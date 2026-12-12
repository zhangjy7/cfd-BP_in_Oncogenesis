#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cluster_BP_pairs.py
===================
Optimized, restartable version of the "clustered biological-process (BP) pairs" calculation
(Clustered_GO.py / the 'submitted to cluster' cell of Clustered_GO.ipynb) AND of the combining steps
(p-values, Human_ClustAll_mir.csv, Human_Clust_mir.json).

WHAT IT COMPUTES (unchanged from the original code)
---------------------------------------------------
For every pair of selected GO biological processes (A, B), A before B in the list of selected BPs:
  * pairs that share more than 1/3 of the genes of A or of B are skipped;
  * genes shared by A and B are removed from both sets, then the genes of A and of B that lie within
    1 Mb of each other are counted (a gene pair is 'close' if the distance between the start positions,
    OR the end positions, OR the mid positions is < 1 Mb; chromosomes are separated by the 1e9 offsets in the
    coordinates):  Pair_Gene, AreaGene, ClustGeneA, ClustGeneB
  * the same is done for the transcription factors / miRNAs of the two BPs:  Pair_TF, AreaTF, ClustTFA, ClustTFB
  * random control: the mean (over ITERATIONS random draws) of Pair, Area and Clust for a random gene set of
    the size of the OTHER BP, compared with the real gene set of this BP; the larger of the two means is kept for
    Pair/Area (columns ...R).
  * p-values:  p = 1 - Poisson.cdf(observed, random mean); for the two Clust columns the smaller p is kept.

WHAT IS FASTER
--------------
  * the 'close gene' test uses vectorised numpy instead of Python loops;
  * the random control is computed ONCE per (BP, set size) for all sizes at the same time (a random draw of
    m genes is the first m genes of a random ordering; the statistics for every m are then obtained from the
    positions of the few genes that lie near the BP). The original recomputed it for every pair and looked up
    every random gene with list.index() in a 40,000-element list;
  * work is spread over several processes, every BP is written to its own file, an interrupted run resumes.

STEPS  (--steps nulls,pairs,combine ; default: all)
-----
  nulls   -> <out>/null_tables.npz        random-control means for every BP and every set size
  pairs   -> <out>/Raw_data_miRNA/Human_Clust<N>_mir.csv and .json    (N = index of BP A in the selected list)
  combine -> <out>/Human_ClustAll_mir.csv , <out>/Human_pVal_mir.csv , <out>/Human_Clust_mir.json

REQUIRED INPUT FILES
--------------------
  BPtoGene2.json      genes of every GO BP with coordinates           (datasets/)
  BPtoTF2.json        TFs / miRNAs of every GO BP with coordinates    (datasets/)
  Gene_coord.csv      gene coordinates (ensembl id, start, end, mid)  (datasets/)
  GO_human_ENSG_P.txt OPTIONAL. Defines the gene pool of the random control exactly as the original
                      (genes that have coordinates AND a GO annotation). Without it the pool is the set of
                      genes found in BPtoGene2.json that have coordinates (18,496 genes with the repository files).

Example:
  python cluster_BP_pairs.py --data-dir datasets --out-dir Human_ClustGO --workers 8
  python cluster_BP_pairs.py --data-dir datasets --out-dir Human_ClustGO --go-annot GO_annotation/GO_human_ENSG_P.txt
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import poisson

KEYS = ('Clustered_GO', 'Clustered_Gene', 'Clustered_TF')
COLS = ['BP_indexA', 'BP_nameA', 'BP_indexB', 'BP_nameB', 'Sum_Genes', 'Pos_Gpairs', 'Sum_TFs', 'Pos_Tpairs',
        'Pair_Gene', 'AreaGene', 'ClustGeneA', 'ClustGeneB', 'Pair_GeneR', 'AreaGeneR', 'ClustGeneAR',
        'ClustGeneBR', 'Pair_TF', 'AreaTF', 'ClustTFA', 'ClustTFB', 'Pair_TFR', 'AreaTFR', 'ClustTFAR',
        'ClustTFBR']
PV_COLS = ['Pair_Gene_pV', 'AreaGene_pV', 'ClustGene_pV', 'Pair_TF_pV', 'AreaTF_pV', 'ClustTF_pV']
RAW_DIR = 'Raw_data_miRNA'


# ----------------------------------------------------------------------------------------------------------
# core statistics
# ----------------------------------------------------------------------------------------------------------
def nbr_matrix(c1, c2, thresh):
    """Boolean matrix (len(c1) x len(c2)): True if any of start/end/mid coordinates is closer than `thresh`."""
    if len(c1) == 0 or len(c2) == 0:
        return np.zeros((len(c1), len(c2)), dtype=bool)
    return (np.abs(c1[:, None, :] - c2[None, :, :]) < thresh).any(axis=2)


def cluster_stats(N):
    """Same numbers as the original Gene_clust():
    PairGene  = number of close (A gene, B gene) pairs
    clustArea = number of clustered A genes that share no close B gene with an earlier clustered A gene
    ClustA    = number of A genes with at least one close B gene
    ClustB    = number of B genes with at least one close A gene
    plus the indices (ascending) of the clustered A genes and of the clustered B genes."""
    rows = N.any(axis=1)
    cols = N.any(axis=0)
    pair = int(N.sum())
    clustA = int(rows.sum())
    clustB = int(cols.sum())
    shared = 0
    if clustA > 1:
        Nf = N[rows].astype(np.float32)
        S = Nf @ Nf.T
        shared = int(np.tril(S > 0, -1).any(axis=1).sum())
    return pair, clustA - shared, clustA, clustB, np.nonzero(rows)[0], np.nonzero(cols)[0]


def _expand_ranges(lo, hi):
    cnt = hi - lo
    tot = int(cnt.sum())
    owner = np.repeat(np.arange(len(lo)), cnt)
    offs = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    return owner, lo[owner] + offs


class Pool_:
    """Gene pool for the random control (coordinates sorted per coordinate type for fast range search)."""

    def __init__(self, ids, coords, thresh):
        self.ids = list(ids)
        self.row = {g: i for i, g in enumerate(self.ids)}
        self.coords = coords
        self.P = len(self.ids)
        self.thresh = thresh
        self.order = [np.argsort(coords[:, c], kind='stable') for c in range(3)]
        self.sorted = [coords[o, c] for c, o in enumerate(self.order)]

    def edges(self, xcoords):
        """All (x, pool gene) pairs closer than thresh in at least one coordinate type. Sorted by x, then gene."""
        keys = []
        for c in range(3):
            v = xcoords[:, c]
            lo = np.searchsorted(self.sorted[c], v - self.thresh, side='right')
            hi = np.searchsorted(self.sorted[c], v + self.thresh, side='left')
            owner, idx = _expand_ranges(lo, hi)
            keys.append(owner.astype(np.int64) * self.P + self.order[c][idx])
        keys = np.unique(np.concatenate(keys)) if keys else np.zeros(0, dtype=np.int64)
        return keys // self.P, keys % self.P

    def null_means(self, xcoords, xids, M, iterations, rng):
        """Means over `iterations` random gene sets of size m (m = 1..M, drawn from the pool without the genes of X)
        of [PairGene, clustArea, ClustA] between the real set X and the random set. Returns array (M, 3);
        row m-1 belongs to size m."""
        excl = np.zeros(self.P, dtype=bool)
        for g in xids:
            r = self.row.get(g)
            if r is not None:
                excl[r] = True
        pool_idx = np.nonzero(~excl)[0]
        Pn = len(pool_idx)
        ex, eg = self.edges(xcoords)
        keep = ~excl[eg]
        ex, eg = ex[keep], eg[keep]
        out = np.zeros((M, 3))
        if len(ex) == 0:
            return out
        starts = np.nonzero(np.r_[True, ex[1:] != ex[:-1]])[0]
        _, first_idx, inv = np.unique(eg, return_index=True, return_inverse=True)
        shared_edge = ex[first_idx][inv] < ex          # gene g is also close to an earlier gene of X
        rank = np.full(self.P, M, dtype=np.int64)
        ar = np.arange(M)
        acc_pair = np.zeros(M, dtype=np.int64)
        acc_clu = np.zeros(M, dtype=np.int64)
        acc_sh = np.zeros(M, dtype=np.int64)
        for _ in range(iterations):
            rows = pool_idx[rng.choice(Pn, M, replace=False)]
            rank[rows] = ar                              # position of the gene in the random ordering
            re = rank[eg]
            acc_pair += np.bincount(re, minlength=M + 1)[:M]
            acc_clu += np.bincount(np.minimum.reduceat(re, starts), minlength=M + 1)[:M]
            acc_sh += np.bincount(np.minimum.reduceat(np.where(shared_edge, re, M), starts), minlength=M + 1)[:M]
            rank[rows] = M
        cp, cc, cs = np.cumsum(acc_pair), np.cumsum(acc_clu), np.cumsum(acc_sh)
        out[:, 0] = cp / iterations
        out[:, 1] = (cc - cs) / iterations
        out[:, 2] = cc / iterations
        return out


# ----------------------------------------------------------------------------------------------------------
# data loading
# ----------------------------------------------------------------------------------------------------------
class Ctx:
    pass


def build_context(cfg):
    c = Ctx()
    c.cfg = cfg
    c.thresh = cfg['dist_thresh']
    d = cfg['data_dir']
    with open(os.path.join(d, cfg['bp_gene'])) as f:
        BG = json.load(f)['BP_to_Gene']
    with open(os.path.join(d, cfg['bp_tf'])) as f:
        BT = json.load(f)['BP_to_TF']
    if len(BG) != len(BT) or any(a['GO_index'] != b['GO_index'] for a, b in zip(BG, BT)):
        raise SystemExit('BPtoGene2.json and BPtoTF2.json do not describe the same GO terms in the same order')

    gc = pd.read_csv(os.path.join(d, cfg['gene_coord']))
    gc = gc[gc['external_gene_name'].notnull()].drop_duplicates('ensembl_gene_id')
    coord_ids = gc['ensembl_gene_id'].astype(str).tolist()
    if cfg.get('go_annot'):
        go = pd.read_csv(cfg['go_annot'], sep=';', usecols=['ensmbl'], dtype=str)['ensmbl'].dropna()
        have = set(go)
        pool_mask = np.array([g in have for g in coord_ids])
        pool_src = 'GO annotation file'
    else:
        have = set(g for x in BG for g in x['Genes'])
        pool_mask = np.array([g in have for g in coord_ids])
        pool_src = 'genes of BPtoGene2.json'
    pool_ids = [g for g, m in zip(coord_ids, pool_mask) if m]
    pool_coords = gc[['start_position', 'end_position', 'mid']].to_numpy(dtype=np.float64)[pool_mask]
    c.pool = Pool_(pool_ids, pool_coords, c.thresh)
    c.pool_src = pool_src

    ng = np.array([len(x['Genes']) for x in BG])
    sel = np.where((ng > cfg['min_genes']) & (ng <= cfg['max_genes']))[0]
    c.n = len(sel)
    c.go, c.name = [], []
    c.genes, c.gcoord, c.tfs, c.tcoord = [], [], [], []
    for i in sel:
        g, t = BG[i], BT[i]
        c.go.append(g['GO_index'])
        c.name.append(g['GO_Name'])
        c.genes.append(np.array(g['Genes'], dtype=object))
        c.gcoord.append(np.transpose(np.array((g['Gene_st'], g['Gene_ed'], g['Gene_mid']), dtype=np.float64)).reshape(-1, 3))
        c.tfs.append(np.array(t['TF'], dtype=object))
        c.tcoord.append(np.transpose(np.array((t['TF_st'], t['TF_ed'], t['TF_mid']), dtype=np.float64)).reshape(-1, 3))
    c.ngene = np.array([len(x) for x in c.genes])
    c.ntf = np.array([len(x) for x in c.tfs])
    if any(len(set(x)) != len(x) for x in c.genes + c.tfs):
        raise SystemExit('A gene set contains duplicated ids; this script assumes unique ids (as in the repository files).')

    def membership(sets):
        u = {}
        cols = [np.array([u.setdefault(g, len(u)) for g in s], dtype=np.int64) for s in sets]
        indptr = np.r_[0, np.cumsum([len(x) for x in cols])]
        data = np.ones(indptr[-1], dtype=np.int32)
        idx = np.concatenate(cols) if len(cols) else np.zeros(0, dtype=np.int64)
        M = sparse.csr_matrix((data, idx, indptr), shape=(len(sets), max(len(u), 1)))
        return cols, (M @ M.T).toarray()

    c.gcol, c.OLg = membership(c.genes)
    c.tcol, c.OLt = membership(c.tfs)
    c.Mg = int(c.ngene.max())
    c.Mt = int(max(c.ntf.max(), 1))
    c.null_g = c.null_t = None
    return c


# ----------------------------------------------------------------------------------------------------------
# step 1: random-control tables
# ----------------------------------------------------------------------------------------------------------
_CTX = None


def _init(cfg, null_path=None):
    global _CTX
    _CTX = build_context(cfg)
    if null_path:
        z = np.load(null_path)
        _CTX.null_g, _CTX.null_t = z['gene'], z['tf']


def _null_task(task):
    kind, xi = task
    c = _CTX
    rng = np.random.default_rng([c.cfg['seed'], 0 if kind == 'g' else 1, xi])
    if kind == 'g':
        arr = c.pool.null_means(c.gcoord[xi], c.genes[xi], c.Mg, c.cfg['iterations'], rng)
    else:
        arr = c.pool.null_means(c.tcoord[xi], c.tfs[xi], c.Mt, c.cfg['iterations'], rng)
    return kind, xi, arr


def _params_key(cfg, c):
    return json.dumps({k: cfg[k] for k in ('iterations', 'seed', 'dist_thresh', 'min_genes', 'max_genes')}
                      | {'n': c.n, 'pool': c.pool.P, 'Mg': c.Mg, 'Mt': c.Mt}, sort_keys=True)


def run_nulls(cfg, workers, c):
    path = os.path.join(cfg['out_dir'], 'null_tables.npz')
    key = _params_key(cfg, c)
    if os.path.exists(path) and not cfg['force']:
        z = np.load(path)
        if str(z['key']) == key:
            print('[nulls] reuse', path)
            return path
        print('[nulls] existing table was made with other parameters -> recomputing')
    tasks = [('g', i) for i in range(c.n)] + [('t', i) for i in range(c.n) if c.ntf[i] > 0]
    G = np.zeros((c.n, c.Mg, 3))
    T = np.zeros((c.n, c.Mt, 3))
    t0 = time.time()
    print('[nulls] %d random-control tables, pool = %d genes (%s), %d iterations each'
          % (len(tasks), c.pool.P, c.pool_src, cfg['iterations']))
    it = (map(_null_task, tasks) if workers == 1 else
          Pool(workers, initializer=_init, initargs=(cfg,)).imap_unordered(_null_task, tasks, chunksize=4))
    for k, (kind, xi, arr) in enumerate(it, 1):
        (G if kind == 'g' else T)[xi] = arr
        if k % 100 == 0 or k == len(tasks):
            print('[nulls] %d/%d  %.0fs' % (k, len(tasks), time.time() - t0), flush=True)
    os.makedirs(cfg['out_dir'], exist_ok=True)
    np.savez_compressed(path + '.tmp.npz', gene=G, tf=T, key=key)
    os.replace(path + '.tmp.npz', path)
    return path


# ----------------------------------------------------------------------------------------------------------
# step 2: all pairs of one BP A with every later BP B
# ----------------------------------------------------------------------------------------------------------
def _pair_task(a):
    c = _CTX
    cfg = c.cfg
    out = os.path.join(cfg['out_dir'], RAW_DIR)
    f_csv, f_json = (os.path.join(out, 'Human_Clust%d_mir.%s' % (a, e)) for e in ('csv', 'json'))
    if os.path.exists(f_csv) and os.path.exists(f_json) and not cfg['force']:
        return a, None, 0.0
    t0 = time.time()
    rows = []
    J = {k: [] for k in KEYS}
    nGA, nTA = int(c.ngene[a]), int(c.ntf[a])
    for b in range(a + 1, c.n):
        nGB, nTB = int(c.ngene[b]), int(c.ntf[b])
        olg = int(c.OLg[a, b])
        if olg > nGA * (1 / 3) or olg > nGB * (1 / 3):
            continue                      # >1/3 of the genes shared: pair is not recorded
        J['Clustered_GO'].append({'clust_GOA': c.go[a], 'clust_GOB': c.go[b],
                                  'clust_NameA': c.name[a], 'clust_NameB': c.name[b]})
        row = [c.go[a], c.name[a], c.go[b], c.name[b], nGA + nGB, nGA * nGB, nTA + nTB, nTA * nTB]
        # --- genes
        kA = ~np.isin(c.gcol[a], c.gcol[b], assume_unique=True)
        kB = ~np.isin(c.gcol[b], c.gcol[a], assume_unique=True)
        pair, area, clA, clB, ia, ib = cluster_stats(nbr_matrix(c.gcoord[a][kA], c.gcoord[b][kB], c.thresh))
        rA, rB = c.null_g[a, nGB - 1], c.null_g[b, nGA - 1]
        row += [pair, area, clA, clB, max(rA[0], rB[0]), max(rA[1], rB[1]), rA[2], rB[2]]
        J['Clustered_Gene'].append({'clust_GeneA': c.genes[a][kA][ia].tolist(),
                                    'clust_GeneB': c.genes[b][kB][ib].tolist()})
        # --- TFs / miRNAs
        if nTA * nTB == 0:
            row += [0] * 8
            J['Clustered_TF'].append({'clust_GeneA': [], 'clust_GeneB': []})
        else:
            kA = ~np.isin(c.tcol[a], c.tcol[b], assume_unique=True)
            kB = ~np.isin(c.tcol[b], c.tcol[a], assume_unique=True)
            pair, area, clA, clB, ia, ib = cluster_stats(nbr_matrix(c.tcoord[a][kA], c.tcoord[b][kB], c.thresh))
            rA, rB = c.null_t[a, nTB - 1], c.null_t[b, nTA - 1]
            row += [pair, area, clA, clB, max(rA[0], rB[0]), max(rA[1], rB[1]), rA[2], rB[2]]
            J['Clustered_TF'].append({'clust_GeneA': c.tfs[a][kA][ia].tolist(),
                                      'clust_GeneB': c.tfs[b][kB][ib].tolist()})
        rows.append(row)
    os.makedirs(out, exist_ok=True)
    pd.DataFrame(rows, columns=COLS).to_csv(f_csv + '.tmp', index=False)
    with open(f_json + '.tmp', 'w') as fh:
        json.dump(J, fh)
    os.replace(f_json + '.tmp', f_json)
    os.replace(f_csv + '.tmp', f_csv)      # csv last: a chunk counts as done only when both files exist
    return a, len(rows), time.time() - t0


def run_pairs(cfg, workers, null_path, c):
    todo = list(range(c.n if cfg['max_bp'] is None else min(cfg['max_bp'], c.n)))
    t0 = time.time()
    print('[pairs] %d BPs (A) to process, %d workers' % (len(todo), workers), flush=True)
    it = (map(_pair_task, todo) if workers == 1 else None)
    if workers == 1:
        _init_inline(c, null_path)
    else:
        it = Pool(workers, initializer=_init, initargs=(cfg, null_path)).imap_unordered(_pair_task, todo)
    done = 0
    for a, nrows, sec in it:
        done += 1
        if done % 20 == 0 or done == len(todo):
            print('[pairs] %d/%d  (last: BP %d, %s rows, %.1fs)  total %.0fs'
                  % (done, len(todo), a, nrows, sec, time.time() - t0), flush=True)


def _init_inline(c, null_path):
    global _CTX
    _CTX = c
    z = np.load(null_path)
    c.null_g, c.null_t = z['gene'], z['tf']


# ----------------------------------------------------------------------------------------------------------
# step 3: p-values and final files
# ----------------------------------------------------------------------------------------------------------
def pvalues(df, method):
    def p(obs, mu):
        obs = obs.to_numpy(dtype=float)
        mu = mu.to_numpy(dtype=float)
        return (1 - poisson.cdf(obs, mu)) if method == 'legacy' else poisson.sf(obs, mu)

    def smaller(pa, pb):                     # original: pVal.remove(max(pa, pb)) -> keeps pa only if pa < pb
        return np.where(pa < pb, pa, pb)

    out = pd.DataFrame(index=df.index)
    out['Pair_Gene_pV'] = p(df['Pair_Gene'], df['Pair_GeneR'])
    out['AreaGene_pV'] = p(df['AreaGene'], df['AreaGeneR'])
    out['ClustGene_pV'] = smaller(p(df['ClustGeneA'], df['ClustGeneAR']), p(df['ClustGeneB'], df['ClustGeneBR']))
    pt, at = p(df['Pair_TF'], df['Pair_TFR']), p(df['AreaTF'], df['AreaTFR'])
    ct = smaller(p(df['ClustTFA'], df['ClustTFAR']), p(df['ClustTFB'], df['ClustTFBR']))
    no_tf = (df['Pos_Tpairs'] == 0).to_numpy()
    no_pair = (df['Pair_TF'] == 0).to_numpy()
    for name, v in (('Pair_TF_pV', pt), ('AreaTF_pV', at), ('ClustTF_pV', ct)):
        out[name] = np.where(no_tf, np.nan, np.where(no_pair, 1.0, v))
    return out


def run_combine(cfg, c):
    raw = os.path.join(cfg['out_dir'], RAW_DIR)
    n = c.n if cfg['max_bp'] is None else min(cfg['max_bp'], c.n)
    missing = [i for i in range(n) if not (os.path.exists(os.path.join(raw, 'Human_Clust%d_mir.csv' % i)) and
                                           os.path.exists(os.path.join(raw, 'Human_Clust%d_mir.json' % i)))]
    if missing:
        raise SystemExit('[combine] %d BP files are missing, e.g. %s. Run the "pairs" step first.' % (len(missing), missing[:5]))
    parts = []
    for i in range(n):
        d = pd.read_csv(os.path.join(raw, 'Human_Clust%d_mir.csv' % i))
        parts.append(d)
    df = pd.concat(parts, ignore_index=True)
    pv = pvalues(df, cfg['pvalue_method'])
    final = pd.concat([df, pv], axis=1)
    pv_tab = pd.concat([df[['BP_indexA', 'BP_indexB', 'BP_nameA', 'BP_nameB']], pv], axis=1)
    if cfg['legacy_layout']:               # layout of the notebook: Clust (24 columns) + pVal (10 columns, ids repeated)
        final = pd.concat([df, pv_tab], axis=1)
    out_csv = os.path.join(cfg['out_dir'], 'Human_ClustAll_mir.csv')
    final.to_csv(out_csv, index=False)
    pv_tab.to_csv(os.path.join(cfg['out_dir'], 'Human_pVal_mir.csv'), index=False)
    print('[combine] %s  %s' % (out_csv, final.shape))

    out_json = os.path.join(cfg['out_dir'], 'Human_Clust_mir.json')
    counts = {k: 0 for k in KEYS}
    with open(out_json + '.tmp', 'w') as fh:
        fh.write('{')
        for k, key in enumerate(KEYS):
            fh.write(('' if k == 0 else ', ') + json.dumps(key) + ': [')
            first = True
            for i in range(n):
                with open(os.path.join(raw, 'Human_Clust%d_mir.json' % i)) as jf:
                    items = json.load(jf)[key]
                for it in items:
                    fh.write(('' if first else ', ') + json.dumps(it))
                    first = False
                counts[key] += len(items)
            fh.write(']')
        fh.write('}')
    os.replace(out_json + '.tmp', out_json)
    if any(v != len(final) for v in counts.values()):
        raise SystemExit('[combine] row counts differ between csv (%d) and json %s' % (len(final), counts))
    print('[combine] %s  %d entries per key' % (out_json, len(final)))


# ----------------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data-dir', default='datasets', help='folder with the three input files (default: datasets)')
    ap.add_argument('--bp-gene', default='BPtoGene2.json')
    ap.add_argument('--bp-tf', default='BPtoTF2.json')
    ap.add_argument('--gene-coord', default='Gene_coord.csv')
    ap.add_argument('--go-annot', default=None, help='optional GO_human_ENSG_P.txt (defines the random gene pool as in the original)')
    ap.add_argument('--out-dir', default='Human_ClustGO')
    ap.add_argument('--steps', default='nulls,pairs,combine')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 0))
    ap.add_argument('--iterations', type=int, default=1000, help='random draws per set size (original: 1000)')
    ap.add_argument('--seed', type=int, default=20260101, help='random seed (results are reproducible for a given seed)')
    ap.add_argument('--min-genes', type=int, default=25, help='BPs need MORE than this many genes (original: 25)')
    ap.add_argument('--max-genes', type=int, default=250, help='and at most this many genes (original: 250)')
    ap.add_argument('--dist-thresh', type=float, default=1e6, help='bp distance below which two genes are "close" (original: 1e6)')
    ap.add_argument('--pvalue-method', choices=['legacy', 'sf'], default='legacy',
                    help='legacy = 1 - poisson.cdf (as in the notebook); sf = poisson.sf (same, but exact for tiny p-values)')
    ap.add_argument('--legacy-layout', action='store_true', help='Human_ClustAll_mir.csv with the 10 repeated pVal columns (34 columns)')
    ap.add_argument('--max-bp', type=int, default=None, help='only the first N BPs as BP A (for tests)')
    ap.add_argument('--force', action='store_true', help='recompute even if outputs exist')
    a = ap.parse_args(argv)
    cfg = dict(vars(a))
    cfg['out_dir'] = os.path.abspath(a.out_dir)
    cfg['data_dir'] = os.path.abspath(a.data_dir)
    if a.go_annot:
        cfg['go_annot'] = os.path.abspath(a.go_annot)
    steps = set(a.steps.split(','))
    os.makedirs(cfg['out_dir'], exist_ok=True)
    t0 = time.time()
    c = build_context(cfg)
    print('[setup] %d selected BPs (%d..%d genes), %d with TFs/miRNAs, pool %d genes (%s)  %.1fs'
          % (c.n, c.ngene.min(), c.ngene.max(), (c.ntf > 0).sum(), c.pool.P, c.pool_src, time.time() - t0), flush=True)
    null_path = os.path.join(cfg['out_dir'], 'null_tables.npz')
    if 'nulls' in steps:
        null_path = run_nulls(cfg, a.workers, c)
    if 'pairs' in steps:
        run_pairs(cfg, a.workers, null_path, c)
    if 'combine' in steps:
        run_combine(cfg, c)
    print('[done] %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
