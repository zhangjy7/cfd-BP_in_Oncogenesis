# This script is used to download count, clinical information, and other patient information of TCGA project.
library(dplyr)
library(DT)
library(SummarizedExperiment)
library(mgsa)

Projects = read.table('TCGA_projects.tsv', sep = '\t', header = T)

Projects_nms = Projects[,1]
Projects_nms = as.character(Projects_nms)


for (it in 1:11) {
  print((it*3-2):(it*3))
  query_TCGA <- GDCquery(project = Projects_nms[(it*3-2):(it*3)],
                         data.category = "Transcriptome Profiling",
                         data.type = "Gene Expression Quantification",
                         file.type = "htseq.counts.gz"
                         #barcode = listSamples,
                         #legacy = TRUE
  )
  GDCdownload(query_TCGA, directory = "Original Data/Cancers/TCGA_proj/GDCdata_counts")
}

for(it in 1:33){
  clinical <- GDCquery_clinic(project = Projects_nms[it], type = "clinical", save.csv = T)
}

for (it in 1:33){
  query_TCGA <- GDCquery(project = Projects_nms[it],
                         data.category = "Transcriptome Profiling",
                         data.type = "Gene Expression Quantification",
                         file.type = "htseq.counts.gz"
                         #barcode = listSamples,
                         #legacy = TRUE
  )
  info = getResults(query_TCGA)
  write.csv(info, paste0(Projects_nms[it], '_counts.csv'), quote = F, row.names = F)
}
