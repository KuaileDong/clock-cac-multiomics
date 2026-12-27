# R 4.4; Bioconductor 3.20.
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# WGCNA also needs the two Bioconductor packages below.
BiocManager::install(c("limma", "fgsea", "org.Hs.eg.db", "GO.db", "AnnotationDbi", "impute", "preprocessCore"), version="3.20", ask=FALSE, update=FALSE)
cran <- c("data.table", "ggplot2", "patchwork", "ggrepel", "matrixStats", "WGCNA", "svglite", "ragg", "stringr", "scales", "statmod")
install.packages(setdiff(cran, rownames(installed.packages())))
