suppressPackageStartupMessages({library(Signac); library(GenomicRanges)})
for (p in c("Signac","GenomeInfoDb","GenomicRanges","Seqinfo","IRanges","S4Vectors")) cat(p, if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "absent", "\n")
m <- Matrix::sparseMatrix(i=c(1,2,3), j=c(1,2,3), x=1, dims=c(3,3), dimnames=list(c("chr1-100-200","chr1-300-400","chr2-100-200"), paste0("c",1:3)))
a <- tryCatch(CreateChromatinAssay(m, sep=c("-","-")), error=function(e) {cat("no genome:", conditionMessage(e), "\n"); NULL})
if (!is.null(a)) { cat("no-genome ok\n"); print(tryCatch(GenomeInfoDb::genome(a), error=function(e) conditionMessage(e))) }
b <- tryCatch(CreateChromatinAssay(m, sep=c("-","-"), genome="hg38"), error=function(e) {cat("genome=hg38:", conditionMessage(e), "\n"); NULL})
cat("seqinfo methods:\n"); print(showMethods(GenomeInfoDb::seqinfo, printTo=FALSE)[1:15])
