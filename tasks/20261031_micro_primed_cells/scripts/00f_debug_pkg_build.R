# 00f_debug_pkg_build.R: R version each relevant package was built under, and where it is installed
cat(R.version.string, "\n.libPaths():", .libPaths(), sep = "\n")
for (p in c("Signac", "SeuratObject", "Seurat", "GenomeInfoDb", "Seqinfo", "GenomicRanges", "IRanges", "S4Vectors", "BiocGenerics")) {
  d <- packageDescription(p)
  cat(sprintf("%-14s %-9s built: %-45s lib: %s | Packaged/Date: %s\n", p, d$Version, d$Built, dirname(dirname(attr(d, "file"))),
              if (!is.null(d$`Date/Publication`)) d$`Date/Publication` else d$Packaged))
}
cat("\nSignac imports:", packageDescription("Signac")$Imports, "\n")
ns <- asNamespace("Signac")
cat("Signac NAMESPACE imports from GenomeInfoDb:", paste(getNamespaceImports("Signac")$GenomeInfoDb, collapse = " "), "\n")
cat("Signac imports from Seqinfo:", paste(getNamespaceImports("Signac")$Seqinfo, collapse = " "), "\n")
cat("GenomeInfoDb::seqinfo identical to Seqinfo::seqinfo:", identical(GenomeInfoDb::seqinfo, Seqinfo::seqinfo), "\n")
cat("existsMethod(seqinfo, ChromatinAssay) on Seqinfo generic:", existsMethod(Seqinfo::seqinfo, "ChromatinAssay"), "\n")
cat("Signac namespace has methods-table entry for seqinfo:",
    any(grepl("seqinfo", ls(ns, all.names = TRUE))), "\n")
print(grep("seqinfo", ls(ns, all.names = TRUE), value = TRUE))
