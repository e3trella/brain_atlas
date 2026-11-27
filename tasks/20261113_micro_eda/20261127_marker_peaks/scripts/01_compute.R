# 01_compute.R: per subtype, the number of cells with each ATAC peak open (all kept cells, and cells with measured
# ATAC only), ATAC depth per subtype, and the peaks of the marker genes. The only script that loads the Seurat object.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(data.table); library(Matrix); library(GenomicRanges)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)
dcfg <- yaml::read_yaml(cfg$dotplot_config)
subtypes <- names(dcfg$subtypes)
genes <- unique(unlist(dcfg$gene_blocks, use.names = FALSE))

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))   # corrected metadata replaces obj@meta.data
A <- LayerData(obj, assay = "ATAC", layer = "counts")
stopifnot(all(A@x == 1))                       # binary peak matrix
annot <- Annotation(obj[["ATAC"]])
rm(obj); invisible(gc())

# Cells kept
st <- as.character(md[[cfg$subtype_col]])
keep <- which(!md$DISEASE %in% cfg$exclude_diseases & !st %in% cfg$exclude_subtypes)
stopifnot(setequal(unique(st[keep]), subtypes))
cells <- data.table(i = keep, subtype = factor(st[keep], levels = subtypes),
                    measured = md$DATA_MODALITY[keep] %in% cfg$measured_atac_modalities,
                    depth = colSums(A)[keep])   # open peaks per cell
cat("cells kept:", nrow(cells), "of", nrow(md), "| measured ATAC:", sum(cells$measured), "\n")
cat("open peaks per cell == nCount_ATAC:", all(cells$depth == md$nCount_ATAC[keep]), "\n")

# Peaks x subtypes: number of cells with the peak open
count_open <- function(idx) {
  f <- cells$subtype[idx]
  G <- sparseMatrix(i = cells$i[idx], j = as.integer(f), x = 1, dims = c(ncol(A), nlevels(f)),
                    dimnames = list(NULL, levels(f)))
  as.matrix(A %*% G)
}
open <- list(all = count_open(seq_len(nrow(cells))), measured = count_open(which(cells$measured)))
dep <- rbind(cells[, .(set = "all", n_cells = .N, mean_depth = mean(depth), median_depth = median(depth)), by = subtype],
             cells[measured == TRUE, .(set = "measured", n_cells = .N, mean_depth = mean(depth),
                                       median_depth = median(depth)), by = subtype])
dep <- dep[order(set, match(subtype, subtypes))]
saveRDS(list(open = open, subtypes = dep), file.path(out, "subtype_open_counts.rds"))
fwrite(dep, file.path(out, "tables", "subtype_depth.csv"))
print(dep)

# Peaks of the marker genes: overlap with gene body (all transcripts) + upstream_bp upstream of the TSS
if (!any(grepl("^chr", GenomeInfoDb::seqlevels(annot)))) GenomeInfoDb::seqlevelsStyle(annot) <- "UCSC"
cat("marker genes not in the annotation:", setdiff(genes, annot$gene_name), "\n")
ga <- annot[annot$gene_name %in% genes & as.character(strand(annot)) != "*"]   # "gap" entries are unstranded
gb <- unlist(range(split(ga, ga$gene_name)))
gb$gene <- names(gb)
stopifnot(!anyDuplicated(gb$gene))
reg <- Extend(gb, upstream = cfg$upstream_bp)
pk <- StringToGRanges(rownames(A))
cat("peaks per chromosome:\n"); print(table(as.character(seqnames(pk))))
ov <- findOverlaps(pk, reg)
no <- setdiff(genes, gb$gene[subjectHits(ov)])
nn <- distanceToNearest(gb[match(no, gb$gene)], pk)   # no hit if the chromosome has no peak
cat("genes without a peak, distance to the nearest peak (bp):\n")
print(data.table(gene = no, chr = as.character(seqnames(gb))[match(no, gb$gene)],
                 distance = mcols(nn)$distance[match(seq_along(no), queryHits(nn))]))
q <- queryHits(ov); s <- subjectHits(ov)
mid <- (start(pk)[q] + end(pk)[q]) / 2
minus <- as.character(strand(gb))[s] == "-"
tss <- ifelse(minus, end(gb)[s], start(gb)[s])   # outermost TSS of the gene
blk <- rbindlist(lapply(names(dcfg$gene_blocks), function(b) data.table(gene = dcfg$gene_blocks[[b]], block = b)))
pg <- data.table(peak = rownames(A)[q], gene = gb$gene[s], dist_tss = ifelse(minus, tss - mid, mid - tss))   # > 0: downstream
pg <- merge(pg, blk, by = "gene")
fwrite(pg, file.path(out, "tables", "marker_gene_peaks.csv"))
n <- pg[, .N, by = gene][match(genes, gene)][, gene := genes][is.na(N), N := 0L]
cat("peaks per marker gene:\n"); print(n, nrows = 100)
cat("peaks:", uniqueN(pg$peak), "| genes without a peak:", n[N == 0, gene], "\n")

writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
cat("done\n")
