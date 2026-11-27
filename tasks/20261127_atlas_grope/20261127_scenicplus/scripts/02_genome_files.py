# Gene annotation and chromosome sizes for the SCENIC+ snakemake pipeline, in UCSC chromosome style.
# `scenicplus prepare_data download_genome_annotations` cannot do the conversion itself because its NCBI query
# (eutils db=genome) no longer returns an id. Input: Snakemake/genome_annotation_ensembl.tsv (Ensembl biomart,
# written by that command). Output: Snakemake/genome_annotation.tsv, Snakemake/chromsizes.tsv.
import pandas as pd

from src.utils import task_dir

sm = task_dir(__file__) / "Snakemake"
chroms = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
ucsc = {c: "chrM" if c == "MT" else f"chr{c}" for c in chroms}

annot = pd.read_csv(sm / "genome_annotation_ensembl.tsv", sep="\t", dtype={"Chromosome": str})
annot = annot[annot.Chromosome.isin(chroms)].copy()
annot["Chromosome"] = annot.Chromosome.map(ucsc)
annot.to_csv(sm / "genome_annotation.tsv", sep="\t", index=False)
print(f"genes: {len(annot)}, chromosomes: {annot.Chromosome.nunique()}")

sizes = pd.read_csv("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes", sep="\t",
                    header=None, names=["Chromosome", "End"])
sizes = sizes[sizes.Chromosome.isin(ucsc.values())]
sizes.insert(1, "Start", 0)
sizes.to_csv(sm / "chromsizes.tsv", sep="\t", index=False)
print(sizes.to_string(index=False))
