# Adding cb_sniffer variant calls to a Seurat object

This page shows how to count known variants in a 10x 5' single-cell BAM with cb_sniffer, load the counts into an existing Seurat object, and plot the cells that carry a variant on its UMAP. 

## Background

cb_sniffer takes as input known variants (for example somatic mutations called from DNA sequencing of the same sample). For each variant and each cell barcode, it counts the UMIs whose reads carry the ref allele and the alt allele. With `--write-mtx` it also writes those counts as two 10x-style matrices, alt and ref, with variants as rows and cells as columns. Seurat can read them the same way it reads gene expression.

That lets you ask which cells, clusters or cell types carry a mutation - for example, to distinguish malignant from normal cells, or to find the lineages a clonal mutation is in.

Things to expect:
- **The data are sparse.** A cell has a few thousand UMIs spread over all its genes, so at any one site most cells have no reads. A variant can only be seen in cells that express the gene.
- **Short-read kits capture mostly the ends of transcripts** Variants near the start of a transcript get the most reads. Variants far from it, such as in the last exon of a long gene, may get few or none.
- **Both matrices are needed.** A cell with no alt UMIs is ref only if it has ref UMIs, and has no coverage at the site if it has none.

## 1. Inputs from a 10x 5' run

| Input | Where to find it |
|---|---|
| BAM (with its `.bai` index) | `cellranger multi`: `outs/per_sample_outs/<sample>/count/sample_alignments.bam`. `cellranger count`: `outs/possorted_genome_bam.bam` |
| Cell barcodes | the same folder's `sample_filtered_feature_bc_matrix/barcodes.tsv.gz` (`multi`), or `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` (`count`) |
| Reference FASTA | `fasta/genome.fa` in the Cell Ranger reference the run used, e.g. `refdata-gex-GRCh38-2024-A`. It's already indexed |
| Variants | a VCF or TSV, with chromosome names matching the reference (`chr1` for the 10x GRCh38 reference) |

Use the gene expression BAM. 5' runs often include V(D)J libraries, whose outputs are separate and aren't used here. Use the filtered barcodes, so that the matrix columns are the cells in your Seurat object.

## 2. Run cb_sniffer

```shell
run=run1/outs/per_sample_outs/sampleA/count

python3 cb_sniffer.py --write-mtx \
    -r refdata-gex-GRCh38-2024-A/fasta/genome.fa \
    $run/sample_alignments.bam \
    sampleA_somatic.vcf.gz \
    $run/sample_filtered_feature_bc_matrix/barcodes.tsv.gz \
    sampleA
```

Or with the Docker image:

```shell
docker run --rm -v $PWD:/data -w /data mgibio/cb_sniffer \
    cb_sniffer --write-mtx -r refdata-gex-GRCh38-2024-A/fasta/genome.fa \
    $run/sample_alignments.bam sampleA_somatic.vcf.gz \
    $run/sample_filtered_feature_bc_matrix/barcodes.tsv.gz sampleA
```

This writes `sampleA_AllCounts.tsv`, `sampleA_counts_CB.tsv`, `sampleA_counts_UB.tsv` and `sampleA.log`, described in the README, plus the matrix folder:

```
sampleA_matrix/
  alt/          matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz
  ref/          same barcodes and features, ref counts
  variants.tsv  one line per matrix row, with position, alleles, type and gene
```

Rows are variants, in the order of `sampleA_AllCounts.tsv`, named `chrom:start:ref>alt` (with any `_` or `|` changed to `-`). Columns are all the barcodes you supplied, in file order. Values are UMIs.

## 3. Add the counts to the Seurat object

`obj` is your existing Seurat object for this sample. The code matches cells by barcode and gives each cell one of four calls for a variant:

| Call | Meaning |
|---|---|
| `mutant` | at least one alt UMI |
| `ref only` | ref UMIs but no alt |
| `no coverage` | in the barcode list, but no usable UMIs here |
| `not tested` | in your object, but not in the barcode list |

```r
library(Seurat)
library(Matrix)

folder <- "sampleA_matrix"
prefix <- ""    # e.g. "sampleA_" if your cell names look like sampleA_AAAC...-1
suffix <- ""    # e.g. "_1" if merge() added one

alt <- Read10X(file.path(folder, "alt"))
ref <- Read10X(file.path(folder, "ref"))
stopifnot(identical(dimnames(alt), dimnames(ref)))

cells <- paste0(prefix, colnames(alt), suffix)
# cells <- paste0(prefix, sub("-1$", "", colnames(alt)))   # obj has no "-1"
colnames(alt) <- colnames(ref) <- cells

# match by barcode; cells of obj missing from the matrix become empty columns
tested <- colnames(obj) %in% cells
message(sum(tested), " of ", ncol(obj), " cells found in ", folder)
stopifnot("no barcodes match: check prefix, suffix and -1" = any(tested))
align_cells <- function(m, cells) {
  missing <- setdiff(cells, colnames(m))
  empty <- sparseMatrix(i = integer(), j = integer(), x = numeric(),
                        dims = c(nrow(m), length(missing)),
                        dimnames = list(rownames(m), missing))
  as(cbind(m, empty)[, cells, drop = FALSE], "CsparseMatrix")
}
alt <- align_cells(alt, colnames(obj))
ref <- align_cells(ref, colnames(obj))

# separate assays, so variants never mix with gene expression
obj[["ALT"]] <- CreateAssayObject(counts = alt)
obj[["REF"]] <- CreateAssayObject(counts = ref)
```

Don't normalize the ALT and REF assays.

## 4. Call one variant in each cell

```r
head(rownames(alt))    # variant names

v <- "chr17:7675088:C>T"
a <- alt[v, ]
r <- ref[v, ]
obj$vaf <- ifelse(a + r > 0, a / (a + r), NA)
obj$call <- ifelse(!tested, "not tested",
            ifelse(a + r == 0, "no coverage",
            ifelse(a > 0, "mutant", "ref only")))

table(obj$call)
table(obj$seurat_clusters, obj$call)    # calls per cluster
```

For cells with an alt UMI at any variant, use `colnames(obj)[colSums(alt) > 0]`.

## 5. Show the calls on the UMAP

```r
colors <- c("mutant" = "#D55E00", "ref only" = "#0072B2",
            "no coverage" = "gray80", "not tested" = "gray92")

# mutant cells highlighted, all others gray
DimPlot(obj, reduction = "umap",
        cells.highlight = list(mutant = colnames(obj)[obj$call == "mutant"]),
        cols.highlight = colors[["mutant"]], cols = "gray80", sizes.highlight = 1.5)

# all four calls, with mutant cells drawn on top
DimPlot(obj, reduction = "umap", group.by = "call", cols = colors,
        order = c("mutant", "ref only"))

# VAF in covered cells
FeaturePlot(obj, "vaf")
```

The second plot is the one to trust when mutant cells look confined to a few clusters: it shows whether the other clusters were covered at all. Use another reduction with `reduction = "tsne"`.
