cb_sniffer 
=============

Mutation barcode caller,  calls mutant and ref barcodes from 10x single cell data   
Bams aligned using 10x cellranger pipeline

Usage
----
```{shell}
python3 cb_sniffer.py -h
usage: cb_sniffer.py [-h] [-mq MAPQ] [-bq BASEQ] -r REFERENCE [--pass-only]
                     [--atac] [--write-mtx]
                     bam_file variant_file barcodes upn

Parse CB barcodes from Single cell rna seq data

positional arguments:
  bam_file              BAM or CRAM file
  variant_file          variants: tsv file (header line optional), or VCF/BCF
                        (optionally gzipped)
  barcodes              list of good barcodes file (may be gzipped)
  upn                   upn/sample name: will be used as prefix for out_file

options:
  -h, --help            show this help message and exit
  -mq, --mapq MAPQ      Skip read with mapq smaller than default : 0
  -bq, --baseq BASEQ    minimum base quality. SNVs and multi-base
                        substitutions: skip reads with a variant base below
                        it. Indels and complex variants: ignore bases below it
                        when calling the read. Default: 1
  -r, --reference REFERENCE
                        reference FASTA the reads were aligned to (indexed,
                        may be bgzipped). Used to check variant ref alleles,
                        to find indels wherever the aligner put them in a
                        repeat, to realign soft-clipped reads at indels, and
                        to decode CRAM input
  --pass-only           VCF input: skip records whose FILTER is not PASS or .
  --atac                scATAC BAM (no UB/UMI tags): count each fragment (read
                        pair) once in place of a UMI, and skip duplicate,
                        secondary and QC-fail reads
  --write-mtx           also write the ref and alt counts per cell as
                        10x-style matrix folders, for Seurat and scanpy, in
                        <upn>_matrix/

```
#### BAM or CRAM
An indexed BAM or CRAM from Cell Ranger, with `CB` and `UB` tags. For a CRAM, the `-r` FASTA must be the reference it was compressed against.

Reads flagged secondary (0x100) or QC-fail (0x200) are skipped. A secondary alignment is another, lower-scoring placement of a multi-mapping read, not part of the read's true alignment. Duplicate-flagged reads are kept, since Cell Ranger flags all but one read per UMI and that one often doesn't cover the variant; the per-UMI collapse counts each UMI once anyway.

Each read is counted at most once per variant. Where a read is split into several alignments, the primary alignment's call is used, and a supplementary (0x800) alignment counts only when the primary doesn't cover the site, as with split reads across a large deletion or a fusion junction. (CellRanger BAMs usually have none, but long-read single-cell BAMs from minimap2 often do)

The default is to assume the input bam is from scRNA and has CB and UB tags. If none of the reads with a listed barcode have a `UB` tag, the run stops and suggests `--atac`.

#### scATAC and Multiome (`--atac`)
scATAC BAMs (Cell Ranger ATAC or ARC) have `CB` tags but no `UB` UMIs. With `--atac`:
- Each fragment (read name) takes the place of a UMI. Both mates of a pair are counted, and the 75% consensus rule is applied per fragment, so overlapping mates count once and a fragment whose mates disagree is dropped.
- Reads flagged duplicate (0x400), secondary (0x100) or QC-fail (0x200) are skipped. Supplementary reads are handled as described above.
- The output columns are unchanged: in `_counts_UB.tsv` and the `CB:UB_barcodes` column, the barcode is `CB:read_name`.
- For Multiome (ARC) runs, Cell Ranger translates ATAC barcodes to their paired gene expression barcodes, so the same barcode list works for both BAMs.
- ATAC reads are aligned with bwa (MAPQ 0-60), so `-mq 30` is a reasonable filter.
- ATAC coverage at any one site is sparse, and outside open chromatin there may be no reads at all; expect far fewer cells per variant than with scRNA.

If `--atac` is given but the reads have `UB` tags, a warning is printed and reads are still counted per fragment, not per UMI.

#### Variant file
Either a VCF/BCF file (plain, gzipped or bgzipped, no index needed) or a tab-separated file. The format is detected from the file contents.

##### VCF
- Each ALT allele of a multi-allelic record is counted separately, as its own output row.
- Symbolic (`<DEL>`), breakend and `*` alleles are skipped with a warning.
- `--pass-only` skips records whose FILTER isn't `PASS` or `.`.
- In the output, `gene` is the record's `ID` (`.` if missing), and `type` is the variant kind: `snp`, `mnp`, `ins`, `del` or `complex`.
- Sample columns are ignored.

##### TSV
```{shell}
chrm	start	stop	ref	var	gene_name	trv_type
19	4xxx	4xxx	G	A	gene_name	silent/misense/frame_shift  
```

The header line is optional. The first line is treated as a header if it starts with `#` or its `start` column isn't an integer; otherwise it's read as a variant.

Accepted `ref`/`var` notations (`start` is 1-based; `stop` isn't used):

| Event | Example ref / var | `start` |
|-------|-------------------|---------|
| SNV | `G` / `A` | the base |
| Multi-base substitution | `ATC` / `GGC` | first base |
| Deletion, dash style | `CT` / `-` | first deleted base |
| Insertion, dash style | `-` / `AC` | base before the insertion |
| Deletion, VCF style | `ACT` / `A` | anchor base (VCF POS) |
| Insertion, VCF style | `A` / `AAC` | anchor base (VCF POS) |
| Complex (unequal-length substitution) | `ACCT` / `GCGGGAAA` | first base |

Shared padding bases are trimmed, so `TG` / `CG` is counted as the SNV `T` / `C`, and `ACCT` / `ACGGGAAT` as the complex variant `C` / `GGGAA` at the third base. A variant whose ref and alt are the same is skipped with a warning.
For multi-base substitutions, only reads covering every base without a gap are counted, and every base must pass `-bq`: a single base below it drops the read.

#### Reference (`-r`, required)
An indexed FASTA (`samtools faidx`; bgzipped is fine): the reference the reads were aligned to. `-r` is now required. Earlier versions made it optional, and without it matched indels only at the exact position given.

- The ref allele of every variant is checked against it, and a warning is printed if it doesn't match. A chromosome missing from the FASTA stops the run, with a hint if the FASTA has it under the other naming convention (`chr1` vs `1`).
- Indels are left-aligned, both the variant and each read's indels, so an indel in a repeat matches wherever the aligner placed it in the repeat.
- A read is called from its CIGAR only if it's aligned with no soft clip, splice or mismatch across the whole repeat the indel is in, plus 5 bases further on any side where the alignment stops at a clip or splice. Such a read is ref if it has no indel there, and alt if its only indel there is the variant.
- Other reads near an indel, such as reads soft-clipped at an insertion or tandem duplication, or reads with a deletion near their end aligned as mismatches, are realigned. The part of the read near the indel, soft clips included, is aligned (Smith-Waterman, with BWA-MEM's scores) to the reference and to the reference with the indel applied. The read is called if it scores at least 3 better against one than the other. Reads that end inside the repeat score the same against both and aren't counted. A read that scores closer to one but covers the repeat with a different indel there, or with different inserted bases, is a third allele and isn't counted as either. Since an insertion in a repeat could be placed anywhere along it, an alt read must match the alt sequence across the whole repeat.
- A read spliced across the repeat isn't counted.
- Bases below `-bq` count for neither allele. A read with one in the repeat or the 5 bases either side, or in its inserted bases, is realigned rather than called from its CIGAR, and low-quality bases are replaced by N (which scores 0 against any base) before it is realigned. A read whose low-quality bases are the ones that tell ref from alt, such as an insertion's bases, isn't counted.
- Complex variants (ref and alt differ in length after trimming, e.g. `ACCT` / `GCGGGAAA`) can be aligned in many ways: as mismatches plus an insertion or deletion, as a deletion next to an insertion, or soft-clipped. A read is called ref from its CIGAR if it matches the reference across the substitution and 5 bases either side, as above. Every other read that reaches the substitution is realigned to the reference and to the reference with the substitution applied.

SNPs and multi-base substitutions use the reference only for the ref allele check.

#### barcodes
One barcode per line, plain or gzipped (e.g. Cell Ranger's `barcodes.tsv.gz`), detected from the file contents.
```{shell}
AACCTGAGAATGTTG-1
AAACCTGAGCTACCGC-1
AAACCTGAGCTGCCCA-1
AAACCTGAGGTCGGAT-1
AAACCTGAGTACGATA-1
AAACCTGAGTGCAAGC-1
AAACCTGAGTGCCATT-1
AAACCTGAGTGGAGTC-1
AAACCTGCAAAGTGCG-1
AAACCTGCATAAGACA-1
```

### Output files 
    1. variant list with barcodes supporting a variant :_AllCounts.tsv
    2. read counts for Chromium cellular barcode sequence(CB_tag) : _counts_CB.tsv
    3. read counts for Chromium molecular barcode(UB_tag): _counts_UB.tsv (with --atac: per fragment)
    4. with --write-mtx, ref and alt counts per cell as 10x-style matrix folders: _matrix/ (see below)


* Additional info on tags
[bam_tags](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/output/bam)


### Matrix output for Seurat and scanpy (`--write-mtx`)

`--write-mtx` also writes the per-cell counts as two 10x-style folders, in addition to the usual outputs:

```
sample_matrix/
  alt/          matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz
  ref/          same barcodes and features, ref counts
  variants.tsv  one line per matrix row, with position, alleles, type and gene
```

Rows are variants, in the order of `_AllCounts.tsv`. Columns are all the barcodes you supplied, in file order. Values are UMIs (fragments with `--atac`), the same as in `_counts_CB.tsv`. Variants are named `chrom:start:ref>alt`, with any `_` or `|` changed to `-`.

Always use both matrices. A cell with alt = 0 is ref only if ref > 0, and has no coverage if ref = 0.

The code below matches cells by barcode and gives each cell one of four calls:

| Call | Meaning |
|---|---|
| `mutant` | at least one alt UMI |
| `ref only` | ref UMIs but no alt |
| `no coverage` | in the barcode list, but no usable UMIs here |
| `not tested` | in your object, but not in the barcode list |

`ref only` does not mean wild type. With one or two UMIs, a heterozygous cell often shows only the ref allele.

Barcodes must match exactly. If few cells are found, compare the names on each side: Cell Ranger barcodes end in `-1`, some tools remove it, and merging samples usually adds a prefix or suffix. Set `prefix` and `suffix` to match, or use the commented line if your object has no `-1`. For several samples, do this for each sample before merging, since the same barcode can occur in more than one.

#### Seurat

`obj` is your existing Seurat object.

```r
library(Seurat)
library(Matrix)

folder <- "sample_matrix"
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

# VAF and call for one variant
v <- "1:13625741:T>C"
a <- alt[v, ]
r <- ref[v, ]
obj$vaf <- ifelse(a + r > 0, a / (a + r), NA)
obj$call <- ifelse(!tested, "not tested",
            ifelse(a + r == 0, "no coverage",
            ifelse(a > 0, "mutant", "ref only")))
```

To show the cells positive for that variant on the UMAP the object already has:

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
```

The second plot is the one to trust when mutant cells look confined to a few clusters: it shows whether the other clusters were covered at all. Use another reduction with `reduction = "tsne"`, and `FeaturePlot(obj, "vaf")` to color by VAF. For cells positive for any variant, use `colnames(obj)[colSums(alt) > 0]`. Don't normalize the ALT and REF assays.

#### scanpy

`adata` is your existing AnnData object.

```python
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

folder = "sample_matrix"
prefix = ""     # e.g. "sampleA_" if your cell names look like sampleA_AAAC...-1
suffix = ""     # e.g. "-0" if anndata.concat(..., index_unique="-") added one

# gex_only=False is required: these are not gene expression features
alt = sc.read_10x_mtx(f"{folder}/alt", gex_only=False)
ref = sc.read_10x_mtx(f"{folder}/ref", gex_only=False)
assert alt.obs_names.equals(ref.obs_names) and alt.var_names.equals(ref.var_names)

names = prefix + alt.obs_names + suffix
# names = prefix + alt.obs_names.str.replace(r"-1$", "", regex=True)   # adata has no "-1"

# match by barcode; cells of adata missing from the matrix become empty rows
row = names.get_indexer(adata.obs_names)
tested = row >= 0
print(f"{tested.sum()} of {adata.n_obs} cells found in {folder}")
assert tested.any(), "no barcodes match: check prefix, suffix and -1"
pick = sparse.csr_matrix(
    (np.ones(tested.sum(), dtype="float32"), (np.flatnonzero(tested), row[tested])),
    shape=(adata.n_obs, alt.n_obs))
alt_counts, ref_counts = (pick @ alt.X).tocsr(), (pick @ ref.X).tocsr()

# a separate AnnData for variants: same cells as adata, one layer per allele
info = pd.read_csv(f"{folder}/variants.tsv", sep="\t", index_col="name",
                   dtype={"chrm": str}, keep_default_na=False)
snv = sc.AnnData(alt_counts, obs=pd.DataFrame({"tested": tested}, index=adata.obs_names),
                 var=info.loc[alt.var_names],
                 layers={"alt": alt_counts, "ref": ref_counts})

# or carry the counts inside adata; columns are named by adata.uns["variants"]
adata.obsm["snv_alt"] = alt_counts
adata.obsm["snv_ref"] = ref_counts
adata.uns["variants"] = snv.var_names.to_numpy(dtype=str)

# VAF and call for one variant
v = "1:13625741:T>C"
a = snv[:, v].layers["alt"].toarray().ravel()
r = snv[:, v].layers["ref"].toarray().ravel()
depth = a + r
adata.obs["vaf"] = np.divide(a, depth, out=np.full(len(a), np.nan), where=depth > 0)
adata.obs["call"] = pd.Categorical(
    np.select([~tested, depth == 0, a > 0], ["not tested", "no coverage", "mutant"], "ref only"))
```

To show the cells positive for that variant on the UMAP already in `adata.obsm["X_umap"]`:

```python
colors = {"mutant": "#D55E00", "ref only": "#0072B2",
          "no coverage": "#CCCCCC", "not tested": "#EBEBEB"}

# mutant cells highlighted, all others gray
sc.pl.umap(adata, color="call", groups=["mutant"], palette=colors, na_color="#CCCCCC")

# all four calls, with mutant cells drawn on top
on_top = np.argsort(adata.obs["call"].map(list(colors)[::-1].index).astype(int), kind="stable")
sc.pl.umap(adata[on_top].copy(), color="call", palette=colors)
```

The second plot is the one to trust when mutant cells look confined to a few clusters: it shows whether the other clusters were covered at all. Use `sc.pl.umap(adata, color="vaf")` to color by VAF. For cells positive for any variant, use `np.asarray(alt_counts.sum(axis=1)).ravel() > 0`.

The counts can't go in `adata.layers`, because layers must have the same genes as `adata`. To save the variant object, use `snv.write_h5ad("sample_snv.h5ad")`. Recent scanpy versions print a `FutureWarning` for `sc.read_10x_mtx`; `sc.io.read_10x_mtx` is the new name.

Dependencies
-------

python3  
pysam and biopython (versions pinned in `requirements.txt`)  

Docker image
----------
[mgibio/cb_sniffer](https://hub.docker.com/r/mgibio/cb_sniffer) (built from the `Dockerfile` in this repo; linux/amd64). The image puts a `cb_sniffer` command on the `PATH`.

```{shell}
docker run --rm -v $PWD:/data -w /data mgibio/cb_sniffer \
    cb_sniffer -r ref.fa sample.bam variants.vcf barcodes.tsv.gz sample
```

On LSF:
```{shell}
LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub -Is -q research-hpc -a "docker(mgibio/cb_sniffer)" /bin/bash
```

To build it yourself:
```{shell}
docker build --platform linux/amd64 -t mgibio/cb_sniffer .
```
