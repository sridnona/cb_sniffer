# Adding cb_sniffer variant calls to a scanpy AnnData object

This page shows how to count known variants in a 10x 5' single-cell BAM with cb_sniffer, load the counts alongside an existing AnnData object, and show the cells that carry a variant on its UMAP. The commands are examples with placeholder file names. A full worked example with data will follow.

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

Use the gene expression BAM. 5' runs often include V(D)J libraries, whose outputs are separate and aren't used here. Use the filtered barcodes, so that the matrix barcodes are the cells in your AnnData object.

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
  variants.tsv  one line per variant, with position, alleles, type and gene
```

Variants are in the order of `sampleA_AllCounts.tsv`, named `chrom:start:ref>alt` (with any `_` or `|` changed to `-`). Barcodes are all the ones you supplied, in file order. Values are UMIs.

## 3. Load the counts

`adata` is your existing AnnData object for this sample. The code matches cells by barcode and gives each cell one of four calls for a variant:

| Call | Meaning |
|---|---|
| `mutant` | at least one alt UMI |
| `ref only` | ref UMIs but no alt |
| `no coverage` | in the barcode list, but no usable UMIs here |
| `not tested` | in your object, but not in the barcode list |

```python
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

folder = "sampleA_matrix"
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
```

The counts can't go in `adata.layers`, because layers must have the same genes as `adata`. To save the variant object, use `snv.write_h5ad("sampleA_snv.h5ad")`. Recent scanpy versions print a `FutureWarning` for `sc.read_10x_mtx`; `sc.io.read_10x_mtx` is the new name.

## 4. Call one variant in each cell

```python
print(snv.var_names[:5])    # variant names

v = "chr17:7675088:C>T"
a = snv[:, v].layers["alt"].toarray().ravel()
r = snv[:, v].layers["ref"].toarray().ravel()
depth = a + r
adata.obs["vaf"] = np.divide(a, depth, out=np.full(len(a), np.nan), where=depth > 0)
adata.obs["call"] = pd.Categorical(
    np.select([~tested, depth == 0, a > 0], ["not tested", "no coverage", "mutant"], "ref only"))

print(adata.obs["call"].value_counts())
print(pd.crosstab(adata.obs["leiden"], adata.obs["call"]))    # calls per cluster
```

For cells with an alt UMI at any variant, use `np.asarray(alt_counts.sum(axis=1)).ravel() > 0`.

## 5. Show the calls on the UMAP

This uses the UMAP already in `adata.obsm["X_umap"]`.

```python
colors = {"mutant": "#D55E00", "ref only": "#0072B2",
          "no coverage": "#CCCCCC", "not tested": "#EBEBEB"}

# mutant cells highlighted, all others gray
sc.pl.umap(adata, color="call", groups=["mutant"], palette=colors, na_color="#CCCCCC")

# all four calls, with mutant cells drawn on top
on_top = np.argsort(adata.obs["call"].map(list(colors)[::-1].index).astype(int), kind="stable")
sc.pl.umap(adata[on_top].copy(), color="call", palette=colors)

# VAF in covered cells
sc.pl.umap(adata, color="vaf")
```

The second plot is the one to trust when mutant cells look confined to a few clusters: it shows whether the other clusters were covered at all.
