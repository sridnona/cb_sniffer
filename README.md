	cb_sniffer 
=============

Mutation barcode caller,  calls mutant and ref barcodes from 10x single cell data   
Bams aligned using 10x cellranger pipeline

Usage
----
```{shell}
python3 cb_sniffer.py -h
usage: cb_sniffer.py [-h] [-mq MAPQ] [-bq BASEQ] -r REFERENCE [--pass-only]
                     [--cell-tag TAG] [--umi-tag TAG] [--atac] [--write-mtx]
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
  --cell-tag TAG        BAM tag holding the cell barcode. Default: CB
  --umi-tag TAG         BAM tag holding the UMI. Default: UB. The README lists
                        the tags that common single-cell technologies use
  --atac                scATAC BAM (no UMI tags): count each fragment (read
                        pair) once in place of a UMI, and skip duplicate,
                        secondary and QC-fail reads
  --write-mtx           also write the ref and alt counts per cell as
                        10x-style matrix folders, for Seurat and scanpy, in
                        <upn>_matrix/

```
#### BAM or CRAM
An indexed BAM or CRAM with a cell barcode tag and a UMI tag, such as the `CB` and `UB` tags that Cell Ranger writes. Other tags can be given with `--cell-tag` and `--umi-tag` ([see below](#cell-barcode-and-umi-tags---cell-tag---umi-tag)). For a CRAM, the `-r` FASTA must be the reference it was compressed against.

Reads flagged secondary (0x100) or QC-fail (0x200) are skipped. A secondary alignment is another, lower-scoring placement of a multi-mapping read, not part of the read's true alignment. Duplicate-flagged reads are kept, since Cell Ranger flags all but one read per UMI and that one often doesn't cover the variant; the per-UMI collapse counts each UMI once anyway.

Each read is counted at most once per variant. Where a read is split into several alignments, the primary alignment's call is used, and a supplementary (0x800) alignment counts only when the primary doesn't cover the site, as with split reads across a large deletion or a fusion junction. (CellRanger BAMs usually have none, but long-read single-cell BAMs from minimap2 often do)

The default is to assume the input bam is from scRNA and has CB and UB tags. If none of the reads with a listed barcode have a UMI, the run stops and suggests `--umi-tag` or `--atac`.

#### Cell barcode and UMI tags (`--cell-tag`, `--umi-tag`)
The defaults are `CB` and `UB`, the corrected barcode and UMI in Cell Ranger BAMs. A partial list of tags used in other technologies:

| Technology or pipeline | Cell tag | UMI tag | Options to add | Notes |
|---|---|---|---|---|
| 10x Genomics, Cell Ranger (3', 5', Multiome gene expression) | `CB` | `UB` | none | |
| 10x Genomics, Cell Ranger ATAC, Multiome ATAC | `CB` | none | `--atac` | |
| 10x Genomics Visium v1/v2, Space Ranger | `CB` | `UB` | none | barcodes are spots, not cells |
| 10x Genomics Visium HD, Space Ranger 3.1+ | `sb` | `UB` | `--cell-tag sb` | barcodes are 2 µm squares, named like `s_002um_00012_00345-1` |
| STARsolo | `CB` | `UB` | none | needs `CB UB` in `--outSAMattributes` and a coordinate-sorted BAM |
| Optimus (WARP) | `CB` | `UB` | none | |
| Drop-seq tools (Drop-seq, Seq-Well) | `XC` | `XM` | `--cell-tag XC --umi-tag XM` | |
| zUMIs (Smart-seq3 and others) | `BC` | `UB` | `--cell-tag BC` | reads with no UMI, such as Smart-seq3 internal reads, are skipped |
| BD Rhapsody | `CB` | `MA` | `--umi-tag MA` | cells are numbers. `MA` is the adjusted UMI; `MR` is the raw one |
| Parse Biosciences split-pipe | `CB` | `pN` | `--umi-tag pN` | from user reports, not Parse's documentation, so check your BAM. The same `CB` can occur in different sublibraries: run each sublibrary's BAM separately |
| Illumina DRAGEN Single Cell RNA | `XB` | `RX` | `--cell-tag XB --umi-tag RX` | uncorrected sequences: reads with a barcode error are lost, and a UMI error looks like an extra UMI |
| PacBio Iso-Seq, Kinnex single-cell | `CB` | `XM` | `--umi-tag XM` | see below |
| Oxford Nanopore, `wf-single-cell` | `CB` | `UB` | none | |

- Use error-corrected UMIs when possible. Sequencing errors in UMIs are indistinguishable from unique molecules.
- Reads whose UMI is missing, empty or `-` (used by STARsolo for unassigned UMIs) are skipped.
- PacBio's tag list also has `UB` for the corrected UMI, but says that no tool currently writes it; after `isoseq correct`, the corrected UMI is in `XM`. After `isoseq groupdedup` each read is already one molecule, with no base qualities, so `-bq` has no effect.
- Probe-based assays (10x Flex, Visium v2 (CytAssist), Visium on FFPE tissue, and Visium HD other than Visium HD 3') can't provide variant information and are thus not supported.
- Methods with no UMI, such as Smart-seq2, aren't supported.

UMIs are expected to be corrected for sequencing errors already. cb_sniffer groups reads by their exact cell barcode and UMI, so with uncorrected UMIs, an error in one splits a molecule into two and inflates the counts. The reads don't need to be deduplicated or collapsed into consensus reads first: cb_sniffer combines the reads of each UMI itself, and calls the UMI only if at least 75% of them agree.
- **Short reads:** Cell Ranger corrects UMIs, and writes them to `UB` (the raw ones are in `UR`).
- **Long reads:** UMI errors are more common, so correction matters more. For Oxford Nanopore data, we suggest EPI2ME's [wf-single-cell](https://github.com/epi2me-labs/wf-single-cell), which writes corrected UMIs to `UB` in its tagged BAM. Not every long-read pipeline does this: some put the raw UMI in `UB`, or the corrected one in another tag.

#### Long reads (ONT, PacBio)
Long-read BAMs are run the same way as short-read ones, but be careful with indels in homopolymers (runs of one base). Nanopore sequencing often gets the length of a run wrong, and such a read looks just like one with a 1-base insertion or deletion. In 10x 3' v3 data from an ONT PromethION, this is how often UMIs appeared to have a variant that wasn't there:

| Variant | Alt UMIs |
|---|---|
| SNV | 0.3-2% |
| 1-base deletion, not in a run | 0.5% |
| 1-base deletion in a run of 4 | 5% |
| 1-base deletion in a run of 5 | 17% |
| 1-base deletion in a run of 6 or more | 36-42% |
| 1-base insertion in a run of 5 / 6 / 7 | 3% / 5% / 13% |
| 1-base insertion in a run of 8 or more | 28-39% |

If any of the first 1000 reads at the variants is over 600 bases, the BAM is taken to be long reads, and a warning is printed (and logged) for each insertion or deletion of a homopolymer's own base in a run of 5 or more. These variants are still counted, but don't call a cell mutant from them alone. Raising `-bq` doesn't help: a cutoff of 20 left these rates about the same and lost more of the correct reads. Error rates depend on the platform, chemistry and basecaller; PacBio HiFi data wasn't tested.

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
chr	start	stop	ref	var	gene_name	trv_type
19	4xxx	4xxx	G	A	gene_name	silent/misense/frame_shift  
```

The header line is optional. The first line is treated as a header if it starts with `#` or its `start` column isn't an integer; otherwise it's read as a variant.

Accepted `ref`/`var` notations (`start` and `stop` are 1-based and inclusive):

| Event | Example ref / var | `start` | `stop` |
|-------|-------------------|---------|--------|
| SNV | `G` / `A` | the base | same as `start` |
| Multi-base substitution | `ATC` / `GGC` | first base | last base |
| Deletion, dash style | `CT` / `-` | first deleted base | last deleted base |
| Insertion, dash style | `-` / `AC` | base before the insertion | same as `start`, or `start` + 1 (MAF) |
| Deletion, VCF style | `ACT` / `A` | anchor base (VCF POS) | last base of `ref` |
| Insertion, VCF style | `A` / `AAC` | anchor base (VCF POS) | same as `start` |
| Complex (unequal-length substitution) | `ACCT` / `GCGGGAAA` | first base | last base of `ref` |

0-based coordintes or unsupported characters will cause an error.

#### Reference (`-r`, required)
An indexed FASTA (`samtools faidx`; bgzipped is fine): the reference the reads were aligned to. `-r` is now required. Earlier versions made it optional, and without it matched indels only at the exact position given.

- The ref allele of every variant is checked against it, and a warning is printed if it doesn't match. A chromosome missing from the FASTA stops the run, with a hint if the FASTA has it under the other naming convention (`chr1` vs `1`).
- Indels are left-aligned, both the variant and each read's indels, so an indel in a repeat matches wherever the aligner placed it in the repeat.
- A read is called from its CIGAR only if it's aligned with no soft clip, splice or mismatch across the whole repeat the indel is in, plus 5 bases further on any side where the alignment stops at a clip or splice. Such a read is ref if it has no indel there, and alt if its only indel there is the variant.
- Other reads near an indel, such as reads soft-clipped at an insertion or tandem duplication, or reads with a deletion near their end aligned as mismatches, are realigned. The part of the read near the indel, soft clips included, is aligned (Smith-Waterman, with BWA-MEM's scores) to the reference and to the reference with the indel applied. The read is called if it scores at least 3 better against one than the other. Reads that end inside the repeat score the same against both and aren't counted. A read that scores closer to one but covers the repeat with a different indel there, or with different inserted bases, is a third allele and isn't counted as either. Since an insertion in a repeat could be placed anywhere along it, an alt read must match the alt sequence across the whole repeat.
- A read spliced across the repeat isn't counted.
- Repeats are followed for up to 8000 bases either side of the variant. If a repeat runs further than that, a warning is printed, and the variant's counts may be wrong. Only reads that span a whole repeat can be called, so an indel in a long one needs long reads. Realigning them is slow in repeats of several kb: about 0.2 seconds per read at 3 kb, 0.8 at 6 kb and 5 at 15 kb.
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

For example commands, from running cb_sniffer on a 10x 5' BAM to showing mutant cells on an existing UMAP, see:
- [Seurat](docs/seurat.md)
- [scanpy](docs/scanpy.md)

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
