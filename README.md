# TRBV9 / TDEP — TCR Beta Chain Analysis Pipeline

End-to-end pipeline for T-cell receptor beta chain (TCR-β) V/C gene usage analysis from Oxford Nanopore sequencing data. Takes raw FASTQ files demultiplexed by barcode, filters and aligns reads, assembles clonotypes with TRUST4, and produces per-barcode gene usage tables and plots plus a cross-barcode comparison.

---

## What It Does

One script: `tcrb_pipeline.sh`

Run it once and it handles everything automatically — environment setup, read filtering, alignment, clonotype assembly, summarisation, and plotting.

### Pipeline steps (per barcode)

**Step 1 — Merge and filter**
All `.fastq` or `.fastq.gz` files in the barcode directory are concatenated into a single merged file. Reads are then filtered with NanoFilt to remove low-quality (default Q < 8) and short (default < 100 bp) reads. Raw and passing read counts are reported.

**Step 2 — Read classification**
The filtered reads are aligned to the IMGT TCR reference (`bcrtcr.fa`) using minimap2 in `map-ont` mode. The resulting SAM is parsed in Python: secondary and supplementary alignments are discarded, and each read is assigned to its best-matching TCR gene (TRB genes are prioritised over other mapped genes; within TRB, highest MAPQ wins). Counts per TRBV/TRBC gene are written to a TSV.

**Step 3 — TRUST4 clonotype assembly**
TRUST4 is run on the filtered FASTQ to assemble full clonotypes (CDR3 sequences with V/D/J/C assignments). Clonotypes with fewer than `MIN_CLONO_READS` supporting reads (default 3) are discarded. TRUST4 output is a TSV with CDR3 nucleotide/amino acid sequences, V/D/J/C gene assignments, and read counts.

**Step 4 — Summarise and plot**
Read-level gene counts (from Step 2) and clonotype-level V/C counts (from TRUST4) are merged into a final usage table. A bar chart is produced showing read counts and clonotype counts side by side for every detected TRBV and TRBC gene.

**After all barcodes — cross-barcode comparison**
A final grouped bar chart is generated showing TRBV/TRBC read-level counts for all barcodes on the same axes, for direct comparison.

---

## Configuration

All variables are at the top of `tcrb_pipeline.sh`. Edit these before running.

### Barcode map

```bash
declare -A BARCODES=(
    [barcode21]="./barcode21"
    [barcode22]="./barcode22"
    [barcode23]="./barcode23"
    [barcode24]="./barcode24"
)
```

Keys are sample labels (used in output filenames and plot titles). Values are paths to the directories containing FASTQ files for that barcode. Paths can be relative or absolute.

### Settings

```bash
OUTDIR="./results"          # Where all output goes
THREADS=8                   # CPU threads for minimap2 and TRUST4
MIN_QUALITY=8               # NanoFilt minimum mean read quality
MIN_LENGTH=100              # NanoFilt minimum read length (bp)
ENV_NAME="tcr_env"          # Conda environment name (created automatically if absent)
REF="$HOME/tcr_reference/bcrtcr.fa"   # IMGT TCR reference FASTA
MIN_CLONO_READS=3           # Minimum reads for a clonotype to be reported
```

`REF` is downloaded automatically from the TRUST4 GitHub repository on first run if not present. To use a custom reference, place your FASTA at the path specified in `REF` before running.

---

## Running

```bash
bash tcrb_pipeline.sh
```

On first run, the script will:
1. Create the conda environment `tcr_env`
2. Install all dependencies (TRUST4, NanoFilt, minimap2, samtools, pandas, matplotlib)
3. Download the IMGT TCR reference if not already at `REF`

Subsequent runs skip steps 1–3 and go straight to processing.

---

## Output

All output is written to `OUTDIR` (default `./results`). Each barcode gets its own subdirectory.

```
results/
├── barcode21/
│   ├── barcode21_merged.fastq.gz          # Merged raw reads
│   ├── barcode21_filtered.fastq           # Quality/length filtered reads
│   ├── barcode21.sam                      # minimap2 alignment
│   ├── barcode21.minimap2.log             # minimap2 log
│   ├── barcode21_read_counts.tsv          # Per-gene read counts (Step 2)
│   ├── barcode21_report.tsv               # TRUST4 clonotype report (Step 3)
│   ├── barcode21.trust4.log               # TRUST4 log
│   ├── barcode21_final_usage.tsv          # Merged read + clonotype counts (Step 4)
│   └── barcode21_FINAL_plot.png           # Per-barcode bar chart (Step 4)
├── barcode22/
│   └── ...
└── ALL_barcodes_comparison.png            # Cross-barcode comparison plot
```

### `{barcode}_read_counts.tsv`

Raw read-level gene counts from minimap2 alignment. One row per gene.

| Column | Description |
|--------|-------------|
| gene | TRBV or TRBC gene name (allele stripped, e.g. TRBV9) |
| read_count | Number of primary reads assigned to this gene |

### `{barcode}_report.tsv`

TRUST4 clonotype output. One row per assembled clonotype.

| Column | Description |
|--------|-------------|
| count | Number of reads supporting this clonotype |
| freq | Clonotype frequency |
| cdr3nt | CDR3 nucleotide sequence |
| cdr3aa | CDR3 amino acid sequence |
| V | V gene assignment |
| D | D gene assignment |
| J | J gene assignment |
| C | C gene assignment |
| cid | Clonotype ID |
| cid_full | Full clonotype ID |

### `{barcode}_final_usage.tsv`

Final merged table used for plotting. Only TRBV and TRBC genes are included. Clonotype counts are from TRUST4 paired clonotypes (must have both TRBV and TRBC assignment).

| Column | Description |
|--------|-------------|
| gene | TRBV or TRBC gene |
| read_count | Reads mapped to this gene (Step 2) |
| clonotype_count | Sum of reads in TRUST4 clonotypes using this V or C gene |

### `{barcode}_FINAL_plot.png`

Grouped bar chart: read counts (dark blue for TRBV, red for TRBC) alongside clonotype counts (lighter shades) for every detected gene. Title shows the minimum clonotype read threshold applied.

### `ALL_barcodes_comparison.png`

One grouped bar per gene, with one bar per barcode. Allows direct visual comparison of TRBV/TRBC usage across all samples.

---

## Dependencies

All installed automatically into the `tcr_env` conda environment on first run.

| Tool | Purpose |
|------|---------|
| TRUST4 | CDR3 clonotype assembly |
| NanoFilt | Read quality and length filtering |
| minimap2 | ONT-mode alignment to IMGT reference |
| samtools | SAM/BAM utilities |
| pandas | Read count parsing and merging |
| matplotlib | Bar chart generation |

Manual install if needed:

```bash
conda create -n tcr_env python=3.10
conda activate tcr_env
conda install -c bioconda -c conda-forge trust4 nanofilt seqkit samtools minimap2
pip install pandas matplotlib
```

---

## Reference

The pipeline uses the IMGT + C region reference distributed with TRUST4:

```
https://raw.githubusercontent.com/liulab-dfci/TRUST4/master/human_IMGT+C.fa
```

Downloaded automatically to `~/tcr_reference/bcrtcr.fa` on first run. To use a different reference (e.g. mouse), download the appropriate FASTA and set the `REF` variable accordingly.

---

## Directory Structure

```
TRBV9_TDEP/
├── tcrb_pipeline.sh        # The pipeline — this is the only file you run
├── README.md
└── results/                # Created on run — all output goes here
```

Place your barcode FASTQ directories alongside the script, or provide absolute paths in the `BARCODES` map.
