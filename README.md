# ITS2 — Mosquito ITS2 Species Identification Pipeline

ITS2 is a Nextflow pipeline for identifying mosquito species from ONT sequencing data using the ITS2 (internal transcribed spacer 2) marker. It processes raw MinKNOW FASTQ output through adapter trimming, quality filtering, and two-phase competitive reference mapping, then BLASTs a polished consensus against NCBI nt (Culicidae-restricted) to assign species identity. A phylogenetic tree is built automatically across all samples in every run. Identification confidence follows ITS2-appropriate thresholds: ≥ 99 % identity for species-level, 95–98 % for genus-level.

---

## Contents

1. [Quick-Start Guide](#quick-start-guide)
2. [Requirements](#requirements)
3. [Run the Pipeline](#run-the-pipeline)
4. [Run Parameters](#run-parameters)
5. [Input Structure](#input-structure)
6. [Output Files](#output-files)
7. [Authors and Acknowledgements](#authors-and-acknowledgements)

---

## Quick-Start Guide

```bash
# 1. Clone
git clone https://github.com/Nunanii/ITS2-Mosquito-ITS2-Species-Identification-Pipeline.git
cd ITS2-Mosquito-ITS2-Species-Identification-Pipeline

# 2. Install all required dependencies
conda create -n its2 -c bioconda -c conda-forge \
    minimap2 samtools porechop chopper mafft fasttree python=3.11
conda activate its2

# Optional — neural-network polishing for better homopolymer accuracy
pip install medaka

# 3. Drop your sequencing run folder(s) into input_folder/
#    ITS2/
#    └── input_folder/
#        └── LUC_MOSITSRUN1_20260424/

# 4. Open run_pipeline.sh and set RUNS to your folder name(s)
#    RUNS="LUC_MOSITSRUN1_20260424"

# 5. Run
chmod +x run_pipeline.sh
./run_pipeline.sh
```

> **No local BLAST database needed.** ITS2 uses the remote NCBI BLAST API — no setup required.

> **Auto-resume.** If the pipeline is interrupted, re-run `./run_pipeline.sh` and it picks up where it left off. Force a clean restart with `./run_pipeline.sh --fresh`

[(↑)](#contents)

---

## Requirements

| Tool | Version | Required | Purpose |
|---|---|---|---|
| [Nextflow](https://www.nextflow.io/) | ≥ 23.04 | Yes | Pipeline executor |
| [minimap2](https://github.com/lh3/minimap2) | ≥ 2.24 | Yes | Read mapping |
| [samtools](https://www.htslib.org/) | **≥ 1.15** | Yes | BAM handling + consensus |
| [Porechop](https://github.com/rrwick/Porechop) | ≥ 0.2.4 | Yes | Adapter trimming |
| [Chopper](https://github.com/wdecoster/chopper) | ≥ 0.5.0 | Yes | Quality/length filter |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | ≥ 7.0 | Yes | Multiple sequence alignment (tree) |
| [FastTree](http://www.microbesonline.org/fasttree/) | ≥ 2.1 | Yes | Phylogenetic tree building |
| Python | ≥ 3.9 | Yes | Bundled helper scripts |
| [Medaka](https://github.com/nanoporetech/medaka) | ≥ 1.8 | No | Neural-network polishing — improves accuracy, not required |

> **All tools except Medaka are required.** Install them all upfront with the conda command below.

> **samtools ≥ 1.15 is required** — `samtools consensus` was introduced in that version.

### Install with conda (recommended)

```bash
conda create -n its2 -c bioconda -c conda-forge \
    minimap2 samtools porechop chopper mafft fasttree python=3.11
conda activate its2

# Optional
pip install medaka
```

[(↑)](#contents)

---

## Run the Pipeline

### Option 1 — `run_pipeline.sh` (recommended)

Copy your run folder(s) into `input_folder/`, then open `run_pipeline.sh` and edit the `RUNS` variable:

```bash
RUNS="LUC_MOSITSRUN1_20260424"

# Multiple runs: comma-separated
RUNS="LUC_MOSITSRUN1_20260424,LUC_MOSITSRUN2_20260427"
```

Then:

```bash
./run_pipeline.sh
```

### Option 2 — Nextflow directly

```bash
nextflow run main.nf \
    -profile standard \
    --base_dir /path/to/ITS2/input_folder \
    --runs "LUC_MOSITSRUN1_20260424"
```

### Execution profiles

| Profile | Use when |
|---|---|
| `standard` | Single workstation / local run |
| `slurm` | HPC with SLURM scheduler |
| `conda` | Resolve dependencies via conda automatically |

[(↑)](#contents)

---

## Run Parameters

### The only variable you need to change

| Parameter | Where | Description |
|---|---|---|
| `RUNS` | `run_pipeline.sh` | Names of the folders you placed inside `input_folder/` |

### All parameters

| Parameter | Default | Description |
|---|---|---|
| `--outdir` | `results/` | Results destination |
| `--threshold_mb` | `6` | Skip barcodes smaller than this (MB) |
| `--min_quality` | `10` | Chopper minimum Phred score |
| `--min_length` | `380` | Minimum read length — ITS2 amplicon lower bound (bp) |
| `--use_medaka` | `true` | Enable Medaka polishing |
| `--medaka_model` | `r1041_e82_400bps_sup_v5.0.0` | Medaka model — match to your flow cell |
| `--min_depth_consensus` | `20` | Min read depth to call a base |
| `--call_fraction` | `0.6` | Fraction of reads needed to call a base |
| `--ncbi_api_key` | *(blank)* | Optional NCBI API key — increases rate limit |
| `--ncbi_entrez_query` | `Culicidae[Organism]` | Restricts BLAST to mosquito sequences |
| `--ncbi_remote_evalue` | `1e-30` | BLAST e-value cutoff |
| `--ncbi_remote_max_targets` | `10` | BLAST hits to retrieve |
| `--blast_parallel` | `6` | Max simultaneous BLAST jobs |
| `--min_id_species` | `99` | Min % identity for species-level ID |
| `--min_id_genus` | `95` | Min % identity for genus-level ID |
| `--borderline_gap` | `2` | Gap (%) below which ambiguity is flagged |

[(↑)](#contents)

---

## Input Structure

Place your run folders directly inside `input_folder/`. ITS2 reads MinKNOW output as-is — no reorganisation needed.

```
ITS2/
├── input_folder/                              ← put your runs here
│   └── LUC_MOSITSRUN1_20260424/
│       └── 20260424_1058_X3_FBA62124_ab12/   ← MinKNOW session dir (auto-detected)
│           └── fastq_pass/
│               ├── barcode01/
│               │   └── *.fastq.gz
│               ├── barcode02/
│               └── ...
├── results/                                   ← created automatically
├── run_pipeline.sh
└── main.nf
```

[(↑)](#contents)

---

## Output Files

```
results/
├── LUC_MOSITSRUN1_20260424/
│   ├── concatenated_fastq/
│   ├── trimmed_fastq/
│   ├── filtered_fastq/
│   ├── consensus/
│   │   └── barcode01/
│   │       └── barcode01_qc.txt       ← depth, map rate, N% metrics
│   ├── blast_results/
│   │   └── barcode01_blast.tsv
│   └── reports/
│       ├── barcode01_summary.tsv
│       └── barcode01_summary.csv
├── phylogenetic_tree/
│   ├── all_samples.fa                 ← all consensus sequences combined
│   ├── aligned.fa                     ← MAFFT alignment
│   └── tree.nwk                       ← Newick tree — upload to https://itol.embl.de
└── pipeline_info/
    ├── report.html
    └── timeline.html
```

### Summary table columns

| Column | Description |
|---|---|
| `Barcode` | Barcode ID |
| `Top_Species` | Top BLAST hit species name |
| `Top_Identity_Pct` | % identity of top hit |
| `Top_Accession` | GenBank accession |
| `2nd_Species` | Second-best hit species |
| `2nd_Identity_Pct` | % identity of second hit |
| `Confidence` | `HIGH_CONFIDENCE` · `AMBIGUOUS_SIBLING_SPECIES` · `AMBIGUOUS_MULTIPLE_GENERA` · `GENUS_LEVEL_ONLY` · `LOW_CONFIDENCE` · `NO_HIT` |
| `Best_Ref` | Reference sequence used for mapping |
| `Mean_Depth` | Mean read depth across consensus |
| `Map_Rate` | % reads that mapped |
| `Consensus_bp` | Consensus sequence length |
| `Pct_N` | % ambiguous bases |
| `QC_Verdict` | `PASS` · `WARN` · `FAIL` |
| `QC_Reasons` | Reason for non-PASS verdict |

[(↑)](#contents)

---

## Authors and Acknowledgements

**Pipeline:** *(Genomics and Bioinformatic Lab, West African Centre for Cell Biology of Infectious Pathogens (WACCBIP), University of Ghana)*

**Tools used:** Nextflow · minimap2 · samtools · Porechop · Chopper · MAFFT · FastTree · Medaka

[(↑)](#contents)
