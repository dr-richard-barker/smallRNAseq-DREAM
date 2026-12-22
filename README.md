# smallRNAseq-DREAM

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Zenodo DOI: pending](https://img.shields.io/badge/Zenodo%20DOI-pending-lightgrey.svg)](data/MANIFEST.md)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Data Source: NASA OSDR](https://img.shields.io/badge/Data%20Source-NASA%20OSDR-red.svg)](https://osdr.nasa.gov)

**A FAIR, cross-species small RNA-seq (miRNA) analysis framework, with an inventory of NASA OSDR plant RNA-seq datasets.**

🌐 **Project site:** https://dr-richard-barker.github.io/smallRNAseq-DREAM/
🗺️ **Interactive Pipeline MetroMap:** https://dr-richard-barker.github.io/smallRNAseq-DREAM/metromap.html

---

## Overview

**smallRNAseq-DREAM** consolidates small RNA-seq analysis work: four analysis engines, a
benchmarking harness, NASA OSDR retrieval tools, and an exploratory scan of OSDR plant RNA-seq
tables for miRNA-related signal.

> **Status of the plant miRNA scan (updated 2026-12-13 after ABAI QC):**
>
> - **OSDR holds no plant small RNA-seq** ([`osdr/README.md`](osdr/README.md)). All four spaceflight
>   datasets in this scan (`OSD-437`, `OSD-120`, `OSD-217`, `OSD-218`) are bulk/poly(A)/ribo-depleted/cDNA
>   RNA-seq, so detected `MIR` loci reflect **pri-miRNA** transcripts rather than mature ~21 nt small RNAs.
> - **Locus map rebuilt from Ensembl Plants (`TAIR10.63`, `biotype=miRNA`)**: `ncrna_quantifier.py` now
>   loads all 325 verified *Arabidopsis thaliana* `biotype=miRNA` genes from
>   `data/ensembl_arabidopsis_mirnas.json` (replacing the earlier 29-ID hand-typed map).
> - **Exact Flight-vs-Ground contrasts selected by name**: `ncrna_quantifier.py` and
>   `mirna_target_network.py` now select matched `Space Flight vs Ground Control` contrasts
>   (`OSD-437` 6d uG vs 1G Earth; `OSD-120` Col-0 Light FLT vs GC; `OSD-217` leaf FLT vs GC;
>   `OSD-218` 4d Col-0 FLT vs GC). Ground-only studies (`OSD-565`, `OSD-782`) are excluded.
> - **Cited target pairs & measured Fisher universe**: `mirna_target_network.py` cites TarDB and
>   primary literature for each of the 24 *Arabidopsis* miRNA–target pairs and runs the Fisher exact
>   test on unique target genes against the actual measured gene universe (`26,742` unique genes,
>   `19,076` with `P ≤ 0.05` in ≥1 study).

What the repository contains:

1. Code that indexes 12 NASA OSDR plant RNA-seq studies (table below, read from the OSDR study
   records): 9 spaceflight, 1 suborbital (high-altitude) and 2 ground studies, across
   *Arabidopsis thaliana*, *Brachypodium distachyon*, *Solanum lycopersicum* and *Brassica rapa*.
2. A scan of GeneLab differential-expression tables for the 325 Ensembl Plants `biotype=miRNA` genes
   using exact Flight-vs-Ground contrasts, written to `mirna_spaceflight_profiles.csv` (196 locus
   rows across 4 studies; 12 with `|log2FC| ≥ 0.5` and `P ≤ 0.05`, notably `ath-MIR163` (`AT1G66725`)
   consistently downregulated across `OSD-120`, `OSD-437`, and `OSD-218`, and `ath-MIR822` (`AT5G03552`)
   altered across `OSD-217`, `OSD-218`, and `OSD-120`).
3. 24 cited *Arabidopsis* miRNA–target pairs (TarDB & primary literature), joined to the same 4
   Flight-vs-Ground studies (`mirna_mrna_regulatory_network.csv`, 91 study-level rows).
4. An empirical Fisher exact test per pathway (`target_gene_pathway_enrichment.csv`) comparing unique
   target genes (`P ≤ 0.05` in ≥1 study) against the measured 26,742-gene universe (*Auxin Signaling
   & Root Gravitropism*: 8/8 unique targets significant, Fisher `P = 0.067`).
5. Seven figures regenerated from those tables. Figures 5 and 7 are schematics.
6. Draft LaTeX manuscripts in `latex/` compiled for **ASGSR** (*Gravitational and Space Research*,
   [`latex/asgsr/`](latex/asgsr/)) and ***npj Microgravity*** ([`latex/npj_microgravity/`](latex/npj_microgravity/)),
   plus an interactive pipeline MetroMap ([`docs/fig_metromap_overview.svg`](docs/fig_metromap_overview.svg),
   [`docs/metromap_pipeline.json`](docs/metromap_pipeline.json)).

---

## The Decision & Analysis Engines

From hands-on testing of four small RNA-seq analysis engines (`nf-core/smrnaseq`, `sRNAtoolbox`,
`miRDeep2`, `miRDeep-P2`), the author's recommended route for cross-species spaceflight analysis is
below ([`docs/00_pipeline_decision.md`](docs/00_pipeline_decision.md)). The quantitative four-engine
benchmark has not been run yet ([`benchmarking/README.md`](benchmarking/README.md)).

```
SRA  →  mirnaQC  →  sRNAbench  →  sRNAde  →  mirNOVO
```

See [`docs/fig_metromap_overview.svg`](docs/fig_metromap_overview.svg) and the
[interactive Pipeline MetroMap](https://dr-richard-barker.github.io/smallRNAseq-DREAM/metromap.html)
for a multi-line overview of all engines and OSDR audit tracks. `pipelines/srnatoolbox/` also
includes a starter [`Singularity.def`](pipelines/srnatoolbox/Singularity.def).

### Four Engine Comparison

| Engine | Kingdom | Path |
|---|---|---|
| `nf-core/smrnaseq` | Both | [`pipelines/nfcore_smrnaseq/`](pipelines/nfcore_smrnaseq/) |
| `sRNAtoolbox` (`sRNAbench` / `sRNAde` / `mirNOVO`) | Both | [`pipelines/srnatoolbox/`](pipelines/srnatoolbox/) |
| `miRDeep2` | Animal | [`pipelines/mirdeep2_animal/`](pipelines/mirdeep2_animal/) |
| `miRDeep-P2` (`miRDP2`) | Plant | [`pipelines/mirdp2_plant/`](pipelines/mirdp2_plant/) |

---

## NASA OSDR Plant Dataset Inventory

Read from each study's OSDR record (`https://osdr.nasa.gov/osdr/data/osd/meta/<n>`) on 2026-10-28.
"RNA-seq samples" counts the samples in the study's RNA-Seq assay. A blank cell means the OSDR record
has no value for that field.

| Study | Species | OSDR project type | Mission | Platform | RNA-seq samples | Library selection (ISA) |
| :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| **OSD-437** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-9 | European Modular Cultivation System (EMCS), Experimental Reference Module (ERM2) | 19 | polyA enrichment |
| **OSD-120** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-3 |  | 36 | ribo-depletion |
| **OSD-218** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-5 | Vegetable Production System (VPS/Veggie) | 32 | polyA enrichment |
| **OSD-217** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-5 | Vegetable Production System (VPS/Veggie) | 12 | cDNA |
| **OSD-375** | *Brachypodium distachyon* | Spaceflight Study | SpaceX-14 | Vegetable Production System (VEGGIE), APEX Growth Unit | 48 | Ribo-depletion (32), cDNA (16) |
| **OSD-480** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-13 | European Modular Cultivation System (EMCS) | 400 |  |
| **OSD-522** | *Arabidopsis thaliana* | Spaceflight Study | SpaceX-13, SpaceX-14 | BRIC-LED | 12 | polyA enrichment |
| **OSD-565** | *Arabidopsis thaliana* | Ground Study |  | KSC Fixation Tubes (KFTs) | 45 | cDNA |
| **OSD-624** | *Arabidopsis thaliana* | High Altitude Study | Unity 22 | Kennedy Space Center Fixation Tubes (KFTs) | 36 | polyA enrichment |
| **OSD-767** | *Solanum lycopersicum* | Spaceflight Study | SpaceX-26 | Vegetable Production System (Veggie) | 36 | polyA enrichment |
| **OSD-782** | *Arabidopsis thaliana* | Ground Study |  |  | 36 | polyA enrichment |
| **OSD-59** | *Brassica rapa* | Spaceflight Study | Expedition 22 | Lada | 2 | mRNA enrichment |

---

## Repository Structure

```
smallRNAseq-DREAM/
├── run_pipeline.py                    # Driver: runs the four stages below in order
├── osdr_api_client.py                 # Stage 1: OSDR study inventory + GeneLab table URLs
├── ncrna_quantifier.py                # Stage 2: Ensembl Plants TAIR10.63 biotype=miRNA Flight-vs-Ground scan
├── mirna_target_network.py            # Stage 3: cited TarDB/literature target pairing + empirical Fisher exact test
├── build_dream_manuscript_figures.py  # Stage 4: Figures 1-7
├── plant_osdr_inventory.csv / .json   # Stage 1 output
├── mirna_spaceflight_profiles.csv     # Stage 2 output
├── mirna_mrna_regulatory_network.csv  # Stage 3 output
├── target_gene_pathway_enrichment.csv # Stage 3 output (measured 26,742-gene universe)
├── figures/                           # Figures 1-7 (Figures 5 and 7 are schematics)
├── osdr/                              # OSDR search/download tool + small-RNA survey
├── meta-analysis/                     # Cross-study miRNA count-matrix tools + cohort table
├── smallrna_from_rnaseq/              # Precursor-level signal from standard plant RNA-seq
├── pipelines/                         # Code and notes for each analysis engine
├── target_prediction/                 # miRNA target prediction (BLAST) draft
├── benchmarking/                      # Synthetic ground-truth accuracy harness (engines not yet run)
├── docs/                              # Pipeline decision, methods tables, manuscript outline, MetroMap SVG/JSON
├── latex/                             # Draft manuscripts (ASGSR & npj Microgravity styles) + Makefile
├── data/                              # MANIFEST.md + ensembl_arabidopsis_mirnas.json; OSDR downloads in data/OSD-*/ (gitignored)
├── third_party/                       # Notes on third-party tool licences
├── requirements.txt / environment.yml
├── .zenodo.json / CITATION.cff
└── LICENSE                            # MIT License
```

---

## Quickstart & Execution Guide

### Prerequisites
Python 3.10+ is required. Set up a virtual environment and install dependencies:

```bash
git clone https://github.com/dr-richard-barker/smallRNAseq-DREAM.git
cd smallRNAseq-DREAM
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### Running the Complete Pipeline
To execute the complete analysis end-to-end:

```bash
python run_pipeline.py
```

Or execute individual pipeline stages:

```bash
# Stage 1: Mine OSDR API metadata & data matrices
python osdr_api_client.py

# Stage 2: Scan Flight-vs-Ground DE tables for Ensembl Plants biotype=miRNA genes
python ncrna_quantifier.py

# Stage 3: Cited miRNA-target pairing & empirical Fisher exact test
python mirna_target_network.py

# Stage 4: Render publication figures (Figures 1-7)
python build_dream_manuscript_figures.py
```

---

## Analytical Methodology

### 1. Data retrieval
Study metadata and file listings come from the OSDR API (`https://osdr.nasa.gov/osdr/data/osd/meta/<n>`
and `https://osdr.nasa.gov/osdr/data/osd/files/<n>`). The GeneLab-processed differential-expression
tables are stored under `data/OSD-*/` (gitignored). No read alignment or normalisation is done in this
repository: every log2FC and p-value is GeneLab's, selected by exact `Space Flight vs Ground Control`
contrast name.

### 2. Locus scan and target pairing
`ncrna_quantifier.py` keeps rows whose ID is in `data/ensembl_arabidopsis_mirnas.json` (325 Ensembl
Plants `TAIR10.63` `biotype=miRNA` genes). `mirna_target_network.py` joins 24 cited miRNA–target
pairs to the target genes' rows across the 4 Flight-vs-Ground studies (91 study-level rows), using
the mean of matching pri-miRNA rows where detected in poly(A)/ribo-depleted/cDNA RNA-seq.

### 3. Empirical Fisher exact test
For each pathway, `scipy.stats.fisher_exact` compares unique target genes with `P ≤ 0.05` in at
least one Flight-vs-Ground study against the actual measured gene universe (`26,742` unique genes,
`19,076` with `P ≤ 0.05` in ≥1 study).

---

## Provenance & Consolidation

This framework consolidates work from five earlier repositories by the author, which are no longer
publicly available (each returned HTTP 404 to a public request on 2026-10-28):
`smallRNAseq_mirDeep2_NFcore_DRB`, `sRNA_toolbox`, `mirDeep2_accuracy_synthetic_microRNA`,
`miRDeep-P2_pipeline` (a fork of [`TF-Chan-Lab/miRDeep-P2_pipeline`](https://github.com/TF-Chan-Lab/miRDeep-P2_pipeline))
and `smallRNA_targets`.

---

## Data Availability & Zenodo Archiving

All input data are public NASA Open Science Data Repository (OSDR) datasets. A Zenodo deposit of the
benchmark bundle is prepared but not yet made: **Zenodo DOI: pending** (see
[`data/MANIFEST.md`](data/MANIFEST.md)).

## License
Distributed under the **MIT License**. See `LICENSE` for more information.
