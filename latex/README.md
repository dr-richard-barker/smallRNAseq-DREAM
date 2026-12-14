# LaTeX Draft Manuscripts (`smallRNAseq-DREAM`)

This directory contains two journal-formatted LaTeX draft manuscripts built from the verified Ensembl Plants (`TAIR10.63`, `biotype=miRNA`) pri-miRNA audit and cross-species framework:

- **`asgsr/main.tex`** — Formatted in the style of *Gravitational and Space Research* (ASGSR): structured Abstract, numbered sections, `unsrtnat` numbered citations.
- **`npj_microgravity/main.tex`** — Formatted in the style of *npj Microgravity* (Nature Portfolio): two-column sans-serif layout, Nature-ordered unnumbered sections (Abstract, Introduction, Results, Discussion, Methods, Data/Code Availability, Acknowledgements, Author Contributions, Competing Interests), superscript citations.
- **`references.bib`** — Shared BibTeX bibliography.

## Compilation

```bash
make all       # compiles both asgsr/main.pdf and npj_microgravity/main.pdf
make asgsr     # compiles ASGSR draft only
make npj       # compiles npj Microgravity draft only
make clean     # removes LaTeX build artifacts
```
