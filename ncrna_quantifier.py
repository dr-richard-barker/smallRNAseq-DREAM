#!/usr/bin/env python3
"""
MicroRNA & Non-Coding RNA Quantification and Audit Module for Plant OSDR Datasets.

Uses the authoritative Ensembl Plants (TAIR10.63) Arabidopsis thaliana gene list
filtered to biotype=miRNA (325 genes, stored in data/ensembl_arabidopsis_mirnas.json)
and selects each study's exact Space Flight vs Ground Control contrast by name.
"""

import os
import json
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
MIRNA_MAP_PATH = os.path.join(DATA_DIR, "ensembl_arabidopsis_mirnas.json")

# Exact Space Flight (numerator) vs Ground Control (denominator) contrasts per study.
# Ground-only studies (e.g., OSD-565 clinorotation, OSD-782 gamma radiation) are excluded
# because they have no Space Flight vs Ground Control contrast.
FLIGHT_VS_GROUND_CONTRASTS = {
    "OSD-437": {
        "assay": "RNA-seq (polyA)",
        "contrast": "(6 day & uG & Space Flight)v(6 day & 1G on Earth & Ground Control)",
    },
    "OSD-120": {
        "assay": "RNA-seq (ribo-depletion)",
        "contrast": "(Col-0 & Space Flight & Light Treatment)v(Col-0 & Ground Control & Light Treatment)",
    },
    "OSD-217": {
        "assay": "RNA-seq (cDNA)",
        "contrast": "(leaf & Space Flight)v(leaf & Ground Control)",
    },
    "OSD-218": {
        "assay": "RNA-seq (polyA)",
        "contrast": "(4 day & Space Flight & Col-0)v(4 day & Ground Control & Col-0)",
    },
}


def load_ensembl_mirna_map():
    if not os.path.exists(MIRNA_MAP_PATH):
        raise FileNotFoundError(
            f"Missing {MIRNA_MAP_PATH}. Generate or restore Ensembl Plants biotype=miRNA map."
        )
    with open(MIRNA_MAP_PATH) as f:
        return json.load(f)


def extract_study_mirnas(osd_id, cfg, mirna_map):
    de_file = os.path.join(DATA_DIR, osd_id, f"{osd_id}_differential_expression.csv")
    if not (os.path.exists(de_file) and os.path.getsize(de_file) > 1000):
        print(f"Skipping {osd_id}: DE file not found at {de_file}", flush=True)
        return []

    contrast = cfg["contrast"]
    lfc_col = f"Log2fc_{contrast}"
    pval_col = f"P.value_{contrast}"
    padj_col = f"Adj.p.value_{contrast}"

    df_de = pd.read_csv(de_file, low_memory=False)
    if lfc_col not in df_de.columns:
        raise KeyError(f"{osd_id}: expected contrast column {lfc_col!r} not found.")

    gene_col = df_de.columns[0]
    records = []

    for _, row in df_de.iterrows():
        gene_id = str(row[gene_col]).strip().upper()
        if gene_id not in mirna_map:
            continue

        lfc_val = float(row[lfc_col]) if pd.notnull(row[lfc_col]) else 0.0
        pval_val = float(row[pval_col]) if (pval_col in df_de.columns and pd.notnull(row[pval_col])) else 1.0
        padj_val = float(row[padj_col]) if (padj_col in df_de.columns and pd.notnull(row[padj_col])) else 1.0

        records.append({
            "Study": osd_id,
            "Assay": cfg["assay"],
            "Contrast": contrast,
            "Gene_ID": gene_id,
            "miRNA_Name": mirna_map[gene_id],
            "log2FC": lfc_val,
            "PValue": pval_val,
            "AdjPValue": padj_val,
            "Significant": bool(abs(lfc_val) >= 0.5 and pval_val <= 0.05),
            "Direction": "Upregulated" if lfc_val > 0 else "Downregulated",
        })

    print(f"{osd_id}: extracted {len(records)} Ensembl biotype=miRNA loci for contrast {contrast}", flush=True)
    return records


def run_ncrna_audit():
    mirna_map = load_ensembl_mirna_map()
    print(f"Loaded {len(mirna_map)} Ensembl Plants TAIR10.63 miRNA genes.", flush=True)

    all_records = []
    for osd_id, cfg in FLIGHT_VS_GROUND_CONTRASTS.items():
        all_records.extend(extract_study_mirnas(osd_id, cfg, mirna_map))

    df_combined = pd.DataFrame(all_records)
    output_csv = os.path.join(BASE_DIR, "mirna_spaceflight_profiles.csv")
    df_combined.to_csv(output_csv, index=False)

    n_sig = int(df_combined["Significant"].sum()) if not df_combined.empty else 0
    print(
        f"\nMicroRNA Audit Complete. Exported {len(df_combined)} verified miRNA locus rows "
        f"({n_sig} with |log2FC|>=0.5 & P<=0.05) to {output_csv}",
        flush=True,
    )
    return df_combined


if __name__ == "__main__":
    run_ncrna_audit()
