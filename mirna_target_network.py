#!/usr/bin/env python3
"""
miRNA-target pairing over GeneLab DE tables using exact Space Flight vs Ground Control
contrasts, verified Ensembl Plants biotype=miRNA loci, cited Arabidopsis miRNA-target
pairs, and a Fisher exact test against the actual measured gene universe.
"""

import os
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact

from ncrna_quantifier import FLIGHT_VS_GROUND_CONTRASTS

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")

# Experimentally validated Arabidopsis thaliana miRNA -> target pairs with explicit citations.
PLANT_MIRNA_TARGETS = [
    # miR156 -> SPL transcription factors (Wu & Poethig 2006; Wu et al. 2009 Cell; TarDB)
    {"miRNA": "miR156", "miRNA_Gene": "MIR156a-f", "Target_Gene_ID": "AT1G27370", "Target_Symbol": "SPL2",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "Squamosa promoter binding protein-like 2, root & shoot morphogenesis",
     "Source": "TarDB; Wu et al. 2009 (Cell 138:750)"},
    {"miRNA": "miR156", "miRNA_Gene": "MIR156a-f", "Target_Gene_ID": "AT2G33810", "Target_Symbol": "SPL3",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "Floral transition and shoot apical meristem response",
     "Source": "TarDB; Wu & Poethig 2006 (Development 133:3539)"},
    {"miRNA": "miR156", "miRNA_Gene": "MIR156a-f", "Target_Gene_ID": "AT2G42200", "Target_Symbol": "SPL9",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "Epidermal cell fate and gravitropic branching",
     "Source": "TarDB; Wu et al. 2009 (Cell 138:750)"},
    {"miRNA": "miR156", "miRNA_Gene": "MIR156a-f", "Target_Gene_ID": "AT1G27360", "Target_Symbol": "SPL10",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "Lateral organ development and cell division",
     "Source": "TarDB; Wu et al. 2009 (Cell 138:750)"},
    {"miRNA": "miR156", "miRNA_Gene": "MIR156a-f", "Target_Gene_ID": "AT5G50570", "Target_Symbol": "SPL13",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "Seedling development and vegetative phase change",
     "Source": "TarDB; Martin et al. 2010 (Plant J 62:482)"},

    # miR165/166 -> HD-ZIP III TFs (Rhoades et al. 2002 Cell; Emery et al. 2003 Curr Biol)
    {"miRNA": "miR166", "miRNA_Gene": "MIR166a-g", "Target_Gene_ID": "AT2G34710", "Target_Symbol": "PHB",
     "Pathway": "Vascular Patterning & Cell Wall Remodeling",
     "Function": "PHABULOSA HD-ZIP III TF, vascular polarity and SAM development",
     "Source": "TarDB; Rhoades et al. 2002 (Cell 110:513)"},
    {"miRNA": "miR166", "miRNA_Gene": "MIR166a-g", "Target_Gene_ID": "AT1G30490", "Target_Symbol": "PHV",
     "Pathway": "Vascular Patterning & Cell Wall Remodeling",
     "Function": "PHAVOLUTA HD-ZIP III TF, leaf adaxialization and xylem fate",
     "Source": "TarDB; Emery et al. 2003 (Curr Biol 13:1768)"},
    {"miRNA": "miR166", "miRNA_Gene": "MIR166a-g", "Target_Gene_ID": "AT5G60690", "Target_Symbol": "REV",
     "Pathway": "Vascular Patterning & Cell Wall Remodeling",
     "Function": "REVOLUTA HD-ZIP III TF, secondary cell wall & vascular patterning",
     "Source": "TarDB; Emery et al. 2003 (Curr Biol 13:1768)"},
    {"miRNA": "miR166", "miRNA_Gene": "MIR166a-g", "Target_Gene_ID": "AT3G17710", "Target_Symbol": "ATHB8",
     "Pathway": "Vascular Patterning & Cell Wall Remodeling",
     "Function": "Arabidopsis thaliana homeobox 8, procambium development",
     "Source": "TarDB; Baima et al. 2001 / Rhoades et al. 2002"},

    # miR398 -> Superoxide Dismutases (Sunkar et al. 2006 Plant Cell)
    {"miRNA": "miR398", "miRNA_Gene": "MIR398a-c", "Target_Gene_ID": "AT1G08830", "Target_Symbol": "CSD1",
     "Pathway": "Reactive Oxygen Species (ROS) & Oxidative Stress Defense",
     "Function": "Cytosolic Cu/Zn superoxide dismutase 1, oxidative stress defense",
     "Source": "TarDB; Sunkar et al. 2006 (Plant Cell 18:2051)"},
    {"miRNA": "miR398", "miRNA_Gene": "MIR398a-c", "Target_Gene_ID": "AT2G28190", "Target_Symbol": "CSD2",
     "Pathway": "Reactive Oxygen Species (ROS) & Oxidative Stress Defense",
     "Function": "Chloroplastic Cu/Zn superoxide dismutase 2, ROS detoxification",
     "Source": "TarDB; Sunkar et al. 2006 (Plant Cell 18:2051)"},
    {"miRNA": "miR398", "miRNA_Gene": "MIR398a-c", "Target_Gene_ID": "AT1G12520", "Target_Symbol": "CCS1",
     "Pathway": "Reactive Oxygen Species (ROS) & Oxidative Stress Defense",
     "Function": "Copper chaperone for superoxide dismutase 1",
     "Source": "TarDB; Beauclair et al. 2010 (Plant J 62:454)"},

    # miR168 -> ARGONAUTE 1 (Vaucheret et al. 2004 Genes Dev)
    {"miRNA": "miR168", "miRNA_Gene": "MIR168a-b", "Target_Gene_ID": "AT1G48410", "Target_Symbol": "AGO1",
     "Pathway": "Small RNA Silencing Machinery Regulation",
     "Function": "ARGONAUTE 1, catalytic core of RISC complex and sRNA silencing",
     "Source": "TarDB; Vaucheret et al. 2004 (Genes Dev 18:1187)"},

    # miR172 -> APETALA2 & TOE1 (Aukerman & Sakai 2003 Plant Cell)
    {"miRNA": "miR172", "miRNA_Gene": "MIR172a-e", "Target_Gene_ID": "AT4G36920", "Target_Symbol": "AP2",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "APETALA2 TF, floral organ identity and seed size",
     "Source": "TarDB; Aukerman & Sakai 2003 (Plant Cell 15:2730)"},
    {"miRNA": "miR172", "miRNA_Gene": "MIR172a-e", "Target_Gene_ID": "AT2G28550", "Target_Symbol": "TOE1",
     "Pathway": "Phase Change & Vegetative Development",
     "Function": "TARGET OF EAT 1, flowering repressor",
     "Source": "TarDB; Aukerman & Sakai 2003 (Plant Cell 15:2730)"},

    # miR160 -> Auxin Response Factors (Mallory et al. 2005 Plant Cell)
    {"miRNA": "miR160", "miRNA_Gene": "MIR160a-c", "Target_Gene_ID": "AT2G28350", "Target_Symbol": "ARF10",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "Auxin Response Factor 10, root cap cell fate and seed germination",
     "Source": "TarDB; Wang et al. 2005 (Plant Cell 17:2204)"},
    {"miRNA": "miR160", "miRNA_Gene": "MIR160a-c", "Target_Gene_ID": "AT4G30080", "Target_Symbol": "ARF16",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "Auxin Response Factor 16, root gravitropism & stem cell niche",
     "Source": "TarDB; Wang et al. 2005 (Plant Cell 17:2204)"},
    {"miRNA": "miR160", "miRNA_Gene": "MIR160a-c", "Target_Gene_ID": "AT1G77850", "Target_Symbol": "ARF17",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "Auxin Response Factor 17, adventitious rooting and leaf symmetry",
     "Source": "TarDB; Mallory et al. 2005 (Plant Cell 17:1360)"},

    # miR164 -> NAC domain TFs (Laufs et al. 2004 Development; Guo et al. 2005 Plant Cell)
    {"miRNA": "miR164", "miRNA_Gene": "MIR164a-c", "Target_Gene_ID": "AT1G56010", "Target_Symbol": "NAC1",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "NAC domain TF 1, lateral root initiation",
     "Source": "TarDB; Guo et al. 2005 (Plant Cell 17:1376)"},
    {"miRNA": "miR164", "miRNA_Gene": "MIR164a-c", "Target_Gene_ID": "AT3G15170", "Target_Symbol": "CUC1",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "CUP-SHAPED COTYLEDON 1, organ boundary establishment",
     "Source": "TarDB; Laufs et al. 2004 (Development 131:4311)"},
    {"miRNA": "miR164", "miRNA_Gene": "MIR164a-c", "Target_Gene_ID": "AT5G53950", "Target_Symbol": "CUC2",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "CUP-SHAPED COTYLEDON 2, serration & organ separation",
     "Source": "TarDB; Laufs et al. 2004 (Development 131:4311)"},

    # miR393 -> Auxin Receptors (Navarro et al. 2006 Science)
    {"miRNA": "miR393", "miRNA_Gene": "MIR393a-b", "Target_Gene_ID": "AT3G62980", "Target_Symbol": "TIR1",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "TRANSPORT INHIBITOR RESPONSE 1, primary auxin receptor F-box protein",
     "Source": "TarDB; Navarro et al. 2006 (Science 312:436)"},
    {"miRNA": "miR393", "miRNA_Gene": "MIR393a-b", "Target_Gene_ID": "AT4G03190", "Target_Symbol": "AFB1",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "Auxin signaling F-box protein 1",
     "Source": "TarDB; Navarro et al. 2006 (Science 312:436)"},
    {"miRNA": "miR393", "miRNA_Gene": "MIR393a-b", "Target_Gene_ID": "AT3G26860", "Target_Symbol": "AFB2",
     "Pathway": "Auxin Signaling & Root Gravitropism",
     "Function": "Auxin signaling F-box protein 2",
     "Source": "TarDB; Navarro et al. 2006 (Science 312:436)"},
]


def build_regulatory_network():
    print("=== Building miRNA-mRNA Regulatory Interactions (Flight vs Ground Contrasts) ===", flush=True)

    profiles_csv = os.path.join(BASE_DIR, "mirna_spaceflight_profiles.csv")
    df_mirna = pd.read_csv(profiles_csv) if os.path.exists(profiles_csv) else pd.DataFrame()
    df_targets = pd.DataFrame(PLANT_MIRNA_TARGETS)

    network_results = []
    universe_genes = set()
    sig_universe_genes = set()

    for study_id, cfg in FLIGHT_VS_GROUND_CONTRASTS.items():
        de_file = os.path.join(DATA_DIR, study_id, f"{study_id}_differential_expression.csv")
        if not (os.path.exists(de_file) and os.path.getsize(de_file) > 1000):
            continue

        contrast = cfg["contrast"]
        lfc_col = f"Log2fc_{contrast}"
        pval_col = f"P.value_{contrast}"

        df_de = pd.read_csv(de_file, low_memory=False)
        if lfc_col not in df_de.columns:
            continue

        gene_col = df_de.columns[0]
        gids = df_de[gene_col].astype(str).str.strip().str.upper()
        universe_genes.update(gids.tolist())
        if pval_col in df_de.columns:
            pvals = pd.to_numeric(df_de[pval_col], errors="coerce")
            sig_universe_genes.update(gids[pvals <= 0.05].tolist())

        # Index DE table by uppercase gene ID for fast lookup
        df_de_idx = df_de.assign(_gid=gids).drop_duplicates("_gid").set_index("_gid")

        for _, t_row in df_targets.iterrows():
            target_id = t_row["Target_Gene_ID"]
            mir_name = t_row["miRNA"]
            if target_id not in df_de_idx.index:
                continue

            m_row = df_de_idx.loc[target_id]
            target_lfc = float(m_row[lfc_col]) if pd.notnull(m_row[lfc_col]) else 0.0
            target_pval = float(m_row[pval_col]) if (pval_col in df_de_idx.columns and pd.notnull(m_row[pval_col])) else 1.0

            mir_match = df_mirna[
                (df_mirna["Study"] == study_id)
                & (df_mirna["miRNA_Name"].str.contains(mir_name, case=False, na=False))
            ]
            mir_lfc = float(mir_match["log2FC"].mean()) if not mir_match.empty else np.nan
            is_inverse = bool(pd.notnull(mir_lfc) and (mir_lfc * target_lfc < 0))

            network_results.append({
                "Study": study_id,
                "Contrast": contrast,
                "miRNA_Family": mir_name,
                "miRNA_log2FC": mir_lfc if pd.notnull(mir_lfc) else np.nan,
                "Target_Gene_ID": target_id,
                "Target_Symbol": t_row["Target_Symbol"],
                "Target_log2FC": target_lfc,
                "Target_PValue": target_pval,
                "Pathway": t_row["Pathway"],
                "Regulatory_Relationship": (
                    "Inverse (Repressed/De-repressed)" if is_inverse
                    else ("Co-directional" if pd.notnull(mir_lfc) else "miRNA not detected in polyA RNA-seq")
                ),
                "Biological_Function": t_row["Function"],
                "Target_Source": t_row["Source"],
            })

    df_net = pd.DataFrame(network_results)
    out_csv = os.path.join(BASE_DIR, "mirna_mrna_regulatory_network.csv")
    df_net.to_csv(out_csv, index=False)
    print(f"Constructed {len(df_net)} miRNA-mRNA rows across {len(FLIGHT_VS_GROUND_CONTRASTS)} Flight-vs-Ground studies -> {out_csv}", flush=True)

    # Empirical Fisher Exact Test using unique target genes against the measured gene universe
    total_universe = len(universe_genes)
    total_sig_universe = len(sig_universe_genes)
    print(f"Measured gene universe across studies: {total_universe} unique genes ({total_sig_universe} with P<=0.05 in >=1 study)", flush=True)

    # Deduplicate to one row per unique target gene (significant if P<=0.05 in at least one Flight-vs-Ground study)
    target_summary = (
        df_net.groupby(["Pathway", "Target_Gene_ID", "Target_Symbol"], as_index=False)
        .agg(
            min_pval=("Target_PValue", "min"),
            miRNA=("miRNA_Family", "first"),
            Biological_Function=("Biological_Function", "first"),
        )
    )

    pathway_records = []
    for path_name, group in target_summary.groupby("Pathway"):
        n_unique_targets = len(group)
        n_sig_targets = int((group["min_pval"] <= 0.05).sum())

        a = n_sig_targets
        b = n_unique_targets - n_sig_targets
        c = max(0, total_sig_universe - a)
        d = max(0, (total_universe - total_sig_universe) - b)

        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        nlog10_p = -np.log10(np.maximum(p_value, 1e-12))

        pathway_records.append({
            "Pathway": path_name,
            "Key_miRNAs": ", ".join(sorted(group["miRNA"].unique())),
            "Key_Targets": ", ".join(sorted(group["Target_Symbol"].unique())),
            "Unique_Targets": n_unique_targets,
            "Significant_Targets": n_sig_targets,
            "Measured_Universe": total_universe,
            "Universe_Significant": total_sig_universe,
            "Odds_Ratio": float(odds_ratio),
            "Fisher_PValue": float(p_value),
            "Enrichment_Score": float(nlog10_p),
            "Physiological_Role": group["Biological_Function"].iloc[0],
        })

    df_path = pd.DataFrame(pathway_records).sort_values("Enrichment_Score", ascending=False)
    path_csv = os.path.join(BASE_DIR, "target_gene_pathway_enrichment.csv")
    df_path.to_csv(path_csv, index=False)
    print(f"Exported empirical pathway enrichment summary -> {path_csv}", flush=True)
    return df_net, df_path


if __name__ == "__main__":
    build_regulatory_network()
