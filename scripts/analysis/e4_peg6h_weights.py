"""Two checks on the pooled PEG time-course contrast (PRJNA1055702), requested in review.

1. Sensitivity: the pooled 1-24 h vs 0 h contrast (WM_Leaf_PEGtime_2024) is replaced by the 6 h vs 0 h
   contrast (WM_Leaf_PEGtime_2024__6h; 3 vs 3 libraries), the DerSimonian-Laird meta-analysis is repeated and
   the Core Drought Signature (CDS) rule is re-applied (meta FDR < 0.01, |meta log2FC| >= 1, >= 3/4 same).
   Recorded: signature size, retention of the original CDS, Jaccard index, direction conflicts, paired-ABRE
   enrichment among induced genes, and directional agreement with watermelon salt (leaf) and cold.
   Cucumber agreement is not recomputed here (needs the orthologue table ref/rbh_wm_cu.tsv).
2. Study weights: random-effects weight (%) of each discovery study for every original CDS gene
   (w = 1 / (SE^2 + tau^2), DL tau^2), summarised as median and IQR, and the number of CDS genes with an
   estimate from each study.

Outputs: results/extended/peg6h_sensitivity.tsv, results/extended/study_weights_cds.tsv,
         results/extended/study_weights_summary.tsv
Run from the project folder (PROJECT_DIR) after a1_de.py and a2_meta.py.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import a2_meta as MA

R = Path(os.environ.get("PROJECT_DIR", ".")) / "results"
O = R / "extended"
O.mkdir(exist_ok=True)
PEG, PEG6 = "WM_Leaf_PEGtime_2024", "WM_Leaf_PEGtime_2024__6h"


def load(studies, override=None):
    lfc, se = {}, {}
    for s in studies:
        name = (override or {}).get(s, s)
        d = pd.read_csv(R / "de" / f"{name}.tsv", sep="\t", index_col=0)
        lfc[s], se[s] = d.log2FoldChange, d.lfcSE
    return pd.DataFrame(lfc), pd.DataFrame(se)


def run_meta(lfc, se, min_k=3):
    keep = lfc.notna().sum(axis=1) >= min_k
    lfc, se = lfc[keep], se[keep]
    est, sre, z, p, tau2, I2, Q, Qp, k = MA.dersimonian_laird(lfc.values, se.values)
    m = pd.DataFrame(index=lfc.index)
    m["meta_log2FC"], m["meta_fdr"], m["tau2"] = est, MA.bh(p), tau2
    sign = np.sign(lfc)
    m["n_same_dir"] = np.where(est > 0, (sign > 0).sum(axis=1), (sign < 0).sum(axis=1))
    return m, lfc, se


def agreement(up, dn, series):
    v = [np.sign(series[g]) == s for gs, s in ((up, 1), (dn, -1)) for g in gs
         if g in series.index and pd.notna(series[g]) and series[g] != 0]
    return float(np.mean(v)) if v else np.nan


def main():
    cnt = pd.read_csv(R / "function" / "promoter_motif_counts.tsv", sep="\t", index_col=0)
    bg = [g for g in pd.read_csv(R / "meta.tsv.gz", sep="\t", index_col=0).index if g in cnt.index]
    salt = pd.read_csv(R / "de" / "WM_salt_LR_2025__leaf.tsv", sep="\t", index_col=0).log2FoldChange
    cold = pd.read_csv(R / "de" / "WM_Leaf_cold_2017.tsv", sep="\t", index_col=0).log2FoldChange

    base, blfc, bse = run_meta(*load(MA.DISCOVERY))
    up0, dn0 = map(set, MA.signature(base))
    ref = up0 | dn0

    rows = []
    for name, override in [("Original (pooled PEG time course)", None),
                           ("Pooled PEG time course replaced by 6 h vs 0 h (3 vs 3)", {PEG: PEG6})]:
        m, _, _ = run_meta(*load(MA.DISCOVERY, override))
        up, dn = map(set, MA.signature(m))
        s = up | dn
        gs = [g for g in up if g in cnt.index]
        a = int((cnt.loc[gs, "ABRE"] >= 2).sum())
        c = int((cnt.loc[bg, "ABRE"] >= 2).sum()) - a
        OR, p = fisher_exact([[a, len(gs) - a], [c, len(bg) - len(gs) - c]])
        rows.append(dict(variant=name, n_cds=len(s), n_up=len(up), n_down=len(dn),
                         retained_from_original=len(s & ref) / len(ref),
                         jaccard=len(s & ref) / len(s | ref),
                         direction_conflicts=len((up & dn0) | (dn & up0)),
                         ABRE_OR_up=OR, ABRE_p_up=p,
                         salt_leaf_agreement=agreement(up, dn, salt),
                         cold_agreement=agreement(up, dn, cold)))
    res = pd.DataFrame(rows)
    res.to_csv(O / "peg6h_sensitivity.tsv", sep="\t", index=False)
    print(res.T.to_string())

    # random-effects weights of each discovery study across the original CDS genes
    g = sorted(ref)
    v = bse.loc[g] ** 2
    w = 1 / v.add(base.loc[g, "tau2"], axis=0)
    pct = w.div(w.sum(axis=1), axis=0) * 100
    pct.to_csv(O / "study_weights_cds.tsv", sep="\t")
    summ = pd.DataFrame({"median_weight_pct": pct.median(), "q25": pct.quantile(0.25),
                         "q75": pct.quantile(0.75), "n_cds_genes_contributing": pct.notna().sum()})
    summ.to_csv(O / "study_weights_summary.tsv", sep="\t")
    print(summ.round(1).to_string())


if __name__ == "__main__":
    main()
