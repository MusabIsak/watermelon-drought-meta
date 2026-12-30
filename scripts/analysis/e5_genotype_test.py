"""M20 (tolerant) vs Y34 (susceptible): two tests of whether CDS genes respond more strongly in Y34.

For every CDS gene with an estimate in both genotypes (PRJNA454040, ~timepoint + condition within genotype),
the signed log2FC is log2FC x sign(meta log2FC), so positive values mean regulation in the signature direction.
  1. Paired Wilcoxon signed-rank test of signed log2FC, Y34 vs M20 (treats genes as independent).
  2. Dependence-adjusted sign test: the fraction of genes with a larger signed response in Y34 is scaled to the
     effective number of independent genes (M_eff; Li & Ji 2005), estimated from the gene-gene correlation of
     these genes across the 43 discovery libraries (within-study z-scores), and tested with a two-sided
     binomial test (k = round(fraction x M_eff), n = round(M_eff)).
Output: results/extended/genotype_tests.tsv
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import a2_meta as MA
import a3_validate as V
from e1_validation_stats import m_eff

R = Path(os.environ.get("PROJECT_DIR", ".")) / "results"
O = R / "extended"


def main():
    tol = pd.read_csv(R / "validation" / "tolerance.tsv", sep="\t", index_col=0)
    sgn = np.sign(tol.meta_log2FC)
    ok = tol.lfc_M20.notna() & tol.lfc_Y34.notna()
    m20, y34 = (tol.lfc_M20 * sgn)[ok], (tol.lfc_Y34 * sgn)[ok]
    n, k = int(ok.sum()), int((y34 > m20).sum())
    w = stats.wilcoxon(y34, m20)
    samples = pd.read_csv(R / "samples.tsv", sep="\t", index_col=0, dtype=str).fillna("")
    s = samples[samples.study.isin(MA.DISCOVERY)]
    tpm = pd.read_csv(R / "tpm_watermelon.tsv.gz", sep="\t", index_col=0)
    z = V.zscore_within(tpm[s.index], s)
    genes = [g for g in ok.index[ok] if g in z.index]
    me = m_eff(z.loc[genes])
    k_eff, n_eff = int(round(k / n * me)), int(round(me))
    p_sign = stats.binomtest(k_eff, n_eff, 0.5).pvalue
    out = pd.DataFrame([dict(n_genes=n, n_larger_in_Y34=k, frac_larger_in_Y34=k / n,
                             median_signed_lfc_Y34=y34.median(), median_signed_lfc_M20=m20.median(),
                             wilcoxon_stat=w.statistic, wilcoxon_p=w.pvalue, n_genes_for_Meff=len(genes),
                             M_eff=me, sign_test_k_eff=k_eff, sign_test_n_eff=n_eff, sign_test_p=p_sign)])
    out.to_csv(O / "genotype_tests.tsv", sep="\t", index=False)
    print(out.T.to_string())


if __name__ == "__main__":
    main()
