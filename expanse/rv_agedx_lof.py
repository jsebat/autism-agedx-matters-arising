#!/usr/bin/env python3
"""Does the null rare-variant result for age at diagnosis hold for loss-of-function variants alone?
The burden classes in rare_full.py pool loss-of-function and missense variants. Here: tier-1 (high-confidence, constrained-gene)
loss-of-function variants only, de novo and inherited analysed separately, in NDD genes (SFARI score 1 + DDG2P confident) and in
all genes. SPARK legacy trio probands (WES IDT, WES Twist, iWGS v1.1; lab tier calls, diagnosis-dnm-expanded-20261014/legacy-collected).
Tests (each carrier class; family-clustered SEs; covariates sex and cohort):
  late   diagnosed after 10 vs before 6 years (Zhang et al. strata), logistic regression: late ~ carrier
  dx_age age at diagnosis in years, linear regression: dx_age ~ carrier
  ADI    positive control for power on the same probands: carrier ~ most vs least deprived third (logistic)
Samples: registered before 22 (main, Zhang et al.'s criterion) and all ages. Reports carrier counts per group, estimates with 95% CIs,
P values and the smallest odds ratio detectable at 80% power (two-sided alpha 0.05) given each model's standard error.
Ancestry: all 13,110 probands are predicted_ancestry == "EUR" (rv_ancestry_check.py, 2026-12-24). PC1-10 (sequencing PCs
of the trio tables; every proband has them) are in every model by default since 2026-12-24; env PCS=0 omits them (output tagged _nopcs).
Output (aggregate): ~/rvh2/agedx/rv_agedx_lof.tsv"""
import os
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
A = "/expanse/projects/sebat1/j3guevar/SPARK-WGS-2026_08/analyses"; X = A + "/diagnosis-dnm-expanded-20261014/legacy-collected"
GS = A + "/family-genesets-meta-20261014/gene_sets"; P = "/expanse/projects/sebat1/jsebat/pgs_rare_h2_drift/pheno"; OUT = os.path.expanduser("~/rvh2/agedx")
gs = lambda n: {l.strip() for l in open(f"{GS}/{n}.txt") if l.strip()}
NDD = gs("sfari_s1") | gs("ddg2p_confident")
env = pd.read_csv(f"{P}/spark_env.tsv", sep="\t").drop_duplicates("subject_sp_id").set_index("subject_sp_id")
PCS = os.environ.get("PCS", "1") == "1"; PCC = [f"PC{i}" for i in range(1, 11)]; PCF = "".join(f" + {p}" for p in PCC) if PCS else ""; TAG = "" if PCS else "_nopcs"

parts = []
for ds, cohorts in [("spark_wes", ["spark_wes_idt", "spark_wes_twist"]), ("spark_wgs", ["spark_wgs"])]:
    tc = pd.read_parquet(f"{X}/{ds}/tier-carriers.parquet", columns=["canonical_allele", "sample", "SYMBOL", "tier"])
    tc = tc[tc.tier.eq("lof_t1")].drop_duplicates(["canonical_allele", "sample"])
    dn = set(map(tuple, pd.read_parquet(f"{X}/{ds}/DNMs.parquet", columns=["canonical_allele", "sample"]).to_numpy()))
    for cohort in cohorts:
        k = pd.read_parquet(f"{X}/{ds}/{cohort}.parquet", columns=["sample", "ind_id", "family_id", "male", "diagnosis_age_years", "registration_age_years"] + PCC).drop_duplicates("sample")
        t = tc[tc["sample"].isin(set(k["sample"]))].copy()
        t["dnm"] = [(a, s) in dn for a, s in zip(t.canonical_allele, t["sample"])]
        t["ndd"] = t.SYMBOL.isin(NDD)
        for mode in ["dnm", "inh"]:
            for gset in ["ndd", "all"]:
                sel = t[(t.dnm if mode == "dnm" else ~t.dnm) & (t.ndd if gset == "ndd" else True)]
                k[f"{mode}_{gset}"] = k["sample"].isin(set(sel["sample"])).astype(int)
        k["cohort"] = cohort; parts.append(k)
K = pd.concat(parts, ignore_index=True)
K["dx_age"] = pd.to_numeric(K.diagnosis_age_years, errors="coerce")
K["late"] = np.where(K.dx_age > 10, 1.0, np.where(K.dx_age < 6, 0.0, np.nan))
K["u22"] = pd.to_numeric(K.registration_age_years, errors="coerce").lt(22)
K["male"] = pd.to_numeric(K.male, errors="coerce")
K["adi"] = pd.to_numeric(K.ind_id.map(env.adi_pct), errors="coerce")
cut = K.adi.quantile([1 / 3, 2 / 3]).to_numpy()
K["high_adi"] = np.where(K.adi.isna(), np.nan, np.where(K.adi > cut[1], 1.0, np.where(K.adi <= cut[0], 0.0, np.nan)))
K["fam"] = pd.factorize(K.family_id.astype(str))[0]
print("probands:", len(K), "| registered <22:", int(K.u22.sum()), "| with age at diagnosis:", int(K.dx_age.notna().sum()), flush=True)

CLS = {"dnm_ndd": "de novo LoF tier 1, NDD genes", "inh_ndd": "inherited LoF tier 1, NDD genes",
       "dnm_all": "de novo LoF tier 1, all genes", "inh_all": "inherited LoF tier 1, all genes"}
rows = []
for samp, d in [("registered before 22", K[K.u22]), ("all ages", K)]:
    for c, lab in CLS.items():
        for test, y, x, fam in [("late vs early (logistic)", "late", c, "binomial"), ("age at diagnosis, years (linear)", "dx_age", c, "gaussian"),
                                ("positive control: carrier ~ most vs least deprived third (logistic)", c, "high_adi", "binomial")]:
            z = d.dropna(subset=[y, x, "male"] + (PCC if PCS else []))
            if z[x].nunique() < 2 or z[y].nunique() < 2: continue
            fml = f"{y} ~ {x} + male + C(cohort){PCF}"
            m = (smf.glm(fml, data=z, family=sm.families.Binomial()) if fam == "binomial" else smf.ols(fml, data=z)).fit(
                cov_type="cluster", cov_kwds={"groups": z.fam.to_numpy()})
            b, se, p = m.params[x], m.bse[x], m.pvalues[x]
            r = dict(sample=samp, variants=lab, test=test, n=int(m.nobs), estimate=np.exp(b) if fam == "binomial" else b,
                     lo95=np.exp(b - 1.96 * se) if fam == "binomial" else b - 1.96 * se, hi95=np.exp(b + 1.96 * se) if fam == "binomial" else b + 1.96 * se,
                     p=p, min_detectable_OR_80pct=np.exp(2.8 * se) if fam == "binomial" else np.nan)
            if test.startswith("late"):
                r["carriers_early"] = f"{int(z.loc[z.late == 0, c].sum())}/{int((z.late == 0).sum())}"
                r["carriers_late"] = f"{int(z.loc[z.late == 1, c].sum())}/{int((z.late == 1).sum())}"
            rows.append(r)
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/rv_agedx_lof{TAG}.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(R.round(4).to_string(index=False), flush=True)
