#!/usr/bin/env python3
"""Reviewer check (2026-12-24): ancestry of the samples in the rare-variant analyses, which apply no ancestry filter.
For SPARK legacy trio probands (~/rvh2/out_trio, as used by rare_full.py / rv_agedx_lof.py), their parents (rv_ses_parents.py),
and the SPARK-WGS-2026_08 sibling-family probands (~/rvh2/out_dnm_v3/spark_wgs_new): predicted ancestry from the lab's ancestry
calls carried in ~/rvh2/agedx/full_probands.parquet (the table cca2.py filters on), and coverage of PC1-10 in the trio tables.
Aggregate counts only. Read-only."""
import os
import numpy as np, pandas as pd
H = os.path.expanduser("~/rvh2"); J = "/expanse/projects/sebat1/j3guevar/SPARK-WGS-2026_08"
X = J + "/analyses/diagnosis-dnm-expanded-20261014/legacy-collected"
A = pd.read_parquet(f"{H}/agedx/full_probands.parquet")
print("full_probands columns:", list(A.columns)[:40])
print("full_probands rows:", len(A), "| ancestry labels:", A.predicted_ancestry.fillna("NA").value_counts().to_dict())
anc = A.drop_duplicates("sample_id").set_index("sample_id").predicted_ancestry
lab = lambda ids: pd.Series(ids).map(anc).fillna("no label").value_counts().to_dict()
tot_kids, tot_par = [], []
for ds, cohorts in [("spark_wes", ["spark_wes_idt", "spark_wes_twist"]), ("spark_wgs", ["spark_wgs"])]:
    for c in cohorts:
        t = pd.read_parquet(f"{H}/out_trio/{c}.parquet")
        k = pd.read_parquet(f"{X}/{ds}/{c}.parquet")
        if c == "spark_wes_idt": print("legacy kids columns:", list(k.columns))
        pcs = [f"PC{i}" for i in range(1, 11) if f"PC{i}" in t.columns]
        print(f"\n{c}: probands {len(t)} | sample==ind_id for {int((t['sample'].astype(str) == t.ind_id.astype(str)).mean() * 100)}% | PCs in table: {len(pcs)}"
              f" | PC1 non-missing: {int(t[pcs[0]].notna().sum()) if pcs else 0}")
        print("  proband ancestry (by sample):", lab(t["sample"].astype(str)), "| by ind_id:", lab(t.ind_id.astype(str)))
        par = pd.concat([k.mother_sample, k.father_sample]).dropna().astype(str).unique()
        print("  parents:", len(par), "| ancestry:", lab(par))
        tot_kids.append(t.ind_id.astype(str)); tot_par.append(pd.Series(par))
        if pcs and "EUR" in set(t.ind_id.astype(str).map(anc)):
            e = t.ind_id.astype(str).map(anc)
            print("  PC1/PC2 mean by label:", t.groupby(e.fillna("no label"))[pcs[:2]].mean().round(4).to_dict())
K = pd.concat(tot_kids).drop_duplicates(); Pp = pd.concat(tot_par).drop_duplicates()
print("\nALL legacy trio probands:", len(K), lab(K)); print("ALL legacy parents:", len(Pp), lab(Pp))
n = pd.read_parquet(f"{H}/out_dnm_v3/spark_wgs_new.parquet"); n = n[n.case.eq(1)]
meta = pd.read_csv(f"{J}/rare/inherited-benchmark-20261010/SPARK.WGS.2026_08.sample_metadata.tsv", sep="\t", dtype=str).set_index("sample_id")
sp = n["sample"].map(meta.ind_id).astype(str)
print("\nspark_wgs_new probands:", len(n), lab(sp), "| meta columns:", list(meta.columns)[:25])
