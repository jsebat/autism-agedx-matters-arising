#!/usr/bin/env python3
"""PC coverage check (2026-12-24): candidate PC sources for SPARK-WGS-2026_08, which has no PCs in agedx/full_probands.parquet.
  (a) pcair.sscore of the 2026-release split-GWAS stratum (cnv_drift/warrier_rep/spark_wgs_2026_08; European participants only; used by the GWAS qcovar and, before 2026-12-24, by cca2.py PCS=1)
  (b) the release's own PCA, scoring-ancestry-20261012/06_pca/global/global_pcs.tsv (release-wide)
  (c) the lab cross-cohort projection onto 1000 Genomes PCs, crosscohort_pgs/run_genome/pcs_spark_wgs2026.tsv
Reports coverage of the release rows of full_probands and of the rare-variant tables, and how the sources correlate. Aggregate only; read-only.
(Earlier run of this script: legacy SPARK WES trios are not in the cross-cohort PCA; their PCs come from the trio tables / full_probands.)"""
import os
import numpy as np, pandas as pd
H = os.path.expanduser("~/rvh2"); J = "/expanse/projects/sebat1/j3guevar/SPARK-WGS-2026_08"
meta = pd.read_csv(f"{J}/rare/inherited-benchmark-20261010/SPARK.WGS.2026_08.sample_metadata.tsv", sep="\t", dtype=str)
s2p = dict(zip(meta.sample_id, meta.ind_id))
def load(path, idcol, fmt):
    d = pd.read_csv(path, sep="\t", dtype={idcol: str})
    d = d.rename(columns={f"PC{i}{fmt}": f"PC{i}" for i in range(1, 11)})
    d["sp"] = d[idcol].map(s2p); return d.dropna(subset=["sp"]).drop_duplicates("sp").set_index("sp")[[f"PC{i}" for i in range(1, 11)]]
src = {"pcair": load("/expanse/projects/sebat1/jsebat/cnv_drift/warrier_rep/spark_wgs_2026_08/pcair.sscore", "#IID", "_AVG"),
       "release_global": load(f"{J}/plink/pgs/analyses/scoring-ancestry-20261012/06_pca/global/global_pcs.tsv", "#IID", "_AVG"),
       "crosscohort": load("/expanse/projects/sebat1/j3guevar/crosscohort_pgs/run_genome/pcs_spark_wgs2026.tsv", "IID", "")}
for k, v in src.items(): print(f"{k}: {len(v)} participants with SP id")
fp = pd.read_parquet(f"{H}/agedx/full_probands.parquet"); fpn = fp[fp.source.eq("spark_wgs_2026_08")].drop_duplicates("sample_id")
cs = fpn.case_status.eq("case")
print("full_probands release rows:", len(fpn), "| cases:", int(cs.sum()), "| EUR:", int(fpn.predicted_ancestry.eq("EUR").sum()))
for k, v in src.items():
    m = fpn.sample_id.isin(v.index)
    print(f"  {k}: covers {int(m.sum())} ({100 * m.mean():.1f}%) | EUR covered {int((m & fpn.predicted_ancestry.eq('EUR')).sum())} | cases covered {int((m & cs).sum())}")
x = pd.read_parquet(f"{H}/out_dnm_v3/spark_wgs_new.parquet"); x["sp"] = x["sample"].map(s2p)
print("out_dnm_v3 spark_wgs_new:", len(x))
for k, v in src.items():
    m = x.sp.isin(v.index); r = [abs(np.corrcoef(x.loc[m, f"PC{i}"], x.loc[m, "sp"].map(v[f"PC{i}"]))[0, 1]) for i in (1, 2, 3)]
    print(f"  {k}: covers {int(m.sum())} | |r| with in-table PC1-3: {np.round(r, 3)}")
c = src["pcair"].join(src["release_global"], lsuffix="_a", rsuffix="_b", how="inner")
print("pcair vs release_global |r| PC1-4:", [round(abs(np.corrcoef(c[f'PC{i}_a'], c[f'PC{i}_b'])[0, 1]), 3) for i in (1, 2, 3, 4)], "n", len(c))
