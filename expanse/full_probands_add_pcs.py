#!/usr/bin/env python3
"""One-off patch (2026-12-24): add PC1-10 to the SPARK-WGS-2026_08 rows of agedx/full_probands.parquet, exactly as full_probands.py now
does (release-wide PCA, 06_pca/global/global_pcs.tsv, SDSM -> SP via the release metadata), without rebuilding the rest of the table.
Nothing else changes: the script checks that every other column and every row is identical before writing. The previous table is kept as
full_probands.parquet.pre_pcs_20261224 (the driver copies it before this runs)."""
import os
import numpy as np, pandas as pd
OUT = os.path.expanduser("~/rvh2/agedx"); J = "/expanse/projects/sebat1/j3guevar/SPARK-WGS-2026_08"
PCC = [f"PC{i}" for i in range(1, 11)]
A = pd.read_parquet(f"{OUT}/full_probands.parquet"); A0 = A.copy()
meta = pd.read_csv(f"{J}/rare/inherited-benchmark-20261010/SPARK.WGS.2026_08.sample_metadata.tsv", sep="\t", dtype=str)
g = pd.read_csv(f"{J}/plink/pgs/analyses/scoring-ancestry-20261012/06_pca/global/global_pcs.tsv", sep="\t", dtype={"#IID": str})
g["sp"] = g["#IID"].map(dict(zip(meta.sample_id, meta.ind_id))); g = g.dropna(subset=["sp"]).drop_duplicates("sp").set_index("sp")
isnew = A.source.eq("spark_wgs_2026_08")
print("rows:", len(A), "| release rows:", int(isnew.sum()), "| release rows with PC1 before:", int(A.loc[isnew, "PC1"].notna().sum()))
for p in PCC:
    A[p] = pd.to_numeric(A[p], errors="coerce")
    A.loc[isnew, p] = A.loc[isnew, "sample_id"].map(g[f"{p}_AVG"]).to_numpy()
print("release rows with PC1-10 after:", int(A.loc[isnew, PCC].notna().all(axis=1).sum()))
print("PC1-10 complete by source:", A[PCC].notna().all(axis=1).groupby(A.source).agg(lambda s: f"{int(s.sum())}/{len(s)}").to_dict())
other = [c for c in A.columns if c not in PCC]
assert len(A) == len(A0) and A[other].equals(A0[other]), "non-PC columns changed"
assert np.allclose(A.loc[~isnew, PCC].astype(float).fillna(-999).to_numpy(), A0.loc[~isnew, PCC].astype(float).fillna(-999).to_numpy()), "other platforms' PCs changed"
A.to_parquet(f"{OUT}/full_probands.parquet", index=False); print("written")
