#!/bin/bash
# Rerun of every non-CCA analysis with ancestry PCs as the default (2026-12-24).
# 1) keeps a copy of every table this overwrites in ~/rvh2/agedx/pre_pcs_20261224/; 2) adds the 2026-release PCs to full_probands.parquet;
# 3) reruns the rare-variant and polygenic-score analyses (PCs on by default in each script); 4) reruns the no-PC versions of the
# rare-variant comparisons (PCS=0, tagged _nopcs) as a check that the old numbers are reproduced.
set -e
PY=/home/jsebat/micromamba/envs/dnmt3a-py/bin/python; export OPENBLAS_NUM_THREADS=1; cd ~/rvh2
B=agedx/pre_pcs_20261224; mkdir -p $B
for f in full_probands.parquet rare_full_cases.parquet rare_compare_full.tsv rare_compare_full_all.tsv rare_full_counts.txt rare_full_counts_all.txt \
         rare_between_full.tsv rare_between_full_all.tsv rare_between_full_parentage.tsv rare_between_full_parentage_all.tsv rv_agedx_lof.tsv \
         rv_parent_ses_t1.tsv rv_parent_genes_t1.tsv rv_sibling_assoc_t1.tsv rv_parent_ses_t1_eur.tsv rv_parent_genes_t1_eur.tsv rv_sibling_assoc_t1_eur.tsv \
         ed3a_full.tsv ptdt_full.tsv ptdt_full_attenuation.tsv ptdt_full_samesrc.tsv ptdt_full_attenuation_samesrc.tsv decomposition.tsv \
         within_family_table_pgs.tsv within_family_table_rare.tsv; do
  [ -e agedx/$f ] && [ ! -e $B/$f ] && cp -p agedx/$f $B/$f
done
echo "backed up: $(ls $B | wc -l) files"
echo "== full_probands_add_pcs";       $PY full_probands_add_pcs.py
echo "== rare_full U22=1";             U22=1 $PY rare_full.py
echo "== rare_full U22=0";             U22=0 $PY rare_full.py
echo "== rare_full PCS=0 U22=1";       PCS=0 U22=1 $PY rare_full.py
echo "== rare_between_full U22=1";     U22=1 $PY rare_between_full.py
echo "== rare_between_full U22=0";     U22=0 $PY rare_between_full.py
echo "== rare_between_full PCS=0";     PCS=0 U22=1 $PY rare_between_full.py
echo "== rv_agedx_lof";                $PY rv_agedx_lof.py
echo "== rv_ses_parents";              $PY rv_ses_parents.py
echo "== rv_ses_parents ANC=eur";      ANC=eur $PY rv_ses_parents.py
echo "== ed3_full";                    $PY ed3_full.py
echo "== ptdt_full";                   $PY ptdt_full.py
echo "== ptdt_full SAMESRC=1";         SAMESRC=1 $PY ptdt_full.py
echo "== agedx_decomp";                $PY agedx_decomp.py
echo "== within_family_table";         $PY within_family_table.py
echo ALL_DONE
