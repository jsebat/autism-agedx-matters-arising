#!/bin/bash
# parental-age / within-cohort sensitivity of the rare-variant splits, now with PCs (default). Old tables are copied to the backup first.
set -e
PY=/home/jsebat/micromamba/envs/dnmt3a-py/bin/python; export OPENBLAS_NUM_THREADS=1; cd ~/rvh2
B=agedx/pre_pcs_20261224; mkdir -p $B
for f in rare_compare_full_strat.tsv rare_compare_full_parage_strat.tsv rare_full_counts_strat.txt rare_full_counts_parage_strat.txt; do
  if [ -e agedx/$f ]; then [ -e $B/$f ] || cp -p agedx/$f $B/$f; [ -s $B/$f ] || { echo "backup of $f missing"; exit 1; }; fi
done
echo "backed up"
ADJ=cohort U22=1 $PY rare_full.py > /dev/null & p1=$!
ADJ=cohort_parage U22=1 $PY rare_full.py > /dev/null & p2=$!
wait $p1; wait $p2
ls -la agedx/rare_compare_full_strat.tsv agedx/rare_compare_full_parage_strat.tsv; cut -f2-4,10-15 agedx/rare_compare_full_parage_strat.tsv; echo ADJ_DONE
