#!/usr/bin/env bash
cd /path/to/home/PfragilePinui/ERC/v2; date
for c in sea all; do
  O=union/full_$c/OUT_union
  echo "== $c: familias=$(ls $O/HOG_seqs 2>/dev/null | wc -l) bootstrap=$(ls $O/BS_trees/*treefile 2>/dev/null | wc -l) ramas=$(ls $O/BL_trees/*treefile 2>/dev/null | wc -l) reconciliadas=$(ls $O/DLCpar/*.locus.recon 2>/dev/null | wc -l)"
  n=0; for f in jobs/*_$c/job.log; do [ -f "$f" ] && grep -qx DONE $f && grep -q . logs/launch_$c.log && grep -q "union $c lista" logs/launch_$c.log && n=$((n+1)); done
  echo "   jobs completos: $n/60   con ERROR: $(grep -l '^ERROR\|Traceback' jobs/*_$c/job.log 2>/dev/null | wc -l)"
  tail -1 logs/launch_$c.log 2>/dev/null
done
