#!/usr/bin/env bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate pggb_env
cd "$(dirname "$0")"
for i in chr[0-9][0-9].fasta; do
  base=$(basename "$i" .fasta)
  [ -d "${base}_p85_s5kb" ] && ls ${base}_p85_s5kb/*.smooth.final.gfa >/dev/null 2>&1 && continue
  echo "Procesando $base..."
  pggb -i "$i" -o "${base}_p85_s5kb" -n 12 -t 30 -p 85 -s 5000 -S
  echo "OK $base"
done
echo FIN_PGGB
