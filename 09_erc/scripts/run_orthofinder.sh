#!/usr/bin/env bash
set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh; conda activate phylogenomics
export PATH=/path/to/home/PfragilePinui/ERC/shim:$PATH; export OMP_NUM_THREADS=16
IN=$1; OUT=$2; OG=$3; T=$4; A=$5
echo "[$(date)] step1 (MSA gene trees + species tree)"
orthofinder -f "$IN" -M msa -ot -y -t $T -a $A -o "$OUT"
RES=$(ls -d "$OUT"/Results_* | head -1)
echo "[$(date)] reroot with $OG"
ST=$(ls "$RES"/Species_Tree/SpeciesTree_rooted.txt "$RES"/Species_Tree/SpeciesTree_unrooted.txt 2>/dev/null | head -1); echo "tree: $ST"; python3 reroot_tree.py "$ST" "$OG" "$OUT/Newly_rooted_species_tree.txt"
echo "[$(date)] step2 (HOGs, resolved gene trees)"
orthofinder -ft "$RES" -s "$OUT/Newly_rooted_species_tree.txt" -M msa -y -t $T -a $A
echo "[$(date)] done"
