#!/usr/bin/env bash
set -euo pipefail
RUN=$(realpath "$1"); OF=$(realpath "$2"); EXCL=${3:-}
BASE=/path/to/home/PfragilePinui
HERE=$(dirname "$(realpath "$0")")
mkdir -p "$RUN"/{SpTree,orthologyGroups,data}
cp "$OF/Species_Tree/SpeciesTree_rooted_node_labels.txt" "$RUN/SpTree/SpTree.nwk"
for f in "$OF"/Phylogenetic_Hierarchical_Orthogroups/N*.tsv; do
  n=$(basename "$f" .tsv)
  python3 "$HERE/convertir_HOGs_a_orthologyGroups.py" "$f" "$n" "$RUN/orthologyGroups" >/dev/null
done
bzip2 -f "$RUN"/orthologyGroups/orthologyGroups.N*.list
for s in $(grep -o '[A-Za-z][A-Za-z0-9]*:' "$RUN/SpTree/SpTree.nwk" | tr -d ':' | grep -v '^N[0-9]*$'); do
  cp "$BASE/agora/data/genes.$s.list" "$RUN/data/"
done
ls "$RUN/data" | wc -l
