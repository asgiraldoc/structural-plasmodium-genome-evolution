REF_GENOME="ancGenomes/basic-workflow/ancGenome.N0.list.bz2"
REF_GENES="ancGenes/all/ancGenes.N0.list.bz2"
AGORA_SCRIPT="$HOME/Agora/src/misc.compareGenomes1.py"
OPTIONS="-mode=printOrthologuesList -minChrSize=50"

for f in genes/genes.*.list.bz2; do
  outname=$(basename "$f" .list.bz2)

  echo "Generating orthologue list for: $outname ..."
  $AGORA_SCRIPT "$f" "$REF_GENOME" "$REF_GENES" $OPTIONS > "${outname}_orthologues.tsv"
done

echo "✅ Orthologue list generation is complete."
