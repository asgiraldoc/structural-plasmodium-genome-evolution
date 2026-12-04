#!/bin/bash

set -e # Termina el script si algún comando falla

AGORA_SCRIPT="$HOME/Agora/src/misc.compareGenomes.py"
OPTIONS="-mode=printOrthologuesList -minChrSize=50"
GENE_DIR="genes"
REF_LIST_DIR="tsvFiles"
BASE_OUT_DIR="clade_orthologues" # Carpeta principal para todos los resultados

echo "Script de comparación de clados iniciado..."

echo "Creando directorios de salida en $BASE_OUT_DIR/"
mkdir -p "$BASE_OUT_DIR/Laverania"
mkdir -p "$BASE_OUT_DIR/Rodent"
mkdir -p "$BASE_OUT_DIR/Vivax_Knowlesi"

echo "--- 🧬 Procesando Clado Laverania (Referencia: PFAL) ---"
REF_GENOME_LAV="ancGenomes/basic-workflow/ancGenome.N3.list.bz2"
REF_GENES_LAV="ancGenes/all/ancGenes.N3.list.bz2"
OUT_DIR_LAV="$BASE_OUT_DIR/Laverania"

laverania_queries=($GENE_DIR/genes.Pfalciparum*.list.bz2 \
                   $GENE_DIR/genes.PpraefalciparumG01.list.bz2 \
                   $GENE_DIR/genes.PreichenowiCDC.list.bz2 \
                   $GENE_DIR/genes.PblacklockiG01.list.bz2 \
                   $GENE_DIR/genes.PadleriG01.list.bz2 \
                   $GENE_DIR/genes.PbillcollinsiG01.list.bz2 \
                   $GENE_DIR/genes.PgaboniSY75.list.bz2)

for f in "${laverania_queries[@]}"; do
  if [[ -f "$f" ]]; then
    outname=$(basename "$f" .list.bz2)
    echo "Comparando $outname contra esenciales de PFAL..."
    $AGORA_SCRIPT "$f" "$REF_GENOME_LAV" "$REF_GENES_LAV" $OPTIONS > "$OUT_DIR_LAV/${outname}_vs_PFAL.tsv"
  fi
done

echo "--- 🐁 Procesando Clado Rodent (Referencia: PBANKA) ---"
REF_GENOME_ROD="ancGenomes/basic-workflow/ancGenome.N7.list.bz2"
REF_GENES_ROD="ancGenes/all/ancGenes.N7.list.bz2"
OUT_DIR_ROD="$BASE_OUT_DIR/Rodent"

rodent_queries=($GENE_DIR/genes.PbergheiANKA.list.bz2 \
                $GENE_DIR/genes.Pchabaudichabaudi.list.bz2 \
                $GENE_DIR/genes.PvinckeivinckeiCY.list.bz2 \
                $GENE_DIR/genes.Pyoeliiyoelii17X.list.bz2)

for f in "${rodent_queries[@]}"; do
  if [[ -f "$f" ]]; then
    outname=$(basename "$f" .list.bz2)
    echo "Comparando $outname contra esenciales de PBANKA..."
    $AGORA_SCRIPT "$f" "$REF_GENOME_ROD" "$REF_GENES_ROD" $OPTIONS > "$OUT_DIR_ROD/${outname}_vs_PBANKA.tsv"
  fi
done

echo "--- 🐒 Procesando Clado Vivax/Knowlesi (Referencia: PKNH) ---"
REF_GENOME_VIV="ancGenomes/basic-workflow/ancGenome.N15.list.bz2" # Usando Pk-H como genoma de referencia
REF_GENES_VIV="ancGenes/all/ancGenes.N15.list.bz2"
OUT_DIR_VIV="$BASE_OUT_DIR/Vivax_Knowlesi"

vivax_knowlesi_queries=($GENE_DIR/genes.Pknowlesi*.list.bz2 \
                        $GENE_DIR/genes.Pvivax*.list.bz2 \
                        $GENE_DIR/genes.Pfragile.list.bz2 \
                        $GENE_DIR/genes.Pinui.list.bz2 \
                        $GENE_DIR/genes.PcynM.list.bz2 \
                        $GENE_DIR/genes.PcoatH.list.bz2 \
                        $GENE_DIR/genes.Pgonderi.list.bz2 \
                        $GENE_DIR/genes.PmalariaeUG01.list.bz2 \
                        $GENE_DIR/genes.Poc221.list.bz2 \
                        $GENE_DIR/genes.Pow222.list.bz2 \
                        $GENE_DIR/genes.PbrasilianumBolivianI.list.bz2)

for f in "${vivax_knowlesi_queries[@]}"; do
  if [[ -f "$f" ]]; then
    outname=$(basename "$f" .list.bz2)
    echo "Comparando $outname contra esenciales de PKNH..."
    $AGORA_SCRIPT "$f" "$REF_GENOME_VIV" "$REF_GENES_VIV" $OPTIONS > "$OUT_DIR_VIV/${outname}_vs_PKNH.tsv"
  fi
done

echo "✅ Todas las comparaciones de clados han finalizado."
echo "Los resultados están en: $BASE_OUT_DIR/"
