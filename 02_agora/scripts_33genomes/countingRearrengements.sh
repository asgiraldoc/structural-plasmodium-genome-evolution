#!/bin/bash

OUTPUT_DIR="analisis_reordenamientos_N0"

PYTHON_SCRIPT="$HOME/Agora/src/mis3.py"
GENES_DIR="genes"
ANC_GENES_DIR="ancGenomes/basic-workflow/"

REF_GENOME="ancGenomes/basic-workflow/ancGenome.N0.list.bz2"
ORTHO_LIST="ancGenes/all/ancGenes.N0.list.bz2"

PARAMS="-minChrSize=50 -mode=identifyRearrangements"


echo "➡️  Creando directorio de salida en: ${OUTPUT_DIR}"
mkdir -p "$OUTPUT_DIR"

FILES_TO_PROCESS=$(ls ${GENES_DIR}/*.list.bz2 ${ANC_GENES_DIR}/*.list.bz2 | grep -v "ancGenes.N0.list.bz2")

echo "🚀 Iniciando análisis comparativo contra N0..."

for studied_genome in $FILES_TO_PROCESS; do
    BASENAME=$(basename "$studied_genome" .list.bz2)
    LOG_FILE="${OUTPUT_DIR}/${BASENAME}.log"
    
    echo "   - Procesando: ${studied_genome}"

    python "$PYTHON_SCRIPT" "$studied_genome" "$REF_GENOME" "$ORTHO_LIST" $PARAMS > "$LOG_FILE" 2>&1
done

echo "✅ Todos los análisis individuales han finalizado."

echo "📊 Generando tabla resumen..."
SUMMARY_FILE="${OUTPUT_DIR}/resumen_final.tsv"

echo -e "Genoma\tFusiones_Fisiones\tTraslocaciones\tInversiones" > "$SUMMARY_FILE"

for log_file in ${OUTPUT_DIR}/*.log; do
    GENOME_NAME=$(basename "$log_file" .log)

    FUSIONS=$(grep "Fusión/Fisión detectados" "$log_file" | awk '{print $NF}' || echo 0)
    TRANSLOCATIONS=$(grep "Traslocaciones Intercromosómicas detectadas" "$log_file" | awk '{print $NF}' || echo 0)
    INVERSIONS=$(grep "Inversiones detectadas" "$log_file" | awk '{print $NF}' || echo 0)
    
    FUSIONS=${FUSIONS:-0}
    TRANSLOCATIONS=${TRANSLOCATIONS:-0}
    INVERSIONS=${INVERSIONS:-0}

    echo -e "${GENOME_NAME}\t${FUSIONS}\t${TRANSLOCATIONS}\t${INVERSIONS}" >> "$SUMMARY_FILE"
done

echo "🎉 ¡Proceso completado!"
echo "Los resultados individuales están en el directorio: '${OUTPUT_DIR}'"
echo "La tabla resumen se encuentra en: '${SUMMARY_FILE}'"
