#!/usr/bin/env bash
set -euo pipefail

OUTPUT_DIR="centromere_extraction"
mkdir -p "$OUTPUT_DIR"

echo "[INFO] Iniciando extracción de centrómeros..."

declare -A START END
START=(
  [01]=699818  [02]=236669  [03]=804988  [04]=471911
  [05]=834915  [06]=357958  [07]=1250877 [08]=1146246
  [09]=1051307 [10]=887868  [11]=1612782 [12]=1215578
  [13]=1058134 [14]=2220726
)

END=(
  [01]=705524  [02]=242407  [03]=810721  [04]=477635
  [05]=840730  [06]=363758  [07]=1256626 [08]=1151917
  [09]=1056983 [10]=893580  [11]=1618602 [12]=1220901
  [13]=1063773 [14]=2226375
)

for chr in $(seq -w 01 14); do
  s=${START[$chr]}
  e=${END[$chr]}
  chr_file="chr${chr}.fasta"
  base_dir="chr${chr}_p85_s5kb"

  echo "[INFO] Procesando $chr_file (rango $s-$e)..."

  og_file=$(find "$base_dir" -name "chr${chr}.*.smooth.final.og" | head -n 1)
  
  if [[ -z "$og_file" ]]; then
    echo "[ERROR] Archivo OG no encontrado para chr${chr}. Saltando..."
    continue
  fi

  ref_path=$(odgi paths -i "$og_file" -L | grep "PcyM" | grep "#1#${chr}" | head -n 1 || true)

  if [[ -z "$ref_path" ]]; then
    echo "[ERROR] No se encontró path PcyM en chr${chr}. Saltando..."
    continue
  fi

  CHR_OUT="$OUTPUT_DIR/chr${chr}"
  mkdir -p "$CHR_OUT"

  echo "[INFO] Extrayendo subgrafo de centrómero..."
  odgi extract \
    -i "$og_file" \
    -r "${ref_path}:${s}-${e}" \
    -o "$CHR_OUT/centromere_subgraph.og"

  echo "[INFO] Calculando estadísticas..."
  odgi stats \
    -i "$CHR_OUT/centromere_subgraph.og" \
    -S > "$CHR_OUT/centromere_stats.txt"

  echo "[INFO] Generando FASTA desde los paths del subgrafo..."
  odgi paths \
    -i "$CHR_OUT/centromere_subgraph.og" \
    -f \
    > "$CHR_OUT/chr${chr}.centromere.fasta"

  echo "[INFO] Calculando GC y longitud..."
  seqkit fx2tab \
    -g -l -n "$CHR_OUT/chr${chr}.centromere.fasta" \
    > "$CHR_OUT/chr${chr}.centromere_gc.tsv"

  echo "✅ Finalizado chr${chr}"
  echo "---------------------------------------------------"
done

echo "🎯 Proceso completo."