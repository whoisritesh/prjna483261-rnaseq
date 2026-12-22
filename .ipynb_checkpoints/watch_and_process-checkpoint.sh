#!/usr/bin/env bash
set -euo pipefail

cd /data/kanaka/ritesh/prjna483261

IDX="refs/grcm39.idx"
THREADS=8
TARGET_SAMPLES=$(tail -n +2 metadata/samples.tsv | wc -l)  # 12
SLEEP_SEC=30

mkdir -p trimmed qc kallisto_quant logs

echo "[$(date '+%F %T')] Watcher started. Waiting for $TARGET_SAMPLES paired samples..."

while true; do
  done_count=0

  for SRR in $(tail -n +2 metadata/samples.tsv | cut -f1); do
    R1="raw_reads/${SRR}_1.fastq.gz"
    R2="raw_reads/${SRR}_2.fastq.gz"
    OUT_DIR="kallisto_quant/${SRR}"
    ABUNDANCE="${OUT_DIR}/abundance.tsv"

    # Skip if already quantified
    if [[ -s "$ABUNDANCE" ]]; then
      ((done_count+=1))
      continue
    fi

    # Both paired files must exist and be non-empty
    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
      continue
    fi

    # Safety check: make sure file sizes are unchanged for 2 minutes (120s)
    s1_a=$(stat -c%s "$R1"); s2_a=$(stat -c%s "$R2")
    echo "[$(date '+%F %T')] Checking size stability for ${SRR} (waiting 120s)..."
    sleep 120
    s1_b=$(stat -c%s "$R1"); s2_b=$(stat -c%s "$R2")
    if [[ "$s1_a" -ne "$s1_b" || "$s2_a" -ne "$s2_b" ]]; then
      echo "[$(date '+%F %T')] ${SRR} is still being written — skipping for now."
      continue
    fi

    # Safety check: verify gzip integrity before processing
    if ! gzip -t "$R1" 2>/dev/null || ! gzip -t "$R2" 2>/dev/null; then
      echo "[$(date '+%F %T')] ${SRR} failed gzip -t (still writing or corrupt) — skipping."
      continue
    fi

    echo "=== [$(date '+%F %T')] Starting Step 2 (fastp) + Step 3 (kallisto) for ${SRR} ==="

    # Step 2: Trim with fastp
    fastp \
      -i "$R1" -I "$R2" \
      -o "trimmed/${SRR}_1.trim.fastq.gz" \
      -O "trimmed/${SRR}_2.trim.fastq.gz" \
      --detect_adapter_for_pe \
      -h "qc/${SRR}_fastp.html" \
      -j "qc/${SRR}_fastp.json" \
      -w "$THREADS" \
      2> "logs/${SRR}_fastp.log"

    # Step 3: Pseudo-align & quantify with kallisto
    mkdir -p "$OUT_DIR"
    kallisto quant \
      -i "$IDX" \
      -o "$OUT_DIR" \
      -b 100 \
      -t "$THREADS" \
      "trimmed/${SRR}_1.trim.fastq.gz" \
      "trimmed/${SRR}_2.trim.fastq.gz" \
      2> "logs/${SRR}_kallisto.log"

    # Clean up trimmed reads to save disk space
    rm -f "trimmed/${SRR}_"*.trim.fastq.gz

    echo "=== [$(date '+%F %T')] Finished ${SRR} ==="
    ((done_count+=1))
  done

  if [[ "$done_count" -ge "$TARGET_SAMPLES" ]]; then
    echo "[$(date '+%F %T')] All $TARGET_SAMPLES samples quantified! Watcher exiting."
    break
  fi

  sleep "$SLEEP_SEC"
done
