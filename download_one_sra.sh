#!/usr/bin/env bash
set -euo pipefail

srr="$1"
mkdir -p sra_cache raw_reads logs

if [[ -s "raw_reads/${srr}_1.fastq.gz" && -s "raw_reads/${srr}_2.fastq.gz" ]]; then
    echo "[$(date)] [${srr}] Skipping (already present)"
    exit 0
fi

echo "[$(date)] [${srr}] Prefetching..."
prefetch --max-size 50G -O sra_cache "${srr}"

echo "[$(date)] [${srr}] Validating..."
vdb-validate "sra_cache/${srr}/${srr}.sra"

echo "[$(date)] [${srr}] Extracting FASTQs..."
fasterq-dump --split-files --threads 4 --progress -O raw_reads "sra_cache/${srr}/${srr}.sra"

echo "[$(date)] [${srr}] Compressing FASTQs..."
if command -v pigz >/dev/null 2>&1; then
    pigz -p 4 -f "raw_reads/${srr}_1.fastq" "raw_reads/${srr}_2.fastq"
else
    gzip -f "raw_reads/${srr}_1.fastq" "raw_reads/${srr}_2.fastq"
fi

rm -rf "sra_cache/${srr}"
echo "[$(date)] [${srr}] Finished"
