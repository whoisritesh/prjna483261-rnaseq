#!/usr/bin/env bash
set -euo pipefail

mkdir -p sra_cache raw_reads logs

while read -r srr; do
    # Skip if both intact paired-end files already exist
    if [[ -s "raw_reads/${srr}_1.fastq.gz" && -s "raw_reads/${srr}_2.fastq.gz" ]]; then
        echo "[$(date)] Skipping ${srr} (already present)"
        continue
    fi

    echo "[$(date)] Prefetching ${srr}..."
    prefetch --max-size 50G -O sra_cache "${srr}"

    echo "[$(date)] Validating ${srr}..."
    vdb-validate "sra_cache/${srr}/${srr}.sra"

    echo "[$(date)] Extracting FASTQs for ${srr}..."
    fasterq-dump --split-files --threads 8 --progress -O raw_reads "sra_cache/${srr}/${srr}.sra"

    echo "[$(date)] Compressing FASTQs for ${srr}..."
    if command -v pigz >/dev/null 2>&1; then
        pigz -p 8 -f "raw_reads/${srr}_1.fastq" "raw_reads/${srr}_2.fastq"
    else
        gzip -f "raw_reads/${srr}_1.fastq" "raw_reads/${srr}_2.fastq"
    fi

    # Remove .sra cache after verified compression to save disk space
    rm -rf "sra_cache/${srr}"
    echo "[$(date)] Finished ${srr}"
done < metadata/srr_list.txt

echo "[$(date)] ALL 12 RUNS COMPLETE"
