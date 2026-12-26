/data/kanaka/ritesh/prjna483261/
│
├── README.md                                  # GitHub landing page documentation
├── PRJNA483261_PROJECT_GUIDE.txt              # Full narrative guide (problem, tools, steps, outputs)
├── PRJNA483261_complete_notes.txt             # Condensed command-line study notes
├── .gitignore                                 # Excludes raw FASTQs, trimmed reads & large binaries
│
├── PRJNA483261_meta_full.tsv                  # Complete sample metadata (SRR IDs & conditions)
├── PRJNA483261_metadata.tsv                   # Simplified metadata table
│
├── download_one_sra.sh                        # Helper script: download a single SRA/ENA sample
├── run_sra.sh                                 # Batch download script for all 12 runs
├── watch_and_process.sh                       # Watcher script: auto QC, trim & kallisto quant
├── run_deseq2.R                               # tximport + DESeq2 DE analysis & plots (3 contrasts)
├── run_enrichment_offline.py                  # Offline gene symbol mapping & gseapy GO/KEGG
├── run_clusterprofiler.R                      # R Bioconductor clusterProfiler GO BP & KEGG
│
├── metadata/                                  # Download & sample lists
│   ├── PRJNA483261_meta_full.tsv
│   ├── fastq_urls.txt                         # Primary ENA download URLs
│   ├── retry_urls.txt                         # Retry URLs for interrupted downloads
│   ├── samples.tsv
│   └── srr_list.txt                           # List of 12 SRR accessions (SRR7657872–SRR7657883)
│
├── raw_reads/                                 # [EXCLUDED FROM GIT] Raw paired-end FASTQs (~70 GB)
│   └── SRR7657872_1.fastq.gz ... SRR7657883_2.fastq.gz
│
├── trimmed/                                   # [EXCLUDED FROM GIT] fastp-trimmed paired-end reads
│   └── SRR7657872_1.trimmed.fastq.gz ... SRR7657883_2.trimmed.fastq.gz
│
├── qc/                                        # fastp QC reports (12 samples, HTML + JSON)
│   ├── SRR7657872_fastp.html
│   ├── SRR7657872_fastp.json
│   └── ... (through SRR7657883)
│
├── refs/                                      # Reference genome index, maps & GMT libraries
│   ├── Mus_musculus.GRCm39.cdna.all.fa.gz     # [EXCLUDED FROM GIT] Raw Ensembl cDNA FASTA
│   ├── grcm39.idx                             # [EXCLUDED FROM GIT] Kallisto index
│   ├── tx2gene.tsv                            # Transcript ID -> Ensembl Gene ID map
│   ├── gene_id_to_symbol.tsv                  # Ensembl Gene ID -> Mouse gene symbol (35,962)
│   └── genesets/
│       ├── GO_BP_2023.gmt                     # Local Enrichr GO Biological Process GMT
│       └── KEGG_2019_Mouse.gmt                # Local Enrichr KEGG Mouse GMT
│
├── kallisto_quant/                            # Per-sample transcript quantification (12 folders)
│   ├── SRR7657872/
│   │   ├── abundance.tsv                      # Transcript counts & TPM (tracked in Git)
│   │   ├── abundance.h5                       # [EXCLUDED FROM GIT] Binary bootstrap file
│   │   └── run_info.json                      # Mapping stats & kallisto command info
│   └── ... (through SRR7657883/)
│
├── results/                                   # DESeq2 differential expression outputs
│   ├── dds_PRJNA483261.rds                    # Saved DESeq2 R object
│   ├── gene_counts_raw.csv                    # Raw gene-level count matrix
│   ├── gene_counts_normalized.csv             # Size-factor normalized count matrix
│   ├── gene_tpm.csv                           # Gene-level TPM expression matrix
│   ├── DESeq2_acute_infected_vs_control_all.csv
│   ├── DESeq2_acute_infected_vs_control_sig.csv
│   ├── DESeq2_chronic_infected_vs_control_all.csv
│   ├── DESeq2_chronic_infected_vs_control_sig.csv
│   ├── DESeq2_chronic_vs_acute_infected_all.csv
│   ├── DESeq2_chronic_vs_acute_infected_sig.csv
│   ├── PCA_plot.png                           # Sample PCA (PC1: 77%, PC2: 10%)
│   ├── sample_correlation_heatmap.png         # Sample-to-sample correlation heatmap
│   ├── Volcano_acute_infected_vs_control.png
│   ├── Volcano_chronic_infected_vs_control.png
│   └── Volcano_chronic_vs_acute_infected.png
│
├── results_enrichment/                        # Pathway enrichment outputs (gseapy + clusterProfiler)
│   ├── DESeq2_acute_infected_vs_control_annotated_{all,sig}.csv
│   ├── DESeq2_chronic_infected_vs_control_annotated_{all,sig}.csv
│   ├── DESeq2_chronic_vs_acute_infected_annotated_{all,sig}.csv
│   ├── Volcano_symbols_acute_infected_vs_control.png
│   ├── Volcano_symbols_chronic_infected_vs_control.png
│   ├── Volcano_symbols_chronic_vs_acute_infected.png
│   ├── GO_BP_{acute_infected_vs_control,chronic_infected_vs_control,chronic_vs_acute_infected}.csv
│   ├── GO_BP_dotplot_{acute_infected_vs_control,chronic_infected_vs_control,chronic_vs_acute_infected}.png
│   ├── KEGG_{acute_infected_vs_control,chronic_infected_vs_control,chronic_vs_acute_infected}.csv
│   ├── KEGG_dotplot_{acute_infected_vs_control,chronic_infected_vs_control,chronic_vs_acute_infected}.png
│   ├── clusterProfiler_GO_BP_acute.csv        # R clusterProfiler GO BP table (acute vs control)
│   ├── clusterProfiler_GO_BP_acute.png        # R clusterProfiler GO BP dot plot
│   ├── clusterProfiler_KEGG_acute.csv         # R clusterProfiler KEGG table (acute vs control)
│   └── clusterProfiler_KEGG_acute.png         # R clusterProfiler KEGG dot plot
│
├── logs/                                      # Execution & integrity logs
│   ├── SRR7657873_fastp.log ... SRR7657883_fastp.log
│   ├── SRR7657873_kallisto.log ... SRR7657883_kallisto.log
│   ├── aria2c.log / aria2c.out / aria2c_retry.log / aria2c_retry.out
│   ├── gzip_check.txt                         # Integrity verification log
│   ├── sra_download.log / sra_parallel.log
│   └── watcher.out
│
├── PRJNA483261_results_bundle.zip             # Compact archive of lightweight results (~82 MB)
└── PRJNA483261_everything_except_raw_reads.zip # Full backup archive excluding raw_reads/
