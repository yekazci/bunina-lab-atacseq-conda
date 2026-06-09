########################################
# Bunina Lab Bulk ATAC-seq Pipeline    #
# Paired-End Mode                      #
########################################

========================================
OVERVIEW
========================================
This pipeline processes paired-end bulk ATAC-seq FASTQ files through the following steps:

  1.  Adapter trimming                 (Trimmomatic)
  2.  Quality control                  (FastQC)
  3.  Alignment to genome              (Bowtie2)
  4.  MAPQ filtering                   (samtools)
  5.  Mitochondrial read removal       (samtools)
  6.  Duplicate removal                (samtools rmdup)
  7.  Tn5 read shift correction        (awk + samtools)
  8.  Sorting, indexing, bigwig        (samtools + bamCoverage)
  9.  Peak calling                     (MACS2)
  10. Consensus peak generation        (bedtools)
  11. TSS enrichment QC                (deeptools computeMatrix + plotProfile)
  12. Fingerprint plot QC              (deeptools plotFingerprint)
  13. Fragment length distribution QC  (deeptools bamPEFragmentSize)
  14. FRiP score calculation           (bedtools + samtools)
  15. Read count matrix                (featureCounts)

All steps are submitted as SLURM jobs and run in parallel where possible.

========================================
REQUIREMENTS
========================================
1. SLURM workload manager (HPC cluster).
2. Java (system-level, used by Trimmomatic JAR).
   Check with: java -version
3. Four conda environments with all required tools.
   See INSTALL_CONDA_ENV.txt for creation instructions.

   Default environment paths:
     atac_env_1    : /fast/AG_Bunina/software_2/conda_envs/atac_env_1
                     (snakemake=6.15.5, samtools=1.19.x, deeptools=3.5.5,
                      bedtools=2.31.1, fastqc=0.11.9, trimmomatic=0.39)
     atac_env_bt2  : /fast/AG_Bunina/software_2/conda_envs/atac_env_bt2
                     (bowtie2=2.3.4.3)
     atac_env_subread : /fast/AG_Bunina/software_2/conda_envs/atac_env_subread
                     (subread=2.0.3 — featureCounts)
     macs2_env     : /fast/AG_Bunina/software_2/conda_envs/macs2_env
                     (macs2=2.2.7.1)

   NOTE: snakemake 6.15.5 is required. The pipeline is NOT compatible with
   snakemake 7.x.x — do not upgrade.

========================================
STEP 0 — VERIFY RAW DATA INTEGRITY (BEFORE ANYTHING ELSE)
========================================
Before merging or running the pipeline, verify that all raw FASTQ files
were received intact from the sequencing facility using their provided
MD5 checksum files.

Run from within the pipeline folder:

    bash verify_md5.sh /path/to/raw/sequencing/folder

Example:
    cd /fast/AG_Bunina/snakemake_pipelines/bunina_lab_atac
    bash verify_md5.sh /fast/AG_Bunina/Sequencing_results/your_run_folder

The script will check every FASTQ file against its .md5 checksum and
produce a log file in the pipeline folder with a full pass/fail report.

    - ALL OK              → safe to proceed to merging and the pipeline.
    - FAILURES DETECTED   → do NOT proceed. Contact the sequencing facility
                            and provide the log file.

Note: the raw sequencing folder is never modified by this script.

========================================
QUICK START
========================================
1. Copy the pipeline folder to your desired location:
      cp -rP /fast/AG_Bunina/snakemake_pipelines/bunina_lab_atacseq_conda /your/destination/

2. Change into the pipeline directory:
      cd /your/destination/bunina_lab_atacseq_conda

3. Copy or symlink your FASTQ files into the test_data/ folder,
   OR set input_dir in modify_this.sh to your FASTQ directory.

4. Open modify_this.sh and set your parameters:
      vim modify_this.sh

5. Always do a dry run first:
      Set dryRun=true in modify_this.sh, then run:
      bash modify_this.sh

6. If the dry run looks correct, set dryRun=false and run:
      bash modify_this.sh

========================================
FILE STRUCTURE
========================================
bunina_lab_atacseq_conda/
├── modify_this.sh           <- THE ONLY FILE YOU NEED TO EDIT
├── Snakefile_PE.sh          <- Pipeline workflow logic (do not edit)
├── config.yaml              <- Pipeline configuration (auto-updated by modify_this.sh)
├── params.sh                <- Runtime parameters (auto-updated by modify_this.sh)
├── runSnakefile.sh          <- SLURM submission script (auto-updated by modify_this.sh)
├── runSnakemakeWrapper.sh   <- Snakemake execution wrapper (do not edit)
├── cluster_resource.yaml    <- SLURM resource specifications per rule (do not edit)
├── human_refs/              <- Reference files (blacklist BED, TSS BED)
├── test_data/               <- Symlinks to example FASTQ files for testing
├── verify_md5.sh            <- MD5 checksum verification utility
├── merge_the_input_files.sh <- Lane-merging utility for multi-lane data
├── INSTALL_CONDA_ENV.txt    <- Instructions for creating the conda environments
└── README.txt               <- This file

========================================
SAMPLE NAMING CONVENTION
========================================
FASTQ files must follow this naming pattern:
   {SAMPLE_ID}_R1.fastq.gz
   {SAMPLE_ID}_R2.fastq.gz

Examples:
   D19_R1.fastq.gz   D19_R2.fastq.gz
   D20_R1.fastq.gz   D20_R2.fastq.gz

If your files come from multiple sequencing lanes, use the provided
merge_the_input_files.sh script to merge and rename them first.

========================================
PARAMETERS (modify_this.sh)
========================================
Only edit modify_this.sh. Parameters are grouped into three sections:

--- SECTION 1: ALWAYS CHANGE ---
  dryRun        Set to true for a test run (recommended first), false for real run.
  email         Your email address for SLURM job notifications.
  input_dir     Path to the folder containing your FASTQ files.
  samples       List of sample IDs matching your FASTQ file prefixes.
                Example: samples=(D19 D20 D43 D44)

--- SECTION 2: CHANGE IF NEEDED ---
  outdir             Output directory (default: test_snakemake_out/ inside pipeline folder).
  nCores             Maximum concurrent SLURM jobs (default: 8).
  GENOMELOC          Path to Bowtie2 genome index base (default: hg38 GRCh38 no-alt).
  tss_bed_file       Path to TSS BED file for TSS enrichment QC (default: hg38 Ensembl 107).
  blacklist_bed_file Path to hg38 blacklist BED file (default: ENCODE hg38-blacklist.v2).

--- DO NOT CHANGE ---
  All four conda environment paths and derived tool paths are set automatically.
  If you moved or recreated a conda environment, update only the relevant
  conda_atac_env_1 / conda_atac_bt2 / conda_atac_subread / conda_macs2_env
  variable in the DO NOT CHANGE block.

========================================
OUTPUT STRUCTURE
========================================
outdir/
├── 1.Trimming/              <- Trimmed FASTQ files (paired only; unpaired discarded)
├── 2.FastQC/                <- FastQC reports (.zip) for trimmed reads
├── 3.ALIGN/                 <- Bowtie2 alignment BAM files
├── 4.Postalignment/
│   ├── MAPQdir/             <- MAPQ-filtered BAMs (MAPQ >= 10)
│   ├── chrM/                <- Mitochondrial-read-removed BAMs
│   ├── RMdup/               <- Duplicate-removed BAMs
│   └── adjustRSS/           <- Tn5 shift statistics and CSV files
├── 5.FINAL_OUTPUT/          <- Final analysis-ready BAMs, BAM indices, bigwig files
├── 6.MACS2_peaks/           <- Per-sample narrowPeak files, consensus peaks BED
├── 7.Postalignment_QC/
│   ├── TSS_results/         <- TSS enrichment matrices and plots
│   ├── Frag_length_dist/    <- Fragment length distribution plots
│   ├── Frip_scores/         <- Per-sample FRiP scores and merged TSV
│   └── Fingerprint_scores/  <- Fingerprint plots
├── 8.FeatureCounts/         <- SAF file and consensus peak count matrix
└── Logs_and_Benchmarks/     <- Log files for all pipeline steps

========================================
REFERENCE FILES
========================================
Genome index (Bowtie2):
    /fast/AG_Bunina/annotations/hg38/GRCh38_noalt_as/GRCh38_noalt_as

TSS BED file (Ensembl GRCh38.107):
    /fast/AG_Bunina/annotations/hg38/ensembl_tss_GRCh38.107.bed

Blacklist BED file (ENCODE hg38-blacklist.v2):
    /fast/AG_Bunina/annotations/hg38/hg38-blacklist.v2.bed

========================================
NOTES
========================================
- Always run a dry run (dryRun=true) before the real run to check that all
  paths and sample names are correctly resolved.
- Reference files in human_refs/ and FASTQ files in test_data/ are symlinks.
  The original files are protected and will not be affected if this folder is deleted.
- The pipeline is designed for hg38 (GRCh38) by default. For other genomes,
  update GENOMELOC, tss_bed_file, and blacklist_bed_file in modify_this.sh.
- snakemake 6.15.5 is required. Do not upgrade — the pipeline is not compatible
  with snakemake 7.x.x.
- The four-environment conda architecture (atac_env_1, atac_env_bt2,
  atac_env_subread, macs2_env) is required due to irreconcilable dependency
  conflicts between old and new tool versions. See INSTALL_CONDA_ENV.txt.
- For questions or issues, contact: yusufenes.kazci@mdc-berlin.de
