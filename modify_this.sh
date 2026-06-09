#!/usr/bin/env bash
# This tells the OS to run this script with bash, found at whatever path env reports.
# Using /usr/bin/env bash instead of /bin/bash makes this portable across machines
# where bash may live in a different location.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : modify_this.sh
# PURPOSE: The only file the user edits. Sets all parameters for the ATAC-seq
#          pipeline, derives all tool paths from four conda environment
#          variables, updates config.yaml and params.sh accordingly, and
#          submits the SLURM job via runSnakefile.sh.
#
# USAGE  :
#   Step 1 — always do a dry run first:
#     Set dryRun=true below, then run: bash modify_this.sh
#   Step 2 — if the dry run looks correct, set dryRun=false and run again:
#     bash modify_this.sh
#
# NOTES  :
#   - Run this script from within the pipeline directory.
#   - Do NOT activate any conda environment before running this script.
#     All tools are called via full absolute paths automatically.
#   - Do NOT use sbatch to submit this script directly.
#     Run it with: bash modify_this.sh
# ══════════════════════════════════════════════════════════════════════════════

# pipeline_dir is defined first, before all sections, so it can be used as
# a base for all default paths below. It captures the directory from which
# this script is run, which must be the pipeline directory.
pipeline_dir="${PWD}"

##############################################################################
# SECTION 1: ALWAYS CHANGE THESE                                             #
# These parameters must be set for every new run.                            #
##############################################################################

# BOOLEAN. Set to true for a dry run first — highly recommended before real run.
# A dry run simulates the workflow without executing any jobs.
dryRun=false

# STRING. Your email address for SLURM job notifications.
email="yusufenes.kazci@mdc-berlin.de"

# STRING. Absolute path to the folder containing input FASTQ files.
# Files must follow the naming pattern: {SAMPLE_ID}_R1.fastq.gz and _R2.fastq.gz.
# Default points to the test_data folder inside the pipeline directory.
input_dir="${pipeline_dir}/test_data"

# LIST. Sample IDs matching FASTQ file prefixes.
# For files D19_R1.fastq.gz and D19_R2.fastq.gz, write: samples=(D19 D20)
samples=(D19 D20)

##############################################################################
# SECTION 2: CHANGE IF NEEDED                                                #
# These parameters have safe defaults. Change only if your run requires it.  #
##############################################################################

# STRING. Absolute path to the output directory.
# All pipeline outputs will be written here.
outdir="${pipeline_dir}/test_snakemake_out"

# INTEGER. Maximum number of concurrent jobs submitted to the cluster.
nCores=8

# STRING. Path to Bowtie2 genome index base (without file extension).
# Default: hg38 GRCh38 no-alt assembly index.
GENOMELOC="/fast/AG_Bunina/annotations/hg38/GRCh38_noalt_as/GRCh38_noalt_as"

# STRING. Path to TSS BED file for TSS enrichment QC.
tss_bed_file="${pipeline_dir}/human_refs/ensembl_tss_GRCh38.107.bed"

# STRING. Path to hg38 blacklist BED file for peak filtering.
blacklist_bed_file="${pipeline_dir}/human_refs/hg38-blacklist.v2.bed"

##############################################################################
# DO NOT CHANGE BELOW THIS LINE                                              #
# All tool paths are derived automatically from the four conda environment   #
# paths below. If you moved or recreated an environment, update only the     #
# relevant path variable here. Do not edit any derived path directly.        #
##############################################################################

# STRING. Path to the primary conda environment containing:
# snakemake, samtools, deeptools, bedtools, fastqc, trimmomatic.
conda_atac_env_1="/fast/AG_Bunina/software_2/conda_envs/atac_env_1"

# STRING. Path to the bowtie2 conda environment.
conda_atac_bt2="/fast/AG_Bunina/software_2/conda_envs/atac_env_bt2"

# STRING. Path to the subread (featureCounts) conda environment.
conda_atac_subread="/fast/AG_Bunina/software_2/conda_envs/atac_env_subread"

# STRING. Path to the macs2 conda environment.
conda_macs2_env="/fast/AG_Bunina/software_2/conda_envs/macs2_env"

# ── Derived tool paths ────────────────────────────────────────────────────────
# All tool paths are derived from the four conda env variables above.
# Never hardcode a tool path anywhere else in the pipeline.

# Tools from atac_env_1.
snakemakeLoc="${conda_atac_env_1}/bin/snakemake"
samtoolsLoc="${conda_atac_env_1}/bin/samtools"
bamCoverageLoc="${conda_atac_env_1}/bin/bamCoverage"
computeMatrixLoc="${conda_atac_env_1}/bin/computeMatrix"
plotProfileLoc="${conda_atac_env_1}/bin/plotProfile"
plotFingerprintLoc="${conda_atac_env_1}/bin/plotFingerprint"
bamPEFragmentSizeLoc="${conda_atac_env_1}/bin/bamPEFragmentSize"
bedtoolsLoc="${conda_atac_env_1}/bin/bedtools"
fastqcLoc="${conda_atac_env_1}/bin/fastqc"
trimmomaticLoc="${conda_atac_env_1}/share/trimmomatic/trimmomatic.jar"
trim_adapt="${conda_atac_env_1}/share/trimmomatic/adapters/NexteraPE-PE.fa"

# Tool from atac_env_bt2.
bowtie2Loc="${conda_atac_bt2}/bin/bowtie2"

# Tool from atac_env_subread.
featureCountsLoc="${conda_atac_subread}/bin/featureCounts"

# Tool from macs2_env.
macs2Loc="${conda_macs2_env}/bin/macs2"

# ── Pipeline internal paths ───────────────────────────────────────────────────
# Paths to the pipeline's own scripts and config files.
# These are derived from pipeline_dir and must not be changed.

configFile="${pipeline_dir}/config.yaml"
clusterConfig="${pipeline_dir}/cluster_resource.yaml"
snakefile="${pipeline_dir}/Snakefile_PE.sh"
slurm_script="${pipeline_dir}/runSnakefile.sh"

# ── Output directory creation ─────────────────────────────────────────────────
# We create the output directory here so it exists before Snakemake starts.

mkdir -p "${outdir}"
# mkdir -p: create the directory and any missing parents; do not fail if it exists.

# ── Update params.sh ──────────────────────────────────────────────────────────
# We propagate runtime parameters to params.sh so that runSnakefile.sh and
# runSnakemakeWrapper.sh can source them without needing to re-parse this file.

second_file="${pipeline_dir}/params.sh"
# second_file: the params.sh file that runSnakefile.sh will source.

# Update or insert dryRun.
if grep -q '^dryRun=' "${second_file}"; then
  sed -i "s/^dryRun=.*/dryRun=${dryRun}/" "${second_file}"
else
  echo "dryRun=${dryRun}" >> "${second_file}"
fi

# Update or insert nCores.
if grep -q '^nCores=' "${second_file}"; then
  sed -i "s|^nCores=.*|nCores=${nCores}|" "${second_file}"
else
  echo "nCores=${nCores}" >> "${second_file}"
fi

# Update or insert snakemakeLoc.
if grep -q '^snakemakeLoc=' "${second_file}"; then
  sed -i "s|^snakemakeLoc=.*|snakemakeLoc=\"${snakemakeLoc}\"|" "${second_file}"
else
  echo "snakemakeLoc=\"${snakemakeLoc}\"" >> "${second_file}"
fi

# ── Update runSnakefile.sh ────────────────────────────────────────────────────
# We update pipeline_dir and email in runSnakefile.sh so the SLURM job
# knows where to find params.sh and where to send notifications.

third_file="${pipeline_dir}/runSnakefile.sh"
# third_file: the SLURM submission script.

# Update pipeline_dir line.
sed -i "s|^pipeline_dir=.*|pipeline_dir=\"${pipeline_dir}\"|" "${third_file}"

# Update mail-user SBATCH directive.
if grep -q '^#SBATCH --mail-user=' "${third_file}"; then
  sed -i "s|^#SBATCH --mail-user=.*|#SBATCH --mail-user=${email}|" "${third_file}"
else
  echo "#SBATCH --mail-user=${email}" >> "${third_file}"
fi

# ── Update config.yaml ────────────────────────────────────────────────────────
# We rewrite all variable fields in config.yaml using the values set above.
# A temp file is used so the original is only replaced if all processing succeeds.

config_file="${pipeline_dir}/config.yaml"
temp_file=$(mktemp)
# mktemp: create a temporary file with a unique name for safe in-place editing.

in_samples_block=0
# in_samples_block: flag that tracks whether we are inside the samples list block.

while IFS= read -r line; do
  # IFS=: preserve leading whitespace on each line.
  # read -r: do not interpret backslashes.

  if [[ $line =~ ^[[:space:]]*input_dir: ]]; then
    echo "  input_dir: \"${input_dir}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*outdir: ]]; then
    echo "  outdir: \"${outdir}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*trimmomaticLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  trimmomaticLoc: \"${trimmomaticLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*trim_adapt[[:space:]]*:[[:space:]]* ]]; then
    echo "  trim_adapt: \"${trim_adapt}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*GENOMELOC[[:space:]]*:[[:space:]]* ]]; then
    echo "  GENOMELOC: \"${GENOMELOC}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*bowtie2Loc[[:space:]]*:[[:space:]]* ]]; then
    echo "  bowtie2Loc: \"${bowtie2Loc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*samtoolsLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  samtoolsLoc: \"${samtoolsLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*bamCoverageLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  bamCoverageLoc: \"${bamCoverageLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*computeMatrixLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  computeMatrixLoc: \"${computeMatrixLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*plotProfileLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  plotProfileLoc: \"${plotProfileLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*plotFingerprintLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  plotFingerprintLoc: \"${plotFingerprintLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*bamPEFragmentSizeLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  bamPEFragmentSizeLoc: \"${bamPEFragmentSizeLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*bedtoolsLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  bedtoolsLoc: \"${bedtoolsLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*fastqcLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  fastqcLoc: \"${fastqcLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*featureCountsLoc[[:space:]]*:[[:space:]]* ]]; then
    echo "  featureCountsLoc: \"${featureCountsLoc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*macs2Loc[[:space:]]*:[[:space:]]* ]]; then
    echo "  macs2Loc: \"${macs2Loc}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*tss_bed_file[[:space:]]*:[[:space:]]* ]]; then
    echo "  tss_bed_file: \"${tss_bed_file}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*blacklist_bed_file[[:space:]]*:[[:space:]]* ]]; then
    echo "  blacklist_bed_file: \"${blacklist_bed_file}\"" >> "${temp_file}"
    continue
  fi

  if [[ $line =~ ^[[:space:]]*samples: ]]; then
    # Write the new samples list as a single-line YAML array.
    echo -n "samples: [" >> "${temp_file}"
    for ((i=0; i<${#samples[@]}; i++)); do
      if (( i > 0 )); then echo -n ", " >> "${temp_file}"; fi
      echo -n "${samples[i]}" >> "${temp_file}"
    done
    echo "]" >> "${temp_file}"
    echo "" >> "${temp_file}"
    in_samples_block=1
    continue
  fi

  if [[ $in_samples_block -eq 1 ]]; then
    # Skip old sample list entries until we reach the next YAML section.
    if [[ $line =~ ^[[:space:]]*[-#] ]]; then
      continue
    elif [[ $line =~ ^[[:space:]]*$ ]]; then
      continue
    elif [[ $line =~ ^[[:alnum:]_]+: ]]; then
      in_samples_block=0
      echo "$line" >> "${temp_file}"
    else
      continue
    fi
  else
    echo "$line" >> "${temp_file}"
  fi

done < "${config_file}"

mv "${temp_file}" "${config_file}"
# mv: replace the original config.yaml with the updated temp file.

# ── BASH_SOURCE guard + sbatch call ──────────────────────────────────────────
# This guard distinguishes two execution modes:
#   bash modify_this.sh   → BASH_SOURCE[0] == $0 → user intent → submit job.
#   source modify_this.sh → BASH_SOURCE[0] != $0 → called internally → skip.
# We do NOT use SLURM_JOB_ID for this guard because it is set inside
# JupyterLab terminals, which would incorrectly block submission from there.

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
  sbatch \
    --mail-user="${email}" \
    "${slurm_script}"
  # sbatch: submit runSnakefile.sh to the SLURM scheduler.
  # --mail-user: override the default email address in the SBATCH header.
fi
