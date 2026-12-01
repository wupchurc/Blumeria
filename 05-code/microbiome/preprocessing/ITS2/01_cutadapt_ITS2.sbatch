#!/bin/bash -l
#SBATCH --job-name=ITS2_Cutadapt
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=wupchurc@umn.edu

set -euo pipefail

# -----------------------------------
# 1. Environment and directories
# -----------------------------------
module load cutadapt fastqc

# Use the CPUs allocated by SLURM
THREADS="$SLURM_CPUS_PER_TASK"

# Blumeria project directory
PROJECT="/projects/standard/szprisco/shared/wupchurc_projects/Blumeria"

# Raw ITS2 FASTQ files (symbolic links to UMGC delivery)
# Includes biological samples, NTCs, and SynMock
RAW_DIR="${RAW_DIR:-${PROJECT}/01-raw_data/microbiome/ITS2}"

# Temporary processing directory (symbolic link to MSI scratch)
WORKDIR="${PROJECT}/scratch/microbiome/ITS2"

# Unique output directory for this preprocessing run
# Name of preprocessing run; can be overridden at submission
RUN_NAME="${RUN_NAME:-cutadapt_linked_v1}"
OUTDIR="${WORKDIR}/${RUN_NAME}"

[[ -d "$RAW_DIR" ]] || {
    echo "ERROR: Raw directory not found: $RAW_DIR"
    exit 1
}

# Prevent accidental overwriting of prior runs.
if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output already exists: $OUTDIR"
    exit 1
fi

mkdir -p "$OUTDIR"/{01_adapter,02_filtered,03_post_qc,logs}

# Save software and run information.
cutadapt --version > "$OUTDIR/logs/cutadapt_version.txt"
fastqc --version > "$OUTDIR/logs/fastqc_version.txt"
cp "$0" "$OUTDIR/logs/submitted_script.sbatch"

# -----------------------------------
# 2. Primer and adapter sequences
# -----------------------------------
ADAPTER="CTGTCTCTTATACACATCT"		# Nextera Adapter

FWD_PRIMER="TCGATGAAGAACGCAGCG"		# 5.8SR (Forward Primer)
REV_PRIMER="TCCTCCGCTTATTGATATGC"	# ITS4 (Reverse)

RC_FWD="CGCTGCGTTCTTCATCGA"
RC_REV="GCATATCAATAAGCGGAGGA"

# -----------------------------------
# 3. Process samples
# -----------------------------------
shopt -s nullglob
R1_FILES=("$RAW_DIR"/*_R1_001.fastq.gz)

if (( ${#R1_FILES[@]} == 0 )); then
    echo "ERROR: No R1 FASTQ files found."
    exit 1
fi

echo "========================================"
echo "ITS2 Cutadapt preprocessing"
echo "========================================"
echo "Input: $RAW_DIR"
echo "Output: $OUTDIR"
echo "Samples detected: ${#R1_FILES[@]}"
echo "CPUs: $THREADS"
echo "========================================"

for R1 in "${R1_FILES[@]}"; do

    FILE="${R1##*/}"
    SAMPLE="${FILE%_R1_001.fastq.gz}"
    R2="$RAW_DIR/${SAMPLE}_R2_001.fastq.gz"

    [[ -f "$R2" ]] || {
        echo "ERROR: Missing R2 for $SAMPLE"
        exit 1
    }

    echo "Processing sample: $SAMPLE"

    # Step A: Nextera adapter removal
    cutadapt --cores "$THREADS" \
        -a "$ADAPTER" \
        -A "$ADAPTER" \
        -o "$OUTDIR/01_adapter/${SAMPLE}_R1_001.fastq.gz" \
        -p "$OUTDIR/01_adapter/${SAMPLE}_R2_001.fastq.gz" \
        "$R1" "$R2" \
        > "$OUTDIR/logs/${SAMPLE}_adapter.log" 2>&1

    # Step B: ITS2 linked-primer removal
    #
    # R1: 5.8SR forward primer + ITS2 + reverse-complement ITS4
    # R2: ITS4 reverse primer + ITS2 + reverse-complement 5.8SR
    #
    # Require the expected 5' primer in each read.
    # Remove the opposite-end primer when present.
    # Discard pairs missing either required 5' primer.
    cutadapt --cores "$THREADS" \
        -a "^${FWD_PRIMER}...${RC_REV}" \
        -A "^${REV_PRIMER}...${RC_FWD}" \
        --discard-untrimmed \
        --pair-filter=any \
        --minimum-length 50 \
        -o "$OUTDIR/02_filtered/${SAMPLE}_R1_001.fastq.gz" \
        -p "$OUTDIR/02_filtered/${SAMPLE}_R2_001.fastq.gz" \
        "$OUTDIR/01_adapter/${SAMPLE}_R1_001.fastq.gz" \
        "$OUTDIR/01_adapter/${SAMPLE}_R2_001.fastq.gz" \
        > "$OUTDIR/logs/${SAMPLE}_primer.log" 2>&1

    echo "Completed sample: $SAMPLE"

done

# -----------------------------------
# 4. Summarize trimming results
# -----------------------------------
echo "========================================"
echo "ITS2 Primer Trimming Summary"
echo "========================================"

for LOG in "$OUTDIR"/logs/*_primer.log; do
    SAMPLE="${LOG##*/}"
    SAMPLE="${SAMPLE%_primer.log}"

    echo "Sample: $SAMPLE"

    grep -E \
        "Total read pairs processed:|Pairs written \(passing filters\):" \
        "$LOG" || true

    echo "----------------------------------------"
done

# -----------------------------------
# 5. Post-trimming quality control
# -----------------------------------
fastqc -t "$THREADS" \
    "$OUTDIR"/02_filtered/*.fastq.gz \
    -o "$OUTDIR/03_post_qc"

echo "ITS2 Cutadapt preprocessing completed."
echo "Outputs: $OUTDIR"
