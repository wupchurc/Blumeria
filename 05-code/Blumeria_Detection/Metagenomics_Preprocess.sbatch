#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32  # 4 jobs * 8 cores each (or 16 jobs * 2 cores for FastQC)
#SBATCH --mem=120g
#SBATCH --tmp=40g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=wupchurc@umn.edu
#SBATCH --job-name=blumeria_pre

# Fail immediately if a pipeline step fails and handle empty loops gracefully
set -e
shopt -s nullglob

# Change to raw data directory
cd /scratch.global/wupchurc/Blumeria_Detection || { echo "Directory not found"; exit 1; }

# Load modules
module load cutadapt bowtie2/2.4.4 parallel fastqc || { echo "Failed to load modules"; exit 1; }

# Clean/create output and log architectures
mkdir -p logs 01_host_removed 02_trimmed 03_fastqc
: > run_bt2.cmd
: > run_cutadapt.cmd
: > run_fastqc.cmd

# ---------------------------------------------------------------------
# Step 1: Remove human host sequences (Resumable)
# ---------------------------------------------------------------------
for i in *_R1_001.fastq.gz; do
	sample="${i%_R1_001.fastq.gz}"
	r2="${sample}_R2_001.fastq.gz"

	# Bowtie2 automatically appends .1.gz to the end of the un-conc path
	expected_bt2_out="01_host_removed/${sample}_host_removed.fastq.1.gz"
	# ONLY run if the output file does not exist yet
	if [ ! -f "$expected_bt2_out" ]; then
		echo "bowtie2 -p 8 -x /common/bioref/ensembl/main/Homo_sapiens-115/GRCh38.p14/bowtie2/genome -1 \"$i\" -2 \"$r2\" \
	       	--un-conc-gz 01_host_removed/${sample}_host_removed.fastq.gz -S /dev/null > logs/${sample}.bowtie2.log 2>&1" >> run_bt2.cmd
	fi
done 

# Only invoke GNU Parallel if there are actually jobs left to do
if [ -s run_bt2.cmd ]; then
	parallel -j 4 < run_bt2.cmd
else
	echo "Step 1: All samples already processed. Skipping."
fi

# ---------------------------------------------------------------------
# Step 2: Trim Adapters
# ---------------------------------------------------------------------
# Bowtie2 automatically inserts ".1" and ".2" before ".gz" for paired-end unmapped files
for i in 01_host_removed/*_host_removed.fastq.1.gz; do
	r2="${i/.1.gz/.2.gz}"
	sample=$(basename "${i%_host_removed.fastq.1.gz}")

	echo "cutadapt --cores 8 --minimum-length 50 -a CTGTCTCTTATACACATCT -A CTGTCTCTTATACACATCT \
	       -o 02_trimmed/${sample}_R1.trimmed.fastq.gz -p 02_trimmed/${sample}_R2.trimmed.fastq.gz \"$i\" \"$r2\" > logs/${sample}.cutadapt.log 2>&1" \
	       >> run_cutadapt.cmd
done

parallel -j 4 < run_cutadapt.cmd

# ---------------------------------------------------------------------
# Step 3: FastQC Quality Check
# ---------------------------------------------------------------------
# Iterate over the newly trimmed R1 files
for i in 02_trimmed/*_R1.trimmed.fastq.gz; do
        sample=$(basename "${i%_R1.trimmed.fastq.gz}")
        r2="02_trimmed/${sample}_R2.trimmed.fastq.gz"

	# -t 8 matches your 8 threads per job. -o specifies the output directory.
        # FastQC handles both R1 and R2 in the same command.
        echo "fastqc -t 2 -o 03_fastqc \"$i\" \"$r2\" > logs/${sample}.fastqc.log 2>&1" >> run_fastqc.cmd
done

parallel -j 16 < run_fastqc.cmd

echo "Pipeline completed successfully"
