Welcome to the EPP-622-Exam3 wiki!

# EPP 622 – Exam 3: Structural Variants

## Setup

For this exam, I am comparing structural variants identified from Cher Brave long-read sequencing data aligned to chromosome 9 versus the complete reference genome. The purpose is to determine how the choice of reference affects read mapping and structural variant detection.

I am using the trimmed Cher Brave reads generated during the previous lab, so I do not need to repeat the fastplong step.

**Input reads:**

`/lustre/isaac24/proj/UTK0505/sydareev/module3/CherBrave3.trimmed.fq.gz`

**Whole-genome reference:**

`/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta`

**Original chromosome 9 reference:**

`/lustre/isaac24/proj/UTK0505/module3_data/AppSpring_Hap1_Chr9.fasta`

**Working directory:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/`

I am using the `svs` Conda environment and following the minimap2, Samtools, and cuteSV methods from the course labs.

The chromosome 9 comparison files are provided in the instructor's shared `module3_data/analyses` directory. I will use these as the original lab baseline and generate my own whole-genome results.

## Step 1: Whole-Genome Alignment (minimap2 + samtools)

### Commands

For this step, I mapped the previously trimmed Cher Brave HiFi reads to the complete AppSpring reference genome using minimap2. I followed the same method used in the chromosome 9 lab, changing the reference genome and input/output paths.

I did not rerun fastplong because the reads had already been trimmed during the previous lab.

**Input reads:**

`/lustre/isaac24/proj/UTK0505/sydareev/module3/CherBrave3.trimmed.fq.gz`

**Reference genome:**

`/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta`

**Working directory:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/`

I created the exam directories using:

```bash
mkdir -p /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/{02_minimap2,03_cutesv}
```

I created a Slurm script named `minimap2.qsh` to align the reads and generate mapping statistics.

**Script: minimap2.qsh**

```bash
#!/bin/bash
#SBATCH --job-name minimap2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=12:00:00
#SBATCH --mem=60G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=sydareev@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate svs

# Move to the exam alignment directory
cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2

# Run minimap2 on the trimmed Cher Brave reads
for FASTQ in /lustre/isaac24/proj/UTK0505/sydareev/module3/CherBrave3.trimmed.fq.gz
do

  SAMPLE="${FASTQ##*/}"
  SAMPLE="${SAMPLE%.trimmed.fq.gz}"

  minimap2 \
  -a -x map-hifi \
  -t 7 \
  /lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta \
  $FASTQ \
  | samtools sort -@ 7 -m 6G -O BAM \
  -o $SAMPLE.bam

  samtools index $SAMPLE.bam
  samtools stats $SAMPLE.bam > $SAMPLE.stats.txt
  samtools coverage $SAMPLE.bam > $SAMPLE.coverage.txt

done
```

I checked the script for Bash syntax errors and submitted it using:

```bash
bash -n /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh && sbatch /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh
```

Slurm assigned job ID `6590721`.

I checked the job status using:

```bash
squeue -j 6590721
```

The job initially entered the pending state before beginning execution.

After the job finished, I checked its final status using:

```bash
sacct -j 6590721 --format=JobID,JobName,State,Elapsed,ExitCode
```

The job completed successfully with an exit code of `0:0` and a total runtime of 3 hours, 39 minutes, and 5 seconds.

I checked the output directory using:

```bash
ls -lh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/
```

I then activated the `svs` environment and checked the BAM file's integrity:

```bash
conda activate svs

samtools quickcheck -v /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam && echo "BAM integrity check passed"
```

The BAM passed the integrity check.

To examine the whole-genome mapping statistics, I ran:

```bash
grep '^SN' /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.stats.txt | head -n 40
```

I retrieved the original chromosome 9 statistics using:

```bash
grep '^SN' /lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.stats.txt | head -n 40
```

### Results

The whole-genome alignment completed successfully and produced a sorted BAM, a BAM index, and mapping statistics.

**Output files:**

| Output | Full path |
|---|---|
| Sorted BAM | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam` |
| BAM index | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam.bai` |
| Mapping statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.stats.txt` |
| Coverage statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.coverage.txt` |
| Slurm script | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh` |

The BAM file was approximately 21 GB.

**Comparison of chromosome 9 and whole-genome mapping statistics:**

The chromosome 9 results were generated during the original lab and obtained from the instructor-provided files. The whole-genome results were generated for this exam.

| Statistic | Chromosome 9 only | Whole genome |
|---|---:|---:|
| Total reads | 2,172,689 | 2,172,689 |
| Mapped reads | 1,947,086 | 2,170,659 |
| Mapping percentage | 89.62% | 99.91% |
| Unmapped reads | 225,603 | 2,030 |
| Reads with mapping quality 0 | 10,973 | 2,101 |
| Non-primary alignments | 6,204,293 | 1,255,712 |
| Supplementary alignments | 4,331,364 | 734,111 |
| Mismatch error rate | 12.35% | 4.92% |
| Average read length | 14,866 bp | 14,866 bp |

### Initial Interpretation

The whole-genome alignment had a higher mapping percentage and fewer unmapped reads than the chromosome 9-only alignment.

The chromosome 9 alignment had approximately five times as many non-primary alignments and almost six times as many supplementary alignments. Its mismatch error rate was also substantially higher.

One important observation is that 89.62% of reads mapped when chromosome 9 was the only reference available. Since chromosome 9 represents only a small portion of the complete genome, this is suspicious.

These results suggest that some reads originating from other chromosomes may have been incorrectly aligned to chromosome 9 when the rest of the genome was unavailable.

The whole-genome reference provided additional locations for these reads to align, resulting in fewer additional alignments and a lower mismatch rate.

However, these statistics alone do not prove which individual reads were mismapped. I will investigate the consequences further by comparing the chromosome 9 structural variant calls from the original lab with the calls generated using the whole-genome alignment.