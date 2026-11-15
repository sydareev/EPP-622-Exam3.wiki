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

## Step 2: Structural Variant Calling (cuteSV)

### Commands

For this step, I used cuteSV to identify structural variants from the whole-genome Cher Brave alignment generated in Step 1.

I followed the instructor's original cuteSV workflow, keeping the same structural variant calling parameters.

**Input BAM:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam`

**Reference genome:**

`/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta`

**Working directory:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/`

I first examined the original cuteSV script provided by the instructor:

```bash
cat /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/cutesv.qsh
```

I initially attempted to create my own script using a heredoc and Nano. However, the first file was empty, and the second attempt had formatting problems that combined commands onto the same lines.

I identified these problems by checking the file size, line count, and contents using `ls`, `wc`, and `nl`.

To correct this, I copied the instructor's original script into my exam directory:

```bash
cp --backup=numbered /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/cutesv.qsh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh
```

This also preserved a backup of my incorrectly formatted script.

I then moved into my cuteSV working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv
```

I updated the BAM input path:

```bash
sed -i 's@/lustre/isaac24/proj/UTK0505/mstaton1/module3/02_minimap2/@/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/@' cutesv.qsh
```

I verified the change using:

```bash
grep 'for BAM' cutesv.qsh
```

Next, I corrected the reference genome path:

```bash
sed -i 's@/lustre/isaac24/proj/UTK0505/module3_data/AppSpring_1.0.0_Hap1.Chr.fasta@/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta@' cutesv.qsh
```

I verified the reference path using:

```bash
grep 'AppSpring_1.0.0_Hap1.Chr.fasta' cutesv.qsh
```

I updated the Slurm partition, time limit, and email address:

```bash
sed -i -e 's/--partition=short/--partition=campus/' -e 's/--qos=short/--qos=campus/' -e 's/--time=1:00:00/--time=12:00:00/' -e 's/mstaton1@utk.edu/sydareev@vols.utk.edu/' cutesv.qsh
```

I checked the Slurm settings:

```bash
grep '^#SBATCH' cutesv.qsh
```

I also added a memory allocation of 48 GB:

```bash
sed -i '/^#SBATCH --cpus-per-task=8$/a #SBATCH --mem=48G' cutesv.qsh
```

The longer runtime and additional memory were requested to accommodate the whole-genome analysis. The cuteSV variant-calling parameters were not changed.

### Final cuteSV Script

The completed script is saved at:

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh`

```bash
#!/bin/bash
#SBATCH --job-name cutesv
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=12:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=sydareev@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate svs

# Run cuteSV on the whole-genome BAM
for BAM in /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/*bam
do

  SAMPLE="${BAM##*/}"
  SAMPLE="${SAMPLE%.bam}"

  echo $SAMPLE

  # Create a working directory for cuteSV
  mkdir -p ${SAMPLE}_workdir

  cuteSV \
  $BAM \
  /lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta \
  $SAMPLE.vcf \
  ${SAMPLE}_workdir \
  --max_cluster_bias_INS 1000 \
  --diff_ratio_merging_INS 0.9 \
  --max_cluster_bias_DEL 1000 \
  --diff_ratio_merging_DEL 0.5 \
  --genotype \
  --threads 8

done
```

I checked the script for Bash syntax errors:

```bash
bash -n cutesv.qsh && echo "Script syntax check passed"
```

The script passed the syntax check.

I submitted the job using:

```bash
sbatch cutesv.qsh
```

Slurm assigned job ID `6593873`.

I checked its status using:

```bash
squeue -j 6593873
```

The job was initially pending while waiting for computing resources.

### Results

The cuteSV job (6593873) completed successfully with an exit code of 0:0.

I verified the job status and output files using:

```bash
sacct -j 6593873 --format=JobID,JobName,State,Elapsed,ExitCode

ls -lh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/

cat /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/slurm-6593873.out
```

The Slurm runtime was 2 minutes and 14 seconds, while cuteSV reported 84.99 seconds of processing time.

The log confirmed that 11 reference chromosomes were processed and that the results were written to the output VCF. The VCF was approximately 88 MB.

**Confirmed output VCF:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf`

**cuteSV working directory:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3_workdir/`

**Slurm output log:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/slurm-6593873.out`

The structural variant statistics generated from this VCF are documented in Step 3.

## Step 3: Structural Variant Statistics (SURVIVOR)

### Commands

After cuteSV completed, I generated statistics for the whole-genome VCF using SURVIVOR. I followed the same SURVIVOR method used in the original structural variant lab.

I activated my Conda environment and moved into the cuteSV directory:

```bash
conda activate svs

cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv
```

I generated whole-genome structural variant statistics using:

```bash
SURVIVOR stats CherBrave3.vcf -1 -1 -1 CherBrave3.vcf.stats.txt
```

The three `-1` arguments disable the minimum SV size, maximum SV size, and minimum read support filters.

I examined the statistics file:

```bash
cat CherBrave3.vcf.stats.txt
```

Next, I extracted chromosome 9 calls from the whole-genome VCF using bcftools:

```bash
bcftools view -t AppSpring_1.0.0_Hap1_Chr09 -Ov -o CherBrave3.Chr09.vcf CherBrave3.vcf
```

This created a separate VCF containing records assigned to chromosome 9 while preserving the VCF header.

I then generated statistics for this chromosome 9 VCF using the same SURVIVOR parameters:

```bash
SURVIVOR stats CherBrave3.Chr09.vcf -1 -1 -1 CherBrave3.Chr09.vcf.stats.txt
```

I examined the resulting statistics:

```bash
cat CherBrave3.Chr09.vcf.stats.txt
```

### Results

SURVIVOR reported 77,886 structural variant calls across the complete genome.

**Whole-genome structural variant counts:**

| SV type | Number of calls |
|---|---:|
| Deletions (DEL) | 41,156 |
| Insertions (INS) | 33,394 |
| Duplications (DUP) | 174 |
| Inversions (INV) | 334 |
| Translocations (TRA) | 2,828 |
| **Total** | **77,886** |

Deletions and insertions accounted for the majority of structural variant calls.

The whole-genome analysis also reported 2,828 candidate translocation calls. These should not automatically be considered validated biological rearrangements.

**Chromosome 9 structural variant counts from the whole-genome alignment:**

| SV type | Number of calls |
|---|---:|
| Deletions (DEL) | 3,349 |
| Insertions (INS) | 2,573 |
| Duplications (DUP) | 13 |
| Inversions (INV) | 19 |
| Translocations (TRA) | 84 |
| **Total** | **6,038** |

The chromosome 9 SV counts were calculated from the whole-genome alignment, not from the original chromosome 9-only BAM.

**Output files:**

| Output | Full path |
|---|---|
| Whole-genome VCF | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf` |
| Whole-genome SV statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf.stats.txt` |
| Chromosome 9 VCF | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.Chr09.vcf` |
| Chromosome 9 SV statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.Chr09.vcf.stats.txt` |

The statistics include calls from all size categories reported by SURVIVOR, including calls smaller than 50 bp.

Translocation calls are included in SURVIVOR's `0-50bp` category, but this does not mean that these rearrangements are necessarily shorter than 50 bp.

## Step 4: Comparison of Chromosome 9 and Whole-Genome Results

### Commands

For this comparison, I used the original chromosome 9 alignment and structural variant statistics provided in the instructor's shared lab directory.

I compared those results with the whole-genome alignment and structural variant statistics generated for this exam.

**Original chromosome 9 BAM:**

`/lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.bam`

**Original chromosome 9 mapping statistics:**

`/lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.stats.txt`

**Original chromosome 9 VCF:**

`/lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf`

**Original chromosome 9 VCF statistics:**

`/lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf.stats.txt`

I examined the original chromosome 9 SV statistics using:

```bash
cat /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf.stats.txt
```

I also examined the alignment records assigned to chromosome 9 in the original lab BAM:

```bash
samtools idxstats /lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.bam | head -n 12
```

To compare this with the whole-genome alignment, I ran:

```bash
samtools idxstats /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam | grep 'AppSpring_1.0.0_Hap1_Chr09'
```

I used the SURVIVOR statistics generated in Step 3 to compare the structural variant calls.

### Results

#### Mapping Statistics Comparison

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

The whole-genome alignment had a higher mapping percentage, fewer unmapped reads, fewer additional alignments, and a lower mismatch error rate.

#### Chromosome 9 Alignment Records

| Statistic | Chr 9-only alignment | Whole-genome alignment |
|---|---:|---:|
| Chromosome 9 length | 96,476,405 bp | 96,476,405 bp |
| Mapped alignment records on Chr 9 | 12,482,743 | 311,474 |

The number of mapped alignment records assigned to chromosome 9 decreased by approximately 97.5%.

These counts include primary, secondary, and supplementary alignments, so they should not be interpreted as unique read counts.

#### Structural Variant Comparison

| SV type | Chr 9 only (lab) | Chr 9 from whole genome | Difference | Percent reduction |
|---|---:|---:|---:|---:|
| Deletions (DEL) | 15,608 | 3,349 | -12,259 | 78.5% |
| Insertions (INS) | 13,754 | 2,573 | -11,181 | 81.3% |
| Duplications (DUP) | 529 | 13 | -516 | 97.5% |
| Inversions (INV) | 204 | 19 | -185 | 90.7% |
| Translocations (TRA) | 0 | 84 | +84 | N/A |
| **Total** | **30,095** | **6,038** | **-24,057** | **79.9%** |

The chromosome 9-only analysis reported 30,095 SV calls. When the reads were mapped against the complete reference genome, only 6,038 calls were assigned to chromosome 9.

This represents a reduction of approximately 79.9%.

### Initial Interpretation

The chromosome 9-only alignment produced several statistics that appear suspicious when compared with the whole-genome results.

One of the biggest red flags is that 89.62% of reads mapped when chromosome 9 was the only reference available, even though chromosome 9 represents only a fraction of the complete genome.

The chromosome 9-only analysis also had substantially more non-primary and supplementary alignments and a higher mismatch error rate.

When the complete reference was available, the number of alignment records assigned to chromosome 9 decreased from 12,482,743 to 311,474.

This suggests that many reads originating from other chromosomes may have been incorrectly aligned to chromosome 9 when the rest of the genome was unavailable.

The number of chromosome 9 structural variant calls also decreased by 79.9%. This is consistent with the possibility that mismapped reads contributed to misleading SV calls in the original analysis.

The largest proportional reductions were observed for duplications and inversions.

However, the difference in SV counts does not necessarily mean that every call lost between the analyses was a false positive. The available reference can affect both the placement of alignments and the ability of cuteSV to detect variants.

Interestingly, the whole-genome alignment also identified 84 candidate translocation calls assigned to chromosome 9, compared with zero in the original analysis. This may be because the complete reference allows alignments involving different chromosomes to be identified.

Overall, these results show that the choice of reference genome can substantially affect both read alignment and structural variant detection.