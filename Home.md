# EPP 622 – Exam 3: Structural Variants

**Sydney Reeves**  
**Option 1: Structural Variants**

## Setup

For this exam, I compared structural variant results from Cher Brave long reads mapped against chromosome 9 alone and against the complete AppSpring reference genome. I wanted to see how the choice of reference affects read mapping and structural variant detection.

I used the Cher Brave reads that were already trimmed during our previous lab, so I didn't rerun fastplong. I followed the minimap2, samtools, cuteSV, and SURVIVOR methods used in class.

**Input reads:**

`/lustre/isaac24/proj/UTK0505/sydareev/module3/CherBrave3.trimmed.fq.gz`

**Whole-genome reference:**

`/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta`

**Chromosome 9 reference:**

`/lustre/isaac24/proj/UTK0505/module3_data/AppSpring_Hap1_Chr9.fasta`

**Exam working directory:**

`/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/`

**Conda environment:** `svs`

For the chromosome 9 comparison, I used the instructor-provided results from the shared `module3_data/analyses/` directory. I generated the whole-genome results in my own exam directory.

The original chromosome 9 files were:

- **BAM:** `/lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.bam`
- **BAM statistics:** `/lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.stats.txt`
- **VCF:** `/lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf`
- **VCF statistics:** `/lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf.stats.txt`

## Step 1: Whole-Genome Alignment (minimap2 + samtools)

### Commands

I mapped the previously trimmed Cher Brave reads to the complete AppSpring reference genome using minimap2. I followed the same alignment method from the chromosome 9 lab, changing the reference genome, file paths, and number of threads.

First, I created separate directories for the alignment and structural variant analyses.

```bash
mkdir -p /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/{02_minimap2,03_cutesv}
```

I created a Slurm script named `minimap2.qsh` to align the reads, sort and index the BAM, and generate mapping statistics.

**Script:** `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh`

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

eval "$(conda shell.bash hook)"
conda activate svs

cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2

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

I checked the script for syntax errors and submitted it to Slurm.

```bash
bash -n /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh && sbatch /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh
```

Slurm assigned job ID `6590721`.

I checked its status while it was running and again after it finished.

```bash
squeue -j 6590721

sacct -j 6590721 --format=JobID,JobName,State,Elapsed,ExitCode
```

I checked the output files and confirmed that the BAM passed an integrity check.

```bash
ls -lh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/

conda activate svs

samtools quickcheck -v /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam && echo "BAM integrity check passed"
```

I examined the whole-genome mapping statistics and the instructor-provided chromosome 9 statistics using:

```bash
grep '^SN' /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.stats.txt | head -n 40

grep '^SN' /lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.stats.txt | head -n 40
```

### Results

The minimap2 job completed successfully with an exit code of `0:0`. Its total runtime was **3 hours, 39 minutes, and 5 seconds**.

The BAM passed the samtools integrity check. The sorted BAM was approximately 21 GB.

**Output files:**

| Output | Full path |
|---|---|
| Sorted BAM | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam` |
| BAM index | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam.bai` |
| Mapping statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.stats.txt` |
| Coverage statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.coverage.txt` |
| Slurm script | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/minimap2.qsh` |

The alignment statistics are compared with the original chromosome 9 results in Step 4.

## Step 2: Structural Variant Calling (cuteSV)

### Commands

I used cuteSV to call structural variants from the whole-genome BAM generated in Step 1.

I followed the instructor's cuteSV workflow and kept the original variant-calling parameters.

First, I examined the instructor's script.

```bash
cat /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/cutesv.qsh
```

I copied the script into my exam directory and modified the input paths and Slurm settings.

```bash
cp --backup=numbered /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/cutesv.qsh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh

cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv
```

I changed the BAM input directory to my whole-genome alignment directory.

```bash
sed -i 's@/lustre/isaac24/proj/UTK0505/mstaton1/module3/02_minimap2/@/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/@' cutesv.qsh

grep 'for BAM' cutesv.qsh
```

I also updated the reference genome path.

```bash
sed -i 's@/lustre/isaac24/proj/UTK0505/module3_data/AppSpring_1.0.0_Hap1.Chr.fasta@/lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta@' cutesv.qsh

grep 'AppSpring_1.0.0_Hap1.Chr.fasta' cutesv.qsh
```

Next, I changed the Slurm partition, time limit, and email address to match my account.

```bash
sed -i -e 's/--partition=short/--partition=campus/' -e 's/--qos=short/--qos=campus/' -e 's/--time=1:00:00/--time=12:00:00/' -e 's/mstaton1@utk.edu/sydareev@vols.utk.edu/' cutesv.qsh

grep '^#SBATCH' cutesv.qsh
```

I added a 48 GB memory allocation.

```bash
sed -i '/^#SBATCH --cpus-per-task=8$/a #SBATCH --mem=48G' cutesv.qsh
```

These changes affected the file paths and job resources, but I didn't change the parameters used by cuteSV to call variants.

<details>
<summary>Script preparation and troubleshooting</summary>

I initially tried to create the script using a heredoc and Nano. My first attempt created an empty file, and the next attempt had formatting problems that combined several commands onto the same lines.

I identified the problems by checking the file size, line count, and contents.

```bash
ls -lh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/

wc -l /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh

nl -ba /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh
```

I corrected the problem by copying the instructor's original script and modifying it with the commands documented above. The `--backup=numbered` option preserved the previous version.

</details>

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

eval "$(conda shell.bash hook)"
conda activate svs

for BAM in /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/*bam
do
  SAMPLE="${BAM##*/}"
  SAMPLE="${SAMPLE%.bam}"

  echo $SAMPLE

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

I checked the script for syntax errors before submitting it.

```bash
bash -n cutesv.qsh && echo "Script syntax check passed"

sbatch cutesv.qsh
```

The script passed the syntax check, and Slurm assigned job ID `6593873`.

I checked the job status using:

```bash
squeue -j 6593873
```

After receiving the completion email, I verified the job status and examined its output files and log.

```bash
sacct -j 6593873 --format=JobID,JobName,State,Elapsed,ExitCode

ls -lh /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/

cat /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/slurm-6593873.out
```

### Results

The cuteSV job completed successfully with an exit code of `0:0`.

The Slurm runtime was **2 minutes and 14 seconds**, while cuteSV reported approximately **85 seconds** of processing time.

The log confirmed that cuteSV processed 11 reference chromosomes and successfully wrote the output VCF.

The resulting VCF was approximately **88 MB**.

**Output files:**

| Output | Full path |
|---|---|
| Whole-genome VCF | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf` |
| cuteSV working directory | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3_workdir/` |
| Slurm script | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/cutesv.qsh` |
| Slurm output log | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/slurm-6593873.out` |

## Step 3: Structural Variant Statistics (SURVIVOR)

### Commands

I used SURVIVOR to generate statistics for the whole-genome VCF, following the same method used in the structural variant lab.

I activated the `svs` environment and moved into my cuteSV directory.

```bash
conda activate svs

cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv
```

I generated statistics for the complete VCF using the same `-1 -1 -1` arguments used in class.

```bash
SURVIVOR stats CherBrave3.vcf -1 -1 -1 CherBrave3.vcf.stats.txt
```

I examined the resulting statistics file.

```bash
cat CherBrave3.vcf.stats.txt
```

To compare the chromosome 9 SV calls, I extracted records assigned to chromosome 9 from the whole-genome VCF using bcftools.

```bash
bcftools view -t AppSpring_1.0.0_Hap1_Chr09 -Ov -o CherBrave3.Chr09.vcf CherBrave3.vcf
```

I then generated statistics for the chromosome 9 VCF using SURVIVOR.

```bash
SURVIVOR stats CherBrave3.Chr09.vcf -1 -1 -1 CherBrave3.Chr09.vcf.stats.txt

cat CherBrave3.Chr09.vcf.stats.txt
```

### Results

SURVIVOR reported **77,886 structural variant calls** across the complete reference genome.

**Whole-genome structural variant counts:**

| SV type | Number of calls |
|---|---:|
| Deletions (DEL) | 41,156 |
| Insertions (INS) | 33,394 |
| Duplications (DUP) | 174 |
| Inversions (INV) | 334 |
| Translocations (TRA) | 2,828 |
| **Total** | **77,886** |

Deletions and insertions accounted for most of the SV calls.

The analysis also identified 2,828 candidate translocation calls. These are computational predictions and shouldn't automatically be considered confirmed biological rearrangements.

**Output files:**

| Output | Full path |
|---|---|
| Whole-genome VCF | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf` |
| Whole-genome VCF statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.vcf.stats.txt` |
| Chromosome 9 VCF from whole-genome alignment | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.Chr09.vcf` |
| Chromosome 9 VCF statistics | `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/03_cutesv/CherBrave3.Chr09.vcf.stats.txt` |

The chromosome 9 results are compared with the original lab results in Step 4.

## Step 4: Comparison of Chromosome 9 and Whole-Genome Results

### Commands

For this comparison, I used the original chromosome 9 statistics provided by the instructor and the whole-genome results generated during this exam.

I examined the original chromosome 9 SV statistics.

```bash
cat /lustre/isaac24/proj/UTK0505/module3_data/analyses/03_cutesv/CherBrave3.vcf.stats.txt
```

I also used samtools idxstats to examine the number of alignment records assigned to chromosome 9 in each BAM.

**Original chromosome 9-only BAM:**

```bash
samtools idxstats /lustre/isaac24/proj/UTK0505/module3_data/analyses/02_minimap2/CherBrave3.bam | head -n 12
```

**Whole-genome BAM:**

```bash
samtools idxstats /lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/02_minimap2/CherBrave3.bam | grep 'AppSpring_1.0.0_Hap1_Chr09'
```

I compared the mapping statistics from Step 1 and the SURVIVOR results from Step 3.

### Results

#### Mapping Statistics Comparison

| Statistic | Chromosome 9 only (lab) | Whole genome |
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

| Statistic | Chromosome 9-only alignment | Whole-genome alignment |
|---|---:|---:|
| Chromosome 9 length | 96,476,405 bp | 96,476,405 bp |
| Mapped alignment records assigned to Chr 9 | 12,482,743 | 311,474 |

The number of alignment records assigned to chromosome 9 decreased by approximately **97.5%** when the complete reference genome was used.

These counts include primary, secondary, and supplementary alignments, so they shouldn't be interpreted as unique read counts.

#### Structural Variant Comparison

| SV type | Chr 9 only (lab) | Chr 9 from whole genome | Difference | Percent reduction |
|---|---:|---:|---:|---:|
| Deletions (DEL) | 15,608 | 3,349 | -12,259 | 78.5% |
| Insertions (INS) | 13,754 | 2,573 | -11,181 | 81.3% |
| Duplications (DUP) | 529 | 13 | -516 | 97.5% |
| Inversions (INV) | 204 | 19 | -185 | 90.7% |
| Translocations (TRA) | 0 | 84 | +84 | N/A |
| **Total** | **30,095** | **6,038** | **-24,057** | **79.9%** |

The original chromosome 9-only analysis reported 30,095 structural variants. When the reads were mapped against the complete genome, only 6,038 SV calls were assigned to chromosome 9.

This represents a **79.9% reduction** in chromosome 9 SV calls.

Duplications and inversions showed the largest proportional decreases.

The whole-genome analysis also identified 84 candidate translocation calls assigned to chromosome 9, compared with none in the chromosome 9-only analysis.

These differences suggest that the reference genome has a substantial effect on both read alignment and SV detection. However, the reduction in SV calls doesn't prove that every call lost between the two analyses was a false positive.

#### Structural Variant Size-Class Statistics

I also examined the SURVIVOR statistics for each VCF to compare the distribution of structural variants across different size classes.

**Original Chromosome 9-Only Analysis (Lab)**

| SV Size | DEL | DUP | INV | INS | TRA | UNK | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 3,892 | 0 | 3 | 3,836 | 0 | 0 | 7,731 |
| 50–100 bp | 3,110 | 0 | 4 | 3,030 | 0 | 0 | 6,144 |
| 100–1,000 bp | 5,529 | 104 | 57 | 4,115 | 0 | 0 | 9,805 |
| 1,000–10,000 bp | 2,411 | 338 | 73 | 2,712 | 0 | 0 | 5,534 |
| >10,000 bp | 666 | 87 | 67 | 61 | 0 | 0 | 881 |
| **Total** | **15,608** | **529** | **204** | **13,754** | **0** | **0** | **30,095** |

**Whole-Genome Analysis**

| SV Size | DEL | DUP | INV | INS | TRA | UNK | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 14,986 | 0 | 0 | 12,933 | 2,828 | 0 | 30,747 |
| 50–100 bp | 9,232 | 0 | 0 | 8,181 | 0 | 0 | 17,413 |
| 100–1,000 bp | 9,570 | 8 | 103 | 8,405 | 0 | 0 | 18,086 |
| 1,000–10,000 bp | 5,589 | 79 | 97 | 3,731 | 0 | 0 | 9,496 |
| >10,000 bp | 1,779 | 87 | 134 | 144 | 0 | 0 | 2,144 |
| **Total** | **41,156** | **174** | **334** | **33,394** | **2,828** | **0** | **77,886** |

**Chromosome 9 Extracted from Whole-Genome Analysis**

| SV Size | DEL | DUP | INV | INS | TRA | UNK | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 1,217 | 0 | 0 | 1,009 | 84 | 0 | 2,310 |
| 50–100 bp | 715 | 0 | 0 | 630 | 0 | 0 | 1,345 |
| 100–1,000 bp | 779 | 1 | 5 | 636 | 0 | 0 | 1,421 |
| 1,000–10,000 bp | 489 | 6 | 7 | 283 | 0 | 0 | 785 |
| >10,000 bp | 149 | 6 | 7 | 15 | 0 | 0 | 177 |
| **Total** | **3,349** | **13** | **19** | **2,573** | **84** | **0** | **6,038** |

**Size-Class Comparison**

| SV Size | Chr 9 Only (Lab) | Chr 9 From Whole Genome | Percent Reduction |
|---|---:|---:|---:|
| 0–50 bp | 7,731 | 2,310 | 70.1% |
| 50–100 bp | 6,144 | 1,345 | 78.1% |
| 100–1,000 bp | 9,805 | 1,421 | 85.5% |
| 1,000–10,000 bp | 5,534 | 785 | 85.8% |
| >10,000 bp | 881 | 177 | 79.9% |
| **Total** | **30,095** | **6,038** | **79.9%** |

The number of SV calls on chromosome 9 decreased across every size class when the complete reference genome was used. The largest proportional reductions were in the 1,000–10,000 bp (85.8%) and 100–1,000 bp (85.5%) categories.

The most common size class also changed. In the chromosome 9-only analysis, the 100–1,000 bp category contained the most SV calls (9,805). After mapping to the whole genome, the 0–50 bp category contained the most calls on chromosome 9 (2,310). This suggests that the choice of reference affected both the number and size distribution of detected structural variants.

SURVIVOR also placed the translocation calls in the 0–50 bp category. However, this classification should not be interpreted as indicating that the translocations themselves were less than 50 bp long.

As with the overall reduction in SV calls, these differences suggest that mismapping may have contributed to the original results, but they do not establish which individual calls were incorrect.

### Directory Structure

The following directory structure shows the files generated during the whole-genome alignment and structural variant analysis.

**Working directory:** `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test3_sv_wholegenome/`

```text
.
├── 02_minimap2
│   ├── CherBrave3.bam
│   ├── CherBrave3.bam.bai
│   ├── CherBrave3.coverage.txt
│   ├── CherBrave3.stats.txt
│   └── minimap2.qsh
└── 03_cutesv
    ├── CherBrave3.Chr09.vcf
    ├── CherBrave3.Chr09.vcf.stats.txt
    ├── CherBrave3.Chr09.vcf.stats.txt_CHR
    ├── CherBrave3.Chr09.vcf.stats.txtsupport
    ├── CherBrave3.vcf
    ├── CherBrave3.vcf.stats.txt
    ├── CherBrave3.vcf.stats.txt_CHR
    ├── CherBrave3.vcf.stats.txtsupport
    ├── CherBrave3_workdir
    ├── cutesv.qsh
    ├── cutesv.qsh.~1~
    └── slurm-6593873.out

3 directories, 16 files
```

## Reflection

### Mapping Statistics

The biggest red flag for me was that 89.62% of the Cher Brave reads mapped when chromosome 9 was the only reference available. Since chromosome 9 represents only a small portion of the complete genome, I wouldn't expect such a high mapping percentage. When I mapped the same reads against the whole genome, the mapping percentage increased to 99.91%.

The chromosome 9-only alignment also had a much higher mismatch error rate (12.35% compared with 4.92%). Its non-primary alignments decreased from 6,204,293 to 1,255,712 with the whole-genome reference, and supplementary alignments decreased from 4,331,364 to 734,111. The number of reads with mapping quality 0 also dropped from 10,973 to 2,101.

These differences suggest that many reads may have aligned to chromosome 9 because their actual genomic locations weren't available in the partial reference. The reads could still produce alignments, but that doesn't mean those alignments were biologically correct.

### Structural Variant Comparison

The chromosome 9-only analysis reported 30,095 SV calls, while the whole-genome analysis reported only 6,038 calls on chromosome 9. That's a reduction of approximately 79.9%.

Deletions decreased from 15,608 to 3,349, insertions from 13,754 to 2,573, duplications from 529 to 13, and inversions from 204 to 19. The largest proportional decrease was in duplications, which dropped by 97.5%.

I think this supports the idea that mismapping contributed to the unexpectedly high number of SV calls in the chromosome 9 analysis. If reads from different chromosomes are incorrectly aligned to the same reference chromosome, cuteSV may interpret some of the resulting alignment differences as structural variants.

The whole-genome analysis also identified 84 candidate translocation calls assigned to chromosome 9, compared with zero in the original analysis. This makes sense because a complete reference provides other chromosomes against which interchromosomal rearrangements can be identified.

However, I don't think we can assume that every SV call lost in the whole-genome analysis was incorrect. Changing the reference also changes how reads align, which can affect whether a variant is detected. We would need additional evidence to determine which calls represent real biological variation.

### Situations Where Only a Partial Reference Is Available

One situation where a partial reference might be necessary is when studying a non-model organism that doesn't have a complete, well-assembled genome. This could be especially relevant for newly studied fungal pathogens or organisms with highly repetitive genomic regions. Researchers may only have a draft assembly or a collection of assembled contigs available.

I do think this level of mismapping could lead to incorrect biological conclusions, especially if the goal were to identify structural variation associated with an important phenotype. For example, if I were investigating differences between virulent and avirulent pathogen isolates, incorrectly mapped reads might make it appear that one isolate had a deletion, duplication, or other rearrangement that wasn't actually present. That could lead me to prioritize the wrong candidate gene or genomic region.

At the same time, I don't think a partial reference would make an entire analysis useless. It would depend on the question being asked and how confidently the reads could be mapped. I would be more comfortable interpreting variants within well-supported, uniquely mapped regions than making conclusions about genome-wide structural variation.