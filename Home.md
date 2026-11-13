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