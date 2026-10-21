# Lab Notebook Wiki — Emily Walker

**Instructions:** Copy each the template to your own github wiki. You are welcome to break into multiple pages if that makes it easier for you, just keep all the sections.

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Your Name: - Emily Walker 

Server: - sphinx.ag.utk.edu

Repository URL: - https://github.com/ewalke50/EPP622-2026-SNPCalling

## Setup

Create directory structure and symbolically link provided files.

```bash
# in my class directory (/lustre/isaac24/proj/UTK0505/ewalke50), make directories for Test 2 and subdirectories for file organization
# symbolic links to reference files in main directory (Test_2)
mkdir Test_2
cd Test_2
mkdir fastqc
mkdir fastp
mkdir bwa-mem2
mkdir bcftools
mkdir eval

# symbolic links to reference files in main directory (Test_2)
ln -s /lustre/isaac24/proj/UTK0505/test2/ref . 
ln -s /lustre/isaac24/proj/UTK0505/test2/reads .
ln -s /lustre/isaac24/proj/UTK0505/test2/check .

# activate conda environment (snps) from class
conda activate snps
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Running FastQC to check quality of the reads and MultiQC to format into a readable .html with all samples.

```
cd fastqc

# because symbolic link is not in this directory, specify output directory 
for file in ../reads/*fastq.gz
do
    fastqc -t 2 $file --outdir .
done

multiqc .
# rename to more informative name 
mv multiqc_report.html multiqc_pretrimming.html
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. Find those numbers with:

```
# use > pretrimming_summary_stats.txt to save output as a file
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t > pretrimming_summary_stats.txt to save output as a file
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/fastqc/multiqc_pretrimming.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Each are labeled below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 804650 + 804650 | 120697500 + 120697500 | No Issues |
| B | 160930 + 160930 | 24139500 + 24139500 | Low Coverage |
| C | 804650 + 804650 | 120697500 + 120697500 | Adapter and Poly-G |
| D | 804650 + 804650 | 120697500 + 120697500 | Low Quality |

## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

### Commands

Run fastp to trim files, with tags for adapter and poly g trimming. Re-run FastQC and MultiQC to check post-trimming read qualities.

```
cd ../fastp

# specify input and output path names in quotes after assigning basename to ensure correct read and write locations
for R1 in ../reads/*_R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename


    fastp   --in1 "../reads/${basename}_R1.fastq.gz" \
        --out1 "./${basename}_R1.trimmed.fastq.gz" \
        --in2 "../reads/${basename}_R2.fastq.gz" \
        --out2 "./${basename}_R2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html
    
done

# fastqc on trimmed .gz files
for file in *.trimmed.fastq.gz
do
    fastqc -t 2 $file
done

multiqc .
# rename multiqc file again 
mv multiqc_report.html multiqc_posttrimming.html

# find genome size from indexed .fa file (for calculating coverage)
awk '{sum += $2} END {print sum}' "../ref/sacCer3.fa.fai"
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. Find those numbers with:

```
# use > posttrimming_summary_stats.txt to save output as a file
for f in *.trimmed.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t > posttrimming_summary_stats.txt
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/fastp/multiqc_posttrimming.html`

For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 804650 + 804650 | 804650 + 804650 | 150.0 + 150.0 | 150.0 + 150.0 |
| B | 160930 + 160930 | 160930 + 160930 | 150.0 + 150.0 | 150.0 + 150.0 |
| C | 804650 + 804650 | 788629 + 788629 | 150.0 + 150.0 | 125.9 + 125.8 |
| D | 804650 + 804650 | 804650 + 804650 | 150.0 + 150.0 | 150.0 + 150.0 |

Coverage: 

A - ((804650 + 804650)*150)/12071326 = ~20X  

B - ((160930 + 160930)*150)/12071326 = ~4X  

C - ((788629 + 788629)*125.85)/12071326 = ~16.4X  

D - ((804650 + 804650)*150)/12071326 = ~20X  

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands
Use bwa-mem2 to generate sorted .bam files using the trimmed .fastq.gz files and the reference, then apply some samtools quality checks and aggregate them with multiqc.

```
cd ../bwa-mem2

# running bwa-mem2 
for R1 in ../02_fastp/*_R1.trimmed.fastq.gz
do
    R2="${R1/_R1/_R2}"
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    echo "$R1"
    echo "$R2"
    echo "$SAMPLE"

    bwa-mem2 mem \
        ../ref/sacCer3.fa \
        -t 2 \
        $R1 \
        $R2 \
      | samtools sort \
        -@ 2 \
        -o "./$SAMPLE.sorted.bam" \
        -
    samtools index "$SAMPLE.sorted.bam"
done

# quality checking
for bamfile in *bam
do
	SAMPLE=${bamfile%.sorted.bam}
	echo $SAMPLE

	samtools stats -@ 2 $bamfile > $SAMPLE.stats.txt
	samtools flagstat -@ 2 $bamfile > $SAMPLE.flagstat.txt
	samtools coverage $bamfile > $SAMPLE.coverage.txt

done

multiqc .
# rename multiqc file again 
mv multiqc_report.html multiqc_bam.html
```


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/bwa-mem2/multiqc_bam.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100% | 100% | 20.0x |
| B | 100% | 100% | 4.0x |
| C | 100% | 100% | 16.4x |
| D | 100% | 100% | 19.1x |

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Create list of all .bam files for variant calling to run on all of them at once; this gives the variant caller more context for smarter calling. Run variant calling on the list of .bams using bcftools mpileup and bcftools call. This generates a single .vcf for all samples. Generate summary statistics using bcftools stats. 

```
cd ../bcftools

# create list of .bam files
ls ../bwa-mem2/*.bam > bam_list.txt

# run snp calling on compiled .bam files
bcftools mpileup \
  -Ou \
  -q 5 \
  -b bam_list.txt \
  -f /lustre/isaac24/proj/UTK0505/ewalke50/Test_2/ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o snp_call.raw.vcf.gz 

# generate stats
bcftools stats snp_call.raw.vcf.gz > snp_call.raw.stats.txt

```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/bcftools/snp_call.raw.stats.txt`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stringent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
# filtering gentle
# QUAL = variant quality score
# INFO/DP = site-level depth across all samples 
bcftools filter -e 'QUAL<20 & INFO/DP<5' -o snp_call.gentle-filtered.vcf.gz snp_call.raw.vcf.gz

# filtering stringent
# QUAL = variant quality score
# INFO/DP = site-level depth across all samples 
# INFO/MQ = site-level mapping quality 
bcftools filter -e 'QUAL<30 & INFO/DP<10 & INFO/MQ<40' -o snp_call.stringent-filtered.vcf.gz snp_call.raw.vcf.gz
```

```bash
# generate stats for gentle filtering
bcftools stats snp_call.gentle-filtered.vcf.gz > snp_call.gentle-filtered.stats.txt

# generate stats for stringent filtering 
bcftools stats snp_call.stringent-filtered.vcf.gz > snp_call.stringent-filtered.stats.txt
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/bcftools/snp_call.gentle-filtered.stats.txt`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/bcftools/snp_call.stringent-filtered.stats.txt`

| VCF | number of SNPs |
| --- | --- |
| raw | 4920 |
| gentle | 4869 |
| stringent | 4774 |

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

Example of how to run evaluate_snps_v4.py:

```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls <yourvcffile> \
    --all-samples --tag strict --outdir outdir
```

```
cd../eval

# run check for raw vcf
python3 ../check/evaluate_snps_v4.py \
    --truth ../check/truth_snps.vcf --calls ../bcftools/snp_call.raw.vcf \
    --all-samples --tag strict --outdir raw_vcf

# run check for gentle filtering 
python3 ../check/evaluate_snps_v4.py \
    --truth ../check/truth_snps.vcf --calls ../bcftools/snp_call.gentle-filtered.vcf \
    --all-samples --tag strict --outdir gentle_vcf

# run check for stringent filtering 
python3 ../check/evaluate_snps_v4.py \
    --truth ../check/truth_snps.vcf --calls ../bcftools/snp_call.stringent-filtered.vcf \
    --all-samples --tag strict --outdir stringent_vcf
```

## Directory structure

From `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
.
├── bcftools
│   ├── bam_list.txt
│   ├── snp_call.gentle-filtered.stats.txt
│   ├── snp_call.gentle-filtered.vcf.gz
│   ├── snp_call.raw.stats.txt
│   ├── snp_call.raw.vcf.gz
│   ├── snp_call.stringent-filtered.stats.txt
│   └── snp_call.stringent-filtered.vcf.gz
├── bwa-mem2
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.coverage.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   ├── Sample_D.stats.txt
│   ├── multiqc_bam.html
│   └── multiqc_data
│       ├── llms-full.txt
│       ├── multiqc.log
│       ├── multiqc.parquet
│       ├── multiqc_citations.txt
│       ├── multiqc_data.json
│       ├── multiqc_general_stats.txt
│       ├── multiqc_samtools_coverage.txt
│       ├── multiqc_samtools_flagstat.txt
│       ├── multiqc_samtools_stats.txt
│       ├── multiqc_software_versions.txt
│       ├── multiqc_sources.txt
│       ├── samtools-coverage-table.txt
│       ├── samtools-coverage_BQ.txt
│       ├── samtools-coverage_Bases.txt
│       ├── samtools-coverage_Coverage.txt
│       ├── samtools-coverage_MQ.txt
│       ├── samtools-coverage_Mean_depth.txt
│       ├── samtools-coverage_Reads.txt
│       ├── samtools-flagstat-pct-table.txt
│       ├── samtools-flagstat-table.txt
│       ├── samtools-stats-dp.txt
│       ├── samtools_alignment_plot.txt
│       └── samtools_insert_size.txt
├── check -> /lustre/isaac24/proj/UTK0505/test2/check
├── eval
│   ├── gentle_vcf
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── raw_vcf
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   └── stringent_vcf
│       ├── Sample_A_strict_false_negatives.tsv
│       ├── Sample_A_strict_false_positives.tsv
│       ├── Sample_A_strict_genotype_confusion.tsv
│       ├── Sample_B_strict_false_negatives.tsv
│       ├── Sample_B_strict_false_positives.tsv
│       ├── Sample_B_strict_genotype_confusion.tsv
│       ├── Sample_C_strict_false_negatives.tsv
│       ├── Sample_C_strict_false_positives.tsv
│       ├── Sample_C_strict_genotype_confusion.tsv
│       ├── Sample_D_strict_false_negatives.tsv
│       ├── Sample_D_strict_false_positives.tsv
│       ├── Sample_D_strict_genotype_confusion.tsv
│       └── summary_all_runs.tsv
├── fastp
│   ├── Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R1.trimmed_fastqc.html
│   ├── Sample_A_R1.trimmed_fastqc.zip
│   ├── Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed_fastqc.html
│   ├── Sample_A_R2.trimmed_fastqc.zip
│   ├── Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R1.trimmed_fastqc.html
│   ├── Sample_B_R1.trimmed_fastqc.zip
│   ├── Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed_fastqc.html
│   ├── Sample_B_R2.trimmed_fastqc.zip
│   ├── Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R1.trimmed_fastqc.html
│   ├── Sample_C_R1.trimmed_fastqc.zip
│   ├── Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed_fastqc.html
│   ├── Sample_C_R2.trimmed_fastqc.zip
│   ├── Sample_D_R1.trimmed.fastq.gz
│   ├── Sample_D_R1.trimmed_fastqc.html
│   ├── Sample_D_R1.trimmed_fastqc.zip
│   ├── Sample_D_R2.trimmed.fastq.gz
│   ├── Sample_D_R2.trimmed_fastqc.html
│   ├── Sample_D_R2.trimmed_fastqc.zip
│   ├── fastp.html
│   ├── fastp.json
│   ├── multiqc_data
│   │   ├── fastp-insert-size-plot.txt
│   │   ├── fastp-seq-content-gc-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_2_Before_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_2_Before_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_2_Before_filtering.txt
│   │   ├── fastp_filtered_reads_plot.txt
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc_sequence_length_distribution_plot.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastp.txt
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_posttrimming.html
│   └── posttrimming_summary_stats.txt
├── fastqc
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   ├── Sample_D_R2_fastqc.zip
│   ├── multiqc_data
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_pretrimming.html
│   └── pretrimming_summary_stats.txt
├── reads -> /lustre/isaac24/proj/UTK0505/test2/reads
└── ref -> /lustre/isaac24/proj/UTK0505/test2/ref

14 directories, 190 files
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228| 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

Samples A, C, and D all had the same number of reads, while B had fewer reads (low coverage: ~4X vs ~20X). With fewer reads, sample B also had the fewest SNPs called (~400 fewer SNPs than the others), but the pipeline still called a majority of the SNPs in B (about 90%) compared to the higher coverage samples. The uncertainty introduced by low sequencing coverage also caused sample B to have the highest number of false positives pre-filtering. This shows that while low coverage does reduce variant discovery and may result in false positives, a robust SNP calling pipeline can still be largely successful even in samples with less than ideal coverage. While samples A, C, and D were similar in coverage, they differed in quality, with sample A having no issues while sample C had adapter and poly-G contamination and sample D had low-quality reads. As a result, sample A had the highest number of total SNPs called and 0 false positives even before trimming, as the high coverage plus high quality allowed for the greatest statistical certainty when SNP calling. Sample C was easily trimmed to remove adapters and poly-g tails, but this resulted in fewer reads after trimming with fastp (about 2% reduction in number of reads) and a consequential slight reduction in total SNPs called and the introduction of 2 false positives in the unfiltered vcf. Overall, this sample still performed very similarly to sample A and only missed 4 more true positives out of nearly 5,000. Sample D had low read quality, with mean quality scores falling into the red in the MultiQC sequence quality histograms. However, no reads were trimmed out with fastp, so the coverage remained similar for downstream processes. The low quality scores did decrease certainty, slightly reduce discovery of true positives (likely dismissed as sequencing errors; lost 16 true positives compared to sample A), and introduce 15 false positives pre-filtering. Still, even the low quality sample was largely successful for SNP discovery with proportionally very few false positives relative to the true positives. This experiment is a testament to moving forward with SNP calling even if sequences aren't perfect. 

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

As discussed above, all of the quality issues resulted in an increased amount of uncertainty relative to the sample that was free of quality concerns. Low coverage appeared to have the strongest impact, introducing the largest number of both false positives and false negatives. However, the number of false positives even at its highest (23) is still a small fraction of the total variants called, and they were completely eliminated by gentle filtering, which only created two additional false negatives for this sample. The only sample in which gentle filtering failed to reduce all false positives was in sample D, which had low quality reads. After gentle filtering for this sample, one false positive remained. For all other samples, stringent filtering only generated additional false negatives and resulted in a reduction of variant data for further investigation. Depending on the nature of the project, it seems that a gentle filtering step is usually sufficient, though it still results in a mild increase of false negatives. If maximal discovery is desired, either very gentle filtering or no filtering at all may be ideal, as the variant caller generally did a good job on its own, and the false negatives were minimal relative to total calls. If it is imperative that no false positives be included, then a more stringent filtering is justified, but it is necessary to keep in mind that real variants will be thrown out as well. 

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

Sample B - false negative #1 at position NC_001134.8:262,727. 
<img width="1500" height="866" alt="jbrow1" src="https://github.com/user-attachments/assets/4d4d7140-0917-4bea-8a1e-22537fd44909" />
This site is a false negative due to low local coverage, with only a few reads at the location in question, resulting in the variant caller failing to call the SNP. 

Sample D - false negative #2 at position NC_001133.9:164,538
<img width="1483" height="911" alt="jbrow3" src="https://github.com/user-attachments/assets/5cec2375-e641-44a1-98d3-f756d5abf6e4" />
This site is another false negative, but this time it is not due to low coverage. Rather, the large number of mismatches in the surrounding area around the site points to low sequencing quality, which is a known issue with sample D. 

Sample B - false positive #1 at position NC_001136.10:1,072,495
<img width="1486" height="914" alt="jbrow2" src="https://github.com/user-attachments/assets/4ab226a0-0ebe-46c3-9e20-b072c0599d2d" />
This site is a false positive due to low local coverage. Because coverage was low, the only sequenced base at this location was an erroneous one, yet it was still called as a variant because it represented 100% of the reads at that location. 

Sample D - false positive #2 at position NC_001136.10:95,711
<img width="1482" height="922" alt="jbrow4" src="https://github.com/user-attachments/assets/e54e5e83-17c7-4d68-bc75-c00fb1d064e4" />
This site is a false positive A -> T SNP, with weak support for the T allele (fewer T calls than A calls in reads). The call has a low variant quality (8.54), and the surrounding pileup has numerous mismatches pointing to quality issues with the reads, consistent with sample D. 

## AI Analysis - Pipeline Audit
This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: GPT-5.6 Terra

Date generated: 9/15/26

Exact prompt: "Please write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF"

Minimum one paragraph each.

> Three things it got right.

The AI pipeline generally followed the same workflow from fastp to bwa-mem2 to bcftools, though it seems to throw in a lot of fluff at each step. In the fastp step, it correctly adds a flag to detect and trim adapters, but it also adds additional trimming flags (front, tail, phred, and length) that I did not use in my own pipeline. It missed the poly-g trimming, which makes sense as I did not specify this in the prompt. I find it interesting the assumptions it chooses here given my simple prompt. The AI also does a good job of adding comments throughout the script to make it more legible, including instructions for running the bash script.      

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

I don't understand the formatting of the bwa-mem2 step. It is much different than the simple for loop we created in class, and while I can see where it is likely providing the same function, I would not feel very comfortable editing this section of the script. I also don't see the command for generating a list of .bams, so I am not sure if it is running the variant calling for all samples at once (though I assume that it is). The AI also includes many flags that we did not work with in class (though the software documentation would offer clarification). The overall structure of the commands is much more complex than my own pipeline, such that it is generally hard to follow, and I would struggle to edit the script to fit my needs.

> How specifically would you assess the results of this pipeline for accuracy?

I would need to of course run the pipeline first (and make sure it runs without error) and then generate MultiQC reports at each step to compare to the MultiQC reports from my own pipeline. I would then exaamine the bcftools stats report to compare the post-filtering to my own pipeline to see if it retained a similar number of SNPs or if the different filtering settings resulted in substantial discrepancies. Finally, I would complete the same truth checking with evaluate_snps_v4.py, which would likely be the most illuminating. If this pipeline differs substantially in true positives, false positives and/or false negatives from my pipeline, then something has gone wrong in the AI pipeline. Unfortunately, this accuracy checking is only possible because I also ran my own pipeline and have simulated data. I do not know how I would evaluate its accuracy if it was all I had to work from. 

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

The labs taught me to generate code that is simple, legible, and minimal. This allows me to easily spot the large amount of fluff included in the AI-generated script that I could simply toss out to make my code easier to read and understand. Learning the basic structure of the commands and the relevant tags for altering important parameters (like for trimming and filtering) also helps me to easily see whether AI is overstepping its bounds with what I want out of each command, which it does consistently. Unfortunately, I can't quite understand every part of the AI code, as it seems overcomplicated and jumbled, but I can more easily pick out the important parts to evaluate. However, the simple, legible code we developed in the labs seems overall much more appealing than the long and convoluted AI code, and I would prefer to use AI as minimally as possible in my coding for that reason. 

> What is the value of learning about a computational genomics task before using AI for it — or is there none?

There is certainly value in learning about a task before using AI for it! For instance, I would not trust AI to set my trimming or filtering parameters. The AI script I generated applied much different filtering and trimming that seems to be quite stringent. Given that we established (above) that stringent filtering generally creates many more false negatives than it removes false positives, I would not want to use such strict parameters for my own data most of the time. However, I wouldn't know this unless I had learned about it first. It is also important to be able to read and understand your own code, which is near impossible if you rely exclusively on AI to write it. Knowing your code makes troubleshooting much easier and faster, which is a huge part of the process. I believe the time it takes to learn and understand the tasks pays dividends in enabling you to understand your data, draw conclusions, choose your parameters, and is overall more efficient than relying on AI to write code and then try to troubleshoot it. 
