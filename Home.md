# Lab Notebook Wiki — Emily Walker

**Instructions:** Copy each the template to your own github wiki. You are welcome to break into multiple pages if that makes it easier for you, just keep all the sections.

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Your Name: - Emily Walker 

Server: - ???

Repository URL: - https://github.com/ewalke50/EPP-622-Test-2

## Setup

Create directory and symbolically link provided files.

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

# Symbolic links to reference files in main directory (Test_2)
ln -s /lustre/isaac24/proj/UTK0505/test2/ref . 
ln -s /lustre/isaac24/proj/UTK0505/test2/reads .
ln -s /lustre/isaac24/proj/UTK0505/test2/check .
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
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t > pretrimming_summary_stats.txt to save output as a file
# > pretrimming_summary_stats.txt to save output as a file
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
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. Find those numbers with:

```
for f in *.trimmed.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t > posttrimming_summary_stats.txt
# > posttrimming_summary_stats.txt to save output as a file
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

Comments 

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

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
#filtering gentle
bcftools filter -i 'QUAL>=20 & INFO/DP>=5' -o snp_call.gentle-filtered.vcf.gz snp_call.raw.vcf.gz

#filtering stringent
bcftools filter -i 'QUAL>=30 & INFO/DP>=10 & INFO/MQ>=40' -o snp_call.stringent-filtered.vcf.gz snp_call.raw.vcf.gz
```

```bash
# bcftools stats on gentle
bcftools stats snp_call.gentle-filtered.vcf.gz > snp_call.gentle-filtered.stats.txt

# bcftools stats on stringent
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
Samples A, C, and D all had the same number of reads, while B had fewer reads (low coverage -- X). With fewer reads, sample B also had the fewest SNPs called (~400 fewer SNPs than the others), but the pipeline still called a majority of the SNPs in B (about 90%) compared to the higher coverage samples. The uncertainty introduced by low sequencing coverage also caused sample B to have the highest number of false positives pre-filtering. This shows that while low coverage does reduce SNP discovery and may result in false positives, a robust SNP calling pipeline can still be largely successful even in samples with less than ideal coverage. While samples A, C, and D were similar in coverage, they differed in quality, with sample A having no issues while sample C had adapter and poly-G contamination and sample D had low-quality reads. As a result, sample A had the highest number of total SNPs called and 0 false positives even before trimming, as the high coverage plus high quality allowed for the greatest statistical certainty when SNP calling. Sample C was easily trimmed to remove adapters and poly-g tails, but this resulted in fewer reads after trimming with fastp (about 2% reduction in number of reads) and a consequential very slight reduction in total SNPs called and the introduction of 2 false positives in the unfiltered vcf. Overall, this sample still performed very similarly to sample A and only missed 4 true positives out of nearly 5,000. Sample D had low read quality, with mean quality scores falling into the red in the MultiQC sequence quality histograms. However, no reads were trimmed out with fastp, so the coverage remained the same for downstream processes. The low quality scores did decrease certainty, slightly reduce discovery of true positives (likely dismissed as sequencing errors; lost 16 true positives compared to sample A), and introduce 15 false positives pre-filtering. Still, even the low quality sample was largely successful for SNP discovery with proportionally very few false positives relative to the true positives. This experiment is a testament to moving forward with SNP calling even if sequences aren't perfect. 

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:

Date generated:

Exact prompt:

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?
