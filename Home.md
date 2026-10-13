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
# in class directory, make directories for Test 2 and subdirectories for file organization
# symbolic links to reference files in main directory (Test_2)
mkdir Test_2
cd Test_2
mkdir fastqc
mkdir fastp
mkdir bwa-mem2
mkdir bcftools

# Symbolic links to reference files in main directory (Test_2)
ln -s /lustre/isaac24/proj/UTK0505/test2/ref . 
ln -s /lustre/isaac24/proj/UTK0505/test2/reads .
ln -s /lustre/isaac24/proj/UTK0505/test2/check .
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Running FastQC to check quality of the reads and MultiQC to format into a readable .html with all samples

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

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
# added > pretrimming_summary_stats.txt to save output as a file
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t > pretrimming_summary_stats.txt to save output as a file
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/ewalke50/Test_2/fastqc/multiqc_pretrimming.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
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
# specify input and output path names in quotes after assigning basename to ensure correct read and write locations
for R1 in ../../raw_data/*_R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename


    fastp   --in1 ${basename}_R1.fastq.gz \
        --out1 ${basename}_R1.trimmed.fastq.gz \
        --in2 ${basename}_R2.fastq.gz \
        --out2 ${basename}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --trim_poly_g
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html
    
done

# fastqc on trimmed .gz files
for file in *.fastq.gz
do
    fastqc -t 2 $file
done

multiqc .
# rename multiqc file again 
mv multiqc_report.html multiqc_posttrimming.html
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
# added > posttrimming_summary_stats.txt to save output as a file
for f in *.fastq.gz; do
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

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands
Use bwa-mem2 to generate sorted .bam files using the trimmed .fastq.gz files and the reference, then apply some samtools quality checks and aggregate them with multiqc.

```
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
	# The ${VAR%pattern} syntax removes "pattern" from the END of the value.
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
commands
```

### Results

bcftools stats report path and name: `_______`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
#filtering gentle
#filtering stringent
```

```bash
# bcftools stats on gentle
# bcftools stats on stringent
```

### Results

bcftools stats report path and name for gentle filtering: `_______`

bcftools stats report path and name: for stringent filtering: `_______`

| VCF | number of SNPs |
| --- | --- |
| raw | \- |
| gentle | \- |
| stringent | \- |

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
code
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | \- | \- | \- | \- | \- | \- |
| A | gentle | \- | \- | \- | \- | \- | \- |
| A | strict | \- | \- | \- | \- | \- | \- |
| B | raw | \- | \- | \- | \- | \- | \- |
| B | gentle | \- | \- | \- | \- | \- | \- |
| B | strict | \- | \- | \- | \- | \- | \- |
| C | raw | \- | \- | \- | \- | \- | \- |
| C | gentle | \- | \- | \- | \- | \- | \- |
| C | strict | \- | \- | \- | \- | \- | \- |
| D | raw | \- | \- | \- | \- | \- | \- |
| D | gentle | \- | \- | \- | \- | \- | \- |
| D | strict | \- | \- | \- | \- | \- | \- |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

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
