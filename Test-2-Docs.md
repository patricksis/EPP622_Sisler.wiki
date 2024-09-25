## SNP and Indel calling

### Raw reads and reference genome
Data for this analysis can be found in:
```
/pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data
```
### 1 fastqc

In order to determine the quality of the reads, we will use FastQC. 

```
spack load fastqc

fastq='/pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data'

out_dir='/pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/1_fastqc'

for file in "$fastq"/*.fastq
do
        fastqc "$file" -o "$out_dir"
done
```
Below is output for SRR6922236:
<img width="1499" alt="Screenshot 2024-09-24 at 8 14 19 PM" src="https://github.com/user-attachments/assets/25c8ac14-6952-4e2b-8fd6-ab7d15a5244f">



### 2 Skewer

In order to remove adapters and poor reads based off of phred quality scores.

```
#!/bin/bash

for f in /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data/*.fastq
do
    BASE=$(basename "$f" | sed 's/.fastq//g')
    echo "$BASE"

    /sphinx_local/software/skewer/skewer \
        -t 2 -l 95 -Q 30 \
        -x AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG \
        "$f" -o "$BASE"
done
```

The number of reads before trimming for `SRR6922236_1.fastq` is:
```
grep -c "^@" SRR6922236_1.fastq
```
978427

And after trimming is completed, the number of reads is:
```
grep -c "^@" SRR6922236_1-trimmed.fastq
```
928918

We removed almost 50,000 reads!

### 3 BWA mem

```
spack load bwa
spack load samtools@1.9%gcc@8.4.1

for file in /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/2_skewer/*.fastq

do
        basename=$(echo "$file" | sed 's/.fastq//')

        bwa mem -t 6 \
                /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data/solenopsis_invicta_genome.fa.gz \
                ${basename}.fastq \
                | samtools sort \
                -@ 3 -m 4g \
                -o ${basename}_sorted.bam
done
```

### 3.1 Add read groups 


```
spack load openjdk@11.0.8_10
spack load samtools@1.15.1

for BAM in *_sorted.bam; do
        SAMPLENAME=$(basename "$BAM" | sed 's/-trimmed_sorted.bam$//')
        /pickett_shared/software/gatk-4.2.6.1/gatk AddOrReplaceReadGroups \
                        --INPUT $BAM \
                        --OUTPUT ${SAMPLENAME}_sorted.RG.bam \
                        --RGSM $SAMPLENAME \
                        --RGLB $SAMPLENAME \
                        --RGPL ILLUMINA \
                        --RGPU $SAMPLENAME

        samtools index ${SAMPLENAME}_sorted.RG.bam
done
```

### 4 GATK