## SNP and Indel calling

### Raw reads and reference genome
Data for this analysis can be found in:
```bash
/pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data
```
Analysis can be found in:
```bash
/pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler
```
### 1 fastqc

In order to determine the quality of the reads, we will use FastQC. 

```bash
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

In order to remove adapters and poor reads based off of phred quality scores, we'll use skewer to trim these off.

```bash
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
```bash
grep -c "^@" SRR6922236_1.fastq
```
978427

And after trimming is completed, the number of reads is:
```bash
grep -c "^@" SRR6922236_1-trimmed.fastq
```
928918

We removed almost 50,000 reads for this sample WOW! A detailed stats table is below.

### 3 BWA mem

Next we'll use the filtered reads and align them to _Solenopsis invicta_ genome using BWA mem.

```bash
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

#### Stats
|Sample      | mapped reads     | supplemental mappings | # of reads | # of reads after trimming |
| ---------- | ---------------- | --------------------- | ---------- | ------------------------- |
| SRR6922141 | 1048750 (98.17%) | 3158                  | 1149144    | 1068322                   |
| SRR6922185 | 1223557 (97.50%) | 1830                  | 1315957    | 1254936                   |
| SRR6922187 | 983683 (99.02%)  | 2867                  | 1083408    | 993505                    |
| SRR6922236 | 921301 (99.18%)  | 1446                  | 978427     | 928918                    |


<pre></pre>

### 3.1 Add read groups 
Now that we have bam files, we can use GATK's suite of tools to add read groups to each sample bam and call variants (SNPs and indels) using HaplotypeCaller. 

First we'll add read groups for each sample in order to give more context for later downstream analysis. Each bam file will also be indexed using `samtools index`.

```bash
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
In order to call variants using GATK, we need to first create a dictionary of our reference genome using GATK's `CreateSequenceDictionary`

```bash
/pickett_shared/software/gatk-4.2.6.1/gatk CreateSequenceDictionary -R /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/raw_data/solenopsis_invicta_genome.fa.gz
```

Now that we added read groups to our samples and a dictionary for our genome, we can finally call variants for each sample. This will be done using GATK's HaplotypeCaller, which will produced vcf files for all of our samples. We are only looking at one specific chromosome of the genome, NC_052664.1

```bash
for file in /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/3_bwa/*.RG.bam

do
        basename=$(echo "$file" | sed 's/_sorted.RG.bam//')


        /pickett_shared/software/gatk-4.2.6.1/gatk \
                --java-options "-Xmx4G" \
                HaplotypeCaller \
                -R ../raw_data/solenopsis_invicta_genome.fa.gz \
                -I ${basename}_sorted.RG.bam \
                -O ${basename}.vcf \
                -bamout ${basename}.RG.realigned.bam \ 
                -L NC_052664.1
done
```
In order to get the number of SNPs and indels for each sample, we'll use `bcftools view` on each file.
```bash
bcftools view -v snps SRR6922236_1.vcf | grep -v "^#" | wc -l
1602
bcftools view -v indels SRR6922236_1.vcf | grep -v "^#" | wc -l
274
```
#### Number of variants per sample

|     Sample | # of SNPs | # of Indels |
| ---------- | --------- | ----------- |
| SRR6922141 | 2315      | 337         |
| SRR6922185 | 1768      | 288         |
| SRR6922187 | 2126      | 310         |
| SRR6922236 | 1602      | 274         |

<pre></pre>

### 5 GVCFs

In addition to creating vcfs, we can also make gvcfs, which are similar to vcfs but reports every site. This is run similarly to the previous step, but we'll add `-ERC GVCF` to output in gvcf format and look at the entire genome.

```bash
#!/bin/bash


for file in /pickett_sphinx/teaching/EPP622_2024/test2/analysis/psisler/3_bwa/*.RG.bam

do
        basename=$(echo "$file" | sed 's/_sorted.RG.bam//')


        /pickett_shared/software/gatk-4.2.6.1/gatk \
                --java-options "-Xmx4G" \
                HaplotypeCaller \
                -R ../raw_data/solenopsis_invicta_genome.fa.gz \
                -I ${file} \
                -O ${basename}.g.vcf \
                -ERC GVCF
done
```

#### 5.1 Combine GVCFs

Next, all gvcf file will be combined into a single file using `CombineGVCFs`. 

Script that generates CombineGVCFs script.
```bash
echo '/pickett_shared/software/gatk-4.2.6.1/gatk CombineGVCFs -R solenopsis_invicta_genome.fa.gz \'

for f in *.g.vcf; do
        echo "--variant $f \\"
done

echo "-O solenopsis_combined.g.vcf"
```
Combine gVCFs:
```bash
/pickett_shared/software/gatk-4.2.6.1/gatk CombineGVCFs -R ../raw_data/solenopsis_invicta_genome.fa.gz \
--variant SRR6922141_1.g.vcf \
--variant SRR6922185_1.g.vcf \
--variant SRR6922187_1.g.vcf \
--variant SRR6922236_1.g.vcf \
-O solenopsis_combined.g.vcf
```

Now that we have a single combined vcf file, we can calculate the genotypes using `GenotypeGVCFs`

```bash
/pickett_shared/software/gatk-4.2.6.1/gatk \
        GenotypeGVCFs \
        -R ../raw_data/solenopsis_invicta_genome.fa.gz  \
        -V solenopsis_combined.g.vcf \
        -O solenopsis_combined.vcf
```

### 6 Filter

Filtering will be done using `VariantFiltration`. These filtering setting are based on the suggested filters from Broad Institute. This will remove any low quality variants and reduce the number of false positives.

```bash
#!/bin/bash

/pickett_shared/software/gatk-4.2.6.1/gatk \
        VariantFiltration \
        -R ../raw_data/solenopsis_invicta_genome.fa.gz  \
        -V ../5_gvcfs/solenopsis_combined.vcf \
        -O solenopsis_combined.GATKfilters.vcf \
        --filter-name "QD_filter" --filter-expression "QD < 2.0" \
        --filter-name "FS_filter" --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter" --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0" \
        --filter-name "MQRankSum" --filter-expression "MQRankSum < -12.5" \
        --filter-name "ReadPosRankSum" --filter-expression "ReadPosRankSum < -8.0"
```

Let's compare how many SNPs are in the non filtered version versus the filtered vcf file. To do this we'll use `bcftools stats`

```bash
bcftools stats -f "PASS,." solenopsis_combined.vcf > solenopsis_combined.vcf.stats.txt
bcftools stats -f "PASS,." solenopsis_combined.GATKfilters.vcf > solenopsis_combined.GATKfilters.vcf.stats.txt
```
#### Filter stats
| File      | SNPs  | Indels |
| --------- | ----- | ------ |
| No filter | 52559 | 7446   |
| Filtered  | 36856 | 5132   |

We filtered out 15,703 SNPs and 2,314 indels!


