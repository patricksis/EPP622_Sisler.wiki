Okay, so for my final project, I want to get deepvariant to work on my data and see how it performs.

I was originally going to use nextflow to create my vcf files, but I ran into some issues with queue times on ISSAC. So instead, I'll use the bam files produced by nextflow to run GATK on sphinx. I'm going to use three files (one trio) for variant calling. This is because I want to leverage the Mendelian inheritance pattern to produce high-confidence variants. 

The files are:
```bash
cut_F1_41_02_combined_1.fq_sorted.bam #Child
cut_Prnt_Fallglo_combined_1.fq_sorted.bam #Parent 1
cut_Prnt_MAuslis_CKDN240009436-1A_2277LMLT4_L8_1.fq_sorted.bam #Parent 2
```
Again, these files were produced by nextflow and were aligned to the `fortune_primary_v1.4.0.fasta` reference using `bwa`.

### GATK analysis 
Analysis:
```bash
/pickett_sphinx/projects/psisler/final
```
Readgroups were added:
```bash
spack load openjdk@11.0.8_10
spack load samtools@1.15.1

for BAM in /pickett_sphinx/projects/psisler/deepvariant/test_set/data/*_sorted.bam; do
        SAMPLENAME=$(basename "$BAM" | sed 's/_sorted.bam$//')
        /pickett_shared/software/gatk-4.2.6.1/gatk AddOrReplaceReadGroups \
                        --INPUT $BAM \
                        --OUTPUT ${SAMPLENAME}_sorted.RG.bam \
                        --RGSM $SAMPLENAME \
                        --RGLB $SAMPLENAME \
                        --RGPL NOVOGEN \
                        --RGPU $SAMPLENAME

        samtools index ${SAMPLENAME}_sorted.RG.bam
```

After readgroup, we'll run `HaplotypeCaller`
```bash
# Loop through all BAM files
for file in /pickett_sphinx/projects/psisler/deepvariant/test_set/analysis/1_readgroups/*.RG.bam; do
            # Extract base name
                basename=$(echo "$file" | sed 's/_sorted.RG.bam//')

                # Run GATK in the background
                /pickett_shared/software/gatk-4.2.6.1/gatk \
                        --java-options "-Xmx30G" \
                        HaplotypeCaller \
                        -R fortune_primary_v1.4.0.fasta \
                        -I ${basename}_sorted.RG.bam \
                        -O ${basename}.vcf &
done
```

Now we have vcf for each of our samples. We'll produce gvcfs as well:

```bash
output_dir="$PWD"

for file in /pickett_sphinx/projects/psisler/deepvariant/test_set/analysis/1_readgroups/*.RG.bam

do
        basename=$(basename "$file" "_sorted.RG.bam")

        /pickett_shared/software/gatk-4.2.6.1/gatk \
                --java-options "-Xmx40G" \
                HaplotypeCaller \
                -R ../../data/fortune_primary_v1.4.0.fasta \
                -I ${file} \
                -O "${output_dir}/${basename}.g.vcf" \
                -ERC GVCF &

done

wait
```

Combine gvcfs:
```bash
/pickett_shared/software/gatk-4.2.6.1/gatk CombineGVCFs \
        -R ../../data/fortune_primary_v1.4.0.fasta \
        --variant ../3_gvcfs/cut_F1_41_02_combined_1.fq.g.vcf \
        --variant ../3_gvcfs/cut_Prnt_Fallglo_combined_1.fq.g.vcf \
        --variant ../3_gvcfs/cut_Prnt_MAuslis_CKDN240009436-1A_2277LMLT4_L8_1.fq.g.vcf \
        -O /pickett_sphinx/projects/psisler/deepvariant/test_set/analysis/4_filter/fallglo_australis_trio.g.vcf
```

Genotype gvcfs:
```bash
/pickett_shared/software/gatk-4.2.6.1/gatk \
        GenotypeGVCFs \
        -R ../../../test_set/data/fortune_primary_v1.4.0.fasta \
        -V fallglo_australis_trio.g.vcf \
        -O fallglo_australis_trio_combined.vcf
```


Filter combined gvcf:
```bash
/pickett_shared/software/gatk-4.2.6.1/gatk \
        VariantFiltration \
        -R ../../../test_set/data/fortune_primary_v1.4.0.fasta \
        -V fallglo_australis_trio_combined.vcf \
        -O fallglo_australis_trio_combined_filtered.vcf \
        --filter-name "QD_filter" --filter-expression "QD < 2.0" \
        --filter-name "FS_filter" --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter" --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0" \
        --filter-name "MQRankSum" --filter-expression "MQRankSum < -12.5" \
        --filter-name "ReadPosRankSum" --filter-expression "ReadPosRankSum < -8.0"
```

Okay nice we have a good filtered gvcf, before we look at how many SNPs and Indels we got, we have one more filtering step.

Like mentioned earlier, I'm using a trio dataset, meaning I can leverage the expected Mendelian inheritance patters to only keep variants that make biological sense. This will ultimately be the training set for DeepVariant

This will require the use of a custom python script:
```python
import sys
import pandas as pd

# Function to apply Mendelian inheritance rules
def genotype_config(df, father, mother, child):
    """
    Filter variants that follow Mendelian inheritance rules.
    """
    trusted_1 = df[df[father].str.startswith('0/0') & df[mother].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[child].str.startswith('0/0')]
    trusted_2 = df[df[father].str.startswith('0/0') & df[mother].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[child].str.startswith(('0/1', "1/0", "0|1", "1|0"))]
    trusted_3 = df[df[father].str.startswith('0/0') & df[mother].str.startswith(('1/1', '1|1')) & df[child].str.startswith(('0/1', "1/0", "0|1", "1|0"))]
    trusted_4 = df[df[father].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[mother].str.startswith('0/0') & df[child].str.startswith('0/0')]
    trusted_5 = df[df[father].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[mother].str.startswith('0/0') & df[child].str.startswith(('0/1', "1/0", "0|1", "1|0"))]
    trusted_6 = df[df[father].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[mother].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[child].str.startswith(('0/1', "1/0", "0|1", "1|0"))]
    trusted_7 = df[df[father].str.startswith(('1/1', '1|1')) & df[mother].str.startswith(('0/1', "1/0", "0|1", "1|0")) & df[child].str.startswith(('0/1', "1/0", "0|1", "1|0"))]
trusted_8 = df[df[father].str.startswith(('1/1', '1|1')) & df[mother].str.startswith(('1/1', '1|1')) & df[child].str.startswith(('1/1', '1|1'))]
trusted = pd.concat([trusted_1, trusted_2, trusted_3, trusted_4, trusted_5, trusted_6, trusted_7, trusted_8])
return trusted

# Input and output file arguments
vcf = sys.argv[1] #input vcf
filtered = sys.argv[2] #output

# Read VCF into a pandas DataFrame, skipping the header lines
df = pd.read_csv(vcf, comment="#", sep="\t", header=None).dropna(how="all")

# Define the column names based on your VCF structure
df.columns = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', 'cut_F1_41_02_combined_1.fq', 'cut_Prnt_Fallglo_combined_1.fq', 'cut_Prnt_MAuslis_CKDN240009436-1A_2277LMLT4_L8_1.fq']

# Apply Mendelian rules for the trio
filtered_trio = genotype_config(df,
                                "cut_Prnt_Fallglo_combined_1.fq",
                                "cut_Prnt_MAuslis_CKDN240009436-1A_2277LMLT4_L8_1.fq",
                                "cut_F1_41_02_combined_1.fq")

# Sort and deduplicate the filtered DataFrame
filtered_trio = filtered_trio.sort_values(by=["CHROM", "POS"]).drop_duplicates()

# Save the filtered DataFrame to a new file
filtered_trio.to_csv(filtered, sep="\t", header=False, index=False)
```

Whew! Now we can check out some numbers:

| File               | # of SNPs  | # of Indels | Total      | % Change                   |
| ------------------ | ---------- | ----------- | ---------- | -------------------------- |
| Pre filtered       | 10,555,287 | 2,120,645   | 12,675,932 | Baseline                   |
| Post filtered      | 8,932,763  | 1,891,892   | 10,824,655 | -15.4% SNPs, -10.8% Indels |
| Mendelian filtered | 4,666,454  | 690,361     | 5,356,815  | -47.7% SNPs, -63.5% Indels |

Commands used:
```bash
#Pre-filtered
#SNPs
bcftools view -v snps fallglo_australis_trio_combined.vcf | grep -v "^#" | wc -l
10555287
#Indels
bcftools view -v indels fallglo_australis_trio_combined.vcf | grep -v "^#" | wc -l
2120645

#Post-filtered 
#SNPs
bcftools view -v snps fallglo_australis_trio_pass.vcf | grep -v "^#" | wc -l
8932763
#Indels
bcftools view -v indels fallglo_australis_trio_pass.vcf | grep -v "^#" | wc -l
1891892

#Mendelian filtered
#SNPs
bcftools view -v snps filtered_trio_with_header.vcf | grep -v "^#" | wc -l
4666454
#Indels
bcftools view -v indels filtered_trio_with_header.vcf | grep -v "^#" | wc -l
```
Wow! Mendelian filtering removed almost half of the SNPs and over half of the Indels!



### DeepVariant

Okay now for the scary part, getting Deepvariant to work. It's actually not that hard! However, due to time constants and lack of knowing exactly how, I'm going to use the default model for both deepvariant and deeptrio and compare them with my truth set I just generated. Running these is actually pretty easy!

Code for deepvariant and deeptrio:
I'm using singularity to run these.
```bash
singularity pull docker://google/deepvariant-lateset
singularity pull docker://google/deepvariant:deeptrio-latest
``` 

Deepvariant:
```bash
#!/bin/bash

# Variables
REFERENCE="/pickett_sphinx/projects/psisler/deepvariant/test_set/data/fortune_primary_v1.4.0.fasta"
BAM_FILE="/pickett_sphinx/projects/psisler/deepvariant/test_set/data/cut_F1_41_02_combined_1.fq_sorted.bam"
OUTPUT_DIR="/pickett_sphinx/projects/psisler/deepvariant/test_set/output"
VCF_OUTPUT="$OUTPUT_DIR/output.vcf"
GVCF_OUTPUT="$OUTPUT_DIR/output.g.vcf.gz"
NUM_THREADS=30

# Path to SIF image
SIF_IMAGE="/home/psisler/singularity/deepvariant_latest.sif"

# Run DeepVariant using Singularity
singularity exec --bind \
    /pickett_sphinx/projects/psisler/deepvariant/test_set/data:/pickett_sphinx/projects/psisler/deepvariant/test_set/data \
    --bind /pickett_sphinx/projects/psisler/deepvariant/test_set/output:/pickett_sphinx/projects/psisler/deepvariant/test_set/output \
    "$SIF_IMAGE" \
    /opt/deepvariant/bin/run_deepvariant \
    --model_type=WGS \
    --ref="$REFERENCE" \
    --reads="$BAM_FILE" \
    --output_vcf="$VCF_OUTPUT" \
    --output_gvcf="$GVCF_OUTPUT" \
    --num_shards="$NUM_THREADS"
```

This will output a few files:
```bash
output.visual_report.html
output.g.vcf.gz.tbi
output.g.vcf.gz
output.vcf
```

Next, deeptrio

### Deeptrio
```bash 
#!/bin/bash

singularity exec --bind \
        /pickett_sphinx/projects/psisler/deepvariant/deeptrio/input:/input \
        --bind /pickett_sphinx/projects/psisler/deepvariant/deeptrio/output:/output \
        /home/psisler/singularity/deepvariant_deeptrio-latest.sif \
        /opt/deepvariant/bin/deeptrio/run_deeptrio \
        --model_type=WGS \
        --ref=/input/fortune_primary_v1.4.0.fasta \
        --reads_child=/input/cut_F1_41_02_combined_1.fq_sorted.bam \
        --reads_parent1=/input/cut_Prnt_Fallglo_combined_1.fq_sorted.bam \
        --reads_parent2=/input/cut_Prnt_MAuslis_CKDN240009436-1A_2277LMLT4_L8_1.fq_sorted.bam \
        --output_vcf_child /output/cut_F1_41_02.output.vcf.gz \
        --output_vcf_parent1 /output/cut_Prnt_Fallglo.output.vcf.gz \
        --output_vcf_parent2 /output/cut_Prnt_MAuslis.output.vcf.gz \
        --sample_name_child 'cut_F1_41_02' \
        --sample_name_parent1 'cut_Prnt_Fallglo' \
        --sample_name_parent2 'cut_Prnt_MAuslis' \
        --num_shards 40 \
        --intermediate_results_dir /output/intermediate_results_dir \
        --output_gvcf_child /output/cut_F1_41_02.g.vcf.gz \
        --output_gvcf_parent1 /output/cut_Prnt_Fallglo.g.vcf.gz \
        --output_gvcf_parent2 /output/cut_Prnt_MAuslis.g.vcf.gz
```

This will output a bunch of files, vcfs and gvcfs for the child and the parents.

Since I'm only looking at the child, I'm just going to vcf files that correspond to that. Since my GATK output includes the parents, I'm going to make a new file that only has the child (cut_F1_41_02_combined_1.fq is the child file):
```bash
bcftools view -s cut_F1_41_02_combined_1.fq -Oz -o filtered_child.vcf.gz filtered_trio_with_header.vcf.gz
```

### Compare

So now I have three files I'm working with:
GATK_child.vcf
deepvariant_child.vcf
deeptrio_child.vcf

Now we have to make sure the headers are the same and normalize them so that they are consistent with each other.
```bash
# Normalize vcf files and reheader
bcftools reheader -s reheader.txt -o standardized_truth.vcf.gz child_truth_set.vcf.gz
bcftools norm -f ../data/fortune_primary_v1.4.0.fasta -Oz -o normalized_truth.vcf.gz standardized_truth.vcf.gz 
```

Great now that everything is consistent, we can now compare all the files together and we'll be using our good friend bcftools! First lets see how many variants are in each file. This will be done the same way as above:

```bash
# Total SNPs for DeepVariant
bcftools view -v snps normalized_deepvariant.vcf.gz | grep -v "^#" | wc -l
9300146

# Total Indels for DeepVariant
bcftools view -v indels normalized_deepvariant.vcf.gz | grep -v "^#" | wc -l
1206648

# Total Variants for DeepVariant
bcftools view -H normalized_deepvariant.vcf.gz | wc -l
10494907

# Total SNPs for DeepTrio
bcftools view -v snps normalized_deeptrio.vcf.gz | grep -v "^#" | wc -l
10746517

# Total Indels for DeepTrio
bcftools view -v indels normalized_deeptrio.vcf.gz | grep -v "^#" | wc -l
1295587

# Total Variants for DeepTrio
bcftools view -H normalized_deeptrio.vcf.gz | wc -l
12028910
```

|                  | SNPs       | Indels    | Total      |
| ---------------- | ---------- | --------- | ---------- |
| Deepvariant      | 9,300,146  | 1,206,648 | 10,494,907 |
| Deeptrio         | 10,746,517 | 1,295,587 | 12,028,910 |
| GATK + Filtering | 4,666,454  | 690,361   | 5,356,815  |


Bcftools as a isec function, meaning we can get the intersection of these files and see what variants are unique or shared across them. I am opting for a pairwise comparison, comparing just two of the files instead of all three.

```bash
#Pair wise comparison
bcftools isec -p deeptrio_vs_deepvariant \ 
    normalized_deeptrio.vcf.gz \ 
    normalized_deepvariant.vcf.gz
bcftools isec -p deeptrio_vs_truth \
    normalized_deeptrio.vcf.gz \
    normalized_truth.vcf.gz
bcftools isec -p deepvariant_vs_truth \ 
    normalized_deepvariant.vcf.gz \ 
    normalized_truth.vcf.gz
```

This will produce a few files, e.x.:
```
Using the following file names:
deeptrio_vs_truth/0000.vcf      for records private to normalized_deeptrio.vcf.gz
deeptrio_vs_truth/0001.vcf      for records private to normalized_truth.vcf.gz
deeptrio_vs_truth/0002.vcf      for records from normalized_deeptrio.vcf.gz shared by both normalized_deeptrio.vcf.gz normalized_truth.vcf.gz
deeptrio_vs_truth/0003.vcf      for records from normalized_truth.vcf.gz shared by both normalized_deeptrio.vcf.gz normalized_truth.vcf.gz
```

Nice! Now using bcftools, we can get the total number of variants unique to each and that are shared, and make a cool venn diagram!

```python
from matplotlib_venn import venn2
import matplotlib.pyplot as plt

# Venn Diagram 1: DeepTrio vs. Truth Set
plt.figure(figsize=(6, 6))
venn = venn2(
    subsets=(8303514, 1631419, 3725396),  # Unique to DeepTrio, Unique to Truth Set, Shared
    set_labels=('DeepTrio', 'Truth Set')
)
plt.title("DeepTrio vs. Truth Set")
plt.savefig("venn_deeptrio_vs_truth.png", dpi=300, bbox_inches="tight")
plt.show()

# Venn Diagram 2: DeepVariant vs. Truth Set
plt.figure(figsize=(6, 6))
venn = venn2(
    subsets=(6939495, 1801403, 3555412),  # Unique to DeepVariant, Unique to Truth Set, Shared
    set_labels=('DeepVariant', 'Truth Set')
)
plt.title("DeepVariant vs. Truth Set")
plt.savefig("venn_deepvariant_vs_truth.png", dpi=300, bbox_inches="tight")
plt.show()

# Venn Diagram 3: DeepTrio vs. DeepVariant
plt.figure(figsize=(6, 6))
venn = venn2(
    subsets=(1628484, 94481, 10400426),  # Unique to DeepTrio, Unique to DeepVariant, Shared
    set_labels=('DeepTrio', 'DeepVariant')
)
plt.title("DeepTrio vs. DeepVariant")
plt.savefig("venn_deeptrio_vs_deepvariant_corrected.png", dpi=300, bbox_inches="tight")
plt.show()
```
![image](https://github.com/user-attachments/assets/cb86e1d8-3bdc-498d-b824-869321ee1f78)
![image](https://github.com/user-attachments/assets/0b7d6b78-2cba-4d3e-9310-a6cd8e7bf0f1)
![image](https://github.com/user-attachments/assets/3d13e0c4-b624-47d1-a793-83bc53e1058d)



Additionally, we can calculate F1, presicion, and recall of deepvariant and deeptrio based of our GATK truth set:

Precision=(True Positive )/(True Positive+False Positive)

Recall=(True Positive )/(True Positive+False Negative)

F1=2∗(Precision∗Recall)/(Precision+Recall)


```python
import matplotlib.pyplot as plt
import numpy as np

# Data
metrics = ['Precision', 'Recall', 'F1-Score']
deeptrio = [30.9, 69.5, 42.9]  # metrics for DeepTrio
deepvariant = [33.9, 66.4, 44.9]  # metrics for DeepVariant

x = np.arange(len(metrics))  
width = 0.35  

fig, ax = plt.subplots()
bars1 = ax.bar(x - width/2, deeptrio, width, label='DeepTrio')
bars2 = ax.bar(x + width/2, deepvariant, width, label='DeepVariant')

ax.set_ylim(0, 100)  

# Add some text
ax.set_xlabel('Metrics')
ax.set_ylabel('Percentage (%)')
ax.set_title('Precision, Recall, and F1-Score Comparison')
ax.set_xticks(x)
ax.set_xticklabels(metrics)
ax.legend()

# Add values on top of bars
for bars in [bars1, bars2]:
    ax.bar_label(bars, fmt='%.1f', padding=3)

fig.tight_layout()

# Save 
plt.savefig("updated_metrics_comparison_bar_chart.png", dpi=300, bbox_inches="tight")
plt.show()
```
![image](https://github.com/user-attachments/assets/86c396ab-ca17-4c50-a3d5-53ffc5405b06)
