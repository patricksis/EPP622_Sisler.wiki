## SNP and Indel analysis 

### Raw reads and genome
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