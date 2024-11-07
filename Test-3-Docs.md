## Genome Assembly
### Data 
Data for this assembly can be found here:
```bash
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/raw_data
```
And the analysis can be found here:
```bash
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/analysis
```

Let's count the number of reads for our input file. This can be down several ways:

```bash
echo $(cat microcitrus_australasica_nanopore.4.fastq | wc -l)/4 | bc
253650
```
We can also look at our fastqc output:

<img width="680" alt="Screenshot 2024-11-04 at 8 19 56 PM" src="https://github.com/user-attachments/assets/d87b34d7-ddd1-4431-a1c1-c08dd9ca1dd7">

Nice! We got the same number, 253650!

### Flye
Install Flye via conda:
```bash
conda create -n flye bioconda::flye
```
Run Flye:
```bash
#!/bin/bash
#SBATCH -J flye
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH -A ISAAC-UTK0318
#SBATCH -p campus
#SBATCH -q campus
#SBATCH -t 2:00:00
#SBATCH --mem=192G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate flye

flye \
        --nano-raw ../../raw_data/microcitrus_australasica_nanopore.4.fastq \
        --iterations 4 \
        --threads 48 \
        --out-dir /lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/analysis/1_flye
```
### Assembly Stats
#### BBmap
Install BBmap
```bash
conda create -n bbmap bioconda::bbmap
```
Use stats.sh to get assembly stats 
```Bash
stats.sh assembly.fasta > assembly.stats
```

| BBmap stats                         |                        |
| ----------------------------------- | ---------------------- |
| Main genome scaffold total          | 635                    |
| Main genome contig total            | 637                    |
| Main genome scaffold sequence total | 35.206 MB              |
| Main genome contig sequence total   | 35.205 MB  (0.001% gap)|
| Main genome scaffold N/L50          | 29/271.964 KB          |
| Main genome contig N/L50            | 29/251.353 KB          |
| Main genome scaffold N/L90          | 207/24.097 KB          |
| Main genome contig N/L90            | 209/24.097 KB          |
| Max scaffold length                 | 2.308 MB               |
| Max contig length                   | 2.308 MB               |
| Number of scaffolds > 50 KB         | 135                    |
| % main genome in scaffolds > 50 KB  | 82.76%                 |

#### Compleasm

Install via conda
```bash
conda create -n compleasm bioconda::compleasm
```
Job script for compleasm. I used the autolineage option and got two outputs; one being Eukaryota and the other Eudicots.

```bash
#!/bin/bash
#SBATCH -J compleasm
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH -A ISAAC-UTK0318
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm
compleasm download eudicots
compleasm \
                run \
                -a assembly.fasta \
                -o flye_assembly.compleasm \
                -t 10 \
                --autolineage
```

| Lineage: Eukaryota     |              | Lineage: Eudicots      |               |
| ---------------------- | ------------ | ---------------------- | ------------- |
| Single-copy            | 13.73% (35)  | Single-copy            | 11.39% (265)  |
| Duplicated             | 0.39% (1)    | Duplicated             | 0.47% (11)    |
| Fragmented             | 0.78% (2)    | Fragmented             | 0.34% (8)     |
| Incomplete             | 0.00% (0)    | Incomplete             | 0.00% (0)     |
| Missing                | 85.10% (217) | Missing                | 87.79% (2042) |
| Total number of BUSCOs | 255          | Total number of BUSCOs | 2326          |

We can see from both outputs (BBmap and compleasm) that this assembly isn't the best. We have a majority of missing BUSCOs for both lineages (85.10% and 87.79%) and only 13.73% and 11.39% being single-copy BUSCOs. Additionally, the BBmap results show many small scaffolds, only 82.76% are > 50KB and our N50 is only 29 (271.964 KB) scaffolds, which is fairly low suggesting some fragmentation.  


#### Visualization with Bandage

![graph_test3](https://github.com/user-attachments/assets/94685150-408f-4b47-b394-90f3cf62df15)




## Structural Variant calling
### Data 
Raw data and index files (note index files were provided from a previous cuteSV analysis):
```bash
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/dogwood/raw_data
```

Analysis folder:
```bash
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/dogwood/analysis
```

### Minimap2 
Here, we will align our reads to chromosome 11 of the dogwood genome. 
```bash
conda create -n minimap2 bioconda::minimap2
```

```bash
#!/bin/bash
#SBATCH -J minimap2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH -A ISAAC-UTK0318
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate minimap2

minimap2 -ax map-hifi -t 47 ../../raw_data/AppSpring_1.0.0_Hap1.Chr11.mmi ../../raw_data/CherBrave_Run1_m64310e_211208_183918.fastq.gz > CherBrave_Run1.sam
```

### Convert sam to bam and index using samtools

```bash
#!/bin/bash
#SBATCH -J samtools
#SBATCH --nodes=1
#SBATCH --cpus-per-task=7
#SBATCH -A ISAAC-UTK0318
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 00:30:00
#SBATCH --mem=28G
#SBATCH --mail-type=END
#SBATCH --mail-user=psisler@vols.utk.edu

module load samtools
samtools sort -m 4G -@ 6 -o CherBrave_Run1.bam CherBrave_Run1.sam
samtools flagstat CherBrave_Run1.bam > CherBrave_Run1.stats
samtools index -@ 6 CherBrave_Run1.bam
```
### Sniffles
Now that we have our aligned bam file, we can call SVs using sniffles. 

Install:
```bash
conda create -n sniffles bioconda::sniffles
```

```bash
#!/bin/bash
#SBATCH -J sniffles 
#SBATCH --nodes=1
#SBATCH --cpus-per-task=11
#SBATCH -A ISAAC-UTK0318
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate sniffles

sniffles --input ../1_minimap/CherBrave_Run1.bam --vcf ./CherBrave.vcf --reference ../../raw_data/AppSpring_1.0.0_Hap1.Chr11.fasta --threads 10
```
In order to get stats for our vcf file, SURVIVOR will be used
```bash
conda install survivor
```
```bash
SURVIVOR stats CherBrave.vcf -1 -1 -1 CherBrave.vcf.statsv
```
#### SVs Stats 
##### Sniffles 
| Length       | Deletions  | Duplications | Inversion | Insertions | Translocations | Unknown |
| ------------ | ---------  | ------------ | --------- | ---------- | -------------- | ------- |
| 0-50bp       | 0          | 0            | 0         | 0          | 0              | 0       |
| 50-100bp     | 7,719      | 0            | 0         | 6,482      | 0              | 0       |
| 100-1000bp   | 7,108      | 12           | 15        | 7,141      | 0              | 0       |
| 1000-10000bp | 2,087      | 35           | 30        | 9,608      | 0              | 0       |
| 10000+bp     | 640        | 423          | 1,723     | 1,344      | 0              | 0       |
| Total        | 17,554     | 470          | 1,768     | 24,575     | 0              | 0       |

CuteSV was previously run on the same data during our in class labs. So we can compare the two callers and see how they are different.
```bash
SURVIVOR stats CherBrave_Run1.gt.vcf -1 -1 -1 CherBrave_Run1.gt.vcf.stats
```

##### CuteSV
| Length       | Deletions  | Duplications | Inversion | Insertions  | Translocations | Unknown |
| ------------ | ---------  | ------------ | --------- | ----------  | -------------- | ------- |
| 0-50bp       | 5,059      | 1            | 2         | 5,056       | 0              | 0       |
| 50-100bp     | 4,263      | 1            | 1         | 3,950       | 0              | 0       |
| 100-1000bp   | 6,512      | 65           | 43        | 4,803       | 0              | 0       |
| 1000-10000bp | 3,484      | 243          | 79        | 3,832       | 0              | 0       |
| 10000+bp     | 594        | 79           | 37        | 35          | 0              | 0       |
| Total        | 19,912     | 389          | 162       | 17,676      | 0              | 0       |


Here we can see how these two callers identify SVs. CuteSV seems to be better at recognizing smaller (0-50bp) insertions and deletions, sniffles did not identify any in this catagory. And on the flip side, sniffles is better at identifying larger (10000+bp) SVs. No translocations and Unknowns were identified by either caller. Sniffles identifies vastly more inversions than CuteSV 