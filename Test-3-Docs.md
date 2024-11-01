## Genome Assembly
### Data 
Data for this assembly can be found here:
```bash
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/raw_data
```
And the analysis can be found here:
```
/lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/analysis
```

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
#SBATCH -t 24:00:00
#SBATCH --mem=192G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate flye

flye \
        --nano-raw ../../raw_data/microcitrus_australasica_nanopore.4.fastq \
        --iterations 4 \
        --threads 48 \
        --out-dir /lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/analysis/1b_flye
```
### Assembly Stats
#### BBmap
Install BBmap and 
```bash
conda create -n bbmap bioconda::bbmap
```
```Bash
stats.sh assembly.fasta > assembly.stats
```

| Main genome scaffold total          | 653                    |
| ----------------------------------- | ---------------------- |
| Main genome contig total            | 657                    |
| Main genome scaffold sequence total | 35.553 MB              |
| Main genome contig sequence total   | 35.553 MB (0.001% gap) |
| Main genome scaffold N/L50          | 26/274.912 KB          |
| Main genome contig N/L50            | 28/271.26 KB           |
| Main genome scaffold N/L90          | 219/23.298 KB          |
| Main genome contig N/L90            | 223/23.298 KB          |
| Max scaffold length                 | 2.863 MB               |
| Max contig length                   | 2.863 MB               |
| Number of scaffolds > 50 KB         | 125                    |
| % main genome in scaffolds > 50 KB  | 81.01%                 |

#### Compleasm
```bash
conda create -n compleasm bioconda::compleasm
```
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


## Structural Variant calling