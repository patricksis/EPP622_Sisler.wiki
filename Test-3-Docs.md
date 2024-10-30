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
#SBATCH -t 16:00:00
#SBATCH --mem=192G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=psisler@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate flye

flye \
        --nano-raw ../../raw_data/microcitrus_australasica_nanopore.4.fastq \
        --out-dir /lustre/isaac/proj/UTK0318/test3/analysis/psisler/m_australasica/analysis/1_flye
```
### Assembly Stats
Install BBmap and 
```bash
conda create -n bbmap bioconda::bbmap
```
```Bash
stats.sh draft_assembly.fasta > draft_assembly.stats

```


## Structural Variant calling