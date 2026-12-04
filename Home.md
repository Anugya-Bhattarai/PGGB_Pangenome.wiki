Welcome to the PGGB_Pangenome wiki!

```
cp /lustre/isaac24/proj/UTK0505/test4_pangenome_data .

```
```
nano combine_fastas.sh
```
```
module load samtools

cat *fasta > pggb_input.fasta
samtools faidx pggb_input.fasta
```
```
bash comnnine_fastas.sh
```
```
nano 03_run_pggb.sh
```
```
#!/bin/bash
#SBATCH --job-name=pggb
#SBATCH --nodes=1
#SBATCH --ntasks=20
#SBATCH --mem=150G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=3:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err

eval "$(conda shell.bash hook)"
conda activate apptainer

# This is necessary to avoid conflict between `which` commands.
unset -f which

## The follow three variable assignments show you how you create lists in bash.
# Percent Mapping Identity: default: 90 - looks for spot that are 90% or greater that are similar to each other: decide what is main path vs what is a node
# Example: P=(25 27), lower P = more diverse grap, shorter edges,but less complex nested variation(snarls) &  higher p = slightly more linear graph, smaller bubbles
P=(25 75 90)

# K-mer size- longer is more specific and shorter more sensitive (default = 51) #51,25
K=(75 51 51)

# Segment Length: size of sequence that is gettig aligned (raw chuncks of genome) (default:5000)
S=(5000 1000 1000)

# Block Length :  (default 5*segment length)
B=(25000 5000 5000)

for p in ${P[@]}; do
        for k in ${K[@]}; do
                for s in ${S[@]}; do
                        for b in ${B[@]}; do
                                echo "Running with paramters: -p $p, -s $s, -k $k, -l $b"
                                apptainer exec -e -B /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data /lustre/isaac24/proj/UTK0505/abhatt18/analyses/panenome/test4_pangenome_data/pggb_0.7.4--h9ee0642_0.sif \
                                  pggb \
                                        -i pggb_input.fasta \
                                        -o PGGB_OUT_p${p}_s${s}_k${k}_b${b} \
                                        -n 4 \
                                        -t 10 \
                                        -p $p \
                                        -s $s \
                                        -k $k \
                                        -l $b \
                                        -S \
                                        -m

                        done
                done
        done
done
```
```
scp -O -r "abhatt18@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT*" /home/anugya/Downloads/
```
