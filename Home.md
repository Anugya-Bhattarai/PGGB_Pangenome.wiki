# Graph-Based Pangenomics Lab Notebook Wiki

Your Name: ANUGYA BHATTARAI

Server: ISAAC-NG

Repository URL: [INSERT_GITHUB_WIKI_URL]

## Biological Background & Data Overview

- **Organism & Genetic System:** North American ash trees (*Fraxinus* spp.; dioecious, ZW sex-determination system where females are heterogametic ZW and males are homogametic ZZ; sex-determining locus is hemizygous/insertion-linked and has translocated across chromosomes from an ancestral Chromosome 3 location)
- **Objective:** Evaluate structural changes in the *Fraxinus* sex-determining locus across haplotypes/species by comparing a locus-level pangenome graph built with **PGGB** and visualized with **ODGI** against linear genome alignments in **Persephone**
- **Source Data Directory:** `/lustre/isaac24/proj/UTK0505/test4_pangenome_data`
- **Working Analysis Directory:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data`
- **Container Image:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/pggb_0.7.4--h9ee0642_0.sif` (`pggb v0.7.4`)
- **Input Locus FASTA Files (`n = 4`):**
  - `[INSERT_FASTA_1_FILENAME]`
  - `[INSERT_FASTA_2_FILENAME]`
  - `[INSERT_FASTA_3_FILENAME]`
  - `[INSERT_FASTA_4_FILENAME]`

## Setup & Input Preparation

Copy locus FASTA files from the shared project directory into the working directory, concatenate them into a single multi-FASTA, and index with `samtools`.

```bash
# Navigate to working directory and copy input FASTA files
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data
cp /lustre/isaac24/proj/UTK0505/test4_pangenome_data/*.fasta .

# Create script to concatenate and index FASTA inputs
nano combine_fastas.sh
```

In `combine_fastas.sh`:

```bash
#!/bin/bash
module load samtools

cat *fasta > pggb_input.fasta
samtools faidx pggb_input.fasta
```

Run script and inspect sequence lengths:

```bash
bash combine_fastas.sh
cat pggb_input.fasta.fai
```

### Results

- **Concatenated multi-FASTA path:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/pggb_input.fasta`
- **FASTA index path:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/pggb_input.fasta.fai`

| Sequence / Haplotype Header | Sequence Length (bp) |
| --- | --- |
| `[INSERT_SEQ_1_ID]` | `[INSERT_SEQ_1_LEN]` |
| `[INSERT_SEQ_2_ID]` | `[INSERT_SEQ_2_LEN]` |
| `[INSERT_SEQ_3_ID]` | `[INSERT_SEQ_3_LEN]` |
| `[INSERT_SEQ_4_ID]` | `[INSERT_SEQ_4_LEN]` |

## Part 1: Pangenome Graph Construction & Parameter Sweep (PGGB)

In `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data`:

```bash
mkdir -p outfiles
nano 03_run_pggb.sh
```

In `03_run_pggb.sh`:

```bash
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

# Avoid conflict between `which` commands inside container
unset -f which

# Parameter sweep lists
P=(25 75 90)
K=(75 51 25 100)
S=(5000 1000)
B=(25000 5000)

for p in ${P[@]}; do
    for k in ${K[@]}; do
        for s in ${S[@]}; do
            for b in ${B[@]}; do
                echo "Running with parameters: -p $p, -s $s, -k $k, -l $b"
                apptainer exec -e \
                    -B /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data \
                    /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/pggb_0.7.4--h9ee0642_0.sif \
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

Submit job and transfer outputs to local workstation:

```bash
sbatch 03_run_pggb.sh

scp -O -r "abhatt18@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT*" /home/anugya/Downloads/
```

### Results

*(Replace `<HASH>` with the actual hash string in your filenames, e.g., `pggb_input.fasta.bf3285f.417fcdf.e423415.smooth.final`)*

| Parameter Set (`p_s_k_b`) | Output Directory | Final GFA & ODGI Graph Paths | MultiQC Report Path |
| --- | --- | --- | --- |
| **`p90_s5000_k51_b25000` (Default)** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k51_b25000/` | `.../PGGB_OUT_p90_s5000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s5000_k51_b25000/multiqc_report.html` |
| **`p90_s5000_k75_b25000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k75_b25000/` | `.../PGGB_OUT_p90_s5000_k75_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s5000_k75_b25000/multiqc_report.html` |
| **`p90_s5000_k75_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k75_b5000/` | `.../PGGB_OUT_p90_s5000_k75_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s5000_k75_b5000/multiqc_report.html` |
| **`p90_s1000_k51_b25000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k51_b25000/` | `.../PGGB_OUT_p90_s1000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k51_b25000/multiqc_report.html` |
| **`p90_s1000_k51_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k51_b5000/` | `.../PGGB_OUT_p90_s1000_k51_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k51_b5000/multiqc_report.html` |
| **`p90_s1000_k75_b25000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k75_b25000/` | `.../PGGB_OUT_p90_s1000_k75_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k75_b25000/multiqc_report.html` |
| **`p90_s1000_k75_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k75_b5000/` | `.../PGGB_OUT_p90_s1000_k75_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k75_b5000/multiqc_report.html` |
| **`p90_s1000_k25_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k25_b5000/` | `.../PGGB_OUT_p90_s1000_k25_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k25_b5000/multiqc_report.html` |
| **`p90_s1000_k100_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k100_b5000/` | `.../PGGB_OUT_p90_s1000_k100_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p90_s1000_k100_b5000/multiqc_report.html` |
| **`p75_s5000_k75_b25000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p75_s5000_k75_b25000/` | `.../PGGB_OUT_p75_s5000_k75_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p75_s5000_k75_b25000/multiqc_report.html` |
| **`p75_s5000_k75_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p75_s5000_k75_b5000/` | `.../PGGB_OUT_p75_s5000_k75_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p75_s5000_k75_b5000/multiqc_report.html` |
| **`p75_s5000_k51_b25000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p75_s5000_k51_b25000/` | `.../PGGB_OUT_p75_s5000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p75_s5000_k51_b25000/multiqc_report.html` |
| **`p75_s5000_k51_b5000`** | `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p75_s5000_k51_b5000/` | `.../PGGB_OUT_p75_s5000_k51_b5000/pggb_input.fasta.<HASH>.smooth.final.gfa` (`*.og`) | `.../PGGB_OUT_p75_s5000_k51_b5000/multiqc_report.html` |

## Part 2: ODGI Graph Statistics & Visualizations

Extract graph length, node count, and edge count across all PGGB parameter combinations:

```bash
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data
grep -E "^(length|nodes|edges):" PGGB_OUT_*/*.stats.yaml
```

### Quantitative Graph Statistics Comparison

| Parameter Set (`-p`, `-s`, `-k`, `-l`) | Graph Length (bp) | Nodes | Edges | 2D Graph Topology Summary |
| --- | --- | --- | --- | --- |
| **`p90_s5000_k51_b25000` (Default)** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Clean linear backbone with 1 large central structural bubble |
| **`p90_s5000_k75_b25000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Clean linear backbone with 1 large central loop/bubble |
| **`p90_s5000_k75_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Tangled multi-loop hairball with dense crossing edges |
| **`p90_s1000_k51_b25000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Mostly linear backbone with small localized loops |
| **`p90_s1000_k51_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Highly tangled hairball with extensive internal crossings |
| **`p90_s1000_k75_b25000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Mostly linear with minor localized bubbles |
| **`p90_s1000_k75_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Elongated multi-strand tangle with parallel loops |
| **`p90_s1000_k25_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Compact, tightly knotted hairball (low k-mer specificity) |
| **`p90_s1000_k100_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Stretched, simplified tangle (high k-mer specificity pruned noise) |
| **`p75_s5000_k75_b25000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Linear backbone with 1 major bubble and minor internal crossings |
| **`p75_s5000_k75_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Dense diagonal hairball with many overlapping loops |
| **`p75_s5000_k51_b25000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Linear backbone with 1 major bubble and few internal chords |
| **`p75_s5000_k51_b5000`** | `[INSERT_BP]` | `[INSERT_NODES]` | `[INSERT_EDGES]` | Complex multi-loop hairball |

### 1D and 2D ODGI Visualizations

#### Baseline Default (`-p 90 -s 5000 -k 51 -l 25000`)
- **2D Layout PNG:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`
- **1D Viz PNG:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.og.viz_multiqc.png`

![p90_s5000_k51_b25000_2D]([INSERT_IMAGE_URL])
![p90_s5000_k51_b25000_1D]([INSERT_IMAGE_URL])

#### Block Length Contrast (`-l 5000` vs. `-l 25000` at `-p 90 -s 5000 -k 75`)
- **2D Layout PNG (`-l 5000`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k75_b5000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`
- **2D Layout PNG (`-l 25000`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s5000_k75_b25000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`

![p90_s5000_k75_b5000_2D]([INSERT_IMAGE_URL])
![p90_s5000_k75_b25000_2D]([INSERT_IMAGE_URL])

#### K-mer Size Contrast (`-k 25` vs. `-k 51` vs. `-k 100` at `-p 90 -s 1000 -l 5000`)
- **2D Layout PNG (`-k 25`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k25_b5000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`
- **2D Layout PNG (`-k 51`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k51_b5000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`
- **2D Layout PNG (`-k 100`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p90_s1000_k100_b5000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`

![p90_s1000_k25_b5000_2D]([INSERT_IMAGE_URL])
![p90_s1000_k51_b5000_2D]([INSERT_IMAGE_URL])
![p90_s1000_k100_b5000_2D]([INSERT_IMAGE_URL])

#### Mapping Identity Contrast (`-p 75` vs. `-p 90` at `-s 5000 -k 51 -l 25000`)
- **2D Layout PNG (`-p 75`):** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/PGGB_OUT_p75_s5000_k51_b25000/pggb_input.fasta.<HASH>.smooth.final.og.lay.draw_multiqc.png`

![p75_s5000_k51_b25000_2D]([INSERT_IMAGE_URL])

### Parameter Sweep Observations

- **Qualitative Graph Structure:**
  - Minimum block length (`-l`) has the most dramatic effect on topology: `-l 5000` produces tangled "hairballs" with numerous long-range crossing edges, whereas `-l 25000` collapses repetitive noise into a clean linear backbone with 1–2 major structural bubbles representing the diverged ZW sex-determining locus.
  - Reducing segment length (`-s 5000` to `-s 1000`) increases sensitivity to local rearrangements, adding smaller secondary loops even when `-l 25000` is used.
  - Increasing Mash k-mer size (`-k 25` $\rightarrow$ `51` $\rightarrow$ `75` $\rightarrow$ `100`) under `-l 5000` progressively untangles the graph by requiring longer exact seeds and pruning spurious repeat cross-alignments.
- **Quantitative Trends (Base Pairs, Nodes, Edges):**
  - `[INSERT_OBSERVATION_FROM_STATS_YAML: e.g., Under -l 5000, node count increases from X to Y and edge count increases from A to B because repetitive sequences are split into many short, highly connected nodes, while total unique graph bp decreases slightly due to repeat collapse.]`
- **Graph Complexity vs. Biological Information:**
  - Permissive thresholds (`-l 5000`, `-k 25`, `-p 75`) maximize alignment sensitivity but obscure true locus-level structural variants inside transposable element (TE) tangles. Default parameters (`p90_s5000_k51_b25000`) filter out short repetitive homologies while preserving true biological divergence as interpretable bubbles.

## Part 3: Linear Sequence Alignments (Persephone)

Index individual assembly FASTA files on ISAAC-NG and transfer them to local desktop for upload into Persephone (`https://persephonesoft.com/free-web-version-persephone/`):

```bash
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data
module load samtools

for f in *.fasta; do
    if [[ "$f" != "pggb_input.fasta" ]]; then
        samtools faidx "$f"
    fi
done

# Transfer indexed FASTAs to local workstation
scp -O "abhatt18@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/*.fasta*" /home/anugya/Downloads/persephone_inputs/
```

### Results

- **Local Persephone Input Files:**
  - `/home/anugya/Downloads/persephone_inputs/[INSERT_FASTA_1_FILENAME]` (and `.fai`)
  - `/home/anugya/Downloads/persephone_inputs/[INSERT_FASTA_2_FILENAME]` (and `.fai`)
  - `/home/anugya/Downloads/persephone_inputs/[INSERT_FASTA_3_FILENAME]` (and `.fai`)
  - `/home/anugya/Downloads/persephone_inputs/[INSERT_FASTA_4_FILENAME]` (and `.fai`)

### Documented Structural Variants (Minimap2 in Persephone)

![Persephone_Minimap2_Alignments]([INSERT_PERSEPHONE_SCREENSHOT_URL])

- **Structural Variant 1 — Large Presence/Absence Variation (PAV) / Hemizygous Insertion (`[INSERT_COORDINATES_AND_TRACKS]`):**
  - **Observation:** `[INSERT_OBSERVATION: e.g., A ~X kb segment present in Haplotype A has no corresponding Minimap2 alignment in Haplotype B, flanked by collinear syntenic regions.]`
  - **Biological Interpretation:** `[INSERT_INTERPRETATION: e.g., Consistent with the female-specific W-linked sex-determining insertion present in single copy in ZW females and absent in ZZ males.]`
- **Structural Variant 2 — Inversion (`[INSERT_COORDINATES_AND_TRACKS]`):**
  - **Observation:** `[INSERT_OBSERVATION: e.g., Crossing ("X-shaped") Minimap2 alignment ribbons across a ~X kb interval indicating reversed sequence orientation between haplotypes.]`
  - **Biological Interpretation:** `[INSERT_INTERPRETATION: e.g., Chromosomal inversions suppress homologous recombination between Z and W haplotypes, maintaining linkage of sex-determining alleles.]`
- **Structural Variant 3 — Inter-chromosomal Translocation / Dispersed Duplication (`[INSERT_COORDINATES_AND_TRACKS]`):**
  - **Observation:** `[INSERT_OBSERVATION: e.g., Homologous blocks of the sex-determining locus align to non-homologous chromosomes/scaffolds across species while flanking regions stay on ancestral Chr 3.]`
  - **Biological Interpretation:** `[INSERT_INTERPRETATION: e.g., Reflects translocation of the sex-determining cassette from its ancestral Chromosome 3 position to a different chromosome.]`

## Directory Structure

From `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data`:

```text
/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data
├── 03_run_pggb.sh
├── combine_fastas.sh
├── outfiles
│   ├── pggb_<JOBID>.err
│   └── pggb_<JOBID>.out
├── pggb_0.7.4--h9ee0642_0.sif
├── pggb_input.fasta
├── pggb_input.fasta.fai
├── PGGB_OUT_p75_s5000_k51_b25000
├── PGGB_OUT_p75_s5000_k51_b5000
├── PGGB_OUT_p75_s5000_k75_b25000
├── PGGB_OUT_p75_s5000_k75_b5000
├── PGGB_OUT_p90_s1000_k100_b5000
├── PGGB_OUT_p90_s1000_k25_b5000
├── PGGB_OUT_p90_s1000_k51_b25000
├── PGGB_OUT_p90_s1000_k51_b5000
├── PGGB_OUT_p90_s1000_k75_b25000
├── PGGB_OUT_p90_s1000_k75_b5000
├── PGGB_OUT_p90_s5000_k51_b25000
├── PGGB_OUT_p90_s5000_k75_b25000
└── PGGB_OUT_p90_s5000_k75_b5000
```

## Part 4: Reflection

> Pangenomes are sometimes advertised as a panacea for solving reference bias. But