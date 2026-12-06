# Graph-Based Pangenomics Lab Notebook Wiki

Your Name: ANUGYA BHATTARAI

Server: ISAAC-NG

Repository URL: https://github.com/Anugya-Bhattarai/PGGB_Pangenome/wiki

## Biological Background & Data Overview

- **Organism & Genetic System:** North American ash trees (*Fraxinus* spp.; dioecious, ZW sex-determination system where females are heterogametic ZW and males are homogametic ZZ; sex-determining locus is hemizygous/insertion-linked and has translocated across chromosomes from an ancestral Chromosome 3 location)
- **Objective:** Evaluate structural changes in the *Fraxinus* sex-determining locus across haplotypes/species by comparing a locus-level pangenome graph built with **PGGB** and visualized with **ODGI** against linear genome alignments in **Persephone**
- **Source Data Directory:** `/lustre/isaac24/proj/UTK0505/test4_pangenome_data`
- **Working Analysis Directory:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data`
- **Container Image:** `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/pggb_0.7.4--h9ee0642_0.sif` (`pggb v0.7.4`)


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


## Part 2: ODGI Graph Statistics & Visualizations

Extract graph length, node count, and edge count across all PGGB parameter combinations:

```bash
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data
grep -E "^(length|nodes|edges):" PGGB_OUT_*/*.stats.yaml
```

### Quantitative Graph Statistics Comparison

| Parameter Set (`-p`, `-s`, `-k`, `-l`) | Final Graph Length (bp) | Total Nodes | Total Edges | 2D Graph Topology Summary |
| --- | --- | --- | --- | --- |
| **`p90_s5000_k51_b25000` (Default)** | `2,935,394` | `54,686` | `73,753` | Clean linear backbone with 1 large central structural bubble |
| **`p90_s5000_k75_b25000`** | `3,050,776` | `39,815` | `53,632` | Clean linear backbone with 1 large central loop/bubble |
| **`p90_s5000_k75_b5000`** | `2,995,201` | `43,826` | `59,038` | Tangled multi-loop hairball with dense crossing edges |
| **`p90_s1000_k51_b25000`** | `3,244,554` | `29,964` | `40,338` | Mostly linear backbone with small localized loops |
| **`p90_s1000_k51_b5000`** | `2,839,125` | `64,119` | `86,530` | Highly tangled hairball with extensive internal crossings |
| **`p90_s1000_k75_b25000`** | `3,289,272` | `24,273` | `32,680` | Mostly linear with minor localized bubbles |
| **`p90_s1000_k75_b5000`** | `2,994,183` | `45,046` | `60,707` | Elongated multi-strand tangle with parallel loops |
| **`p90_s1000_k25_b5000`** | `2,861,079` | `60,078` | `81,153` | Compact, tightly knotted hairball (low k-mer specificity) |
| **`p90_s1000_k100_b5000`** | `3,165,308` | `27,623` | `37,213` | Stretched, simplified tangle (high k-mer specificity pruned noise) |
| **`p75_s5000_k75_b25000`** | `3,021,325` | `43,003` | `57,945` | Linear backbone with 1 major bubble and minor internal crossings |
| **`p75_s5000_k75_b5000`** | `2,945,632` | `47,566` | `64,099` | Dense diagonal hairball with many overlapping loops |
| **`p75_s5000_k51_b25000`** | `2,895,089` | `60,443` | `81,521` | Linear backbone with 1 major bubble and few internal chords |
| **`p75_s5000_k51_b5000`** | `2,757,952` | `72,273` | `97,567` | Complex multi-loop hairball |


### Parameter Sweep Observations

- **Qualitative Graph Structure:**
  - Minimum block length (`-l`) has the most dramatic effect on topology: `-l 5000` produces tangled "hairballs" with numerous long-range crossing edges, whereas `-l 25000` collapses repetitive noise into a clean linear backbone with 1–2 major structural bubbles representing the diverged ZW sex-determining locus.
  - Reducing segment length (`-s 5000` to `-s 1000`) increases sensitivity to local rearrangements, adding smaller secondary loops even when `-l 25000` is used.
  - Increasing Mash k-mer size (`-k 25` $\rightarrow$ `51` $\rightarrow$ `75` $\rightarrow$ `100`) under `-l 5000` progressively untangles the graph by requiring longer exact seeds and pruning spurious repeat cross-alignments.

- **Graph Complexity vs. Biological Information:**
  - Permissive thresholds (`-l 5000`, `-k 25`, `-p 75`) maximize alignment sensitivity but obscure true locus-level structural variants inside transposable element (TE) tangles. Default parameters (`p90_s5000_k51_b25000`) filter out short repetitive homologies while preserving true biological divergence as interpretable bubbles.

## Part 3: Linear Sequence Alignments (Persephone)

# Transfer indexed FASTAs to local workstation

```
scp -O "abhatt18@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data/*.fasta*" /home/anugya/Downloads/persephone_inputs/
```

### Results

### Documented Structural Variants (Minimap2 in Persephone)

![Screenshot from 2026-12-06 17-13-52](https://github.com/user-attachments/assets/1505f57e-6236-4e0f-9ede-b6023946449b)


- **Tracks & SDR Coordinates Visualized:**
  - **Green Ash (*Fraxinus pennsylvanica*):** `GreenAsh_hap1_Chr17.fasta / Chr17` (`35,086,213 bp`); SDR track `25,432,000–26,405,000 bp` (`24` annotated features)
  - **White Ash (*Fraxinus americana*):** `WhiteAsh_hap1_Chr17.fasta / Chr17` (`36,267,714 bp`); SDR track `26,335,000–27,288,000 bp` (`22` annotated features)
  - **Carolina Ash (*Fraxinus caroliniana*):** `CarolinaAsh_hap1_Chr15.fasta / Chr15` (`~18.0 Mb`); SDR track `8,900,000–9,900,000 bp` (`19` annotated features)
  - **Oregon Ash (*Fraxinus latifolia*):** `OregonAsh_hap1_Chr08.fasta / Chr08` (`~22.3 Mb`); SDR track `12,591,000–14,271,000 bp` (`42` annotated features)

- **Structural Variant 1 — Inter-chromosomal Translocation & Chromosome Fission/Fusion (`Chr17` vs. `Chr15` vs. `Chr08`):**
  - **Observation:** Green Ash and White Ash retain the SDR on homologous `Chr17` (`~35.1–36.3 Mb`), whereas in Carolina Ash (`Chr15`, `~18.0 Mb`) and Oregon Ash (`Chr08`, `~22.3 Mb`), the SDR resides on completely different, much shorter chromosomes. Dense, overlapping red and blue alignment ribbons connect the entire ~36 Mb `Chr17` of White Ash into the ~18 Mb `Chr15` of Carolina Ash, and further shift across `Chr08` in Oregon Ash.
  - **Biological Interpretation:** Reflects evolutionary chromosome rearrangements alongside mobility of the *Fraxinus* sex-determining locus across non-homologous chromosomes from its ancestral position.

- **Structural Variant 2 — Large Chromosomal Inversions (`Chr17` vs. `Chr15` and `Chr15` vs. `Chr08`):**
  - **Observation:** Across every pairwise comparison—especially between White Ash `Chr17` and Carolina Ash `Chr15`, and between Carolina Ash `Chr15` and Oregon Ash `Chr08`—large bundles of red (inverted/reverse-complement) ribbons cross over blue (forward/collinear) ribbons in wide "X" patterns spanning megabase-scale intervals.
  - **Biological Interpretation:** Large-scale inversions rearrange synteny blocks between species and suppress homologous recombination around the sex-determining locus, locking sex-linked genes into a non-recombining haplotype.

- **Structural Variant 3 — SDR Expansion / Presence-Absence & Copy-Number Variation (`OregonAsh_hap1_Chr08: 12.59–14.27 Mb` vs. `GreenAsh / WhiteAsh / CarolinaAsh`):**
  - **Observation:** While the SDR spans `~0.95–1.00 Mb` with `19–24` annotated gene features in Green Ash (`973 kb`, `24` features), White Ash (`953 kb`, `22` features), and Carolina Ash (`1,000 kb`, `19` features), the Oregon Ash SDR expands to **`1.68 Mb`** (`12,591,000–14,271,000 bp`) and nearly doubles in gene/feature count to **`42` features**, accompanied by crisscrossing local ribbons (tandem/dispersed duplications and insertions) within the SDR window.
  - **Biological Interpretation:** Demonstrates rapid structural turnover, transposable element accumulation, and local gene duplication/insertion within the non-recombining sex-determining region across *Fraxinus* lineages.

## Directory Structure

From `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/pangenome/test4_pangenome_data`:

```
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

> **1. Pangenomes are sometimes advertised as a panacea for solving reference bias. But are they really? What do your parameter sweeps with PGGB tell you about complex kinds of variation, i.e., translocations between chromosomes.**

Pangenome graphs significantly reduce single-reference bias at the local scale, but our PGGB parameter sweep and Persephone whole-chromosome alignments demonstrate that they are far from a universal panacea—particularly when dealing with repeat-rich plant genomes and inter-chromosomal translocations. In a linear reference workflow, mapping reads from Oregon Ash (`Chr08`) or Carolina Ash (`Chr15`) onto a Green Ash (`Chr17`) reference results in unmapped reads, soft-clipping, or false variant calls across the ~1.68 Mb expanded sex-determining region (SDR) because divergent W-linked insertions and structural rearrangements lack collinear coordinates. By representing all four *Fraxinus* SDR haplotypes simultaneously in a sequence graph, PGGB captures shared syntenic sequence as a conserved backbone while encoding lineage-specific insertions, deletions, and inversions as bubbles. However, our parameter sweep revealed that whether those bubbles reflect true biological variation or computational artifacts depends heavily on alignment thresholds. 


> **2. What do you find confusing about pangenomes and the reference genomes used to build them?**

What I find most confusing about pangenomes and their underlying reference assemblies is the tension between assembly completeness, coordinate stability, and biological interpretability. Because a pangenome graph is only as accurate as the input assemblies used to construct it, any assembly errors, unpurged haplotigs, or misassembled repetitive regions in the source genomes get permanently baked into the graph as false structural bubbles or tangled loops. At the same time, unlike a linear reference genome where every base has a simple, universal chromosome-and-position coordinate (`Chr:Pos`), pangenome graphs replace linear coordinates with complex networks of nodes, edges, and overlapping paths. Translating downstream functional annotations, variant calls, and population-level allele frequencies back onto a multi-path graph—especially when the input assemblies have different chromosome numbers or translocated loci like *Fraxinus* `Chr17`, `Chr15`, and `Chr08`—remains conceptually and practically challenging.

> **3. In an ideal scenario, would a pangenome benefit your work? Why or why not?**

In an ideal scenario, a graph-based pangenome would substantially benefit my research on plant pathogen genomics and effector evolution (such as in *Plasmopara viticola*). Just as the *Fraxinus* sex-determining region undergoes rapid expansion (`0.95 Mb` to `1.68 Mb`), gene duplication (`19` to `42` features), and chromosomal translocation within repeat-rich genomic neighborhoods, filamentous plant pathogens house their virulence effectors inside dynamic, TE-rich compartments that evolve via presence/absence variation, copy-number expansion, and ectopic rearrangement[cite: 2]. Relying on a single linear reference genome blinds population studies to novel effector alleles that are absent from the reference isolate and introduces severe mapping bias in hyper-variable regions. A locus-level or chromosome-level pangenome graph built from haplotype-resolved long-read assemblies across diverse pathogen isolates would allow me to map population resequencing reads directly onto all known effector haplotypes simultaneously, track structural movement of effector clusters, and measure selection without reference bias. At the same time, this lab highlighted practical caveats I would need to manage: because pathogen genomes are heavily enriched in repetitive transposable elements, building an interpretable graph requires careful repeat-aware parameter tuning (such as setting `-l` above typical TE lengths and optimizing `-k` and `-p`) alongside well-curated, phased assemblies so that repetitive noise does not obscure true virulence variation.

> **4. Had you heard about pangenomes before this class? If so, how has your perspective on them shifted? What did you learn?**

Yes, I had heard about pangenomes and learned their theoretical concepts prior to this class. However, approaching pangenomes purely from theory gave me the impression that building one was a rigid, heavily complex coding task requiring massive computational power and runtime. After working through this lab, my perspective shifted completely: I realized that computational cost and workflow design depend directly on the biological question, the input data type, read length and assembly contiguity, what specific regions or taxa are being compared, and the scale of the graph being constructed. Rather than a single "one-size-fits-all" command, pangenome graph construction requires careful upfront planning and thoughtful parameter exploration. As demonstrated in our PGGB parameter sweep, graph topology is highly user-dependent—changing minimum block length (`-l`), segment length (`-s`), mapping identity (`-p`), or k-mer size (`-k`) can transform the exact same set of sequences from a tangled, repetitive hairball into a clean linear backbone with well-defined structural bubbles.

> **5. What do you find confusing about pangenomes? The field is young and rapidly evolving, so there are still many unsolved problems in this space (both technical and biological).**

From a technical standpoint, the most confusing aspect is parameter selection and validation—much of the workflow involves iterative tweaking, which raises the question of how to objectively determine whether a chosen graph topology represents the "correct" biological truth rather than an artifact of over-collapsing or over-splitting alignments, and where to draw the line on how much sequence variation to retain versus filter out. From a biological standpoint, it remains unclear whether every base-level and repetitive variant needs to be encoded in a graph to answer meaningful evolutionary questions, and why whole-genome pangenomes are emphasized when pairwise or multi-genome linear alignments (like Minimap2 in Persephone) already reveal large-scale structural variations such as the inter-chromosomal translocations and megabase inversions across *Fraxinus* `Chr17`, `Chr15`, and `Chr08`. Based on what we observed, pangenome graphs feel far more interpretable and biologically informative when applied at a targeted, locus-level scale rather than across entire repeat-rich plant chromosomes.

> **6. Given what you learned about haplotype-resolved genomes, does it matter if you use haplotype-resolved (2 phased haplotypes) or primary (unphased, single-haplotype assemblies) for building a pangenome? Why or why not?**

Using haplotype-resolved assemblies rather than unphased primary assemblies matters substantially when building a pangenome, especially for diploid or dioecious organisms with heteromorphic or hemizygous sex chromosomes like North American *Fraxinus* species. Because *Fraxinus* uses a ZW sex-determination system where females carry a single-copy W-linked insertion that is absent in ZZ males, an unphased primary assembly collapses two divergent homologous chromosomes into a single mosaic consensus sequence. During primary contig collapsing or haplotig purging, the hemizygous W-specific sex-determining region can either be discarded into alternate contigs—completely erasing the sex-determining locus from the primary assembly—or stitched together into a chimeric Z/W sequence that does not exist biologically. When unphased primary assemblies are used as input for PGGB, true presence/absence bubbles between Z and W haplotypes are lost, allele frequencies are distorted, and artificial breakpoints are introduced into the graph paths. Haplotype-resolved assemblies preserve the true biological continuity of each phased chromosome (`hap1` and `hap2`), allowing the pangenome graph to represent Z and W haplotypes as distinct, traversable paths and accurately capture structural heterozygosity.

