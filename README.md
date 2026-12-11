# MitoSkim

```
        ___  ____ _        _____ _    _
        |  \/  (_) |      /  ___| |  (_)
        | .  . |_| |_ ___ \ `--.| | ___ _ __ ___
        | |\/| | | __/ _ \ `--. \ |/ / | '_ ` _ \
        | |  | | | || (_) /\__/ /   <| | | | | | |
        \_|  |_/_|\__\___/\____/|_|\_\_|_| |_| |_|
  mitochondrial genomes and trees from genome skims   v1.0
```

MitoSkim recovers plant mitochondrial data from genome skims, the low-coverage
shotgun libraries routinely sequenced from herbarium specimens and for plastome or
DNA barcoding projects. The workflow comprises two branches that can be run
separately or together. **MitoSkim mapping** maps the reads of many samples to a
reference mitogenome and builds a phylogenomic matrix and a maximum likelihood tree
from mitochondrial genes, introns and intergenic spacers. **MitoSkim de novo**
assembles the mitogenome of each sample with GetOrganelle, then finishes, polishes
and annotates the assembly and compares it with the reference. When both branches
are run, each assembly is compared base by base with the mapping consensus of the
same sample, so that each method serves as an independent check on the other.

MitoSkim is implemented as a [Snakemake](https://snakemake.readthedocs.io) workflow
with a menu-driven launcher. It runs on laptops and workstations under Linux, macOS
or Windows (through WSL2) as well as on SLURM clusters, and a single script installs
all of its dependencies.

MitoSkim was developed for, and has so far been tested only on, the mitogenomes of
land plants. Almost every step is shaped by how plant mitogenomes differ from those
of animals and fungi, and the workflow cannot be applied to other groups without
changes ([Plant mitogenomes, and fungal or animal ones](#plant-mitogenomes-and-fungal-or-animal-ones)).

## Contents

1. [Quick start](#1-quick-start)
2. [Installation](#2-installation)
3. [Your own project](#3-your-own-project)
4. [Choosing a reference and what distance does](#4-choosing-a-reference-and-what-distance-does), with [plant, fungal and animal mitogenomes](#plant-mitogenomes-and-fungal-or-animal-ones)
5. [How the mapping branch works](#5-how-the-mapping-branch-works)
6. [How the de novo branch works](#6-how-the-de-novo-branch-works)
7. [Both branches together](#7-both-branches-together)
8. [Output and how to read it](#8-output-and-how-to-read-it)
9. [Settings](#9-settings)
10. [Running on a cluster](#10-running-on-a-cluster)
11. [Troubleshooting](#11-troubleshooting)
12. [Validation](#12-validation)
13. [Software used and citation](#13-software-used-and-citation)

Several terms recur throughout this guide. A **genome skim** contains reads from all
three genomes of the plant cell. Plastid reads predominate, mitochondrial reads are
less abundant, and nuclear reads are spread thinly across a much larger genome. An
**MTPT** (mitochondrial plastid DNA) is a stretch of plastid origin integrated into
the mitogenome, whereas a **NUMT** (nuclear mitochondrial DNA) is a stretch of
mitochondrial origin integrated into the nuclear genome. **IGS** denotes the
intergenic spacers, the noncoding sequence between genes. **Depth**, or coverage, is
the number of reads covering a given base.

---

## 1. Quick start

```bash
git clone https://github.com/Pangolin69/MitoSkim.git
cd MitoSkim
bash install.sh          # one conda environment with every program (10 to 20 minutes)
bash mitoskim test       # simulated five-sample data set, mapping branch end to end
```

The test downloads a reference mitogenome and plastome from NCBI, simulates reads
for five samples on the tree ((A1,A2),(B1,B2),OUT) and runs the mapping branch. It
ends with `test/run/11_mapping/iqtree/mito_igs_masked/REPORT.txt` and a tree that
should show this topology with strong support. `bash mitoskim test --mode both` adds
GetOrganelle assemblies of two of the samples and their comparison with the
consensus (about half an hour on two cores).

Then, for your own data:

```bash
bash mitoskim init ~/projects/my_skims     # a project folder with config.yaml
# put the reads in ~/projects/my_skims/reads and edit config.yaml (section 3)
bash mitoskim setup --project ~/projects/my_skims
bash mitoskim --project ~/projects/my_skims
```

The last command opens a menu that asks which branch to run, which samples, whether
to run here or as a SLURM job, and whether to do a dry run first.

---

## 2. Installation

### What you need

A 64-bit Linux or macOS computer, or Windows with
[WSL2](https://learn.microsoft.com/windows/wsl/install) (run everything inside the
Linux terminal of WSL2). Internet access during installation. Disk space of about
5 GB for the software plus two to three times the size of your raw reads for the
results. Memory depends on the branch. The mapping branch runs in 8 to 16 GB. In the
de novo branch memory grows with the amount of sequence per sample, because
GetOrganelle holds its read index and assembly graph in memory. The simulated test
needs less than 1 GB, whereas the deepest *Solanum* skims (about 250x mitochondrial
depth) needed up to about 90 GB per assembly.

### The easy way

```bash
bash install.sh
```

`install.sh` does five things. Apart from the package cache of an existing conda
installation, it writes nothing outside the MitoSkim folder.

1. It looks for `mamba`, `micromamba` or `conda`. If none is found it offers to
   install [Miniforge](https://conda-forge.org/download/) (a small conda) into
   `MitoSkim/.miniforge`.
2. It creates one conda environment in `MitoSkim/.conda_env` from
   `environment.yml`, with Snakemake, fastp, Bowtie2, SAMtools, BCFtools, minimap2,
   BLAST+, GetOrganelle, SPAdes, BBMap, IQ-TREE, MAFFT and RagTag from
   [bioconda](https://bioconda.github.io) and conda-forge.
3. It compiles **afin**, the contig extender of
   [Fast-Plast](https://github.com/mrmckain/Fast-Plast), which is not packaged in
   bioconda, into `MitoSkim/resources/bin`.
4. It downloads the GetOrganelle seed and label databases for plant plastomes and
   mitogenomes (`embplant_pt`, `embplant_mt`) into `MitoSkim/resources/getorganelle_db`.
5. It checks every program and prints what it found.

`bash mitoskim check` repeats the check at any time. You never need to activate
the environment yourself. The launcher `mitoskim` puts
it on the `PATH` for every run. To remove MitoSkim, delete the folder.

Three options change this behavior. `--yes` answers every question with yes, `--env PATH` puts the environment
elsewhere, and `--use-existing` skips conda and uses the programs already on your `PATH`
(afin and the GetOrganelle databases are still installed).

### Without conda (clusters with modules, own installations)

Everything MitoSkim calls is an ordinary command on the `PATH`, so any installation
works. Load or install the programs of `environment.yml`, then run
`bash install.sh --use-existing`, which compiles afin, fetches the GetOrganelle
databases and reports anything missing. On a cluster with environment modules you
can also list the modules in the `modules:` section of `config.yaml` and add
`--use-envmodules` to the Snakemake options (after `--` on the `mitoskim` command
line); every rule then loads the modules it needs.

### OMM_MACSE (optional)

By default the coding sequences are aligned in reference coordinates (section 5.7),
which needs no extra software. If you want codon-aware alignment with
[OMM_MACSE](https://www.agap-ge2pop.org/macse/), download its Singularity image
(`.sif`) from the MACSE website, install
[Apptainer](https://apptainer.org) or Singularity, and set in `config.yaml`

```yaml
mapping:
  macse: true
  macse_sif: /path/to/OMM_MACSE_V12.02.sif
  macse_bind: /scratch/my_project      # folders outside your home that the container must see
  genetic_code: 1                      # the standard code, used for plant mitochondria
```

### Apple computers

Not every bioconda package is built for Apple Silicon, so on these machines
`install.sh` sets `CONDA_SUBDIR=osx-64` and the environment runs through Rosetta 2.
MitoSkim is developed and tested on Linux and has not been tested on macOS. The
environment includes the GNU versions of `zcat`, `timeout` and `readlink` that the
scripts rely on, but the de novo branch will be slow, and the container step
(OMM_MACSE) is not available.

---

## 3. Your own project

### The project folder

A project is a folder with a `config.yaml`. `bash mitoskim init DIR` makes one with
the default settings and empty `reads/` and `references/` folders. You can also run
in the MitoSkim folder itself, which is the default when no `--project` is given.
All results are written into the project folder, and relative paths in
`config.yaml` are read from there.

### Reads

Put the raw paired reads into `reads/`, one pair of files per sample, named
`<sample>_1.fastq.gz` and `<sample>_2.fastq.gz`. The part before `_1` becomes the
sample name, so `S2_1.fastq.gz` is sample `S2`. Other endings (`_R1.fq.gz`,
`_R1_001.fastq.gz`) are fine when you set `read_suffix_1` and `read_suffix_2`
accordingly. Raw reads are best, because MitoSkim cleans them itself (fastp,
section 5.2), but cleaned reads work too.

### config.yaml

In most projects only the first block of `config.yaml` needs to be edited; the remaining settings have defaults suitable for plant genome skims.

```yaml
mode: mapping                  # mapping, denovo or both (the menu sets this)
reads_dir: reads
read_suffix_1: "_1.fastq.gz"
read_suffix_2: "_2.fastq.gz"
exclude: []                    # samples to leave out
ref_mt_accession: NC_035964.1  # annotated reference mitogenome, downloaded by setup
ref_mt_gb: references/ref_mt.gb
ref_pt_accession: PV802131.2   # plastome of the group, downloaded by setup
ref_pt_fa: references/ref_pt.fasta
mt_size: 430000                # expected mitogenome size in bp
```

The example accessions are a *Solanum* mitogenome and plastome. Replace them with
the closest relatives of your group that are available in GenBank (section 4). The
reference mitogenome must be an **annotated GenBank record** (with CDS, rRNA and tRNA
features), because MitoSkim takes the gene structure from it. The plastome may be
any plastome of the group. If you already have the files, put them at `ref_mt_gb`
and `ref_pt_fa` and leave the accessions as they are; `setup` only downloads
missing files.

Then, for the tree, name the outgroup:

```yaml
mapping:
  outgroup: "OUT1,OUT2"        # sample names, comma separated
```

### Setup and dry run

```bash
bash mitoskim setup --project DIR
```

`setup` checks every program, downloads the references, counts the samples and
runs a Snakemake **dry run** of each branch. A dry run lists every step that would
be run without running anything; it is the quickest way to find a wrong path. The
results are in `DIR/logs/dryrun_<mode>.log`.

### Running

```bash
bash mitoskim --project DIR                                       # the menu
bash mitoskim run --project DIR --mode mapping --yes              # no questions
bash mitoskim run --project DIR --mode denovo --samples S2,S43 --yes
bash mitoskim run --project DIR --mode both --samples S2,S43 --map-samples S2,S43,S3,S7,OUT1 --yes
bash mitoskim run --project DIR --mode mapping --cores 8 --mem 32 --yes
bash mitoskim run --project DIR --mode mapping --dry-run
```

On your own computer MitoSkim uses all cores and 90% of the memory unless you give
`--cores` and `--mem` (GB). Snakemake runs as many steps side by side as fit in
these, using the threads and memory of each step in `config.yaml`. A run that is
stopped (power cut, time limit) continues where it stopped when you start the same
command again, and a changed setting reruns only the steps that depend on it. Anything after `--` goes to Snakemake, for example
`-- --until map_sample` (stop after mapping) or `-- --forcerun polish` (redo
polishing and everything after it).

---

## 4. Choosing a reference and what distance does

The reference mitogenome does different jobs in the two branches, so its distance
from your samples matters in different ways.

In the **mapping branch** the reference is the coordinate system of the whole
matrix. A read is kept only when it aligns end to end with mismatches and indel
bases amounting to at most a fraction `max_div` of its length (default 0.05, about 7
in 150 bp; section 5.3). Plant
mitochondrial genes evolve slowly (synonymous substitution rates are several times
lower than in the plastome), so coding sequences of a whole family usually map
well. Introns diverge faster and intergenic spacers fastest of all. Spacers are
also the regions most affected by rearrangement, which in plant mitogenomes is so
frequent that much of the spacer DNA of one genus is missing from another.

In the **de novo branch** the reference serves as a seed for two of the three
GetOrganelle modes, as the gene set for annotation (a gene counts as complete at 85%
identity or more over 90% of each exon), for the RagTag scaffold, and for the
comparison of structure. The standard GetOrganelle mode uses GetOrganelle's own
database of plant mitochondrial genes, so assembly works even with a distant
reference; annotation and comparison become less informative.

| Your samples vs the reference | Mapping branch | De novo branch |
|---|---|---|
| Same genus or section | CDS, introns and most spacers map; the spacer set is rich | everything works as intended |
| Same family, another genus | CDS and introns map well; spacers are patchy, and the sample filter (`igs_min_sample_frac`) keeps only those shared by most samples | assembly unaffected; a few divergent exons may be called partial |
| Another family or order | CDS map, the most divergent exons lose reads; switch off spacers (`include_igs: false`); raising `max_div` to 0.08 recovers reads but also lets in more NUMT and MTPT reads | assembly unaffected; annotate with care; the scaffold and breakpoints say little |

A practical test is the `mean_depth_regions` and `mt_kept_pct` columns of
`11_mapping/mapping_summary.tsv` after a small run of three or four samples. If
samples of similar sequencing depth keep very different fractions of their
mitochondrial reads, divergence from the reference is the usual cause. Compare only
samples of similar depth, because the kept fraction falls steeply with depth,
largely through duplicate removal (from about 70% in the shallowest *Solanum* skims
to 10% to 25% in the deepest).

When several references are available, choose the closest one with a good
annotation; for a genus split by a deep node, run the mapping branch once with a
reference from each side and compare the trees.

### Plant mitogenomes, and fungal or animal ones

MitoSkim was built for land plants, and its design follows from five properties that
set plant mitogenomes apart from those of animals and fungi.

1. **Plastid DNA everywhere.** A plant cell also holds a plastome, whose reads
   outnumber mitochondrial reads several times over in a genome skim, and plant
   mitogenomes carry plastid-derived insertions (MTPTs). This is why every read
   mapping in MitoSkim is competitive against a plastome, why plastid reads are
   depleted before assembly, and why plastid contigs and plastid tracts are set
   aside during finishing.
2. **Size and structure.** Plant mitogenomes span about 66 kb to 11 Mb (most lie
   between 200 and 800 kb), are rich in repeats and recombine across them, so they exist as several
   alternative arrangements and rarely assemble into one circle from short reads.
   Hence the masking of repeat copies in the reference, the GetOrganelle cascade
   that keeps the slimmed graph rather than insisting on a circle, and the caution
   about breakpoints.
3. **Slow substitution, fast rearrangement.** Plant mitochondrial genes evolve
   several times more slowly than plastid genes, while gene order and spacer
   content change rapidly. Reads of a whole family therefore map to one reference
   under a 5% mismatch limit, but spacers are often missing from part of the
   samples. Hence the spacer blocks, the 80% sample filter and the window depth
   used to score presence and absence.
4. **Spacers carry the signal.** With so little substitution in genes, most
   informative sites lie in the intergenic spacers, which is why MitoSkim recovers
   them at all, and why it screens them so carefully for foreign reads.
5. **Group II introns.** Plant mitochondrial genes contain cis-spliced and
   trans-spliced group II introns (*nad1*, *nad2*, *nad5*), which the reference
   preparation handles explicitly.

Several defaults are plant values too, namely `mt_size` (430 kb), the 1.2 Mb cap on
the contig set, the 120 kb minimum plastome, the triage depth thresholds, the
GetOrganelle option `-F embplant_mt` and the GetOrganelle databases that `install.sh`
downloads (`embplant_pt`, `embplant_mt`).

**Fungi.** Fungal mitogenomes (about 20 to 250 kb) are closer to the plant case in
size, but version 1.0 cannot be run on them as it stands. A plastome is a required
input of both branches, and there is none in a fungus (for a fungus or oomycete
sequenced from infected plant tissue, the host plastome and mitogenome are in fact
the right competitors). In addition, the GetOrganelle modes must be changed to
`-F fungus_mt` and the `fungus_mt` database installed, and the size settings scaled
down. Two biological differences need care. Fungal mitochondria use other genetic
codes (table 4 in molds, table 3 in yeasts; `mapping.genetic_code` for OMM_MACSE),
and their group I introns are often optional, present in some strains and absent
from others, so reference-coordinate intron alignments mix homologous and missing
sequence; running with `include_introns: false` is the safer choice.

**Animals.** Animal mitogenomes (about 15 to 20 kb) are small, compact, nearly free
of spacers and introns, present at very high copy number and, in vertebrates, fast
evolving. Most of what MitoSkim adds is then unnecessary, while its plant thresholds
are wrong by an order of magnitude. A 5% mismatch limit would also discard many reads
of congeneric species. For animals, dedicated tools such as
[MitoZ](https://github.com/linzhi2013/MitoZ),
[MitoFinder](https://github.com/RemiAllio/MitoFinder) or GetOrganelle itself with
`-F animal_mt` are the better choice.

---

## 5. How the mapping branch works

The mapping branch was developed on herbarium genome skims of *Solanum*, and every
step can be read in `rules/mapping.smk` and `scripts/mapping/`. Its outputs are in `11_mapping/`.

### 5.1 Reference preparation (`11_mapping/ref/`, `11_mapping/ref_prep/`)

`mt_prepare_reference.py` reads the annotated mitogenome and the plastome and
writes every reference file the branch needs.

- **Masked mitogenome.** Plant mitogenomes carry long repeats. A read from a
  repeat has two equally good places to map, receives a mapping quality near zero
  and would be lost. For each pair of repeats of at least 100 bp and at least 98%
  identity the second copy is masked with N, so reads from duplicated genes keep a
  unique place to land.
- **Regions.** Protein-coding exons (CDS) in transcript order, one copy per gene;
  cis-spliced group II introns (trans-spliced introns have no continuous sequence
  and are left out); and intergenic spacer blocks. Spacers are what remains after
  removing genes, open reading frames, introns, RNA genes, masked copies, repeats of
  50 bp or more and plastid-derived stretches (each with 20 bp of flanking
  sequence). Fragments shorter than 100 bp are discarded, and the rest is grouped
  into blocks of about 5 kb, each of which becomes its own partition.
- **MTPTs.** Stretches shared with the plastome (exact 25-mer seeds chained along
  diagonals) are listed and kept out of the spacer set, because plastid reads,
  which are far more numerous, would otherwise pile onto them.

`map_reference.sh` joins the masked mitogenome and the plastome into one
reference and builds the Bowtie2 index.

### 5.2 Read cleaning (`01_reads/`)

```
fastp -i R1 -I R2 --merge --detect_adapter_for_pe --dedup --trim_poly_g \
      --low_complexity_filter --length_required 30 --cut_right --cut_right_mean_quality 20
```

Adapters are detected automatically and from the pair overlap, duplicate reads removed, poly-G tails of
two-color sequencers trimmed, and the 3' ends cut once a 4 bp window falls below
mean quality 20. Overlapping pairs are merged into single reads (short inserts are
common in herbarium DNA), and merged reads and orphans go on as single-end reads.
Both branches use these cleaned reads.

### 5.3 Competitive mapping (`11_mapping/bam/`)

```
bowtie2 --very-sensitive -X 1000 -x mt_cp.fasta -1 clean_1 -2 clean_2 -U clean_se
samtools fixmate | samtools sort | samtools markdup
samtools view -q 30 -F 3332 -e '[NM] <= 0.05 * qlen'
```

**Competitive** means that every read is mapped to the mitogenome and the plastome
at the same time. A plastid read that resembles an MTPT then goes to the plastome,
where it fits better, instead of creating false variants in the mitogenome. Nuclear
reads find no good target and stay unmapped. Reads are aligned **end to end** (no
soft clipping), so a read that only partly matches cannot hide its mismatching
part.

A read on the mitogenome is kept when four conditions hold.

- Mapping quality $\mathrm{MAPQ} \ge 30$. Mapping quality is a Phred-scaled
  confidence that the read sits in the right place ($\mathrm{MAPQ} \approx -10\log_{10} P(\text{wrong place})$);
  Bowtie2 gives 30 or more only to reads with one clearly best alignment, so reads
  from repeats and from sequence shared with the plastome drop out.
- It is primary, mapped, and not a PCR or optical duplicate (`-F 3332`).
- Its edit distance is small, $\mathrm{NM} \le \delta_{\max} \cdot L$, where NM is the
  number of mismatches and indel bases, $L$ the read length and
  $\delta_{\max}$ = `max_div` (0.05). This filter removes NUMT reads and reads of other
  organisms that map with many differences.
- It maps to a mitochondrial contig (plastid hits only count in the summary).

`mapping_summary.tsv` gives per sample the reads on the mitogenome and on the
plastome before filtering, the reads kept, the percentage kept and the mean depth
over the analyzed regions.

### 5.4 Consensus (`11_mapping/consensus/`)

All samples are piled up together over the analyzed regions
(`bcftools mpileup -a FORMAT/AD -q 30 -Q 20`), which gives for every sample $s$ and
reference position $i$ the read count of each base $b$, written $n_{s,i}(b)$.
`mt_consensus.py` then makes a **haploid majority consensus**. With
$D_{s,i} = \sum_b n_{s,i}(b)$ and the most frequent base $b^{*}$, the call is

```math
c_{s,i} =
\begin{cases}
b^{*} & \text{if } D_{s,i} \ge D_{\min} \text{ and } n_{s,i}(b^{*})/D_{s,i} \ge f_{\min}\\
\texttt{N} & \text{otherwise}
\end{cases}
```

with $D_{\min}$ = `min_dp` (default 3) and $f_{\min}$ = `min_af` (default 0.8). A mitogenome is effectively
haploid and uniform within a plant, so a site where the majority base has less than 80% of
the reads is not a heterozygote but a sign of mixed reads (NUMTs, MTPTs, paralogs,
contamination) and is set to N rather than guessed. Such a site is called a
**mixed site**. Samples with less than `min_callable` (10%) of the regions called
are left out.

Because every sample is written in reference coordinates, the consensus sequences
are already aligned with each other. Indels are not written by default
(`indels: false`); with `indels: true` they are called and written in, and the
sequences are aligned later (section 5.7).

The output holds alignments of the whole region set (`<prefix>_all.fasta`) and of
each region type (`_cds`, `_intron`, `_igs`), one FASTA per gene, intron and
spacer block (`<prefix>_all_genes/`), and statistics per sample.

### 5.5 Flagging foreign reads

Reads that escape the mapping filters (recent NUMTs, plastid insertions, contamination
or a second mitotype within one plant) leave a local signature. The region they map to
carries clearly more mixed sites, or more substitutions found in no other sample, than
the rest of the same mitogenome. With `flag: true` every CDS, intron and spacer block
$r$ of every sample $s$ is screened for this signature, provided that at least
`flag_min_covered` (50%) of the region is covered.

For sample $s$ and region $r$, let $m_{s,r}$ be the number of mixed sites among
$n_{s,r}$ covered positions, and let $p_{s,r}$ and $d_{s,r}$ be the numbers of private
differences and of all differences from the reference among $k_{s,r}$ called
positions. A **private difference** is an allele that differs from the reference and
is carried by no other sample, so substitutions shared with relatives, which carry
phylogenetic signal, cannot raise a flag.

The baseline mixed-site rate is taken over the other coding sequences of the same
sample,

```math
b_{s,r} = \frac{\sum_{c \in \mathrm{CDS},\, c \ne r} m_{s,c}}{\sum_{c \in \mathrm{CDS},\, c \ne r} n_{s,c}} .
```

The expected private rate is the private rate of the sample over all other regions
$q$, multiplied by the relative rate of the region. This relative rate is the median
difference rate of the region across samples, $\tilde{d}_{r}$, divided by the median
of the overall difference rates of the samples, $\tilde{d}$, and is applied only when
it exceeds one, so that regions evolving faster than average are not mistaken for
artifacts,

```math
e_{s,r} = \frac{\sum_{q \ne r} p_{s,q}}{\sum_{q \ne r} k_{s,q}} \, \max\!\left(1, \frac{\tilde{d}_{r}}{\tilde{d}}\right) .
```

A region is flagged when either condition holds,

```math
m_{s,r} \ge 5 \quad \text{and} \quad \frac{m_{s,r}}{n_{s,r}} > 3 \max\!\left(b_{s,r},\, 10^{-4}\right)
```

```math
p_{s,r} \ge 5 \quad \text{and} \quad \frac{p_{s,r}}{k_{s,r}} > 3 \max\!\left(e_{s,r},\, 10^{-4}\right)
```

each requiring both a minimum of five sites (`flag_min_sites`) and a rate above three
times the baseline (`flag_fold`). Both baselines are set to at least one site per 10 kb
($10^{-4}$), so that a sample with an almost clean mitogenome is not flagged for a
handful of sites. Each sample is thus compared only with itself, and genuinely
divergent lineages are not penalized.

Flags are computed once, on the combined set of CDS, introns and spacers, and the
same flags are then applied to the separate CDS, intron and spacer alignments. A
flagged region is set to N in the affected sample only. A region flagged in at least
`flag_region_frac` (25%) of the assessed samples, and in at least two, points to a
problem with the region or the reference rather than with a sample, and is removed from
all samples. The outgroup (`mapping.outgroup`) is screened in the same way but excluded
from the medians and from the region counts. `<prefix>_all_flags.tsv` lists every flag,
and the **masked** alignments and per-gene files (`_masked`) have the flags applied.
The unmasked set is kept as well, so that conclusions can be checked against the
masking; the default tree is built from the masked set. A sample whose whole CDS
difference rate exceeds three times the median of all samples receives a
`sample_divergent` note in the flags file. This marks either a genuinely divergent
lineage or a contaminated sample, and nothing is masked for it.

### 5.6 Spacers

Spacers are the most informative and the least reliable part of the matrix.
Besides flagging, every spacer position is kept only when it is called in at least
`igs_min_sample_frac` (80%) of the samples,

```math
\frac{S_{i}}{S} \ge 0.8 ,
```

where $S_{i}$ is the number of samples whose consensus calls a base at position $i$
(that is, $c_{s,i} \ne$ N) and $S$ is the number of samples in the consensus. A spacer
position that most samples lack belongs to sequence their mitogenomes do not share
with the reference, and the few reads that map there are mostly foreign.

`11_mapping/igs_window_depth.tsv.gz` gives each sample's read depth in 500 bp
windows along every spacer. Depth near the sample's mitochondrial median means the
stretch is present; depth near zero, while neighboring genes are covered, means
it is absent. This is the basis for presence and absence calls of spacer stretches
across lineages.

### 5.7 Alignment (`11_mapping/align/`)

For each gene file, samples with less than `min_seq_called` (20%) of the gene
called are dropped, and genes with fewer than `min_seqs` (4) sequences are left out.
With the default settings the sequences are already aligned in reference
coordinates and are copied as they are. With `macse: true` the CDS go through
OMM_MACSE, which aligns codons and handles frameshifts; with `indels: true`
introns and spacers are aligned with MAFFT L-INS-i. `genes_used.tsv` lists what
happened to every gene.

### 5.8 Matrix (`11_mapping/matrix/`)

[BAD2matrix](https://github.com/dpl10/BAD2matrix) concatenates the gene
alignments into one PHYLIP matrix and writes a NEXUS partition file with one
partition per gene, intron and spacer block. MitoSkim renames the partitions after
the genes.

### 5.9 Tree (`11_mapping/iqtree/`)

```
iqtree3 -s matrix.phy -p partitions.nex -m MFP+MERGE --seed 12345 -o OUTGROUP     # search 1
iqtree3 -s matrix.phy -p run_01/run.best_scheme.nex --seed 12345+k-1              # searches 2 to 30
iqtree3 -s matrix.phy -p run_01/run.best_scheme.nex --seed BEST \
        -B 10000 -bnni -alrt 1000 --sampling GENESITE                             # final run
```

The first search runs **ModelFinder** with `MFP+MERGE`, which finds the best
substitution model for each partition and merges partitions that evolve alike,
judged by BIC. The other 29 searches reuse this partition scheme and differ only
in their random seed. Maximum likelihood tree search is heuristic, and a single
search can stop on a local optimum; 30 independent searches show whether the best
tree is found repeatedly. `runs_table.tsv` lists the log-likelihood of each search
and its difference from the best; when many searches reach the same best value,
the search has converged.

The best search is then repeated with its own seed and support values.
**UFBoot** (`-B 10000`, ultrafast bootstrap with `-bnni` to reduce overestimation)
and the **SH-aLRT** test (`-alrt 1000`) are written on each branch as
`SH-aLRT/UFBoot`. `--sampling GENESITE` resamples first genes and then sites
within genes, which respects the fact that sites of one gene share a history and
gives more honest support for a multi-gene matrix. By the
[IQ-TREE guidelines](http://www.iqtree.org/doc/Frequently-Asked-Questions#how-do-i-interpret-ultrafast-bootstrap-ufboot-support-values)
a branch is well supported when $\mathrm{SH\text{-}aLRT} \ge 80$ and
$\mathrm{UFBoot} \ge 95$.

`REPORT.txt` summarizes the searches and names the final tree
(`final/<prefix>_masked_final.treefile`, Newick, open in
[FigTree](https://github.com/rambaut/figtree) or [iTOL](https://itol.embl.de)).

---

## 6. How the de novo branch works

The de novo branch assembles each sample separately (`01` to `10`). Plant
mitogenomes rarely close from short reads, because repeats longer than the insert
size break the assembly graph; the branch therefore aims at the most complete and
cleanest set of contigs, with every gene found, and reports honestly how far each
sample got.

### 6.1 Triage (`02_triage/`)

Two million read pairs are mapped competitively to the reference mitogenome and
the plastome. The mitochondrial depth of the whole sample is estimated as

```math
\widehat{D}_{\mathrm{mt}} = \frac{B_{\mathrm{mt}}}{B_{\mathrm{sub}}} \cdot \frac{B_{\mathrm{clean}}}{G_{\mathrm{mt}}}
```

where $B_{\mathrm{mt}}$ is the number of subsample bases mapping to the mitogenome
(MAPQ ≥ 20), $B_{\mathrm{sub}}$ the bases in the subsample, $B_{\mathrm{clean}}$ all
clean bases of the sample and $G_{\mathrm{mt}}$ the expected mitogenome size
(`mt_size`). The plastid depth is estimated the same way. Because only reads with MAPQ ≥ 20
count, reads from repeats (and, for the plastome, from the inverted repeat) are left
out, so both estimates are conservative; in the simulated test the mitochondrial
estimate was about 80% of the true depth. A sample is routed to the
**full** cascade at $\widehat{D}_{\mathrm{mt}} \ge 25$, to the **lowcov** cascade
between 8 and 25, and to **skip** below 8, where an assembly would be mostly
fragments. Skipped samples still appear in every table, with their depth.

### 6.2 Plastome (`03_plastome/`)

Each sample's own plastome is assembled with GetOrganelle (`-F embplant_pt`). A
plastome you supply as `references/plastomes/<sample>.fasta` is used instead. An
assembly shorter than `plastome.min_len` (120 kb) is rejected and the reference
plastome used. The sample's plastome is needed to recognize plastid contigs and as
the competitor in every later read mapping.

### 6.3 GetOrganelle cascade (`04_getorganelle_mt/`)

Up to three GetOrganelle runs with increasing effort. Samples routed to the full
cascade try the modes in the order standard, seeded, shortk; lowcov samples start
with shortk and then try seeded.

| Mode | Options | Meant for |
|---|---|---|
| standard | `-F embplant_mt -R 20 -k 21,45,65,85,105` | the GetOrganelle recommendation for plant mitogenomes |
| seeded | `-s reference -R 30 -k 21,33,55,77,99` | adds the reference mitogenome as seed |
| shortk | `-s reference -R 40 -k 21,...,65 -w 0.6`, all reads | short herbarium inserts, low depth |

When plastid depth exceeds mitochondrial depth fourfold or more, read pairs that
align end to end to the sample's own plastome are removed before assembly, so
GetOrganelle extends through mitochondrial reads rather than through MTPTs into
the plastome. Each attempt is scored

```math
S = 10^{6}\,\mathbf{1}[\text{circular}] + 10^{5} f_{\mathrm{genes}} + \frac{\min(L, 500\,000)}{50} - 10\,n
```

where $f_{\mathrm{genes}}$ is the fraction of reference genes found, $L$ the
assembly length and $n$ the number of contigs. A circular solution always wins.
Otherwise gene content dominates, since a complete gene set is worth ten times the
largest possible length term, and each contig costs as much as 500 bp of length.
The cascade stops once an attempt closes a circle or finds at least 95% of the
genes (`stop_when: good`). The best attempt
goes on, taken from GetOrganelle's slimmed mitochondrial graph. All attempts and
their graphs are kept.

### 6.4 Finishing (`05_finishing/`)

- **classify** sets aside plastid contigs (covered at least 80% by the plastome at
  97% identity or more and at least twice the mitochondrial median depth, or 99%
  identical to the sample's plastome over 80% of their length at any depth) and contigs below 0.2 times the
  mitochondrial median depth (nuclear copies, contaminants). A plastid-like contig
  at mitochondrial depth is kept, since it is an MTPT. With a `nuclear_genome` in
  `config.yaml`, contigs that align over half their length to it (85% identity or
  more) and over less than 20% to the reference mitogenome are set aside as
  nuclear.
- **afin** extends and fuses contigs using only reads recruited to the
  mitochondrial contigs.
- **gap walking** recruits read pairs with one mate on a contig, reassembles them
  locally with SPAdes using the current contigs as trusted contigs, and keeps new
  sequence only when it is anchored to an existing contig and at mitochondrial
  depth (0.25 to 4 times the median). Each round reaches one insert size further
  into every gap; up to three rounds.
- **scaffold** orders the contigs along the reference with RagTag. This is a view
  for browsing, not a claim about structure, since plant mitogenome structure
  differs even between close relatives.
- **plastid cut** removes tracts of 2 kb or more that are 98% or more identical to
  the sample's plastome and splits the contig there. Such tracts arise when the
  assembly graph runs from a short real MTPT into the plastome itself, which read
  support cannot detect. A real recent MTPT longer than 2 kb would be cut as well;
  if your reference shows long recent MTPTs, raise `plastid_cut_min`. The same step
  drops contigs contained in a longer one (95% of their length at 99% identity or
  more) and sets aside contigs shorter than 10 kb that align over less than 20% of
  their length to the reference (`small_contig_max`), which in *Solanum* were
  high-copy nuclear repeats at mitochondrial depth.

### 6.5 Polishing and depth (`06_polish/`)

All clean reads are mapped end to end to the contigs plus the plastome. Variants
supported by at least 5 reads and 80% of them are written in (haploid). Contigs
whose median depth is below 0.25 of the median over all contigs are set aside
(`low_depth_contigs.fasta`). Depth is summarized in 1 kb windows; windows below
0.25 times the median are flagged **low** (possible misjoin or foreign sequence) and
above 2 times **high** (collapsed repeats or MTPTs), and `depth_profile.svg` draws
them.

### 6.6 Annotation and comparison (`07_annotation/`, `08_compare/`)

Every reference CDS exon, rRNA and tRNA is searched in the assembly with BLASTN. A
gene is **complete** when every exon is found over at least 90% of its length at
85% identity or more, **partial** when some of it is found, and **missing**
otherwise; extra copies are listed. minimap2 then aligns the assembly to the
reference and reports the fraction of the reference covered, the collinear blocks
of 2 kb or more and the **breakpoints** between blocks on the same contig (changes of
order or orientation). Read them with two cautions. On fragmented assemblies they
are a lower bound, since a rearrangement between contigs is not seen. And a contig
that runs through a long repeat may continue along the other copy's flank, which
is one of the alternative arrangements that recombination across repeats creates
in every plant mitogenome; the simulated test, which has no rearrangements at all,
shows four or five such breakpoints per assembly. Only breakpoints away from
repeats, confirmed in the GetOrganelle graph, indicate real structural change.

### 6.7 Summary (`09_summary/`, `10_final/`)

`summary.tsv` has one row per sample with a verdict. **complete circular** means one
circular sequence; **near complete** at least 95% of the genes complete in at most
10 contigs; **draft** at least 80% of the genes complete; **fragmentary** fewer;
**skipped** a sample below the depth threshold; **failed** no contigs at all.
`genes_matrix.tsv` shows every gene by sample (C complete, P partial, - missing).
`10_final/` collects per sample the mitogenome, annotation (GFF3), gene sequences,
depth profile, scaffold and the GetOrganelle graph (`.gfa`; open it in
[Bandage](https://rrwick.github.io/Bandage/), where alternative paths through
repeats are real alternative arrangements, not errors), and in `genes_by_gene/`
one FASTA per gene across samples.

---

## 7. Both branches together

`mode: both` runs both branches and then compares, for every sample with an
assembly, the assembly with that sample's mapping consensus
(`12_compare/denovo_vs_mapping.tsv`). Each assembly is aligned to the reference with
minimap2, which gives every assembly base a reference position, and at every
position called by both methods the two bases are compared.

| Column | Meaning |
|---|---|
| `both_called` | positions called by both methods |
| `differences` | of these, positions where the two disagree |
| `placement` | differences within 10 bp of an indel in the assembly alignment, or at a position that differs in three or more samples; this is one indel or tandem repeat placed in different columns by the two methods, not a base error |
| `other_differences` | differences minus placement |
| `per_10kb` | `other_differences` per 10 kb of `both_called` |
| `mapping_only`, `assembly_only` | positions only one method covers |

As a rule of thumb, two independent methods that agree on more than 99.9% of
shared positions (`per_10kb` below 10) support each other. A sample with many other differences
deserves a look at its flags (section 5.5) and depth profile (section 6.5).

---

## 8. Output and how to read it

```
project/
  00_references/       reference files used by the de novo branch
  01_reads/            fastp-cleaned reads and fastp reports (fastp.html)
  02_triage/ ... 10_final/     de novo branch (section 6)
  11_mapping/
    mapping_summary.tsv          reads and depth per sample
    consensus/<prefix>_all.fasta consensus alignment of all regions
    consensus/<prefix>_all_flags.tsv           flagged regions
    consensus/<prefix>_region_sets_by_sample.tsv   called %, mixed sites, differences per region type
    align/ matrix/               per-gene alignments, concatenated matrix
    iqtree/<prefix>_masked/REPORT.txt          the tree in one page
    iqtree/<prefix>_masked/final/*.treefile    the final tree
    igs_window_depth.tsv.gz      spacer depth in windows
  12_compare/denovo_vs_mapping.tsv   (mode both)
  logs/  benchmarks/                 log and time/memory record of every step
```

The output prefix is `mapping.prefix` (default `mito`) followed by `_cds_only`
when introns are off, `_igs` when spacers are on and `_indels` when indels are
on, so the default matrix is `mito_igs`.

**Reading the mapping results.** Start with `mapping_summary.tsv`. A sample with
mean depth below about 5 contributes many N, and the consensus cannot do better
than its reads. Then `region_sets_by_sample.tsv`; mixed sites per 10 kb well above
the other samples mean foreign reads, often contamination or a divergent sample.
Then the flags, and finally `REPORT.txt` and the tree. Compare the trees of the
masked and unmasked sets (`tree_sets: [masked, unmasked]`) or of the CDS alone
(`include_introns: false`, `include_igs: false`) when a node is in doubt; a node
that changes with the region set rests on few sites.

**Reading the de novo results.** Start with `report.md`, then `summary.tsv` and
`genes_matrix.tsv`. Low or skipped samples are usually a matter of sequencing depth
(compare `mt_depth_est`). A depth profile with long low stretches inside a contig
points to a misjoin or foreign sequence.

---

## 9. Settings

All settings are in `config.yaml`, each with a comment. The ones most often
changed are listed here; any of them can also be given for one run on the command
line, as in `-- --config mapping='{"max_div": 0.08}'`.

| Setting | Default | What it does |
|---|---|---|
| `mode` | mapping | branch to run (the menu sets it) |
| `exclude`, `only` | | samples to leave out, or to run alone |
| `mt_size` | 430000 | expected mitogenome size, for the triage depth |
| `sample_plastomes` | references/plastomes | own plastomes `<sample>.fasta`, used instead of assembling them |
| `nuclear_genome` | | nuclear genome FASTA for the nuclear screen of contigs |
| `stretches` | | table (name, start, end) of reference stretches whose presence is scored in each assembly |
| `triage.min_depth_full`, `min_depth_lowcov` | 25, 8 | routing thresholds |
| `getorganelle_mt.stop_when` | good | good, complete (only a circle stops the cascade) or never |
| `finishing.gapwalk_rounds` | 3 | 0 switches gap walking off |
| `finishing.max_total_mt` | 1200000 | above this the contig set is reduced to contigs matching the reference; set to about three times the mitogenome size |
| `finishing.plastid_cut_min` | 2000 | shortest plastid tract cut out of contigs |
| `mapping.include_introns`, `include_igs` | true | region sets |
| `mapping.max_div` | 0.05 | mismatches and indel bases allowed per read base |
| `mapping.min_dp`, `min_af` | 3, 0.8 | consensus thresholds |
| `mapping.flag` | true | masking of regions with foreign reads |
| `mapping.igs_min_sample_frac` | 0.8 | share of samples that must call a spacer position |
| `mapping.indels` | false | write indels into the consensus |
| `mapping.macse` | false | OMM_MACSE for the CDS |
| `mapping.tree_sets` | [masked] | masked, unmasked or both |
| `mapping.iqtree_runs` | 30 | independent tree searches |
| `mapping.outgroup` | | sample names to root the tree |
| `threads`, `mem_mb` | | cores and memory of each step |

---

## 10. Running on a cluster

`bash mitoskim` offers to submit a SLURM job when `sbatch` is available, and
`--slurm` does so without the menu. The whole run goes into **one allocation**, in
which Snakemake places every step by its cores and memory; this avoids queueing
hundreds of small jobs. The job is sized by branch and number of samples (for
example 24 cores and 400 GB for the de novo branch of many samples, 8 cores and
24 GB for mapping four samples); `--cpus`, `--mem`, `--time`, `--account` and
`--partition` change this. The account and partition can also be set once with
`export MITOSKIM_ACCOUNT=...` and `MITOSKIM_PARTITION=...`.

```bash
bash mitoskim run --project DIR --mode denovo --slurm --account project_123 --partition small --yes
squeue -u $USER
tail -f DIR/logs/mitoskim_<jobid>.out
```

The de novo branch is limited by memory, since GetOrganelle keeps only two or three
cores busy but needs tens of GB per sample; the mapping branch is limited by
cores. A job that hits its time limit continues where it stopped when submitted
again. A stall watchdog ends a job in which no step has finished for 12 hours while
less than half a core is busy (or for 24 hours in any case) and writes what was
still running to `logs/stall_<jobid>.txt`; `STALL_OFF=1` switches it off.

---

## 11. Troubleshooting

| Problem | What to do |
|---|---|
| `No samples found` | check `reads_dir` and `read_suffix_1` in `config.yaml`; the file names must end exactly in the suffix |
| `ref_mt_gb ... not found` | run `bash mitoskim setup`, or put your GenBank file at `ref_mt_gb` |
| the reference has no CDS | use an annotated RefSeq or GenBank record of the mitogenome, not a FASTA |
| mapping keeps few reads | the reference is too distant (section 4), or the sample is shallow; check `mapping_summary.tsv` |
| a GetOrganelle step is killed for lack of memory | raise `mem_mb.getorganelle`, so that fewer assemblies run side by side, or give the run more memory (`--mem`) |
| afin or RagTag missing | the steps are skipped and the contigs passed on unchanged; run `bash install.sh` again to compile afin |
| `mt_consensus.py` missing | the mapping branch needs it in `scripts/mapping/`; download the release again |
| a run stopped half way | start the same command again; finished steps are not repeated |
| `LockException` | another run is active in the folder, or one was killed; if none is running, add `-- --unlock` once |
| something else | the log of the failing step is named in the error message (`logs/<step>/<sample>.log`) |

---

## 12. Validation

The test data set of `bash mitoskim test` (five samples simulated from the
*Solanum pennellii* mitogenome on the tree ((A1,A2),(B1,B2),OUT), 30x
mitochondrial and 100x plastid reads) gives the following with the default
settings.

- The mapping branch keeps 96.6 to 97.9% of the mitochondrial reads of each sample
  (mean depth 33x over the regions). The spacer filter keeps 272,020 of 272,139 bp,
  as expected when every sample carries every spacer.
- Flagging removes five regions from all samples, namely *cox2*, *rpl16*, *rps3* and
  the introns of *cox2* and *rps3*. All lie in a 6 kb repeat whose second copy is
  masked in the reference. The simulation mutated the two copies independently, so
  reads of both copies mapped to the one unmasked copy and produced mixed sites, the
  situation that the region-wide rule is meant to catch. Two single sample-by-region
  masks are added, one of them (five private differences in *nad1* of B2) a chance
  cluster of simulated substitutions, which shows that short regions can be masked
  occasionally without cause.
- The tree recovers the simulated topology with SH-aLRT/UFBoot of 100/100 on both
  clades, and the branch lengths match the simulated distances (0.004 to each clade,
  0.001 within clades, 0.012 to the outgroup).
- In `mode: both` (run with flagging and spacers off, so on CDS and introns only),
  the de novo branch assembles both test samples into 14 and 15 contigs of 385 kb
  with all 37 protein-coding genes complete and 99.5% identity to the reference (the
  simulated divergence), and the assemblies agree with the mapping consensus at every
  one of about 58,500 positions called by both.

On real data the workflow was applied to herbarium genome skims of 51 Morelloid
*Solanum* samples on the CSC Roihu cluster (Winslow et al., in preparation). De novo
assemblies of 37 samples and *S. lycopersicum* agreed with the mapping consensus at
more than 99.99% of jointly called positions; apart from seven indels placed in
different alignment columns, the two differed at only 18 sites in seven samples.

---

## 13. Software used and citation

| Program | Used for | Reference |
|---|---|---|
| [Snakemake](https://snakemake.github.io) | workflow | Mölder et al. 2021, F1000Research 10:33 |
| [fastp](https://github.com/OpenGene/fastp) | read cleaning | Chen et al. 2018, Bioinformatics 34:i884 |
| [Bowtie2](https://github.com/BenLangmead/bowtie2) | read mapping | Langmead & Salzberg 2012, Nature Methods 9:357 |
| [SAMtools, BCFtools](https://www.htslib.org) | alignments, pileup | Danecek et al. 2021, GigaScience 10:giab008 |
| [minimap2](https://github.com/lh3/minimap2) | assembly alignment | Li 2018, Bioinformatics 34:3094 |
| [BLAST+](https://blast.ncbi.nlm.nih.gov) | annotation, plastid screen | Camacho et al. 2009, BMC Bioinformatics 10:421 |
| [GetOrganelle](https://github.com/Kinggerm/GetOrganelle) | organelle assembly | Jin et al. 2020, Genome Biology 21:241 |
| [SPAdes](https://github.com/ablab/spades) | gap walking | Prjibelski et al. 2020, Current Protocols in Bioinformatics 70:e102 |
| [afin, Fast-Plast](https://github.com/mrmckain/Fast-Plast) | contig extension | McKain & Wilson 2017, Fast-Plast, GitHub |
| [RagTag](https://github.com/malonge/RagTag) | scaffold view | Alonge et al. 2022, Genome Biology 23:258 |
| [BBMap](https://sourceforge.net/projects/bbmap/) | re-pairing reads | Bushnell 2014, BBMap, SourceForge |
| [MAFFT](https://mafft.cbrc.jp) | alignment with indels | Katoh & Standley 2013, Mol. Biol. Evol. 30:772 |
| [OMM_MACSE](https://www.agap-ge2pop.org/macse/) | codon alignment (optional) | Ranwez et al. 2018, Mol. Biol. Evol. 35:2582; Scornavacca et al. 2019, Mol. Biol. Evol. 36:861 |
| [BAD2matrix](https://github.com/dpl10/BAD2matrix) | matrix concatenation | Salinas et al. 2024, Applications in Plant Sciences 12:e11604 |
| [IQ-TREE](http://www.iqtree.org) | tree search, ModelFinder, UFBoot | Minh et al. 2020, Mol. Biol. Evol. 37:1530; Wong et al. 2025 (IQ-TREE 3); Kalyaanamoorthy et al. 2017, Nature Methods 14:587; Hoang et al. 2018, Mol. Biol. Evol. 35:518; Guindon et al. 2010, Syst. Biol. 59:307 |

If you use MitoSkim, please cite it as

> Winslow S, Knapp S, Särkinen T, Poczai P (2026) Mitochondrial phylogenomics of the
> Morelloid clade (*Solanum*, Solanaceae). Genome Biology and Evolution, under preparation.

together with the programs above that your run used. The `09_summary/settings_used.tsv`
file lists every setting of a run, for the Methods section.

MitoSkim is released under the MIT License (`LICENSE`). `scripts/mapping/bad2matrix.py`
is part of BAD2matrix and keeps its own GPL-2.0 license; afin is compiled from
Fast-Plast (MIT) at installation.
