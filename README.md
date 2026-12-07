[![Cargo Build & Test](https://github.com/rderelle/noref/actions/workflows/ci.yml/badge.svg)](https://github.com/rderelle/noref/actions/workflows/ci.yml)
[![Clippy check](https://github.com/rderelle/noref/actions/workflows/clippy.yml/badge.svg)](https://github.com/rderelle/noref/actions/workflows/clippy.yml)
[![codecov](https://codecov.io/github/rderelle/noref/graph/badge.svg?token=6B8WIGZL2F)](https://codecov.io/github/rderelle/noref)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://bioconda.github.io/recipes/noref/README.html)

<p align="center">
  <img src="images/noref_logo.svg" alt="noref" width="360">
</p>


noref ('no reference' genome needed) is designed for fast and easy within-species phylogenetic analyses (population genomics) in bacteria and haploid eukaryotes. It takes genome assemblies as input (not sequencing reads).

It was developed to perform both steps, SNP calling and detection of recombination tracts, in a reference-free manner (see also the 'distance' command of [Verticall](https://github.com/rrwick/Verticall)). This greatly simplifies phylogenetic workflows: there is no need to choose a suitable reference, and both steps are handled by a single tool. 
However, noref is not designed for detailed analyses of recombination events. More sophisticated tools such as [Gubbins](https://github.com/nickjcroucher/gubbins) or [ClonalFrameML](https://github.com/xavierdidelot/ClonalFrameML) are better suited for this purpose.

> [!NOTE]
> Please note that this tool is still under development.

## under the hood
- SNP calling: this is essentially the algorithm developed in [kamino](https://github.com/rderelle/kamino), but using nucleotides instead of amino acids. Also, the genomic positions in the original input assemblies of each extracted sequence from each variant group are saved in memory instead of protein names, allowing the next step to happen.
- detection of recombination: SNPs are first clustered by isolate profile. Then each input assembly is scanned for local enrichment of each SNP cluster independently, using a window scan and a binomial test (p-value threshold with Bonferroni correction): SNPs in significant windows are masked in the corresponding isolate.

## installation
```bash
conda install bioconda::noref
```
or from source:

```bash
git clone https://github.com/rderelle/noref.git
cd noref
cargo build --release           # binary: target/release/noref
```

## usage
```bash
# standard analysis of genome assemblies using 4 CPUs
noref -i <input_dir> -t 4

# also get NJ trees (of the raw and filtered SNP alignments)
noref -i <input_dir> -t 4 --nj

# also get a recombination gff file for Phandango, on the genome of isolate '670-6B'
noref -i <input_dir> -t 4 --plot 670-6B
```
## examples
All examples were run using noref v0.3.0 (Bioconda binary) with parameters `-p name_isolate --nj -t 4`. Runtimes (seconds) and RAM usage (GB) were measured on a MacBook Pro M4 (using 4 threads).

#### 171 Streptococcus pneumoniae - 2s / 0.2GB
This dataset corresponds to the PMEN2 group analysed by [Croucher et al 2014](https://link.springer.com/article/10.1186/1741-7007-12-49). Genome assemblies were obtained from the AllTheBacteria project.
<p align="center"><img src="images/pneumo.png" alt="NoRef results from the pneumo dataset" width="800"></p>

#### 1932 Neisseria gonnorahea - 32s / 1GB
This dataset corresponds to the Euro-GASP 2020 study published by [Golparian et al 2024](https://www.thelancet.com/journals/lanmic/article/PIIS2666-5247(23)00370-1/fulltext). Genome assemblies were obtained from the AllTheBacteria project.
<p align="center"><img src="images/neisseria.png" alt="NoRef results from the neisseria dataset" width="800"></p>

#### 307 Aspergillus fumigatus (fungi) - 58s / 3.3GB
This dataset corresponds to the first large population genomic study of A. fumigatus published by [Lofgren et al 2022](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001890). Genome assemblies were downloaded the associated Zenodo record.
<p align="center"><img src="images/aspergillus.png" alt="NoRef results from the aspergillus dataset" width="800"></p>

## input
Input consists of genome assembly files in FASTA format (gzipped or not), with one file per sample. Files can be placed in a single directory, specified with the `-i` argument. Files are then recognised by their extension (.fa, .fas, .fasta, .fna; case-insensitive; gzipped or not) and filenames minus extensions become isolate names in the final alignment. 

Alternatively, the path of input files can be provided in a headerless tab-delimited file using the `-I` argument. This is useful when file names do not encode the sample name or when assemblies are located in multiple directories. The first column of the tab-delimited file should contain the isolate names in the final alignment and the second column the path of genome files.
```bash
SPN_034	SPN_034.fasta.gz
SAMEA677448	ncbi/GCA_000123456.1/genomic.fna.gz
Spe_USA300	S_pneumoniae/USA300.fa
```

## output
SNP alignments (with some constant positions; not a pseudo-alignment of genomes), midpoint rooted NJ trees with `--nj`, and a recombination gff file for [Phandango](https://github.com/jameshadfield/phandango) with `-p`/`--plot`.
For the latter, the name of the input isolate whose genome the recombinant SNPs will be mapped onto should be indicated.

Unlike ClonalFrameML and Gubbins, noref operates in reference-free mode and does not infer recombination events. The Phandango plot therefore has the following limitations:
- not all masked SNPs can be mapped onto the chosen genome, so some are missing from the plot.
- which isolates carry the recombinant base at a masked SNP is inferred by parsimony on the midpoint-rooted NJ tree, so it is approximate.
- blocks are reported per isolate, not per event (a recombination shared by several isolates appears once in each of them), so the line graph at the bottom of Phandango is not a recombination rate and is not comparable to a Gubbins graph

---
This codebase is provided under the MIT License. The code was drafted using AI assistance.
