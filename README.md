i# Genome Assembly, Annotation, and Regulatory Genomics Analysis Scripts

This repository contains scripts used for genome assembly, genome annotation, transposable element analysis, comparative genomics, A/B compartment analysis, accessible chromatin region analysis, motif enrichment analysis, and GO enrichment visualization.

The scripts are organized according to the main analysis order of the study:

```text
Genome assembly → Genome annotation / TE analysis → Phylogeny / synteny / duplication → A/B compartment → ACR / ATAC analysis → GO enrichment
```

## Repository structure

```text
Genome_3D_Regulatory_Evolution/
├── README.md
├── .gitignore
├── 01_genome_assembly/
│   └── 01_hifi_hic_assembly.sh
├── 02_genome_annotation_TE/
│   ├── 02_genome_annotation.sh
│   ├── 03_functional_annotation.sh
│   ├── 04_ncrna_annotation.sh
│   ├── gene_intron_intergenic_boxplot.R
│   ├── density_two_species_plot.R
│   ├── LTR_insert_time.R
│   ├── LTR_promoter_methylation_plot.R
│   └── LTR_gene_expression_plot.R
├── 03_phylogeny_synteny_duplication/
│   ├── 05_phylogeny_gene_family.sh
│   ├── 06_jcvi_synteny.sh
│   └── 07_ks_duplication.sh
├── 04_AB_compartment/
│   ├── AB_compartment_switch_GO_cluster_plot.R
│   └── AB_feature_boxplot.r
├── 05_ACR_ATAC_analysis/
│   ├── ACR_number_length_percentage_upload.R
│   ├── ACR_to_TSS_distance_plot_upload.R
│   ├── ACR_annotation_plot_upload.R
│   ├── ACR_Expression_Plots_upload.R
│   ├── ACR_nearest_gene_AB_distance_plot.R
│   ├── ACR_conserved_specific_radial_plot.R
│   └── HOMER_motif_bubble.r
└── 06_GO_enrichment/
    ├── GO_enrichment.R
    └── GO_plot.R

## 01_genome_assembly

Scripts for HiFi genome assembly and Hi-C-assisted chromosome-level scaffolding.

| Script                    | Description                                |
| ------------------------- | ------------------------------------------ |
| `01_hifi_hic_assembly.sh` | HiFi genome assembly and Hi-C scaffolding. |

## 02_genome_annotation_TE

Scripts for genome annotation, repeat annotation, TE/LTR-related analysis, functional annotation, ncRNA annotation, and basic gene structure visualization.

| Script                             | Description                                                                                                                        |
| ---------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------- |
| `02_genome_annotation.sh`          | Genome structural annotation, including repeat annotation, gene prediction, BUSCO assessment, and transcription factor annotation. |
| `03_functional_annotation.sh`      | Functional annotation using public protein and domain databases.                                                                   |
| `04_ncrna_annotation.sh`           | Non-coding RNA annotation using Rfam, tRNAscan-SE, and rRNA BLASTN.                                                                |
| `gene_intron_intergenic_boxplot.R` | Boxplots for gene length, intron length, and intergenic region length.                                                             |
| `density_two_species_plot.R`       | Line plot comparing TE or LTR density around genes between two species.                                                            |
| `LTR_insert_time.R`                | Visualization of LTR insertion time distribution.                                                                                  |
| `LTR_promoter_methylation_plot.r`  | Comparison of promoter methylation between genes with and without LTR insertion.                                                   |
| `LTR_gene_expression_plot.R`       | Comparison of gene expression between genes with and without LTR insertion.                                                        |

## 03_phylogeny_synteny_duplication

Scripts for phylogenetic inference, gene family analysis, synteny visualization, Ks distribution analysis, and gene duplication classification.

| Script                        | Description                                                                                                              |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------ |
| `05_phylogeny_gene_family.sh` | Ortholog clustering, phylogenetic inference, divergence time estimation, and gene family expansion/contraction analysis. |
| `06_jcvi_synteny.sh`          | Synteny analysis and visualization using JCVI.                                                                           |
| `07_ks_duplication.sh`        | Ks distribution analysis and gene duplication mode classification.                                                       |

## 04_AB_compartment

Scripts for A/B compartment feature comparison and A/B compartment-associated visualization.

| Script                                    | Description                                                                                                    |
| ----------------------------------------- | -------------------------------------------------------------------------------------------------------------- |
| `AB_compartment_switch_GO_cluster_plot.R` | GO cluster visualization for genes associated with A/B compartment switching.                                  |
| `AB_feature_boxplot.R`                    | Boxplots comparing gene density, TE density, expression level, and methylation level between A/B compartments. |

## 05_ACR_ATAC_analysis

Scripts for accessible chromatin region analysis, conserved/specific ACR classification, ACR-associated expression analysis, and motif enrichment visualization.

| Script                                    | Description                                                                                 |
| ----------------------------------------- | ------------------------------------------------------------------------------------------- |
| `ACR_number_length_percentage_upload.R`   | Summary plots for ACR number, total ACR length, and genome percentage.                      |
| `ACR_to_TSS_distance_plot_upload.R`       | Distance distribution between ACRs and nearest transcription start sites.                   |
| `ACR_annotation_plot_upload.R`            | Genomic annotation of ACRs, including promoter, genic, and distal classes.                  |
| `ACR_Expression_Plots_upload.R`           | Association between ACRs and gene expression.                                               |
| `ACR_nearest_gene_AB_distance_plot.R`     | Distance between ACRs and nearest genes in A/B compartments.                                |
| `ACR_conserved_specific_radial_plot.R`    | Radial barplot showing promoter, genic, and distal composition of conserved/specific ACRs.  |
| `HOMER_motif_bubble.R`                    | Bubble plot for HOMER motif enrichment results.                                             |

## 06_GO_enrichment

Scripts for GO enrichment analysis and GO enrichment visualization.

| Script            | Description                         |
| ----------------- | ----------------------------------- |
| `GO_enrichment.R` | GO enrichment analysis using topGO. |
| `GO_plot.R`       | GO enrichment bubble plot.          |

## Software requirements

The scripts require commonly used bioinformatics tools and R packages.

### Command-line tools

* hifiasm
* samtools
* BUSCO
* EDTA
* TEsorter
* RepeatMasker
* GeneWise
* HISAT2
* StringTie
* TransDecoder
* AUGUSTUS
* EvidenceModeler
* DIAMOND
* InterProScan
* KOBAS
* Infernal
* tRNAscan-SE
* BLAST+
* OrthoFinder
* MAFFT
* trimAl
* IQ-TREE
* PAML
* CAFE5
* JCVI
* MCScanX
* WGDI
* DupGen_finder
* HOMER

### R packages

* ggplot2
* dplyr
* tidyr
* readr
* data.table
* stringr
* patchwork
* cowplot
* ggpubr
* ggforce
* ggnewscale
* GenomicRanges
* rtracklayer
* topGO
* Rgraphviz
* GOSemSim
* GO.db

## Usage

Modify the input file paths and parameters at the beginning of each script before running.

Example shell script:

```bash
bash 01_genome_assembly/01_hifi_hic_assembly.sh
```

Example R script:

```bash
Rscript 05_ACR_ATAC_analysis/ACR_annotation_plot_upload.R
```

## Notes

1. Raw sequencing data and large intermediate files are not included in this repository.
2. Local absolute paths were removed or should be replaced before running the scripts.
3. Scripts are grouped by analysis module for clarity and reproducibility.
4. Output figures and large result tables are not included.
5. Some R scripts use `.r` as the file extension and others use `.R`; both can be executed with `Rscript`.

