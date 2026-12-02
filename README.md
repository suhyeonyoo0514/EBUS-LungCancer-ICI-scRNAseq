# Code for "Clonally expanded CD8+ CXCL13+ T cells in metastatic lymph node aspirates mark immunotherapy benefit in advanced non-small cell lung cancer"

Analysis code for the single-cell RNA-seq, paired TCR/BCR-seq and public bulk RNA-seq analyses of the paper.

The repository contains code only. No sequencing data, sample tables or intermediate result tables are included.

## Repository structure

Each chapter folder corresponds to one part of the analysis. Scripts are numbered in the order they were run, and
every script starts with a header listing its input, steps, output, the figure panels it produces and the tools used
(with versions).

| Folder | Content | Figures |
|---|---|---|
| `00_common/` | Colors (`color.R`) and plotting helpers sourced by the other chapters | - |
| `01_demultiplexing_for_multiplexed_library/` | freemuxlet (Demuxafy) demultiplexing of multiplexed libraries, cell-to-donor assignment | - |
| `02_preprocessing_and_lineage_annotation/` | QC, DoubletFinder, Harmony integration, clustering, lineage annotation | 1B-E, S1 |
| `03_malignant_cells_and_metaprograms/` | inferCNV, malignant-cell classification, NMF metaprograms, bulk validation of MPs (SU2C-MARK, TCGA, George 2015) | S2, S3 |
| `04_total_immune_analysis/` | Immune reclustering (lv1, lv2), composition (propeller), myeloid SCPA / M1-M2, CellPhoneDB | 2A-E, S4, S5, S6 |
| `05_T_cell_analysis/` | T/NK subtypes, functional signatures, Milo, CD8 composition, Ro/e, CD8 trajectory, tradeSeq | 3, S7 |
| `06_repertoire_analysis/` | scRepertoire clonotypes, clone size, expansion scores, STARTRAC, TCR/BCR clonality, Bm isotypes | 4, S8 |
| `07_external_bulk_analysis/` | Public bulk RNA-seq cohorts: NS-Forest cell-type signatures, DCB association, meta-analysis, survival, OAK subgroups, Gide lymph nodes | 5, S9 |

Figure 1A was drawn with BioRender and is not produced by this code.

## Running the code

- Scripts are run from their own chapter folder; shared code is loaded with `source("../00_common/...")`.
- Input and output file names are set at the top of each script (variables in capitals). Paths are relative and
  must be set to the location of the files on your system.
- Inputs produced by an earlier script are named in the header (`Input :`) together with the script that writes them.
- Input tables that are not produced by the code (for example the sample table, the cluster-to-donor table of the
  multiplexed libraries and the expected doublet numbers per library) are not included in this release.
- Shell scripts (`*.sh`) were run on a Linux server; R and Python scripts list their packages and versions in the header.

## Data

| Data | Source |
|---|---|
| Single-cell RNA-seq and paired TCR/BCR-seq (this study) | GEO SuperSeries GSE356709 (GSE356703: newly generated EBUS-TBNA samples; GSE356708: previously profiled samples reanalyzed) |
| SMC-KAIST NSCLC bulk RNA-seq (Kang et al., 2024) | GEO GSE218989 |
| OAK / POPLAR bulk RNA-seq and clinical data (Patil et al., 2022) | EGA EGAS00001005013 (controlled access) |
| SU2C-MARK NSCLC bulk RNA-seq and clinical data (Ravi et al., 2023) | dbGaP phs002822 (controlled access); clinical annotations from Table S1 of the paper |
| Gide et al., 2019 melanoma | cBioPortal; Tables S1-S2 of the paper |
| TCGA LUAD / LUSC, George et al., 2015 SCLC | see the header of `03_malignant_cells_and_metaprograms/09_bulk_TCGA_George_MP5_stage.R` |

Controlled-access data (OAK / POPLAR, SU2C-MARK) must be requested from EGA and dbGaP. They are not included here,
and the file names in the scripts are placeholders. Patient-level tables written by the scripts from these data must
not be redistributed.

## Citation

[Citation of the paper]

## License

[License]
