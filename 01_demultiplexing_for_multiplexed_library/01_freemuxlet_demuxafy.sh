#!/bin/bash
# =============================================================================
# 01. Genotype-free demultiplexing of one multiplexed pool with freemuxlet, then donor matching
#     (run once per pool)
#
# Tools : popscle dsc-pileup / freemuxlet (https://github.com/statgen/popscle)
#         in the Demuxafy Singularity image, version 2.1.0 (Neavin et al., 2024;
#         https://github.com/drneavin/Demultiplexing_Doublet_Detecting_Docs),
#         which also provides Freemuxlet_summary.sh and Assign_Indiv_by_Geno.R
# Reference SNPs used : 1000 Genomes Project phase 1 integrated variants lifted over to GRCh38,
#                       East Asian (ASN) subset, "chr"-prefixed and sorted
#                       (ALL.wgs.integrated_phase1.liftover38.ASN_filt_Chr_sorted.vcf)
# Parameters : default, except --nsample = number of donors in the pool
# =============================================================================
set -e

POOL="<pool>"                     # pool name
BAM="<sample_alignments.bam>"     # Cell Ranger multi: outs/per_sample_outs/<pool>/count/sample_alignments.bam
BARCODES="<barcodes.tsv>"         # Cell Ranger multi: .../count/sample_filtered_feature_bc_matrix/barcodes.tsv (unzipped)
REF_VCF="<reference_SNP.vcf>"     # reference SNPs (see header)
DONOR_VCF="<donor_genotypes.vcf.gz>"   # SNP-array genotypes of the donors in this pool
N_DONOR="<n>"                     # number of donors in this pool

mkdir -p dsc-pileup freemuxlet Assign_output

# allele counts at reference SNPs for each cell barcode
singularity exec Demuxafy.sif popscle dsc-pileup \
  --sam "$BAM" --vcf "$REF_VCF" --group-list "$BARCODES" --out "dsc-pileup/dsc_pileup.$POOL"

# genotype clusters and singlet / doublet / ambiguous calls
singularity exec Demuxafy.sif popscle freemuxlet \
  --plp "dsc-pileup/dsc_pileup.$POOL" --nsample "$N_DONOR" --out "freemuxlet/dsc_pileup.$POOL.freemuxlet"

singularity exec Demuxafy.sif bash Freemuxlet_summary.sh \
  "freemuxlet/dsc_pileup.$POOL.freemuxlet.clust1.samples.gz" > freemuxlet_summary.tsv

# correlate cluster genotypes with SNP-array donor genotypes
#   -> Assign_output/ref_clust_pearson_correlations.tsv, Genotype_ID_key.txt
#   -> curated cluster-to-donor table -> 02_assign_cells_to_donors.R
singularity exec Demuxafy.sif Assign_Indiv_by_Geno.R \
  -r "$DONOR_VCF" -c "freemuxlet/dsc_pileup.$POOL.freemuxlet.clust1.vcf.gz" -o Assign_output
