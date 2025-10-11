#!/bin/bash

# Output directory relative to path/to/map-to-genome (i.e. you must be inside the map-to-genome
# repo directory for this to work!)
OUTDIR="./tests/testdata"

#####################
# Getting BAM files #
#####################

#### 1 - Download CRAMs ####

mkdir -p ${OUTDIR}/cram_files/
wget -P ${OUTDIR}/cram_files/ -nc ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR125/ERR12549242/46643_1%235.cram
wget -P ${OUTDIR}/cram_files/ -nc ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR125/ERR12549242/46643_1%235.cram.crai

#### 2 - Convert CRAMs to BAMs ####

# 2.1 - Retrieve reference genome
mkdir -p ${OUTDIR}/reference_genomes/
wget -P ${OUTDIR}/reference_genomes/ -nc https://ftp.ensembl.org/pub/release-104/fasta/felis_catus/dna/Felis_catus.Felis_catus_9.0.dna.toplevel.fa.gz
gunzip ${OUTDIR}/reference_genomes/Felis_catus.Felis_catus_9.0.dna.toplevel.fa.gz

# 2.2 - Index reference genome
docker run -v ${OUTDIR}/:/opt/data/ quay.io/biocontainers/samtools:1.22--h96c455f_0 \
    samtools faidx "/opt/data/reference_genomes/Felis_catus.Felis_catus_9.0.dna.toplevel.fa"

# 2.3 - Generate BAMs
mkdir -p ${OUTDIR}/bam_files/
docker run -v ${OUTDIR}/:/opt/data/ quay.io/biocontainers/samtools:1.22--h96c455f_0 \
    samtools view \
        -b \
        -T "/opt/data/reference_genomes/Felis_catus.Felis_catus_9.0.dna.toplevel.fa" \
        -o "/opt/data/bam_files/46643_1#5.bam" \
        "/opt/data/cram_files/46643_1#5.cram"

#### 3 - Create csv file ####

echo "sample,bam" > ${OUTDIR}/bam_files/bam_files.csv
echo "46643_1#5,$(pwd)/tests/testdata/bam_files/46643_1#5.bam" >> ${OUTDIR}/bam_files/bam_files.csv

#############################
# Getting reference genomes #
#############################

#### 1 - Retrieve genomes ####

wget -P ${OUTDIR}/reference_genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/854/865/GCF_000854865.1_ViralProj15029/GCF_000854865.1_ViralProj15029_genomic.fna.gz
wget -P ${OUTDIR}/reference_genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/850/105/GCF_000850105.1_ViralProj14686/GCF_000850105.1_ViralProj14686_genomic.fna.gz
gunzip ${OUTDIR}/reference_genomes/GCF_000854865.1_ViralProj15029_genomic.fna.gz
gunzip ${OUTDIR}/reference_genomes/GCF_000850105.1_ViralProj14686_genomic.fna.gz

#### 2 - Create csv file ####

echo "organism,reference" > ${OUTDIR}/reference_genomes/reference_genomes.csv
echo "feline_immunodeficiency_virus,$(pwd)/tests/testdata/reference_genomes/GCF_000854865.1_ViralProj15029_genomic.fna" >> ${OUTDIR}/reference_genomes/reference_genomes.csv
echo "feline_leukemia_virus,$(pwd)/tests/testdata/reference_genomes/GCF_000850105.1_ViralProj14686_genomic.fna" >> ${OUTDIR}/reference_genomes/reference_genomes.csv
