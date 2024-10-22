# :sparkles: *map-to-genome*: a pipeline to further explore SPARKI's hits :sparkles:

## Introduction

*map-to-genome* is a pipeline written in NextFlow that allows a further verification of SPARKI's hits. Say SPARKI has spotted HPV16 as a significant hit (i.e. with a high minimiser proportion and statistically relevant) in your samples and you'd like to further investigate and validate those hits for a publication. You can use this pipeline to help you achieve that!

For further information on [SPARKI](https://gitlab.internal.sanger.ac.uk/team113_projects/jb62-projects/sparki) and our end-to-end pathogen identification pipeline, [*sparki-nf*](https://gitlab.internal.sanger.ac.uk/team113_projects/jb62-projects/sparki-nf), please refer to these tools' repositories.

## Pipeline summary

Below is a summary of what the pipeline *map-to-genome* does:

- It creates an index for each reference genome provided as input using `bwa index`.
- It takes the unmapped reads of all samples provided as input and aligns them against all reference genomes provided as input using `bwa mem`; PCR duplicates are marked up afterwards using `samtools markdup`
- It calculates key mapping statistics for each 'sample-genome' pair, including:
- - The number of mapped and unmapped reads.
- - The mean and median mapping quality across all mapped reads.
- - The proportion of PCR duplicates across mapped reads.
- - The proportion of the genome that was covered during the mapping process.
- It collates the mapping statistics of all sample-genome pairs into a single report.

## Inputs

- `bam_files`: this must be a `.csv` file containing 2 columns:
- - `sample`: the `sample` column must have sample IDs.
- - `bam`: the `bam` column must have paths to SAM/BAM/CRAM files.
- `ref_genomes`: this must be a `.csv` file containing 2 columns:
- - `organism`: the `organism` column must have the names of the organisms you'd like to investigate (e.g. `HPV16`)
- - `reference`: the `reference` column must have paths to FASTA files.
- `outdir`: this is the path to an output directory, where all results will be saved to.

## Usage
```
module load nextflow

nextflow run main.nf -params-file params.json -c nextflow.config -profile farm22
```

