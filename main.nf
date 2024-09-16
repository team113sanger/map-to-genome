#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { GET_UNMAPPED_READS; INDEX_GENOME; MAP_TO_GENOME; GET_MAPPING_STATS; COLLATE_MAPPING_STATS } from './modules/modules.nf'

workflow {
    
    /*************************/
    /**** Load input data ****/
    /*************************/

    // BAM files.
    bams = Channel.fromPath(params.bam_files)       
        .splitCsv(header: true, sep: ",")
        .map { row -> tuple(row.sample_id, row.bam_path) }

    // Reference genomes.
    ref_genomes = Channel.fromPath(params.ref_genomes)       
        .splitCsv(header: true, sep: ",")
        .map { row -> tuple(row.organism, row.reference_prefix) }

    /************************/
    /**** Start analysis ****/
    /************************/

    // Get unmapped reads from each BAM file.
    GET_UNMAPPED_READS(bams)
        .set { fastqs }

    // Index reference genomes.
    INDEX_GENOME(ref_genomes)

    // Create combinations between FASTQ pairs and reference genomes.
    combined = fastqs.combine(INDEX_GENOME.out.ref_genome_files)
    combined.view()

    // Align unmapped reads against given reference genomes.
    MAP_TO_GENOME(combined)

    // Obtain mapping statistics for each sample.
    GET_MAPPING_STATS(MAP_TO_GENOME.out.bam)

    // Collect paths to mapping statistics files.
    GET_MAPPING_STATS.out.mapping_stats
        .map { it[1] }
        .collect()
        .set { all_mapping_stats }

    mapping_stats_dir = file("${params.outdir}/mapping_stats")
    
    // Collate mapping statistics
    COLLATE_MAPPING_STATS(
        all_mapping_stats,
        mapping_stats_dir
    )

}
