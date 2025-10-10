#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include {
    GET_UNMAPPED_READS ;
    INDEX_GENOME ;
    MAP_TO_GENOME ;
    MARK_PCR_DUPLICATES ;
    BAM_TO_BED ;
    FASTA_TO_BED ;
    GET_MAPPING_STATS ;
    GET_COVERAGE ;
    COLLATE_MAPPING_STATS
} from './modules/modules.nf'

workflow {

    /*************************/
    /**** Load input data ****/
    /*************************/

    // BAM files.
    bams = Channel.fromPath(params.bam_files)
        .splitCsv(header: true, sep: ",")
        .map { row -> tuple(row.sample, row.bam) }

    // Reference genomes.
    ref_genomes = Channel.fromPath(params.ref_genomes)
        .splitCsv(header: true, sep: ",")
        .map { row -> tuple(row.organism, row.reference) }

    /************************/
    /**** Start analysis ****/
    /************************/

    // Get unmapped reads from each BAM file.
    GET_UNMAPPED_READS(bams).set { fastqs }

    // Index reference genomes.
    INDEX_GENOME(ref_genomes).set { indexed_ref_genomes }

    // Create combinations between FASTQ pairs and reference genomes.
    combined = fastqs.combine(indexed_ref_genomes)

    // Align unmapped reads against given reference genomes.
    MAP_TO_GENOME(combined)

    // Mark PCR duplicates.
    MARK_PCR_DUPLICATES(MAP_TO_GENOME.out.sam_file)

    // Get BEDs from BAM files.
    BAM_TO_BED(MARK_PCR_DUPLICATES.out.bam_file)

    // Get BED from FASTA files.
    FASTA_TO_BED(BAM_TO_BED.out.sample_bed)

    // Obtain mapping statistics for each sample.
    GET_MAPPING_STATS(FASTA_TO_BED.out.sample_and_organism_bed)

    // Get coverage.
    GET_COVERAGE(GET_MAPPING_STATS.out.mapping_stats_before_coverage)

    // Collect paths to mapping statistics files.
    GET_COVERAGE.out.mapping_stats_after_coverage
        .map { it[1] }
        .collect()
        .set { all_mapping_stats }

    mapping_stats_dir = file("${params.outdir}/mapping_stats/")

    // Collate mapping statistics
    COLLATE_MAPPING_STATS(
        all_mapping_stats,
        mapping_stats_dir,
    )
}
