process GET_UNMAPPED_READS {
    publishDir "${params.outdir}/fastq_files/", pattern: "*.fq"
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), path(BAM)

    output:
    tuple val(SAMPLE_ID), path("*_1.fq"), path("*_2.fq"), emit: fastq_files

    script:
    """
    samtools view -b -f 4 ${BAM} | \
    samtools collate - -u -O | \
    samtools fastq \
        -c 6 \
        -@ 8 \
        -1 ${SAMPLE_ID}_1.fq \
        -2 ${SAMPLE_ID}_2.fq \
        -0 /dev/null \
        -s /dev/null \
        -n
    """

    stub:
    """
    touch ${SAMPLE_ID}_1.fq
    touch ${SAMPLE_ID}_2.fq
    """
}

process INDEX_GENOME {
    container "quay.io/biocontainers/bwa:0.7.19--h577a1d6_1"

    input:
    tuple val(ORGANISM), path(REFERENCE)

    output:
    tuple val(ORGANISM), path(REFERENCE), path("*.amb"), path("*.ann"), path("*.bwt"), path("*.pac"), path("*.sa"), emit: ref_genome_files

    script:
    """
    bwa index ${REFERENCE}
    """

    stub:
    """
    touch ${ORGANISM}.fa.amb
    touch ${ORGANISM}.fa.ann
    touch ${ORGANISM}.fa.bwt        
    touch ${ORGANISM}.fa.pac
    touch ${ORGANISM}.fa.sa
    """
}

process MAP_TO_GENOME {
    container "quay.io/biocontainers/bwa:0.7.19--h577a1d6_1"

    input:
    tuple val(SAMPLE_ID), path(FASTQ1), path(FASTQ2), val(ORGANISM), path(REFERENCE), path(INDEX_AMB), path(INDEX_ANN), path(INDEX_BWT), path(INDEX_PAC), path(INDEX_SA)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path("*.sam"), path(REFERENCE), emit: sam_file

    script:
    """
    bwa mem -t 2 ${REFERENCE} ${FASTQ1} ${FASTQ2} > ${SAMPLE_ID}_${ORGANISM}_mapping.sam
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_mapping.sam
    """
}

process MARK_PCR_DUPLICATES {
    publishDir "${params.outdir}/bam_files/", pattern: "*.bam"
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path("*.bam"), path(REFERENCE), emit: bam_file

    script:
    """
    samtools collate -u -O ${SAM} | \
    samtools fixmate -@ 2 -m -u - - | \
    samtools sort -@ 2 -u - | \
    samtools markdup -@ 2 - ${SAMPLE_ID}_${ORGANISM}_mapping_sorted.dupmarked.bam
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_mapping_sorted.dupmarked.bam
    """
}

process BAM_TO_BED {
    publishDir "${params.outdir}/bed/samples/", pattern: "*sample.bed"
    container "quay.io/biocontainers/bedtools:2.31.1--h13024bc_3"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(BAM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path("*.bed"), path(BAM), path(REFERENCE), emit: sample_bed

    script:
    """
    bedtools bamtobed -i ${BAM} > ${SAMPLE_ID}_${ORGANISM}_sample.bed
    """
}

process FASTA_TO_BED {
    publishDir "${params.outdir}/bed/organisms/", pattern: "*organism.bed"
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAMPLE_BED), path(BAM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAMPLE_BED), path("*.bed"), path(BAM), emit: sample_and_organism_bed

    script:
    """
    samtools faidx -o ref.fai ${REFERENCE}
    echo -e "\$(cut -f1 ref.fai)\t1\t\$(cut -f2 ref.fai)\t\$(cut -f1 ref.fai)" \
        > ${ORGANISM}_organism.bed
    """
}

process EXTRACT_READ_INFO {
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAMPLE_BED), path(ORGANISM_BED), path(BAM)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAMPLE_BED), path(ORGANISM_BED), path("*read_numbers.csv"), path("*mapq_scores.txt"), emit: read_info

    script:
    """
    # Count all reads.
    samtools view -c ${BAM} > ${SAMPLE_ID}_${ORGANISM}_read_numbers.csv

    # Count unmapped reads.
    samtools view -c -f 4 ${BAM} >> ${SAMPLE_ID}_${ORGANISM}_read_numbers.csv

    # Count mapped reads.
    samtools view -c -F 4 ${BAM} >> ${SAMPLE_ID}_${ORGANISM}_read_numbers.csv

    # Count duplicates.
    samtools view -c -f 1024 ${BAM} >> ${SAMPLE_ID}_${ORGANISM}_read_numbers.csv 

    # Get mapping quality (MAPQ) scores and save them to output file.
    samtools view -F 4 ${BAM} | awk '{print \$5}' | sort -n \
        > ${SAMPLE_ID}_${ORGANISM}_mapq_scores.txt
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_read_numbers.csv
    touch ${SAMPLE_ID}_${ORGANISM}_mapq_scores.txt
    """
}

process GET_COVERAGE {
    container "quay.io/biocontainers/bedtools:2.31.1--h13024bc_3"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(SAMPLE_BED), path(ORGANISM_BED), path(READ_NUMBERS), path(MAPQ_SCORES)

    output:
    tuple val(SAMPLE_ID), val(ORGANISM), path(READ_NUMBERS), path(MAPQ_SCORES), path("*coverage.txt"), emit: read_info_and_coverage

    script:
    """
    # Get genome coverage.
    bedtools coverage -a ${ORGANISM_BED} -b ${SAMPLE_BED} | awk '{print \$8}' > \
        ${SAMPLE_ID}_${ORGANISM}_coverage.txt
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_coverage.txt
    """
}

process COLLATE_READ_INFO_AND_COVERAGE {
    publishDir "${params.outdir}/mapping_stats/"
    container "rocker/r-ver:4.4.0"

    input:
    tuple val(SAMPLE_ID), val(ORGANISM), path(READ_NUMBERS), path(MAPQ_SCORES), path(COVERAGE)

    output:
    tuple val(SAMPLE_ID), path("*mapping_stats.csv"), emit: mapping_stats

    script:
    """
    #!/usr/bin/env Rscript

    read_numbers <- scan("${READ_NUMBERS}")
    mapq_scores <- scan("${MAPQ_SCORES}")
    coverage <- scan("${COVERAGE}")
    
    stats <- c(
        "sample" = "${SAMPLE_ID}",
        "organism" = "${ORGANISM}",
        "all_count" = read_numbers[1],
        "unmapped_count" = read_numbers[2],
        "mapped_count" = read_numbers[3],
        "mapped_mean_qual" = mean(mapq_scores),
        "mapped_median_qual" = median(mapq_scores),
        "mapped_min_qual" = min(mapq_scores),
        "mapped_max_qual" = max(mapq_scores),
        "genome_coverage" = coverage[1],
        "duplicate_count" = read_numbers[4]
    )

    df <- as.data.frame(t(stats))
    write.csv(df, "${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv", row.names = FALSE)
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv
    """
}

process COLLATE_ALL_SAMPLE_GENOME_PAIRS {
    publishDir "${params.outdir}"
    container "rocker/r-ver:4.4.0"

    input:
    path ALL_MAPPING_STATS

    output:
    path "*.csv"

    script:
    """
    #!/usr/bin/env Rscript

    files <- list.files(
        path = ".",
        pattern = "*_mapping_stats.csv", 
        full.names = TRUE
    )
    dfs <- lapply(files, read.csv)
    merged_df <- do.call(rbind, dfs)

    write.csv(merged_df, "collated_mapping_stats.csv", row.names = FALSE)
    """

    stub:
    """
    touch collated_mapping_stats.csv
    """
}
