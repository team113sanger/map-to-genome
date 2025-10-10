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
    tuple val(SAMPLE_ID), path("*.sam"), val(ORGANISM), path(REFERENCE), emit: sam_file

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
    tuple val(SAMPLE_ID), path(SAM), val(ORGANISM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), path("*.bam"), val(ORGANISM), path(REFERENCE), emit: bam_file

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
    publishDir "${params.outdir}/bed/samples/", pattern: "*.bed"
    container "quay.io/biocontainers/bedtools:2.31.1--h13024bc_3"

    input:
    tuple val(SAMPLE_ID), path(BAM), val(ORGANISM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), path(BAM), path("*.bed"), val(ORGANISM), path(REFERENCE), emit: sample_bed

    script:
    """
    bedtools bamtobed -i ${BAM} > ${SAMPLE_ID}_${ORGANISM}.bed
    """
}

process FASTA_TO_BED {
    publishDir "${params.outdir}/bed/organisms/", pattern: "*.bed"
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), path(BAM), path(SAMPLE_BED), val(ORGANISM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), path(BAM), path(SAMPLE_BED), path("*.bed"), val(ORGANISM), path(REFERENCE), emit: sample_and_organism_bed

    script:
    """
    samtools faidx -o ref.fai ${REFERENCE}
    echo -e "\$(cut -f1 ref.fai)\t1\t\$(cut -f2 ref.fai)\t\$(cut -f1 ref.fai)" \
        > ${ORGANISM}.bed
    """
}

process GET_MAPPING_STATS {
    //publishDir "${params.outdir}/mapping_stats/", pattern: "*.csv"
    container "quay.io/biocontainers/samtools:1.22--h96c455f_0"

    input:
    tuple val(SAMPLE_ID), path(BAM), path(SAMPLE_BED), path(ORGANISM_BED), val(ORGANISM), path(REFERENCE)

    output:
    tuple val(SAMPLE_ID), path(BAM), path(SAMPLE_BED), path(ORGANISM_BED), val(ORGANISM), path(REFERENCE), path("*.csv"), emit: mapping_stats_before_coverage

    script:
    """
    # Count all reads.
    ALL_COUNT=\$(samtools view -c ${BAM})

    # Count unmapped reads.
    UNMAPPED_COUNT=\$(samtools view -c -f 4 ${BAM})

    # Count mapped reads.
    MAPPED_COUNT=\$(samtools view -c -F 4 ${BAM})

    # Get mean and median mapping qualities for the mapped reads.
    MEAN_AND_MEDIAN=\$(samtools view -F 4 ${BAM} | awk '{print \$5}' | sort | datamash -t, mean 1 median 1)
    if [ -z \${MEAN_AND_MEDIAN} ]; then MEAN_AND_MEDIAN="0,0"; fi

    # Get min observed mapping quality for the mapped reads.
    MIN_VAL=\$(samtools view -F 4 ${BAM} | awk '{print \$5}' | sort -n | head -1)
    if [ -z \${MIN_VAL} ]; then MIN_VAL="0"; fi

    # Get max observed mapping quality for the mapped reads.
    MAX_VAL=\$(samtools view -F 4 ${BAM} | awk '{print \$5}' | sort -n | tail -1)
    if [ -z \${MAX_VAL} ]; then MAX_VAL="0"; fi

    # Count duplicates.
    DUPLICATE_COUNT=\$(samtools view -c -f 1024 ${BAM})

    # Save values to output file.
    echo "\${ALL_COUNT},\${UNMAPPED_COUNT},\${MAPPED_COUNT},\${MEAN_AND_MEDIAN},\${MIN_VAL},\${MAX_VAL},\${DUPLICATE_COUNT}" \
        > ${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv
    """
}

process GET_COVERAGE {
    publishDir "${params.outdir}/mapping_stats/", pattern: "*.csv"
    container "quay.io/biocontainers/bedtools:2.31.1--h13024bc_3"

    input:
    tuple val(SAMPLE_ID), path(BAM), path(SAMPLE_BED), path(ORGANISM_BED), val(ORGANISM), path(REFERENCE), path(STATS)

    output:
    tuple val(SAMPLE_ID), path("*.csv"), val(ORGANISM), path(REFERENCE), emit: mapping_stats_after_coverage

    script:
    """
    # Get genome coverage.
    COVERAGE=\$(bedtools coverage -a ${ORGANISM_BED} -b ${SAMPLE_BED} | awk '{print \$8}')
    echo "\$(cat ${STATS}),\${COVERAGE}" > ${SAMPLE_ID}_${ORGANISM}_mapping_stats_and_coverage.csv
    """

    stub:
    """
    touch ${SAMPLE_ID}_${ORGANISM}_mapping_stats_and_coverage.csv
    """
}

process COLLATE_MAPPING_STATS {
    publishDir "${params.outdir}"

    input:
    val ALL_MAPPING_STATS
    path MAPPING_STATS_DIR

    output:
    path "*.csv"

    script:
    """
    echo "sample,organism,all_count,unmapped_count,mapped_count,mapped_mean_qual,mapped_median_qual,mapped_min_qual,mapped_max_qual,duplicate_count,genome_coverage" \
        > collated_mapping_stats.csv

    for STATS in ${MAPPING_STATS_DIR}/*.csv; do

        echo \${STATS}
            
        SAMPLE_ID=\$(basename \${STATS} | awk -F '_' '{print \$1}')
        ORGANISM=\$(basename \${STATS} | awk -F '_' '{print \$2}')
        VALUES=\$(cat \${STATS})

        echo "\${SAMPLE_ID},\${ORGANISM},\${VALUES}" >> collated_mapping_stats.csv

    done
    """

    stub:
    """
    touch collated_mapping_stats.csv
    """
}
