process GET_UNMAPPED_READS {
    publishDir "${params.outdir}/fastq", pattern: "*.fq"
    module "samtools-1.14/python-3.12.0"

    input:
        tuple val(SAMPLE_ID), path(BAM)

    output:
        tuple val(SAMPLE_ID), 
              path("*_1.fq"), 
              path("*_2.fq"), emit: fastqs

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
    module "bwa-0.7.17"

    input:
        tuple val(ORGANISM), path(REFERENCE)

    output:
        tuple val(ORGANISM), 
              path(REFERENCE), 
              path("*.amb"),
              path("*.ann"), 
              path("*.bwt"), 
              path("*.pac"), 
              path("*.sa"), emit: ref_genome_files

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
    publishDir "${params.outdir}/bam", pattern: "*.bam"
    module "bwa-0.7.17"
    module "samtools-1.14/python-3.12.0"

    input:
        tuple val(SAMPLE_ID), 
              path(FASTQ1), 
              path(FASTQ2),
              val(ORGANISM), 
              path(REFERENCE), 
              path(INDEX_AMB), 
              path(INDEX_ANN),
              path(INDEX_BWT), 
              path(INDEX_PAC), 
              path(INDEX_SA)

    output:
        tuple val(SAMPLE_ID),
              path("*.bam"), 
              val(ORGANISM), 
              path(REFERENCE), emit: bam

    script:
        """
        bwa mem -t 2 ${REFERENCE} ${FASTQ1} ${FASTQ2} | \
        samtools sort -@ 2 -o ${SAMPLE_ID}_${ORGANISM}_mapping.bam -
        """

    stub:
        """
        touch ${SAMPLE_ID}_${ORGANISM}_mapping.bam
        """

}

process GET_MAPPING_STATS {
    publishDir "${params.outdir}/mapping_stats", pattern: "*.csv"
    module "samtools-1.14/python-3.12.0"

    input:
        tuple val(SAMPLE_ID), 
              path(BAM), 
              val(ORGANISM), 
              path(REFERENCE)

    output:
        tuple val(SAMPLE_ID), 
              path("*.csv"),
              val(ORGANISM),
              path(REFERENCE), emit: mapping_stats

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

        # Get min observed mapping quality for the mapped reads.
        MIN_VAL=\$(samtools view -F 4 ${BAM} | awk '{print \$5}' | sort -n | head -1)

        # Get max observed mapping quality for the mapped reads.
        MAX_VAL=\$(samtools view -F 4 ${BAM} | awk '{print \$5}' | sort -n | tail -1)

        # Save values to output file.
        echo "\${ALL_COUNT},\${UNMAPPED_COUNT},\${MAPPED_COUNT},\${MEAN_AND_MEDIAN},\${MIN_VAL},\${MAX_VAL}" \
            > ${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv
        """

    stub:
        """
        touch ${SAMPLE_ID}_${ORGANISM}_mapping_stats.csv
        """

}

process COLLATE_MAPPING_STATS {
    publishDir "${params.outdir}"

    input:
        val(ALL_MAPPING_STATS)
        path(MAPPING_STATS_DIR)

    output:
        path("*.csv")

    script:
        """
        echo "sample,organism,all_count,unmapped_count,mapped_count,mapped_mean_qual,mapped_median_qual,mapped_min_qual,mapped_max_qual" \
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
