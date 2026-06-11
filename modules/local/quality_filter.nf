/*
 * QUALITY_FILTER
 *
 * Chopper filters reads by quality score and length.
 *
 * Why Q10?
 *   ONT reads have a per-base error rate of roughly 5–15 %.  Q10 corresponds
 *   to ~90 % accuracy per base.  Reads below this are more noise than signal
 *   and their inclusion increases the N-content of the consensus.
 *
 * Why 380–700 bp?
 *   The ITS2 amplicon for Culicidae is typically 380–500 bp.  The upper
 *   bound of 700 bp catches real reads with slight library variation while
 *   excluding chimeric reads that survived Porechop, which tend to be much
 *   longer than the expected amplicon size.
 */

process QUALITY_FILTER {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/filtered_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(trimmed_fastq)

    output:
    tuple val(run_name), val(barcode), path("${barcode}_filtered.fastq.gz"),
          emit: fastq

    script:
    """
    BEFORE=\$(zcat ${trimmed_fastq} | awk 'NR%4==1' | wc -l)

    zcat ${trimmed_fastq} | \
        chopper \
            --quality ${params.min_quality} \
            --minlength ${params.min_length} \
            --maxlength 700 \
        2>/dev/null | \
        gzip > ${barcode}_filtered.fastq.gz

    AFTER=\$(zcat ${barcode}_filtered.fastq.gz | awk 'NR%4==1' | wc -l)
    PCT=0
    [ "\$BEFORE" -gt 0 ] && PCT=\$(( AFTER * 100 / BEFORE ))
    echo "  ${barcode}: \$BEFORE → \$AFTER reads (\${PCT}% kept)"
    """
}
