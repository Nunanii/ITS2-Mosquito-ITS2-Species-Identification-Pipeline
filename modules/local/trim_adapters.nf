/*
 * TRIM_ADAPTERS
 *
 * Porechop removes sequencing adapters that ONT ligates to both ends of every
 * read.  Without trimming, adapter sequence causes spurious mismatches at read
 * ends and can confuse the minimap2 alignment score.
 *
 * --discard_middle removes chimeric reads — reads where two separate DNA
 * molecules were ligated end-to-end during library prep.  In ITS2 work these
 * would produce a consensus with sequence from two different species merged
 * into one read, which is worse than no read at all.
 */

process TRIM_ADAPTERS {

    tag "${run_name}/${barcode}"
    label 'process_medium'

    publishDir "${params.outdir}/${run_name}/trimmed_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(raw_fastq)

    output:
    tuple val(run_name), val(barcode), path("${barcode}_trimmed.fastq.gz"),
          emit: fastq

    script:
    """
    # --threads    : parallel worker threads inside Porechop
    # --discard_middle : drop chimeric reads (two molecules ligated together)
    porechop \
        -i ${raw_fastq} \
        -o ${barcode}_trimmed.fastq.gz \
        --threads ${params.threads_porechop} \
        --discard_middle \
        2>${barcode}_porechop.log

    N=\$(zcat ${barcode}_trimmed.fastq.gz | awk 'NR%4==1' | wc -l)
    echo "  ${barcode}: \$N reads after adapter trimming"
    """
}
