/*
 * CONCAT_FASTQ
 *
 * MinKNOW splits sequencing output into many small FASTQ chunks
 * (typically one per ~4000 reads).  This process merges all chunks for a
 * single barcode into one FASTQ.gz so every downstream step sees one file.
 *
 * The merge is a plain zcat | gzip — no deduplication or reordering.
 * Read order within the merged file is arbitrary but that does not matter
 * for minimap2 or Chopper, both of which treat reads independently.
 */

process CONCAT_FASTQ {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/concatenated_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(barcode_dir)

    output:
    tuple val(run_name), val(barcode), path("${barcode}_all.fastq.gz"),
          emit: fastq

    script:
    """
    # zcat handles both .fastq.gz and .fastq; the glob picks up all chunks
    # in the barcode directory regardless of the ONT naming convention used
    zcat ${barcode_dir}/*.fastq.gz 2>/dev/null | gzip > ${barcode}_all.fastq.gz

    N_READS=\$(zcat ${barcode}_all.fastq.gz | awk 'NR%4==1' | wc -l)
    echo "  ${barcode}: \$N_READS reads concatenated"
    """
}
