/*
 * WRITE_SUMMARY
 *
 * Calls assess_confidence.py to interpret BLAST results against the QC
 * metrics and writes a per-barcode summary in both TSV and CSV formats.
 *
 * Confidence levels (Culicidae ITS2):
 *   HIGH_CONFIDENCE          — top hit ≥ 99 %, gap to 2nd hit ≥ 2 %
 *   AMBIGUOUS_SIBLING_SPECIES — top hit ≥ 99 %, gap < 2 %, same genus
 *                               (e.g. An. gambiae vs An. coluzzii — these
 *                               two are morphologically identical and their
 *                               ITS2 sequences differ by only ~1 %)
 *   AMBIGUOUS_MULTIPLE_GENERA — top hit ≥ 99 %, gap < 2 %, different genera
 *   GENUS_LEVEL_ONLY          — top hit 95–98 % (species uncertain)
 *   LOW_CONFIDENCE            — top hit < 95 %
 *   NO_HIT                    — BLAST returned no results
 */

process WRITE_SUMMARY {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/reports", mode: 'copy'

    input:
    tuple val(run_name), val(barcode),
          path(consensus_fasta),
          path(blast_tsv),
          path(qc_txt)

    output:
    tuple val(run_name), val(barcode),
          path("${barcode}_summary.tsv"),
          path("${barcode}_summary.csv"),
          emit: summary

    script:
    """
    assess_confidence.py \
        --barcode   "${barcode}" \
        --blast     ${blast_tsv} \
        --qc        ${qc_txt} \
        --min-id-species ${params.min_id_species} \
        --min-id-genus   ${params.min_id_genus} \
        --gap            ${params.borderline_gap} \
        --qc-min-depth   ${params.qc_min_depth} \
        --qc-max-pct-n   ${params.qc_max_pct_n} \
        --qc-min-len     ${params.qc_min_len} \
        --qc-max-len     ${params.qc_max_len} \
        --qc-min-map-rate ${params.qc_min_map_rate} \
        --out-tsv   ${barcode}_summary.tsv \
        --out-csv   ${barcode}_summary.csv
    """
}
