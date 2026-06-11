/*
 * MEDAKA_POLISH
 *
 * Medaka is a neural-network polisher trained on ONT data.  It corrects
 * systematic homopolymer-length errors that majority vote cannot fix —
 * the pore consistently miscounts runs of the same base (e.g. AAAA vs AAAAA)
 * in the same direction, so those errors appear in every read and survive
 * into the samtools consensus.  Medaka's RNN was trained to recognise and
 * correct these pore-specific patterns.
 *
 * Model choice:
 *   r1041_e82_400bps_sup_v5.0.0 → R10.4.1 flow cell + SUP basecalling.
 *   Run: medaka tools list_models   to see all available options.
 *   Using the wrong model is worse than no polishing at all.
 *
 * medaka 2.x renamed the command from medaka_consensus to medaka consensus.
 * This process tries the old name first, then the new subcommand form.
 * If both fail (e.g. GPU not available, model mismatch), it falls back
 * gracefully to the samtools draft — the pipeline continues either way.
 */

process MEDAKA_POLISH {

    tag "${run_name}/${barcode}"
    label 'process_high'

    input:
    tuple val(run_name), val(barcode),
          path(draft_fasta),
          path(filtered_fastq)

    output:
    tuple val(run_name), val(barcode),
          path("${barcode}_polished.fasta"),
          emit: consensus

    script:
    def label = "${barcode}"
    """
    mkdir -p medaka_out

    # medaka 1.x uses medaka_consensus; medaka 2.x uses medaka consensus.
    # Try old form first, then new, then fall back to the draft.
    if command -v medaka_consensus &>/dev/null; then
        medaka_consensus \
            -i ${filtered_fastq} \
            -d ${draft_fasta} \
            -o medaka_out \
            -t ${params.threads_medaka} \
            -m ${params.medaka_model} \
            2>medaka.log \
            || echo "  ${label}: medaka_consensus exited non-zero — will fall back to draft"
    elif command -v medaka &>/dev/null; then
        medaka consensus \
            --model ${params.medaka_model} \
            --threads ${params.threads_medaka} \
            ${filtered_fastq} ${draft_fasta} medaka_out/consensus.fasta \
            2>medaka.log \
            || echo "  ${label}: medaka consensus exited non-zero — will fall back to draft"
    else
        echo "  ${label}: medaka not found — falling back to draft" >&2
    fi

    if [ -s medaka_out/consensus.fasta ]; then
        sed "s/^>.*/>${label}/" medaka_out/consensus.fasta > ${label}_polished.fasta
        echo "  ${label}: Medaka polishing complete"
    else
        echo "  ${label}: falling back to samtools draft" >&2
        cp ${draft_fasta} ${label}_polished.fasta
    fi
    """
}
