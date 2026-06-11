/*
 * BLAST_REMOTE
 *
 * Submits each consensus to NCBI remote BLAST (blastn vs nt) with the
 * Culicidae[Organism] Entrez filter so only mosquito sequences are scored.
 *
 * Why remote BLAST?
 *   The nt database is ~4 TB and updated monthly.  Keeping a local copy
 *   current is a real overhead.  Our target is Culicidae ITS2, so the
 *   restricted search space is small — remote jobs typically finish in
 *   1–3 minutes, which is acceptable.
 *
 * Why ITS2 for mosquito ID?
 *   ITS2 (internal transcribed spacer 2) lies between the 5.8S and 28S
 *   rRNA genes.  It evolves fast enough to separate sibling species like
 *   An. gambiae and An. coluzzii but is conserved enough that universal
 *   primers amplify all Culicidae.  COI works too but ITS2 gives sharper
 *   separation within the gambiae complex.
 *
 * maxForks limits simultaneous remote jobs — too many parallel requests
 * causes NCBI to rate-limit or reject submissions.
 */

process BLAST_REMOTE {

    tag "${run_name}/${barcode}"
    label 'process_long'

    maxForks params.blast_parallel.toInteger()

    publishDir "${params.outdir}/${run_name}/blast_results", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(consensus_fasta)

    output:
    tuple val(run_name), val(barcode),
          path("${barcode}_blast.tsv"),
          emit: blast

    script:
    """
    # run_blast.py handles submit → poll → parse and writes a TSV.
    # --entrez restricts the NCBI search to Culicidae sequences only —
    # without this filter, a good Anopheles ITS2 hit could lose to a
    # bacterial sequence with a coincidentally similar region.
    run_blast.py \
        --query        ${consensus_fasta} \
        --out          ${barcode}_blast.tsv \
        --evalue       ${params.ncbi_remote_evalue} \
        --perc-id      ${params.ncbi_remote_perc_identity} \
        --max-hits     ${params.ncbi_remote_max_targets} \
        --entrez       "${params.ncbi_entrez_query}" \
        --max-attempts 3 \
        2>${barcode}_blast.log
    """
}
