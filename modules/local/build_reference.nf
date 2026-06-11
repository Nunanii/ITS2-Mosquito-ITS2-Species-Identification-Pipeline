/*
 * BUILD_REFERENCE
 *
 * Downloads a curated set of ITS2 sequences for West African Culicidae from
 * NCBI Entrez and writes a multi-FASTA used for read mapping.
 *
 * This reference is NOT used for final species identification — BLAST against
 * the full nt database handles that.  We just need a reference that is close
 * enough to each species to map reads against so we can build a consensus.
 *
 * Species list covers the major malaria vectors and nuisance mosquitoes
 * documented in West Africa (see bin/build_reference_db.py for the full list).
 *
 * storeDir means Nextflow only runs this process once and then reuses the
 * cached FASTA on every subsequent run — no unnecessary re-downloads.
 */

process BUILD_REFERENCE {

    tag "ITS2 reference database"
    label 'process_low'

    storeDir "${projectDir}/db"

    output:
    tuple path("mosquito_its2_curated.fa"),
          path("mosquito_its2_curated.fa.fai"),
          emit: ref

    script:
    def api_key_env = params.ncbi_api_key ? "export NCBI_API_KEY=${params.ncbi_api_key}" : "true"
    """
    ${api_key_env}

    echo "  Downloading ITS2 reference sequences from NCBI..."
    build_reference_db.py --out mosquito_its2_curated.fa

    # Build samtools index so we can extract individual reference sequences
    # by name during the two-phase mapping step (GENERATE_CONSENSUS).
    # samtools faidx requires consistent line widths — the FASTA written by
    # build_reference_db.py uses 60 bp/line which satisfies this requirement.
    samtools faidx mosquito_its2_curated.fa
    """
}
