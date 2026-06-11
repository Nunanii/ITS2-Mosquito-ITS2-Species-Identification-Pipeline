/*
 * workflows/its2.nf — ITS2 main workflow
 *
 * Pipeline stages:
 *   1.  BUILD_REFERENCE   — download curated ITS2 reference sequences from NCBI
 *                           (cached permanently with storeDir — only runs once)
 *   2.  CONCAT_FASTQ      — merge MinKNOW per-file chunks into one FASTQ per barcode
 *   3.  TRIM_ADAPTERS     — Porechop: remove sequencing adapters + chimeric reads
 *   4.  QUALITY_FILTER    — Chopper: Q≥10, 380–700 bp (ITS2 amplicon range)
 *   5.  GENERATE_CONSENSUS — two-phase mapping:
 *                            Phase 1: map all reads to full reference panel → pick
 *                                     best reference by mapped-read count
 *                            Phase 2: remap to that single reference → samtools
 *                                     consensus → optional iterative refinement
 *   6.  MEDAKA_POLISH     — neural-network polishing (optional, skipped if use_medaka=false)
 *   7.  BLAST_REMOTE      — remote NCBI nt BLAST restricted to Culicidae
 *   8.  WRITE_SUMMARY     — per-barcode TSV/CSV with species call, QC verdict
 *   9.  BUILD_TREE        — MAFFT alignment + FastTree phylogenetic tree across
 *                           all passing barcodes in all runs
 */

include { BUILD_REFERENCE    } from '../modules/local/build_reference'
include { CONCAT_FASTQ       } from '../modules/local/concat_fastq'
include { TRIM_ADAPTERS      } from '../modules/local/trim_adapters'
include { QUALITY_FILTER     } from '../modules/local/quality_filter'
include { GENERATE_CONSENSUS } from '../modules/local/generate_consensus'
include { MEDAKA_POLISH      } from '../modules/local/medaka_polish'
include { BLAST_REMOTE       } from '../modules/local/blast_remote'
include { WRITE_SUMMARY      } from '../modules/local/write_summary'
include { BUILD_TREE         } from '../modules/local/build_tree'

workflow ITS2_WORKFLOW {

    // ── Step 1: Build curated ITS2 reference (runs once, cached forever) ────
    BUILD_REFERENCE()
    ref_ch = BUILD_REFERENCE.out.ref

    // ── Discover barcodes from all requested run folders ──────────────────
    // Emits one item per barcode: [run_name, barcode, barcode_dir_path]
    barcode_ch = Channel
        .fromList(params.runs.tokenize(','))
        .flatMap { run_name ->
            def run_dir = file("${params.base_dir}/${run_name}")
            if (!run_dir.exists()) {
                log.warn "Run directory not found: ${run_dir}"
                return []
            }

            // MinKNOW always creates a timestamped session subdirectory
            // e.g. 20260424_1058_X3_FBA62124_ab12cd34
            def session_dirs = run_dir.listFiles()
                                      ?.findAll { it.isDirectory() && it.name =~ /^\d{8}_/ }
                                      ?.sort()
            if (!session_dirs) {
                log.warn "No MinKNOW session directory found in ${run_dir}"
                return []
            }

            def fastq_pass = session_dirs[0].resolve('fastq_pass')
            if (!fastq_pass.exists()) {
                log.warn "No fastq_pass directory found in ${session_dirs[0]}"
                return []
            }

            // Filter barcodes by data size — skip tiny ones that likely have no signal
            fastq_pass.listFiles()
                ?.findAll { it.isDirectory() && it.name.startsWith('barcode') }
                ?.findAll { dir ->
                    def size_bytes = dir.toFile().listFiles()
                                        ?.collect { it.length() }
                                        ?.sum() ?: 0
                    def size_mb = size_bytes / (1024 * 1024)
                    size_mb >= params.threshold_mb.toInteger()
                }
                ?.collect { dir -> tuple(run_name, dir.name, dir) }
                ?: []
        }

    // ── Step 2–4: Pre-processing per barcode ─────────────────────────────
    CONCAT_FASTQ(barcode_ch)
    TRIM_ADAPTERS(CONCAT_FASTQ.out.fastq)
    QUALITY_FILTER(TRIM_ADAPTERS.out.fastq)

    // ── Step 5: Two-phase consensus generation ───────────────────────────
    // Combine each filtered FASTQ with the shared reference (value channel)
    consensus_input = QUALITY_FILTER.out.fastq
        .combine(ref_ch)

    GENERATE_CONSENSUS(consensus_input)

    // ── Step 6: Optional Medaka polishing ────────────────────────────────
    // Join the consensus draft with its corresponding filtered FASTQ
    // (Medaka re-polishes the draft using the original ONT reads)
    if (params.use_medaka.toBoolean()) {
        medaka_input = GENERATE_CONSENSUS.out.draft
            .join(QUALITY_FILTER.out.fastq, by: [0, 1])
            .map { run_name, barcode, draft_fa, qc_txt, filtered_fq ->
                   tuple(run_name, barcode, draft_fa, filtered_fq) }

        MEDAKA_POLISH(medaka_input)
        polished_ch = MEDAKA_POLISH.out.consensus
    } else {
        // No Medaka — rename draft output to match polished channel structure
        polished_ch = GENERATE_CONSENSUS.out.draft
            .map { run_name, barcode, draft_fa, qc_txt ->
                   tuple(run_name, barcode, draft_fa) }
    }

    // ── Step 7: Remote BLAST (Culicidae-restricted) ───────────────────────
    BLAST_REMOTE(polished_ch)

    // ── Step 8: Write per-barcode summary ────────────────────────────────
    summary_input = polished_ch
        .join(BLAST_REMOTE.out.blast, by: [0, 1])
        .join(GENERATE_CONSENSUS.out.draft.map { rn, bc, fa, qc -> tuple(rn, bc, qc) },
              by: [0, 1])

    WRITE_SUMMARY(summary_input)

    // ── Step 9: Phylogenetic tree across all passing barcodes ─────────────
    // Collect every polished consensus FASTA into a single list, then
    // align with MAFFT and build a tree with FastTree.
    // We need at least 3 sequences for a meaningful tree.
    all_consensus = polished_ch
        .map { run_name, barcode, fa -> fa }
        .collect()

    BUILD_TREE(all_consensus)
}
