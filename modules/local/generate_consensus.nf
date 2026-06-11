/*
 * GENERATE_CONSENSUS
 *
 * Two-phase competitive mapping strategy for ITS2:
 *
 * Phase 1 — Map all reads to the full reference panel (all species at once).
 *   samtools idxstats counts how many reads aligned to each reference sequence.
 *   We pick the reference with the highest count — that is the species the
 *   mosquito most likely belongs to.
 *
 *   Why competitive mapping rather than mapping to one species at a time?
 *   A read from An. gambiae has to outscore every other species' reference
 *   to land on An. gambiae.  This self-selects for the correct species even
 *   when closely related An. coluzzii reads are in the same pool.
 *
 * Phase 2 — Remap to the single best reference.
 *   Remapping to just one reference gives tighter alignments and higher
 *   depth at amplicon ends, which produces a more complete consensus.
 *
 * Iterative refinement (one round):
 *   After the draft consensus is called, we remap reads to it and call
 *   consensus again.  This corrects alignment-edge artefacts where reads
 *   were slightly misaligned against the curated reference rather than
 *   against sequence from their own species.
 *
 * Known fix: samtools faidx is NOT called on the N-stripped draft before
 *   iterative remapping.  The awk N-removal step produces variable-length
 *   lines that break faidx.  minimap2 does not need a .fai index —
 *   it builds its own internal index from the FASTA directly.
 *   The same fix applies: reads are converted from BAM to FASTQ via
 *   samtools fastq before being passed to minimap2 in the refinement step.
 */

process GENERATE_CONSENSUS {

    tag "${run_name}/${barcode}"
    label 'process_medium'

    publishDir "${params.outdir}/${run_name}/consensus/${barcode}", mode: 'copy',
               saveAs: { fn -> fn.endsWith('_qc.txt') ? fn : null }

    input:
    tuple val(run_name), val(barcode),
          path(filtered_fastq),
          path(ref_fasta), path(ref_fai)

    output:
    tuple val(run_name), val(barcode),
          path("${barcode}_draft.fasta"),
          path("${barcode}_qc.txt"),
          emit: draft

    script:
    """
    # ── Phase 1: Competitive mapping to full reference panel ─────────────
    # All species compete simultaneously for each read.  The species that
    # aligns best wins — no pre-filtering needed.
    echo "  ${barcode}: Phase 1 — competitive mapping to all references..."
    minimap2 -ax map-ont -t ${params.threads_minimap} \
        ${ref_fasta} ${filtered_fastq} \
        2>phase1_minimap.log | \
        samtools sort -@ ${params.threads_minimap} -o phase1.bam
    samtools index phase1.bam

    # ── Pick the best reference by read count ────────────────────────────
    # idxstats columns: ref_name, ref_length, mapped_reads, unmapped_reads
    BEST_REF=\$(samtools idxstats phase1.bam | \
        awk '\$3>0 {print \$3, \$1}' | sort -rn | head -1 | awk '{print \$2}')

    if [ -z "\$BEST_REF" ]; then
        echo "  ${barcode}: no reads mapped — skipping" >&2
        echo -e "best_ref=NONE\nmean_depth=0\nmap_rate=0\nconsensus_status=NO_MAP" \
            > ${barcode}_qc.txt
        # Write an empty placeholder so Nextflow does not fail on missing output
        echo ">no_consensus" > ${barcode}_draft.fasta
        exit 0
    fi

    MAPPED_COUNT=\$(samtools idxstats phase1.bam | \
        awk -v r="\$BEST_REF" '\$1==r{print \$3}')
    echo "  ${barcode}: best reference = \$BEST_REF (\$MAPPED_COUNT reads)"

    # ── Phase 2: Remap to single best reference ───────────────────────────
    # samtools faidx extracts the best reference sequence from the indexed
    # curated FASTA (the .fai file was built by BUILD_REFERENCE).
    echo "  ${barcode}: Phase 2 — remapping to \$BEST_REF..."
    samtools faidx ${ref_fasta} "\$BEST_REF" > best_ref.fa

    minimap2 -ax map-ont -t ${params.threads_minimap} \
        best_ref.fa ${filtered_fastq} \
        2>phase2_minimap.log | \
        samtools sort -@ ${params.threads_minimap} -o aligned.bam
    samtools index aligned.bam

    MEAN_DEPTH=\$(samtools depth aligned.bam | \
        awk '{s+=\$3; n++} END{printf "%.0f", (n>0 ? s/n : 0)}')
    MAP_RATE=\$(samtools flagstat aligned.bam | \
        awk '/primary mapped/ {match(\$0, /\\(([0-9.]+)%/, a); print (RLENGTH>0 ? a[1] : 0)}')
    [ -z "\$MAP_RATE" ] && MAP_RATE=0
    echo "  ${barcode}: depth = \${MEAN_DEPTH}x, mapping rate = \${MAP_RATE}%"

    # ── Phase 3: Initial consensus by majority vote ───────────────────────
    # --min-depth  : positions covered by fewer reads than this become N
    # --call-fract : fraction of reads that must agree on a base
    echo "  ${barcode}: calling initial consensus (min-depth ${params.min_depth_consensus})..."
    samtools consensus -f fasta \
        --min-depth ${params.min_depth_consensus} \
        --call-fract ${params.call_fraction} \
        -o draft_raw.fasta \
        aligned.bam \
        2>samtools_consensus.log

    if [ ! -s draft_raw.fasta ]; then
        echo "  ${barcode}: empty consensus (coverage too low?)" >&2
        echo -e "best_ref=\$BEST_REF\nmean_depth=\$MEAN_DEPTH\nmap_rate=\$MAP_RATE\nconsensus_status=EMPTY" \
            > ${barcode}_qc.txt
        echo ">no_consensus" > ${barcode}_draft.fasta
        exit 0
    fi

    # Strip N characters from amplicon ends — long N-stretches confuse
    # minimap2 in the next step by appearing as valid (but unresolved) sequence
    awk '/^>/{print; next} {gsub(/N/, ""); print}' draft_raw.fasta > draft_clean.fasta
    polished=draft_clean.fasta

    # ── Phase 4: Iterative refinement (one round) ─────────────────────────
    if [ "${params.iterative_refinement}" = "true" ] && [ -s "\$polished" ]; then
        echo "  ${barcode}: iterative refinement..."
        mkdir -p iter1
        cp "\$polished" iter1/ref.fa

        # minimap2 reads FASTQ, not BAM — convert first with samtools fastq.
        # We do NOT call samtools faidx on iter1/ref.fa because the N-stripped
        # FASTA has variable-length lines which would cause faidx to error.
        # minimap2 builds its own internal index and does not need a .fai file.
        samtools fastq aligned.bam | \
            minimap2 -ax map-ont -t ${params.threads_minimap} \
                iter1/ref.fa - \
                2>iter1/minimap.log | \
            samtools sort -@ ${params.threads_minimap} -o iter1/aligned.bam
        samtools index iter1/aligned.bam

        samtools consensus -f fasta \
            --min-depth ${params.min_depth_consensus} \
            --call-fract ${params.call_fraction} \
            -o iter1/refined.fasta \
            iter1/aligned.bam \
            2>iter1/samtools.log

        if [ -s iter1/refined.fasta ]; then
            polished=iter1/refined.fasta
            echo "  ${barcode}: refinement complete"
        else
            echo "  ${barcode}: refinement produced nothing — keeping draft"
        fi
    fi

    # ── Relabel and collect statistics ────────────────────────────────────
    sed "s/^>.*/>${barcode}/" "\$polished" > ${barcode}_draft.fasta

    CON_LEN=\$(grep -v "^>" ${barcode}_draft.fasta | tr -d '\n' | wc -c)
    PCT_N=\$(grep -v "^>" ${barcode}_draft.fasta | \
        awk '{n+=gsub(/N/,"N"); t+=length(\$0)} END{printf "%d", (t>0 ? int(n*100/t) : 100)}')
    echo "  ${barcode}: consensus length = \${CON_LEN} bp, N% = \${PCT_N}%"

    # Write QC metrics for downstream QC gate and summary table
    cat > ${barcode}_qc.txt <<EOF2
best_ref=\$BEST_REF
mapped_count=\$MAPPED_COUNT
mean_depth=\$MEAN_DEPTH
map_rate=\$MAP_RATE
consensus_length=\$CON_LEN
pct_n=\$PCT_N
consensus_status=OK
EOF2
    """
}
