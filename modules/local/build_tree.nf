/*
 * BUILD_TREE
 *
 * Builds a maximum-likelihood phylogenetic tree from all passing consensus
 * sequences across all runs.
 *
 * Why a tree?
 *   A phylogenetic tree lets you spot misidentifications immediately —
 *   a sample labelled An. gambiae that clusters with An. arabiensis stands
 *   out visually.  It also shows intraspecific variation across collection
 *   sites, which is useful for population-level analyses.
 *
 * Tools:
 *   MAFFT   — multiple sequence alignment.  --auto selects the best
 *              algorithm for the input size (FFT-NS-2 for large datasets,
 *              G-INS-i for small ones where higher accuracy is feasible).
 *
 *   FastTree — approximate maximum-likelihood tree under the GTR + CAT
 *              model.  Much faster than RAxML for typical run sizes
 *              (< 200 sequences) and accurate enough for species-level
 *              visualisation.
 *
 * The output Newick file can be visualised at https://itol.embl.de
 * (upload tree.nwk → automatic rendering).
 *
 * At least 3 sequences are needed for a meaningful tree.  If fewer are
 * available, this process exits cleanly and writes a warning file.
 */

process BUILD_TREE {

    tag "phylogenetic tree"
    label 'process_medium'

    publishDir "${params.outdir}/phylogenetic_tree", mode: 'copy'

    input:
    path(consensus_fastas)

    output:
    path("all_samples.fa"),   optional: true, emit: combined
    path("aligned.fa"),       optional: true, emit: aligned
    path("tree.nwk"),         optional: true, emit: tree
    path("tree_warning.txt"), optional: true, emit: warning

    script:
    """
    # Collect all consensus sequences into one file.
    # Skip placeholder sequences from barcodes that had no mapping.
    for fa in ${consensus_fastas}; do
        # Skip files that only contain the >no_consensus placeholder
        if grep -q "^>no_consensus" "\$fa" 2>/dev/null; then
            continue
        fi
        cat "\$fa" >> all_samples.fa
        echo "" >> all_samples.fa
    done

    N=\$(grep -c "^>" all_samples.fa 2>/dev/null || echo 0)
    echo "  Collected \$N consensus sequences for tree"

    if [ "\$N" -lt 3 ]; then
        echo "  ⚠ Need ≥ 3 sequences for a tree — only \$N available" >&2
        echo "Need at least 3 sequences. Only \$N available." > tree_warning.txt
        exit 0
    fi

    # ── MAFFT multiple alignment ──────────────────────────────────────────
    # --auto  : picks algorithm based on input size
    # --thread: parallel threads
    echo "  Aligning with MAFFT (\$N sequences)..."
    mafft --auto --thread ${params.threads_mafft} all_samples.fa > aligned.fa \
        2>mafft.log

    # ── FastTree maximum-likelihood tree ──────────────────────────────────
    # -nt  : nucleotide sequences
    # -gtr : generalised time-reversible model (appropriate for ITS2)
    echo "  Building tree with FastTree..."
    FastTree -nt -gtr aligned.fa > tree.nwk 2>fasttree.log

    echo "  ✓ Tree written to tree.nwk"
    echo "    View at: https://itol.embl.de (upload tree.nwk)"
    """
}
