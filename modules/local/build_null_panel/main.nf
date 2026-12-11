// Mononucleotide-shuffled copies of one oligo for the matched null panel.
// bin/shuffle_panel.py does the work and documents what it guarantees:
// exact composition, distinct from the original and from each other, and
// shuffle k reproducible on its own (seeded by seed, oligo and k), so raising
// params.null_shuffles keeps the existing shuffles and their simulations.
//
// One task per oligo, not per arm: every arm simulates the SAME shuffles, so
// arms differ only in their force field, as the observed panel does.
//
// DECIDED 2026-11-25: MONONUCLEOTIDE shuffle. It preserves base composition and
// randomises arrangement. The rationale is that composition here is fixed by the
// prior ChIP data, so this null supports the specificity of that input and of
// the motifs discovered in that workflow - it asks whether the arrangement
// matters given the composition, not whether composition matters.
//
// Known limitation to state in the methods: 3SPN.2C encodes sequence-dependent
// DNA geometry and flexibility at the base-step level, so a mononucleotide
// shuffle also changes dinucleotide step statistics. An occupancy difference
// between observed and null therefore cannot, on its own, separate motif
// arrangement from altered bendability. A dinucleotide-preserving shuffle would
// isolate arrangement but is conservative, absorbing real signal if preference
// is itself a dinucleotide-level shape effect. Reporting both nulls would
// bound the answer from each side if the question becomes contested.
process BUILD_NULL_PANEL {
    label 'analysis'
    tag "${sequence_id}"

    container params.containers['cgas-python']

    input:
    tuple val(sequence_id), path(fasta)

    output:
    path "${sequence_id}_null_panel.tsv", emit: sheet
    path "shuffles/*.fa"               , emit: fastas
    path "versions.yml"                , emit: versions

    script:
    """
    set -euo pipefail
    shuffle_panel.py \\
        --fasta ${fasta} \\
        --sequence-id ${sequence_id} \\
        --shuffles ${params.null_shuffles} \\
        --seed ${params.seed} \\
        --out-dir shuffles \\
        --out-sheet ${sequence_id}_null_panel.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: "\$(python3 -c 'import platform; print(platform.python_version())')"
	    shuffle: "mononucleotide"
	    null_shuffles: "${params.null_shuffles}"
	END_VERSIONS
    """

    stub:
    """
    set -euo pipefail
    mkdir -p shuffles
    printf 'sequence_id\\tshuffle\\tsim_id\\tfasta\\tlength\\tidentity_to_original\\n' \\
        > ${sequence_id}_null_panel.tsv
    seq=\$(grep -v '^>' ${fasta} | tr -d '\\n')
    for k in \$(seq 1 ${params.null_shuffles}); do
        printf '>%s__sh%s\\n%s\\n' ${sequence_id} "\$k" "\$seq" > shuffles/${sequence_id}__sh\$k.fa
        printf '%s\\t%s\\t%s__sh%s\\t%s\\t%s\\t1.0\\n' ${sequence_id} "\$k" ${sequence_id} "\$k" \\
            "\$PWD/shuffles/${sequence_id}__sh\$k.fa" "\${#seq}" >> ${sequence_id}_null_panel.tsv
    done
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
