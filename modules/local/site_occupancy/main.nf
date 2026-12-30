// Break one trajectory's protein-DNA contact down by cGAS binding site.
//
// Runs ALONGSIDE EXTRACT_OCCUPANCY on the same trajectory and the same bead
// map, not inside it. Occupancy's headline number must not move: a campaign in
// flight has already produced it, and extract_occupancy.py is deliberately
// untouched by this feature.
//
// The bead map from GENESIS_SETUP has no res_id column - merge_cg_system.py
// never sees author numbering - so site_occupancy.py maps CG protein residues
// to the reference structure at analysis time. Adding res_id upstream instead
// would change GENESIS_SETUP's inputs, and under cache 'deep' that rehashes
// and re-runs every setup task of a running campaign.
//
// Gated on params.site_table AND params.site_reference_structure. With either
// unset the process is not instantiated, so enabling it costs nothing upstream
// and disabling it changes nothing downstream.
process SITE_OCCUPANCY {
    label 'analysis'
    tag  "${sequence_id}/${arm}/rep${replicate}"

    container params.containers['cgas-python']

    input:
    tuple val(sequence_id), val(lineage_id), val(arm), val(replicate),
          path(traj), path(bead_map)
    path sites
    path protein_structure

    output:
    tuple val(sequence_id), val(arm), path("${prefix}_site_occupancy.tsv"), emit: site_occupancy
    path "${prefix}_site_occupancy.log"                                   , emit: log
    path "versions.yml"                                                   , emit: versions

    script:
    prefix = "${sequence_id}_${arm.replaceAll(/[^A-Za-z0-9._-]/, '_')}_rep${replicate}"
    // The same convention EXTRACT_OCCUPANCY uses, so the two cannot disagree
    // about what counts as a contact. Validated numerically because a value
    // from the command line arrives as a String, so `--cg_box_size null` would
    // otherwise be the four-letter word.
    def contact_convention
    if (params.contact_minimum_image) {
        if (!params.cg_box_size.toString().isNumber() ||
            params.cg_box_size.toString().toDouble() <= 0) {
            error "params.cg_box_size must be a positive number when " +
                  "contact_minimum_image is true (got: ${params.cg_box_size})"
        }
        contact_convention = "--box-angstrom ${params.cg_box_size}"
    } else {
        contact_convention = '--raw-contacts'
    }
    """
    set -euo pipefail
    site_occupancy.py \\
        --run-dir . \\
        --bead-map ${bead_map} \\
        --sites ${sites} \\
        --protein-structure ${protein_structure} \\
        --contact-cutoff ${params.contact_cutoff} \\
        --equil-frac ${params.equil_frac} \\
        ${contact_convention} \\
        --out-tsv ${prefix}_site_occupancy.tsv \\
        2>&1 | tee ${prefix}_site_occupancy.log

    # A header-only table means no frame was analysed, which the summary above
    # would otherwise report as zeros indistinguishable from "nothing bound".
    if [ "\$(wc -l < ${prefix}_site_occupancy.tsv)" -lt 2 ]; then
        echo "${prefix}_site_occupancy.tsv has only a header: no frames were" >&2
        echo "analysed. Check equil_frac against the trajectory length." >&2
        exit 1
    fi

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
        scipy: \$(python3 -c 'import scipy; print(scipy.__version__)')
        gemmi: \$(python3 -c 'import gemmi; print(gemmi.__version__)')
    VERSIONS
    """

    stub:
    prefix = "${sequence_id}_${arm.replaceAll(/[^A-Za-z0-9._-]/, '_')}_rep${replicate}"
    """
    set -euo pipefail
    printf 'metric\\tname\\tmean\\tmedian\\tmax\\tdenominator\\n' > ${prefix}_site_occupancy.tsv
    printf 'site_coverage\\tA\\t0.0\\t0.0\\t0.0\\t6\\n' >> ${prefix}_site_occupancy.tsv
    printf 'stub\\n' > ${prefix}_site_occupancy.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
