// One arm's null occupancy table from its shuffle simulations.
//
// Per arm, because a threshold learned under one force field does not
// transfer to another: enumerate_arms.py writes null jobs for every arm for
// exactly that reason, and CALL_SITES for an arm reads only this arm's table.
// bin/assemble_null.py refuses an incomplete null rather than thresholding on
// less than was declared.
process ASSEMBLE_NULL {
    label 'analysis'
    tag "${arm}"

    container params.containers['cgas-python']

    input:
    tuple val(arm), path(occupancy, stageAs: 'occ/*')
    path panel_sheets, stageAs: 'panel/*'
    val replicates

    output:
    tuple val(arm), path("null_occupancy_${prefix}.tsv"), emit: null_occupancy
    path "versions.yml"                                , emit: versions

    script:
    prefix = arm.replaceAll(/[^A-Za-z0-9._-]/, '_')
    """
    set -euo pipefail
    assemble_null.py \\
        --arm '${arm}' \\
        --panel-sheets panel/* \\
        --occupancy occ/* \\
        --replicates ${replicates} \\
        --out null_occupancy_${prefix}.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: "\$(python3 -c 'import platform; print(platform.python_version())')"
	    pandas: "\$(python3 -c 'import pandas; print(pandas.__version__)')"
	END_VERSIONS
    """

    stub:
    prefix = arm.replaceAll(/[^A-Za-z0-9._-]/, '_')
    """
    set -euo pipefail
    printf 'sequence_id\\tshuffle_id\\treplicate\\tposition\\tdwell_frac\\n' > null_occupancy_${prefix}.tsv
    for f in occ/*; do
        tail -n +2 "\$f" | awk -F'\\t' 'BEGIN{OFS="\\t"} {split(\$1,a,"__sh"); print a[1], (a[2]==""?1:a[2]), \$3, \$4, \$5}' \\
            >> null_occupancy_${prefix}.tsv
    done
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
