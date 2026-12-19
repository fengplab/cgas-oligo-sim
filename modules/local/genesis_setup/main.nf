// Build CG topology and coordinates for one oligo with the GENESIS-CG-tool.
//
// aa_2_cg.jl flags RECONCILED against `aa_2_cg.jl -h` from genesis_cg_tool
// 52b13a3a (the genesis-cg image). Confirmed present, with the help's own
// types and defaults:
//   --force-field-protein (default "AICG2+")   --force-field-DNA (default "3SPN.2C")
//   --output-name   --pwmcos   -p/--pfm   --pwmcos-scale (Float64, 1.0)
//   --pwmcos-shift (Float64, 0.0)   --patch ("Append (apply patch) to .itp file")
//   --mmCIF ("Use mmCIF format PDB file as input")
// The two force-field flags are the tool's own defaults; they are passed
// explicitly so the run report records them rather than relying on a default.
//
// build_dna.jl flags RECONCILED against its -h from the same checkout:
//   -s/--sequence ("File name for DNA sequence (.fasta)")
//   -C/--cg       ("Generate CG topology and coordinates (3SPN.2C)")
//   -o/--output   ("PDB file name (output)", default "_DNA_constructed_")
//   -t/--template (Int64, default 1: 0 = ideally regular B-DNA, 1 = average)
//
// params.dna_template carries -t. DECIDED 2026-11-30: average B-DNA (1), which
// is also the tool's default; nextflow.config records what remains
// unestablished about what "average" covers.
//
// --5P ("CG: Starting from Phosphate at the 5-end") is deliberately NOT
// passed. The bead-map convention this pipeline rests on is 3n-1 beads per
// strand, because the 5' nucleotide has no DP bead; --5P would make it 3n and
// shift every nt_index by one. merge_cg_system.py already refuses a .gro whose
// first DNA residue carries a DP bead, so adding the flag fails loudly rather
// than mis-indexing - but do not add it.
//
// -p/--param is not passed either: the help notes it "will OVERWRITE the
// templated params", so it would silently replace the -t template.
//
// VERIFIED 2026-12-14 by running the real tools in a cloud session
// (genesis_cg_tool 52b13a3a, Julia 1.10, ArgParse 1.2.0; atdyn built from
// GENESIS 7c7425ce):
//   * aa_2_cg.jl --output-name X writes X.itp / X.gro with moleculetype X; it
//     appends "_cg" only when no name is given. So the name passed is cgas_cg.
//     build_dna.jl -o X writes X_cg.itp / X_cg.gro, moleculetype X_cg.
//   * atdyn reads the assembled .top, finds every ./top/ include, and runs
//     dynamics on it - once the starting coordinates do not overlap.
// STILL UNVERIFIED: [cg_ele_chain_pairs] 'ON 1 - 3 : 1 - 3' is accepted
// (the run log shows ELECT energy), but whether it is the intended pairing
// has not been checked against the manual.
//
// Worth knowing if DNA is ever passed through aa_2_cg.jl rather than built by
// build_dna.jl: --3spn-param defaults to 0, which the help glosses as "no
// params". Asking for --force-field-DNA 3SPN.2C without it yields a system
// with no DNA parameters and no error.
process GENESIS_SETUP {
    label 'analysis'

    // Hash input FILES BY CONTENT, not by name/size/timestamp.
    //
    // This is what makes a null panel extensible. BUILD_NULL_PANEL embeds
    // params.null_shuffles in its script, so raising the shuffle count reruns
    // it and regenerates every shuffle FASTA in a fresh work directory. The
    // sequences themselves are unchanged - shuffle_panel.py draws shuffle k
    // from a generator seeded by (seed, sequence_id, k), independent of S - but
    // under Nextflow's default caching the regenerated files carry new
    // timestamps, so every shuffle that had already been simulated was
    // re-simulated. Measured in a stub run: going from 4 shuffles to 6 kept
    // only the observed oligo's task and re-ran all four existing shuffles.
    //
    // With content hashing, shuffles 1..S cache and only the new ones run, so
    // a campaign can be launched at one S and extended later without paying
    // for the first S again.
    //
    // Only this process needs it. GENESIS_CG_RUN and everything downstream
    // consume THIS task's outputs, which keep their work directory when it
    // caches, so default hashing suffices for them. Confining it here also
    // keeps content hashing off the large trajectories.
    cache 'deep'

    // Unique per task: nextflow.config publishes top/ under a directory named
    // from this tag, so it must name the arm as well as the oligo.
    tag  "${sequence_id}/${arm}"

    // The published genesis-cg image (docs/containers.tsv), unless the config
    // EXPLICITLY sets params.julia_exe - only then does a local install run.
    // main.nf checks at launch that the local settings come as a set. Verified
    // in Nextflow 25.10.2: a null container runs natively even with
    // singularity.enabled = true.
    container { params.julia_exe ? null : params.containers['genesis-cg'] }

    // Everything that varies per arm travels IN the tuple. Declaring cgas_pdb
    // and pfm as separate inputs made them broadcast value channels, so every
    // arm would have received the same structure - which silently defeats the
    // whole point of a structure arm.
    // flex: [beads: "93-100,130-144", n_beads: "361", seq: "..."], all empty
    // when the structure declares no flexible spans. Bead indices are
    // positions in cgas_pdb, computed by prepare_structures.py from that file.
    input:
    tuple val(sequence_id), val(lineage_id), val(arm), val(mode), val(motif),
          path(seq_fasta), path(cgas_pdb), path(pfm), val(flex)

    output:
    tuple val(sequence_id), val(lineage_id), val(arm),
          path("${prefix}_system.top"), path("${prefix}_init.gro"),
          path("top/*")                                   , emit: system
    tuple val(sequence_id), val(arm), path("${prefix}_bead_map.tsv"), emit: bead_map
    path "${prefix}_setup.log"                             , emit: log
    path "versions.yml"                                    , emit: versions

    script:
    // The same oligo appears in several arms, so the arm goes in the filename.
    // Sanitised because arm labels contain ':' (e.g. "structure:6CT9").
    prefix = "${sequence_id}_${arm.replaceAll(/[^A-Za-z0-9._-]/, '_')}"
    // Local mode: the checkout named in the config. Container mode: the
    // image's own copy, pinned by the recipe (genesis-cg.def).
    def tool = params.julia_exe ? params.genesis_cg_tool : '/opt/genesis_cg_tool'
    // aa_2_cg.jl takes a positional PDB and reads mmCIF only with --mmCIF.
    // prepare_structures.py writes .wt.cif, so an mmCIF reaching the
    // prepared_structures sheet is the expected case, not an edge one.
    def cif_flag = cgas_pdb.name.toLowerCase() =~ /\.(cif|mmcif)(\.gz)?$/ ?
                   '--mmCIF ' : ''
    // Shell start (params.cg_start_shell_max): with it, place_protein.py draws
    // the start between the min gap and this distance from the DNA instead of
    // anywhere in the box. Validated numerically because a value supplied on
    // the command line arrives as a String, so `--cg_start_shell_max null`
    // would otherwise be the four-letter string.
    def shell_flag = ''
    if (params.cg_start_shell_max != null) {
        if (!params.cg_start_shell_max.toString().isNumber() ||
            params.cg_start_shell_max.toString().toDouble() <= 0) {
            error "params.cg_start_shell_max must be a positive number or null " +
                  "(got: ${params.cg_start_shell_max})"
        }
        shell_flag = "--max-gap ${params.cg_start_shell_max} \\\n        "
    }
    // The scripts carry a `#!/usr/bin/env julia` shebang, which needs julia on
    // PATH and ignores --project. Calling julia explicitly removes both
    // problems; inside a container the shebang is used as before.
    def jl_project = (params.julia_exe && params.julia_project) ? params.julia_project : tool
    def jl = params.julia_exe ? "${params.julia_exe} --project=${jl_project}" : ''
    // A task-local depot goes FIRST, always. Julia writes new precompilation
    // caches to the first depot and reads from the rest, and inside the
    // container the baked depot at /opt/julia-depot is READ-ONLY, so a cache
    // miss there is fatal:
    //   IOError: open("/opt/julia-depot/compiled/v1.10/ArgParse/...pidfile")
    //   read-only file system (EROFS)
    // Observed with the published image. Prepending $PWD/.julia-depot (the
    // task's own work directory, writable and private to the task) lets the
    // miss be served by a local recompile instead of killing the task, while
    // the baked cache is still used whenever it is valid.
    //
    // Appending the inherited value rather than replacing it keeps both cases
    // right: in the container it becomes
    // "$PWD/.julia-depot:/opt/julia-depot"; with a local julia and no
    // params.julia_depot it becomes "$PWD/.julia-depot:", whose trailing colon
    // is Julia's own notation for "then the default depots".
    // julia_depot is a local-install setting; the image brings its own depot.
    def depot_tail = (params.julia_exe && params.julia_depot) ?
        params.julia_depot : '\${JULIA_DEPOT_PATH:-}'
    def jl_env = "export JULIA_DEPOT_PATH=\"\$PWD/.julia-depot:${depot_tail}\"" +
                 "\n    export JULIA_PROJECT='${jl_project}'"
    def jl_version = params.julia_exe ? params.julia_exe : 'julia'
    // Flexible spans. aa_2_cg.jl --config reads a TOML whose [IDR] table names
    // beads with its own selection syntax ("a to b, c"; selection.jl). Two
    // keys, the same beads in both (coarse_graining.jl, genesis_cg_tool
    // 52b13a3a):
    //   AICG2p_IDR_nonlocal  drops every Go native contact touching them;
    //   AICG2p_IDR_local     drops the structure-based Gaussian 1-3 angle and
    //                        1-4 dihedral terms touching them, leaving the
    //                        sequence-based flexible local potential.
    // The shipped example test/coarse-graining/histone.toml declares histone
    // tails flexible exactly this way.
    //
    // The TOML carries NO comments: genesis_cg_tool's own TOML reader splits
    // any line containing '=' as a key, comment or not.
    def flex_beads = (flex?.beads ?: '').toString()
    def idr_sel = flex_beads.tokenize(',').collect { r ->
        def ab = r.trim().tokenize('-')
        ab.size() == 2 ? "${ab[0]} to ${ab[1]}" : ab[0]
    }.join(', ')
    def config_flag = flex_beads ? '--config idr.toml ' : ''
    def idr_write = flex_beads ? """
    # Flexible spans: beads ${flex_beads} (prepare_structures.py, from ${cgas_pdb}).
    printf '[IDR]\nAICG2p_IDR_local = "%s"\nAICG2p_IDR_nonlocal = "%s"\n' \
        '${idr_sel}' '${idr_sel}' > idr.toml
    { echo "flexible spans (beads): ${flex_beads}"; cat idr.toml; } \
        | tee -a ${prefix}_setup.log
""" : """
    echo "flexible spans: none - every residue keeps its native-structure terms" \
        | tee -a ${prefix}_setup.log
"""
    // Read the OUTPUT, not the input: a TOML that is ignored or names the
    // wrong beads still yields a clean-looking .itp with the loops pinned.
    def idr_check = flex_beads ? """
    check_flexible_itp.py --itp cgas_cg.itp --beads '${flex_beads}' \
        --n-beads ${flex.n_beads} --seq '${flex.seq}' 2>&1 \
        | tee -a ${prefix}_setup.log
""" : ''
    def pwmcos_block = params.pwmcos ? """
    # PWMcos ON. The PFM becomes a force-field term, so this arm imposes the
    # motif and cannot test whether cGAS prefers it.
    ${jl} ${tool}/src/aa_2_cg.jl ${cgas_pdb} ${cif_flag}--pwmcos -p ${pfm} \\
        --verbose \\
        --patch cgas_cg.itp \\
        --pwmcos-scale ${params.pwmcos_scale} \\
        --pwmcos-shift ${params.pwmcos_shift} 2>&1 | tee -a ${prefix}_setup.log
""" : """
    echo "PWMcos OFF: any sequence preference must emerge from 3SPN.2C" \\
        | tee -a ${prefix}_setup.log
"""
    """
    set -euo pipefail

    ${jl_env}

    ${jl} ${tool}/tools/modeling/DNA_general/build_dna.jl \\
        -s ${seq_fasta} -C -t ${params.dna_template} \\
        -o ${prefix}_dna 2>&1 | tee ${prefix}_setup.log

    # --verbose is load-bearing, not chatter. genesis_cg_tool's
    # coarse_graining.jl warns "abnormal bond length ... r0 = ..." when a
    # consecutive C-alpha distance falls outside 3.6-4.0 A - but only
    # `if verbose`. Without the flag the one diagnostic for a chain break in
    # the reference structure is never printed, and the bond is still created
    # with the measured distance as its equilibrium length.
${idr_write}
    ${jl} ${tool}/src/aa_2_cg.jl ${cgas_pdb} ${cif_flag}${config_flag}\\
        --force-field-protein AICG2+ \\
        --force-field-DNA 3SPN.2C \\
        --verbose \\
        --output-name cgas_cg 2>&1 | tee -a ${prefix}_setup.log

    # An mmCIF read as a PDB yields no ATOM records, so the tool writes an
    # EMPTY system rather than failing - the bead map and every occupancy
    # profile downstream would then be silently wrong. Assert instead.
    for f in cgas_cg.itp cgas_cg.gro; do
        if [ ! -s "\$f" ]; then
            echo "aa_2_cg.jl produced no \$f from ${cgas_pdb}." >&2
            echo "If that file is mmCIF, --mmCIF must be passed; this run used" >&2
            echo "  '${cif_flag}'" >&2
            exit 1
        fi
    done
    if [ "\$(grep -c '^ *[0-9]' cgas_cg.gro || true)" -lt 3 ]; then
        echo "cgas_cg.gro has fewer than 3 coordinate lines: the structure" >&2
        echo "parsed to an empty or near-empty system." >&2
        exit 1
    fi

    # In AICG2+ the reference structure IS the force field: coarse_graining.jl
    # builds every protein bond as CGTopBond(i, i+1, dist12) with dist12 the
    # measured C-alpha distance, so a chain break becomes a stretched
    # equilibrium bond with no restoring force and no error. The tool warns
    # ("abnormal bond length", outside 3.6-4.0 A) but does not stop.
    #
    # The decision is made in ONE place, merge_cg_system.py below, which reads
    # the same coordinates with residue names: every long spacing fails, and a
    # short one fails unless it is a cis peptide before a proline
    # (params.cg_cis_pro_ca_min..max). The tool's warnings are kept here in the
    # log, beside the verdict.
    if grep -qi 'abnormal bond length' ${prefix}_setup.log; then
        echo "genesis_cg_tool flagged C-alpha spacing(s) outside 3.6-4.0 A;" \
             "merge_cg_system.py decides below (cis X-Pro accepted, breaks fail)" \
            | tee -a ${prefix}_setup.log
    fi
${idr_check}${pwmcos_block}
    # A NaN in a topology is a geometry the tool could not measure - e.g. a
    # dihedral over collinear C-alpha atoms. atdyn then rejects the line with
    # "not supported function type", which names the wrong problem; fail here
    # with the real one.
    for itp in cgas_cg.itp ${prefix}_dna_cg.itp; do
        if grep -qiw 'nan' "\$itp"; then
            echo "\$itp contains NaN parameter(s): the reference geometry could" >&2
            echo "not be measured (collinear or coincident atoms). First lines:" >&2
            grep -iw -m3 'nan' "\$itp" >&2
            exit 1
        fi
    done

    # Everything the system .top includes travels in top/, and the .top names
    # it as ./top/<file>. atdyn resolves #include relative to the including
    # file's directory, with no search path, and a missing include is a hard
    # "file open error" (src/lib/fileio_gropp.fpp, open_include, GENESIS
    # 7c7425ce). GENESIS_CG_RUN stages this list back into top/.
    #
    # The shared parameter files (atom types, flexible local terms, pair
    # energies) live in the tool's param/ directory. Which ones are needed is
    # read from the .top files the tool wrote for each molecule, so the list
    # cannot drift from the tool's own; their order is kept, since atom types
    # must be defined before any molecule uses them.
    mkdir -p top
    cp ${prefix}_dna_cg.itp cgas_cg.itp top/
    params_used=\$(cat cgas_cg.top ${prefix}_dna_cg.top \\
        | sed -n 's|^#include "\\./param/\\([^"]*\\)".*|\\1|p' | awk '!seen[\$0]++')
    if [ -z "\$params_used" ]; then
        echo "no ./param/ includes found in cgas_cg.top or ${prefix}_dna_cg.top;" >&2
        echo "genesis_cg_tool's .top layout has changed - check before simulating" >&2
        exit 1
    fi
    for f in \$params_used; do
        cp "${tool}/param/\$f" top/
    done
    echo "parameter files: \$(echo \$params_used | tr '\\n' ' ')" | tee -a ${prefix}_setup.log

    # The combined .top is assembled here, not by the tool. [molecules] names
    # must match [moleculetype] in each .itp, and their order must match the
    # .gro: chain indices 1,2 = DNA strands, 3 = cGAS. Verified against the
    # tool's output (52b13a3a): with --output-name cgas_cg the protein is
    # moleculetype "cgas_cg", and build_dna.jl -o <x> names the DNA "<x>_cg".
    for mt in "${prefix}_dna_cg:top/${prefix}_dna_cg.itp" "cgas_cg:top/cgas_cg.itp"; do
        name=\${mt%%:*}; itp=\${mt#*:}
        if ! awk '/moleculetype/ {f = 1; next} f && !/^ *;/ && NF {print \$1; exit}' "\$itp" \\
                | grep -qx "\$name"; then
            echo "\$itp does not define moleculetype \$name, which the .top names" >&2
            exit 1
        fi
    done
    {
      for f in \$params_used; do printf '#include "./top/%s"\\n' "\$f"; done
      echo '#include "./top/${prefix}_dna_cg.itp"'
      echo '#include "./top/cgas_cg.itp"'
      echo
      echo '[ system ]'
      echo '${sequence_id} cGAS-DNA'
      echo
      echo '[ molecules ]'
      echo '${prefix}_dna_cg 1'
      echo 'cgas_cg 1'
      echo
      echo '[ cg_ele_chain_pairs ]'
      echo 'ON 1 - 3 : 1 - 3'
    } > ${prefix}_system.top

    if [ "${params.pwmcos}" = "true" ]; then
      { echo; echo '[ pwmcos_chain_pairs ]'; echo 'ON 1 - 2 : 3 - 3'; } \\
        >> ${prefix}_system.top
    fi

    # Concatenating .gro files does not work: each has a title line, an atom
    # count and a trailing box line, so `cat` buries those in the middle and
    # leaves atom indices restarting. merge_cg_system.py writes one valid .gro
    # with continuous indices, and emits the matching bead map from the same
    # parse so the two cannot disagree about bead order.
    merge_cg_system.py \\
        --dna ${prefix}_dna_cg.gro \\
        --protein cgas_cg.gro \\
        --box-angstrom ${params.cg_box_size} \\
        --cis-pro-ca-min ${params.cg_cis_pro_ca_min} \\
        --cis-pro-ca-max ${params.cg_cis_pro_ca_max} \\
        --title "${sequence_id} cGAS-DNA CG system" \\
        --out-gro ${prefix}_init.gro \\
        --out-bead-map ${prefix}_bead_map.tsv 2>&1 | tee -a ${prefix}_setup.log

    # The merged .gro is NOT a starting structure: the DNA sits where
    # build_dna.jl built it and the protein in its crystal frame, overlapping.
    # GENESIS_CG_RUN places the protein per replicate. Here, once per oligo and
    # arm, refuse a box that cannot work - DNA or protein within the start gap
    # of its own periodic copy, or no valid placement at all - before any
    # replicate is submitted.
    place_protein.py --check-only \
        --gro ${prefix}_init.gro \
        --bead-map ${prefix}_bead_map.tsv \
        --box-angstrom ${params.cg_box_size} \
        --min-gap ${params.cg_start_min_gap ?: params.cg_cutoffdist_ele} \
        ${shell_flag}2>&1 | tee -a ${prefix}_setup.log

    cat <<-VERSIONS > versions.yml
	"${task.process}":
	    genesis_cg_tool: "\$(git -C ${tool} rev-parse HEAD 2>/dev/null || echo 'not a git checkout')"
	    dna_template: "${params.dna_template}"
	    flexible_beads: "${flex_beads ?: 'none'}"
	    julia: \$(${jl_version} --version | awk '{print \$3}')
	VERSIONS
    """

    stub:
    prefix = "${sequence_id}_${arm.replaceAll(/[^A-Za-z0-9._-]/, '_')}"
    """
    set -euo pipefail
    mkdir -p top && touch top/stub.itp
    echo stub > ${prefix}_system.top
    echo stub > ${prefix}_init.gro
    printf 'bead_index\\trole\\tnt_index\\tstrand\\tcopy\\n0\\tdna\\t1\\t1\\t1\\n' \\
        > ${prefix}_bead_map.tsv
    # Records the flexible selection that reached this task, so a stub run
    # proves the structure join carries it and not only that the task ran.
    echo "flexible spans (beads): ${flex?.beads ?: 'none'} n_beads=${flex?.n_beads ?: ''} seq=${flex?.seq ?: ''}" \
        > ${prefix}_setup.log
    echo '"${task.process}": {stub: true}' > versions.yml
    """
}
