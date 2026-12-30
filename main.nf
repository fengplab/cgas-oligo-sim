#!/usr/bin/env nextflow

/*
 * cgas-oligo-sim - CG simulation, occupancy site calling, pose clustering and
 * visualisation, in one execution.
 *
 * This is the CLUSTER pipeline. A laptop branch is maintained separately.
 *
 * Two entry points into the same downstream analysis:
 *
 *   params.oligos set  -> the simulation tier runs. The arm matrix is generated
 *                         here, every (arm, oligo, replicate) is submitted as an
 *                         independent task, and occupancy and contacts are
 *                         produced by the pipeline.
 *   params.oligos null -> the simulation tier is skipped and params.occupancy
 *                         and params.contacts are required instead, which is the
 *                         visualisation-only path.
 *
 * The matched null is simulated in the same run: BUILD_NULL_PANEL shuffles
 * each oligo, the shuffles run through the same setup, simulation and
 * extraction as <sequence_id>__sh<k>, and ASSEMBLE_NULL turns them into one
 * null table per arm for CALL_SITES. params.null_occupancy, when set, replaces
 * that in-run null for every arm and the shuffle simulations are not run.
 * Still external: the pose ensembles (params.poses) in the no-oligos path.
 */

include { ENUMERATE_ARMS    } from './modules/local/enumerate_arms/main.nf'
include { GENESIS_SETUP     } from './modules/local/genesis_setup/main.nf'
include { GENESIS_CG_RUN    } from './modules/local/genesis_cg_run/main.nf'
include { EXTRACT_OCCUPANCY } from './modules/local/extract_occupancy/main.nf'
include { SITE_OCCUPANCY    } from './modules/local/site_occupancy/main.nf'
include { EXTRACT_POSES     } from './modules/local/extract_poses/main.nf'
include { CALL_SITES        } from './modules/local/call_sites/main.nf'
include { CROSS_ARM_REPORT  } from './modules/local/cross_arm_report/main.nf'
include { CLUSTER_POSES     } from './modules/local/cluster_poses/main.nf'
include { MAKE_FIGURES      } from './modules/local/make_figures/main.nf'
include { BUILD_INDEX       } from './modules/local/build_index/main.nf'
include { BUILD_NULL_PANEL  } from './modules/local/build_null_panel/main.nf'
include { ASSEMBLE_NULL     } from './modules/local/assemble_null/main.nf'

// Shuffled copies run under <sequence_id>__sh<k> (bin/shuffle_panel.py, SEP).
// Real ids containing the separator are refused at launch, so this test cannot
// misfile an oligo as a shuffle. A function, because strict syntax allows no
// top-level variable.
def isNullSim(id) {
    return id.toString().contains('__sh')
}

// Containers by default; a local install ONLY where the config sets one. The
// settings that describe a local install must therefore come as a set:
// julia_depot or julia_project without julia_exe, or genesis_cg_tool without
// it, would otherwise be ignored in container mode while looking as if they
// were in force. The per-image params that predate docs/containers.tsv are
// refused rather than ignored, for the same reason.
def checkToolchain() {
    // containsKey, not params[n]: reading an undeclared param makes Nextflow
    // warn "Access to undefined parameter" on every run, set or not.
    def gone = ['container_python', 'container_genesis']
        .findAll { n -> params.containsKey(n) && params[n] }
    if (gone) {
        error "params ${gone} no longer exist: images come from " +
              "${params.containers_tsv} (scripts/build_containers.sh writes " +
              "it). Remove them from your config."
    }
    def julia_only = ['julia_depot', 'julia_project', 'genesis_cg_tool']
        .findAll { n -> params[n] }
    if (julia_only && !params.julia_exe) {
        error "${julia_only} set but params.julia_exe is not. Those describe a " +
              "local Julia install and are not used with the genesis-cg " +
              "image, which carries its own genesis_cg_tool at " +
              "/opt/genesis_cg_tool. Set julia_exe to run locally, or remove " +
              "them to use the image."
    }
    if (params.julia_exe && !params.genesis_cg_tool) {
        error "params.julia_exe is set (local GENESIS_SETUP) but " +
              "params.genesis_cg_tool is not: the local run needs the path to " +
              "the genesis_cg_tool checkout."
    }
}

// genesis_cg_tool's build_dna.jl reads the oligo FASTA with read_DNA_sequence,
// which skips header lines and CONCATENATES every sequence line in the file:
// a multi-record FASTA becomes one long duplex of every oligo end to end, with
// no error. The same reader indexes line[1] (a blank line throws) and accepts
// only uppercase A, C, G, T. Checked at launch, per file, so the cause is named
// before any task runs. bin/prepare_sequences.py --out-oligos writes files
// that pass.
def checkOligoFasta(sid, fa) {
    def lines = fa.readLines()
    def nrec = lines.count { l -> l.startsWith('>') }
    if (nrec != 1) {
        error "oligos: ${sid}: ${fa} holds ${nrec} FASTA record(s); exactly " +
              "one is required. build_dna.jl concatenates every record in a " +
              "file into ONE duplex. Write one file per oligo with " +
              "bin/prepare_sequences.py --out-oligos --out-fasta-dir."
    }
    if (!lines[0].startsWith('>')) {
        error "oligos: ${sid}: ${fa} does not start with a '>' header line."
    }
    if (lines.any { l -> l.isEmpty() }) {
        error "oligos: ${sid}: ${fa} contains a blank line, which build_dna.jl " +
              "cannot read."
    }
    def bad = lines.findAll { l -> !l.startsWith('>') && !(l.trim() ==~ /[ACGT]+/) }
    if (bad) {
        error "oligos: ${sid}: ${fa} has sequence line(s) that are not " +
              "uppercase A/C/G/T only, which build_dna.jl rejects: ${bad[0]}"
    }
}

def requireParam(name, value, hint) {
    if (value == null) {
        error "params.${name} is required. ${hint}"
    }
    return value
}

// A samplesheet row is only usable if every column it is read for is present.
// Failing here names the row; failing later names a null path.
def requireCols(row, cols, what) {
    def missing = cols.findAll { c -> !row[c] }
    if (missing) {
        error "${what} row is missing ${missing.join(', ')}: ${row}"
    }
    return row
}

workflow {

    main:

    checkToolchain()

    // Images from docs/containers.tsv that processes in this workflow use. A
    // name missing from the TSV would leave `container` null and run the task
    // outside Singularity without any error, so stop before any task starts.
    // genesis-cg is required unless BOTH GENESIS processes are set to local
    // installs in the config; the Python processes have no local mode.
    def genesis_local = params.julia_exe && params.genesis_bin
    def required_containers = ['cgas-python'] +
        ((params.oligos && !genesis_local) ? ['genesis-cg'] : [])
    def missing_containers = required_containers.findAll { n -> !params.containers[n] }
    if (missing_containers) {
        error "No published image for ${missing_containers} in ${params.containers_tsv} " +
              "(build and record it with scripts/build_containers.sh)"
    }

    requireParam('outdir', params.outdir,
                 'Publish directory on NFS, so results open from the laptop.')

    // simulate_only stops after occupancy extraction. It exists because the
    // two inputs below can only be produced FROM simulations: the null is the
    // occupancy of shuffled oligos, and rmsd_cutoff is chosen from real poses.
    // Requiring them up front made the first real run impossible. Rerunning
    // the same command later without the flag, with -resume, reuses every
    // simulation task, so nothing expensive runs twice.
    if (params.simulate_only && !params.oligos) {
        error "params.simulate_only needs params.oligos: with no oligos " +
              "there is nothing to simulate."
    }
    // The null replicate count defaults to the observed one. The threshold is
    // a percentile of per-position MEANS over replicates; with fewer null
    // replicates those means are noisier, the null spreads, and its 90th
    // percentile rises - a conservative bias that grows as R_null falls.
    if (params.null_replicates != null && params.null_replicates < 1) {
        error "params.null_replicates must be >= 1, or null to match " +
              "params.cg_replicates; got ${params.null_replicates}."
    }
    if (params.null_replicates != null && params.null_replicates != params.cg_replicates) {
        log.warn "null_replicates (${params.null_replicates}) differs from " +
                 "cg_replicates (${params.cg_replicates}). Observed and null " +
                 "means then carry different replicate noise, which biases " +
                 "the threshold. Leave null_replicates unset to match them."
    }
    if (params.oligos && params.null_occupancy) {
        log.warn "params.null_occupancy is set: it is used as the null for " +
                 "EVERY arm and the in-run shuffle simulations are skipped. " +
                 "Unset it to simulate the matched null in this run."
    }
    if (!params.simulate_only) {
        if (!params.oligos) {
            requireParam('null_occupancy', params.null_occupancy,
                         'Long-format TSV of the matched shuffle null: ' +
                         'sequence_id, shuffle_id, replicate, position, ' +
                         'dwell_frac. Without params.oligos nothing in the ' +
                         'run simulates it.')
            requireParam('poses', params.poses,
                         'Samplesheet TSV: sequence_id, site_id, npz_path. ' +
                         'Required only when params.oligos is unset, because ' +
                         'then nothing in the run extracts poses.')
        }
        requireParam('rmsd_cutoff', params.rmsd_cutoff,
                     'Pose-clustering cutoff in Angstrom. No default: run ' +
                     'cluster_poses.py --report-only and choose from the ' +
                     'sweep.')
    }

    if (params.oligos) {

        requireParam('panel', params.panel,
                     'TSV with a sequence_id column: the oligo panel that ' +
                     'defines the arm matrix.')
        requireParam('structures', params.structures,
                     'Samplesheet TSV with a structure_id column; see ' +
                     'conf/structures.template.tsv')
        requireParam('prepared_structures', params.prepared_structures,
                     'TSV: structure_id, pdb[, flexible_beads, flexible_seq, ' +
                     'n_protein_beads]. Written by prepare_structures.py as ' +
                     '<out-dir>/prepared_structures.tsv; that step is run by ' +
                     'hand - it is not in the workflow.')

        // Checked here rather than in GENESIS_SETUP's script block, so a typo
        // stops the run before any task is submitted instead of after the
        // first one fails. build_dna.jl -t takes 0 or 1 and nothing else.
        if (!(params.dna_template in [0, 1])) {
            error "params.dna_template must be 0 (ideally regular B-DNA) or " +
                  "1 (average B-DNA, the tool's default); got " +
                  "${params.dna_template}."
        }

        // ---- arm matrix ----
        // An absent motif table is the no-motif case and must still stage a
        // file, because the process declares a path input. ENUMERATE_ARMS tests
        // for this placeholder by name.
        ch_no_file = channel.fromPath("${projectDir}/assets/NO_FILE", checkIfExists: true)
        ch_motifs  = params.motif_pfms
            ? channel.fromPath(params.motif_pfms, checkIfExists: true)
            : ch_no_file

        ENUMERATE_ARMS(
            channel.fromPath(params.panel,      checkIfExists: true),
            channel.fromPath(params.structures, checkIfExists: true),
            ch_motifs
        )

        // One row per trajectory. A null row names the ORIGINAL oligo plus a
        // shuffle number; it is renamed here to the shuffled copy's id, so
        // every step from setup to extraction treats it as one more sequence
        // with its own FASTA, topology and files. With an external
        // null_occupancy the null rows are dropped instead.
        ch_jobs = ENUMERATE_ARMS.out.jobs
            .splitCsv(header: true, sep: '\t')
            .filter { row -> row.panel == 'observed' || !params.null_occupancy }
            .map { row ->
                row.panel == 'null'
                    ? row + [sequence_id: "${row.sequence_id}__sh${row.shuffle}".toString()]
                    : row
            }

        // ---- inputs addressed by identity, never by file order ----
        ch_oligos = channel.fromPath(params.oligos, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
            .map { row ->
                requireCols(row, ['sequence_id', 'fasta'], 'oligos samplesheet')
                if (isNullSim(row.sequence_id)) {
                    error "oligos samplesheet: sequence_id '${row.sequence_id}' " +
                          "contains '__sh', which names a shuffled copy in " +
                          "the null panel. Rename the oligo."
                }
                def fa = file(row.fasta, checkIfExists: true)
                checkOligoFasta(row.sequence_id, fa)
                tuple(row.sequence_id,
                      row.lineage_id ?: row.sequence_id,
                      fa)
            }

        // flexible_* are optional, so a hand-written two-column sheet still
        // works. When present they were computed by prepare_structures.py from
        // the exact file in `pdb`: bead indices are positions in that file, and
        // are only meaningful together with it. GENESIS_SETUP declares those
        // beads AICG2p_IDR_local/_nonlocal and then checks the .itp to prove it.
        ch_structures = channel.fromPath(params.prepared_structures, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
            .map { row ->
                requireCols(row, ['structure_id', 'pdb'], 'prepared_structures samplesheet')
                def flex = [beads  : (row.flexible_beads ?: '').trim(),
                            n_beads: (row.n_protein_beads ?: '').trim(),
                            seq    : (row.flexible_seq ?: '').trim()]
                if (flex.beads && !(flex.n_beads && flex.seq)) {
                    error "prepared_structures: ${row.structure_id} has " +
                          "flexible_beads but no n_protein_beads/flexible_seq. " +
                          "Regenerate the sheet with prepare_structures.py " +
                          "rather than editing it: the checks after the CG " +
                          "build need both."
                }
                if (flex.beads && params.pwmcos) {
                    error "prepared_structures: ${row.structure_id} declares " +
                          "flexible spans and params.pwmcos is on. Whether " +
                          "genesis_cg_tool's PWMcos term honours the IDR " +
                          "selection is UNVERIFIED, so the combination is " +
                          "refused rather than run unchecked."
                }
                tuple(row.structure_id, file(row.pdb, checkIfExists: true), flex)
            }

        // ---- matched null: shuffled copies, run as sequences in their own right ----
        // One task per oligo; every arm simulates the same shuffles.
        if (!params.null_occupancy) {
            BUILD_NULL_PANEL(ch_oligos.map { seq, _lineage, fa -> tuple(seq, fa) })
            ch_null_sheets = BUILD_NULL_PANEL.out.sheet.collect()
            ch_null_oligos = BUILD_NULL_PANEL.out.sheet
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    requireCols(row, ['sequence_id', 'sim_id', 'fasta'], 'null panel sheet')
                    tuple(row.sim_id, row.sequence_id, file(row.fasta, checkIfExists: true))
                }
            ch_null_vers = BUILD_NULL_PANEL.out.versions
        } else {
            ch_null_sheets = channel.empty()
            ch_null_oligos = channel.empty()
            ch_null_vers   = channel.empty()
        }
        ch_oligos_all = ch_oligos.mix(ch_null_oligos)

        ch_pfms = params.motif_pfms
            ? channel.fromPath(params.motif_pfms, checkIfExists: true)
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    requireCols(row, ['family', 'pfm'], 'motif_pfms samplesheet')
                    tuple(row.family, file(row.pfm, checkIfExists: true))
                }
            : channel.empty()

        // The multibasin arm names SEVERAL structures in one field
        // ("a,b"), and GENESIS_SETUP builds from a single reference structure.
        // That id matches no structure_id, so combine(by:) below would delete
        // the whole arm without a word. Drop it loudly instead.
        ch_jobs_split = ch_jobs.branch { r ->
            multibasin: r.structures.contains(',')
            single:     true
        }

        ch_jobs_split.multibasin
            .map { r -> r.arm }
            .unique()
            .subscribe { arm ->
                log.warn "Skipping arm '${arm}': it names several reference " +
                         "structures (multi-basin), which GENESIS_SETUP does not " +
                         "build. Pass --multibasin false to stop generating it."
            }

        ch_jobs_run = ch_jobs_split.single

        // ---- setup runs once per (oligo, arm), not per replicate ----
        ch_setup_keys = ch_jobs_run
            .map { r -> tuple(r.sequence_id, r.arm, r.mode, r.motif, r.structures) }
            .unique()

        // combine(by: 0), not join(by: 0): an oligo appears in several arms, so
        // the keys are not unique on this side and join would silently keep one
        // pairing per key and drop the rest.
        ch_setup = ch_setup_keys
            .map { seq, arm, mode, motif, struct -> tuple(seq, arm, mode, motif, struct) }
            .combine(ch_oligos_all, by: 0)
            .map { seq, arm, mode, motif, struct, lineage, fasta ->
                tuple(struct, seq, arm, mode, motif, lineage, fasta)
            }
            .combine(ch_structures, by: 0)
            .map { _struct, seq, arm, mode, motif, lineage, fasta, pdb, flex ->
                tuple(motif, seq, arm, mode, lineage, fasta, pdb, flex)
            }
            // A motif arm needs its PFM; every other arm stages the placeholder.
            .branch { motif, _seq, _arm, _mode, _lineage, _fasta, _pdb, _flex ->
                with_motif: motif as boolean
                without:    true
            }

        ch_setup_motif = ch_setup.with_motif
            .combine(ch_pfms, by: 0)
            .map { _motif, seq, arm, mode, lineage, fasta, pdb, flex, pfm ->
                tuple(seq, lineage, arm, mode, _motif, fasta, pdb, pfm, flex)
            }

        ch_setup_plain = ch_setup.without
            .combine(ch_no_file)
            .map { _motif, seq, arm, mode, lineage, fasta, pdb, flex, no_file ->
                tuple(seq, lineage, arm, mode, '', fasta, pdb, no_file, flex)
            }

        ch_setup_all = ch_setup_motif.mix(ch_setup_plain)

        // Every join above is a combine(by:), which drops a key that the other
        // side lacks instead of failing. One guard covers all of them: if the
        // number of (oligo, arm) setups does not survive the joins, a
        // sequence_id, structure_id or motif family referenced by the arm
        // matrix is missing from a samplesheet, and those arms would simply
        // never run while the pipeline reported success.
        ch_setup_keys.count()
            .combine(ch_setup_all.count())
            .subscribe { expected, got ->
                if (got != expected) {
                    error "setup lost ${expected - got} of ${expected} " +
                          "(oligo, arm) combinations while joining the " +
                          "samplesheets. A sequence_id, structure_id or motif " +
                          "family named in the arm matrix is absent from " +
                          "params.oligos, params.prepared_structures or " +
                          "params.motif_pfms."
                }
            }

        GENESIS_SETUP(ch_setup_all)

        // ---- one task per job row, all submittable at once ----
        // Keyed on [sequence_id, arm] so a replicate can never be attached to
        // another arm's topology.
        // The bead map travels with the system: GENESIS_CG_RUN places the
        // protein per replicate and needs each bead's role. join, not combine:
        // one bead map per [sequence_id, arm], and a missing one must fail
        // rather than drop that system's replicates.
        ch_runs = GENESIS_SETUP.out.system
            .map { seq, lineage, arm, top, gro, topdir ->
                tuple([seq, arm], lineage, top, gro, topdir)
            }
            .join(
                GENESIS_SETUP.out.bead_map.map { seq, arm, bm -> tuple([seq, arm], bm) },
                failOnMismatch: true, failOnDuplicate: true
            )
            .combine(
                ch_jobs_run.map { r -> tuple([r.sequence_id, r.arm], r.replicate, r.seed) },
                by: 0
            )
            .map { key, lineage, top, gro, topdir, bead_map, replicate, seed ->
                tuple(key[0], lineage, key[1], replicate as Integer, seed as Integer,
                      top, gro, topdir, bead_map)
            }

        GENESIS_CG_RUN(ch_runs)

        ch_occ_in = GENESIS_CG_RUN.out.traj
            .map { seq, lineage, arm, replicate, dcd ->
                tuple([seq, arm], lineage, replicate, dcd)
            }
            .combine(
                GENESIS_SETUP.out.bead_map.map { seq, arm, bm -> tuple([seq, arm], bm) },
                by: 0
            )
            .map { key, lineage, replicate, dcd, bead_map ->
                tuple(key[0], lineage, key[1], replicate, dcd, bead_map)
            }

        EXTRACT_OCCUPANCY(ch_occ_in)

        // The per-site breakdown runs on the SAME trajectory and bead map,
        // alongside occupancy rather than inside it, so no headline number a
        // campaign has already produced can move. Gated on both parameters:
        // the site table cannot be applied without a structure to read author
        // numbering from, because GENESIS_SETUP's bead map carries none.
        if (params.site_table && params.site_reference_structure) {
            SITE_OCCUPANCY(
                ch_occ_in,
                file(params.site_table, checkIfExists: true),
                file(params.site_reference_structure, checkIfExists: true)
            )
        } else if (params.site_reference_structure && !params.site_table) {
            error "params.site_reference_structure is set but params.site_table " +
                  "is not; there is nothing to attribute contacts to."
        }

        // Occupancy is grouped BY ARM and called per arm. call_sites.py takes
        // no arm column and computes n_rep from replicate labels, which repeat
        // across arms, so one pooled table would average different force
        // fields and inflate replicate_frac toward 1. The single combined
        // report is assembled afterwards by CROSS_ARM_REPORT.
        ch_occ_split = EXTRACT_OCCUPANCY.out.occupancy
            .branch { seq, _arm, _f ->
                null_sim: isNullSim(seq)
                observed: true
            }
        ch_occ_by_arm = ch_occ_split.observed
            .map { _seq, arm, f -> tuple(arm, f) }
            .groupTuple()

        // The null, per arm: a threshold learned under one force field does not
        // transfer to another. ASSEMBLE_NULL refuses an incomplete null.
        if (!params.null_occupancy) {
            ASSEMBLE_NULL(
                ch_occ_split.null_sim.map { _seq, arm, f -> tuple(arm, f) }.groupTuple(),
                ch_null_sheets,
                params.null_replicates ?: params.cg_replicates
            )
            ch_null_by_arm = ASSEMBLE_NULL.out.null_occupancy
            ch_null_vers   = ch_null_vers.mix(ASSEMBLE_NULL.out.versions)
        } else {
            ch_null_by_arm = channel.empty()
        }

        // Contacts are not arm-partitioned downstream (cluster_poses reads one
        // table keyed by sequence_id and site_id), so they are pooled, with the
        // arm retained as a column in the file itself.
        // Shuffles are a threshold, not a result: their contacts stay out.
        ch_contacts = EXTRACT_OCCUPANCY.out.contacts
            .filter { seq, _arm, _f -> !isNullSim(seq) }
            .map { _seq, _arm, f -> f }
            .collectFile(name: 'contacts_all.tsv', keepHeader: true, skip: 1,
                         sort: true, storeDir: "${params.outdir}/occupancy")

        // poses, cross-arm report and the figure steps are wired after the
        // branch, because CALL_SITES must be instantiated exactly once.
        ch_sim_versions = ENUMERATE_ARMS.out.versions
            .mix(GENESIS_SETUP.out.versions)
            .mix(GENESIS_CG_RUN.out.versions)
            .mix(EXTRACT_OCCUPANCY.out.versions)
            .mix(params.site_table && params.site_reference_structure
                 ? SITE_OCCUPANCY.out.versions : Channel.empty())
            .mix(ch_null_vers)

        // Every replicate in the job matrix must reach an occupancy table.
        // The joins above are combine(by:), which drop a key instead of
        // failing; a lost replicate would leave an arm silently thinner than
        // its declared replicate count, and replicate_frac would be computed
        // against the wrong denominator.
        ch_jobs_run.count()
            .combine(EXTRACT_OCCUPANCY.out.occupancy.count())
            .subscribe { expected, got ->
                if (got != expected) {
                    error "occupancy extracted for ${got} of ${expected} " +
                          "replicate jobs: ${expected - got} were lost " +
                          "between the job matrix and EXTRACT_OCCUPANCY."
                }
            }

        // One long-format table per arm, the shape CALL_SITES and a later
        // --occupancy run read. Published in both modes: in simulate_only it
        // is the deliverable, in a full run it is the record of what was
        // called against.
        ch_occ_split.observed
            .map { _seq, arm, f ->
                tuple("occupancy_${arm.replaceAll(/[^A-Za-z0-9._-]/, '_')}.tsv", f)
            }
            .collectFile(keepHeader: true, skip: 1, sort: true,
                         storeDir: "${params.outdir}/occupancy")

    } else {

        requireParam('occupancy', params.occupancy,
                     'Long-format TSV: sequence_id, replicate, position, ' +
                     'dwell_frac. Required when params.oligos is not set, ' +
                     'because then nothing in the run produces it.')
        requireParam('contacts', params.contacts,
                     'Long-format TSV: sequence_id, site_id, residue, ' +
                     'position, contact_frac. Required when params.oligos is ' +
                     'not set.')

        // One pseudo-arm, so the arm-scoped CALL_SITES signature serves both
        // paths and the process is still instantiated exactly once.
        ch_occ_by_arm = channel.fromPath(params.occupancy, checkIfExists: true)
            .map { f -> tuple('external', [f]) }
        ch_contacts   = channel.fromPath(params.contacts, checkIfExists: true)
        ch_null_by_arm  = channel.empty()
        ch_sim_versions = channel.empty()
    }

    if (params.simulate_only) {
        // Stop here. Setup logs, trajectories, per-replicate occupancy and
        // contacts are published by the process-scope publishDir; the
        // per-arm occupancy tables and contacts_all.tsv by collectFile above.
        ch_sim_versions
            .collectFile(name: 'versions.yml', storeDir: "${params.outdir}/pipeline_info")
    } else {

        // Each arm with its own null. An external null_occupancy serves every
        // arm; otherwise the in-run null is joined on the arm, and a mismatch
        // - an arm with occupancy but no null, or the reverse - fails the run
        // rather than dropping that arm.
        ch_call_in = params.null_occupancy
            ? ch_occ_by_arm.combine(channel.fromPath(params.null_occupancy, checkIfExists: true))
            : ch_occ_by_arm.join(ch_null_by_arm, failOnMismatch: true, failOnDuplicate: true)

        // Called once for both paths: a process may be invoked only once per
        // workflow, so this cannot sit inside either branch.
        CALL_SITES(ch_call_in)

        if (params.oligos) {

            // ---- poses, per (arm, sequence_id), after that arm's sites exist ----
            // Trajectories are grouped so one task sees every replicate of a pair,
            // and the replicate labels travel with them so the pairing is explicit
            // rather than positional.
            ch_traj_grouped = GENESIS_CG_RUN.out.traj
                .filter { seq, _lineage, _arm, _replicate, _dcd -> !isNullSim(seq) }
                .map { seq, _lineage, arm, replicate, dcd ->
                    tuple(tuple(arm, seq), replicate, dcd)
                }
                .groupTuple()

            ch_pose_in = ch_traj_grouped
                .combine(
                    GENESIS_SETUP.out.bead_map
                        .map { seq, arm, bm -> tuple(tuple(arm, seq), bm) },
                    by: 0
                )
                .map { key, reps, dcds, bm -> tuple(key[0], key[1], reps, dcds, bm) }
                // Sites are per arm, so join on the arm alone: every sequence in
                // that arm reads the same sites table.
                .combine(CALL_SITES.out.sites, by: 0)

            EXTRACT_POSES(ch_pose_in)

            ch_poses = EXTRACT_POSES.out.manifest
                .map { _arm, f -> f }
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    requireCols(row, ['sequence_id', 'site_id', 'npz_path'],
                                'extracted poses manifest')
                    tuple(row.sequence_id, row.site_id,
                          file(row.npz_path, checkIfExists: true))
                }

            // ---- one report across all arms ----
            // arm=path pairs, so the script never infers an arm from a filename.
            CROSS_ARM_REPORT(
                CALL_SITES.out.sites.map   { arm, f -> "${arm}=${f.name}" }.collect(),
                CALL_SITES.out.profile.map { arm, f -> "${arm}=${f.name}" }.collect(),
                CALL_SITES.out.sites.map   { _arm, f -> f }.collect(),
                CALL_SITES.out.profile.map { _arm, f -> f }.collect()
            )

            ch_sites       = CROSS_ARM_REPORT.out.sites
            ch_extra_vers  = EXTRACT_POSES.out.versions
                .mix(CROSS_ARM_REPORT.out.versions)

        } else {

            ch_poses = channel.fromPath(params.poses, checkIfExists: true)
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    requireCols(row, ['sequence_id', 'site_id', 'npz_path'],
                                'poses samplesheet')
                    tuple(row.sequence_id, row.site_id,
                          file(row.npz_path, checkIfExists: true))
                }
            // .first() here, not at the consumers: this makes ch_sites a value
            // channel in BOTH branches, so it can feed two processes.
            ch_sites      = CALL_SITES.out.sites.map { _arm, f -> f }.first()
            ch_extra_vers = channel.empty()
        }

        // One occupancy and one profile file for the figure steps, which take a
        // single table each. The per-arm detail lives in the cross-arm comparison.
        ch_occupancy_one = ch_occ_by_arm.map { _arm, fs -> fs }.flatten().first()
        ch_profile_one   = CALL_SITES.out.profile.map { _arm, f -> f }.first()

        CLUSTER_POSES(ch_poses, ch_contacts.first())

        MAKE_FIGURES(
            ch_profile_one,
            ch_sites,
            ch_occupancy_one,
            ch_contacts.first()
        )

        BUILD_INDEX(
            ch_sites,
            CLUSTER_POSES.out.summary.map { _id, f -> f }.collect(),
            CLUSTER_POSES.out.pdb.map     { _id, f -> f }.collect(),
            MAKE_FIGURES.out.figures.collect()
        )

        // No emit section: this is the entry workflow, and only a NAMED workflow may
        // emit. Outputs reach the user via the process-scope publishDir default in
        // nextflow.config (mode 'copy', to params.outdir on NFS). That default is
        // global, so grepping this module for publishDir finds nothing.
        ch_sim_versions
            .mix(CALL_SITES.out.versions)
            .mix(ch_extra_vers)
            .mix(CLUSTER_POSES.out.versions)
            .mix(MAKE_FIGURES.out.versions)
            .mix(BUILD_INDEX.out.versions)
            .collectFile(name: 'versions.yml', storeDir: "${params.outdir}/pipeline_info")
    }
}
