#!/bin/bash
# Everything in rosetta_gaps/ that can be tested without Rosetta.
#
#     bash rosetta_gaps/tests/run_tests.sh [scratch dir]
#
# Covers: gap enumeration and its four refusal paths, job generation and its
# numbering, the three model-validity checks, the spread arithmetic, promotion
# with metadata preservation, localisation of a fixed-set failure, and
# acceptance of the promoted file by bin/prepare_structures.py.
#
# NOT covered, because Rosetta is not here: remodel, loopmodel, the flag names
# this repository writes into flag files, container paths, and Slurm.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
RG=$(dirname "$HERE")
REPO=$(dirname "$RG")
T="${1:-$(mktemp -d)}"
mkdir -p "$T"
PASS=0
FAIL=0

ok()   { PASS=$((PASS+1)); echo "ok   $1"; }
bad()  { FAIL=$((FAIL+1)); echo "FAIL $1"; }
is()   { if [ "$2" = "$3" ]; then ok "$1"; else bad "$1 (got '$2', want '$3')"; fi; }
has()  { if grep -q -- "$2" "$3" 2>/dev/null; then ok "$1"; else bad "$1"; fi; }
dies() { if "$@" >/dev/null 2>&1; then bad "should have failed: $*"; else ok "refused: ${*:1:3}"; fi; }

echo "scratch: $T"
echo
echo "== fixture =="
python3 "$HERE/make_fixture.py" "$T/fixture.cif" >/dev/null
printf 'structure_id\tpdb_id\tchain\tcif_path\trevert\tassembly\nfake_all\tFAKE\tall\t%s\tauto\t\n' \
    "$T/fixture.cif" > "$T/structures.tsv"
ok "fixture written"

echo
echo "== find_gaps =="
python3 "$RG/bin/find_gaps.py" --samplesheet "$T/structures.tsv" \
    --out "$T/gaps.tsv" > "$T/find.log"
is "4 runs found" "$(( $(wc -l < "$T/gaps.tsv") - 1 ))" 4
is "2 eligible"   "$(awk -F'\t' 'NR>1 && $15=="yes"' "$T/gaps.tsv" | wc -l | tr -d ' ')" 2
# Author numbering must come out of the deposited scheme, not from the SEQRES
# index: the fixture offsets them by 100 on purpose.
has "gap reported in author numbering (106-108)" $'106\t108' "$T/gaps.tsv"
has "missing sequence read from SEQRES (STV)" "STV" "$T/gaps.tsv"
is "DNA chain not reported" "$(awk -F'\t' 'NR>1 && $3=="B"' "$T/gaps.tsv" | wc -l | tr -d ' ')" 0
is "terminal runs marked ineligible" \
   "$(awk -F'\t' 'NR>1 && $14!="internal" && $15=="yes"' "$T/gaps.tsv" | wc -l | tr -d ' ')" 0

echo
echo "== hand-edited samplesheets: a stray tab is refused, not misread =="
# One extra tab on a row makes pandas use the first column as a row index and
# shift every value right: structure_id reads as the PDB ID, cif_path as the
# revert value. It was caught on 6CT9 only because "auto" is not a file. A
# commented row must be skipped, and a row with FEWER fields (an old sheet
# without the newer trailing columns) must still read.
awk 'NR==1' "$T/structures.tsv" | sed 's/$/\tflexible_auth/' > "$T/s_tabs_ok.tsv"
awk 'NR>1' "$T/structures.tsv" | sed 's/^/#/' >> "$T/s_tabs_ok.tsv"
awk 'NR>1' "$T/structures.tsv" >> "$T/s_tabs_ok.tsv"
sed '$ s/$/\t\t/' "$T/s_tabs_ok.tsv" > "$T/s_tabs_bad.tsv"
python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_tabs_ok.tsv" \
    --out "$T/gaps_tabs.tsv" > /dev/null 2>&1
is "commented row skipped, short row read" \
   "$(( $(wc -l < "$T/gaps_tabs.tsv") - 1 ))" 4
dies python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_tabs_bad.tsv" \
    --out "$T/gaps_tabs_bad.tsv"
python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_tabs_bad.tsv" \
    --out "$T/gaps_tabs_bad.tsv" > "$T/tabs_bad.log" 2>&1 || true
has "refusal names the line and both counts" "fields but the header" \
    "$T/tabs_bad.log"
is "rosetta_gaps and pipeline copies of strict_tsv.py identical" \
   "$(cmp -s "$RG/bin/strict_tsv.py" "$REPO/bin/strict_tsv.py" && echo same)" same

python3 - "$T" <<'PY'
import sys, gemmi
from pathlib import Path
T = Path(sys.argv[1])
d = gemmi.cif.read(str(T / "fixture.cif")); b = d.sole_block()
b.find_mmcif_category("_pdbx_poly_seq_scheme.").erase()
d.write_file(str(T / "noscheme.cif"))
d2 = gemmi.cif.read(str(T / "fixture.cif")); b2 = d2.sole_block()
t = b2.find("_pdbx_poly_seq_scheme.", ["pdb_seq_num", "pdb_mon_id", "auth_mon_id"])
for r in t:
    if r.str(0) == "106":
        r[1] = "SER"; r[2] = "SER"
d2.write_file(str(T / "liar.cif"))
PY
for name in noscheme liar; do
    printf 'structure_id\tpdb_id\tchain\tcif_path\n%s\tFAKE\tA\t%s\n' \
        "$name" "$T/$name.cif" > "$T/s_$name.tsv"
done
printf 'structure_id\tpdb_id\tchain\tcif_path\ndna\tFAKE\tB\t%s\n' \
    "$T/fixture.cif" > "$T/s_dna.tsv"
dies python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_noscheme.tsv" --out "$T/x.tsv"
dies python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_liar.tsv" --out "$T/x.tsv"
dies python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_dna.tsv" --out "$T/x.tsv"

echo
echo "== make_inputs =="
# --min-fixed 6 because the fixture chain is 18 residues long and its merged
# loop covers 12 of them. The production default of 8 is unchanged; this is the
# fixture being small, not the threshold being relaxed. The negative case below
# still trips the same guard.
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" --out-dir "$T/jobs" \
    --rosetta-db /DB --loopmodel-bin loopmodel --remodel-bin remodel \
    --nstruct 50 --chunk 25 --min-fixed 6 > "$T/make.log"
W="$T/jobs/fake_all"
is "18 full-pose residues" "$(( $(wc -l < "$W/numbering.tsv") - 1 ))" 18
is "5 residues marked modelled" \
   "$(awk -F'\t' 'NR>1 && $7==1' "$W/numbering.tsv" | wc -l | tr -d ' ')" 5
is "expected sequence" "$(cat "$W/expected_sequence.txt")" "GKLMSTVWYACDEFGHIK"
is "5 insertion lines in the blueprint" \
   "$(grep -c '^0 x ' "$W/insert.blueprint")" 5
# Stage 1 reads insert.blueprint, stage 2 reads loops/all.loop. They must
# describe the same rebuilt region: a residue mobile in one and fixed in the
# other means the two stages disagree about what is being rebuilt.
if python3 "$HERE/check_blueprint_spans.py" --work-dir "$W" \
        >"$T/bp_default.log" 2>&1; then
    ok "blueprint and loop spans agree"
else
    bad "blueprint and loop spans disagree"; cat "$T/bp_default.log"
fi
is "blueprint covers every observed residue" \
   "$(grep -vc '^0 x ' "$W/insert.blueprint")" 13
# The fixture's two gaps are close enough that their flanked spans overlap, so
# they must become ONE loop rather than two overlapping LOOP lines.
is "overlapping spans merged into one loop" "$(wc -l < "$W/loops/all.loop" | tr -d ' ')" 1
has "loop in full-pose numbering" "LOOP 3 14 0 0 1" "$W/loops/all.loop"
has "NGK flag set present" "loops:kic_omega_sampling" "$W/flags.ngk"
has "score file requested" "out:file:scorefile" "$W/flags.ngk"
# A flank big enough to reach a modelled residue must be refused, not silently
# anchored on a position Rosetta invented; and a flank that swallows the whole
# chain must be refused too, because it leaves the drift check and the spread
# superposition with no fixed residues and they would then pass vacuously.
dies python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" \
    --out-dir "$T/jobs_bigflank" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --flank 0
dies python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" \
    --out-dir "$T/jobs_toolong" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --flank 40 --min-fixed 6

echo
echo "== check_models, stage insert =="
# 'break' is INSIDE a loop span, so stage 1 accepts it and records a note:
# loopmodel's extend flag rebuilds that span, and chasing closure in stage 1 is
# work that gets discarded. 'break-outside' is in a residue no loop covers, and
# nothing downstream rebuilds those - a break there would end up as the
# equilibrium bond length of the AICG2+ topology - so it must be refused.
for defect in none break break-outside sequence drift; do
    rm -f "${W:?}"/[0-9]*.pdb "${W:?}"/insert_selected.pdb
    python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode insert -n 3 \
        --defect "$defect" >/dev/null
    python3 "$RG/bin/check_models.py" --work-dir "$W" --stage insert \
        >"$T/insert_$defect.log" 2>&1 || true
    verdict=$(awk -F'\t' 'NR==2{print $2}' "$W/insert_report.tsv")
    case "$defect" in
        none)  is "clean candidate accepted" "$verdict" "yes" ;;
        break) is "in-loop break accepted at stage 1" "$verdict" "yes"
               has "and recorded as a note" "inside a loop span" \
                   "$W/insert_report.tsv" ;;
        break-outside)
               is "break-outside candidate rejected" "$verdict" "no"
               has "reported as a C-N distance" "C-N" \
                   "$W/insert_report.tsv"
               has "named as outside every loop" "outside every loop" \
                   "$W/insert_report.tsv" ;;
        *)     is "$defect candidate rejected" "$verdict" "no" ;;
    esac
done

# The same break must NOT be tolerated at stage 2: that output is what gets
# promoted, and genesis_cg_tool records the measured C-alpha distance as the
# bond's r0, so a surviving break becomes a stretched equilibrium bond with no
# restoring force and no error.
rm -f "${W:?}"/[0-9]*.pdb
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode insert -n 1 >/dev/null
python3 "$RG/bin/check_models.py" --work-dir "$W" --stage insert >/dev/null 2>&1
rm -rf "${W:?}/models"
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode ngk -n 2 \
    --amplitude 0.0 >/dev/null
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode insert -n 1 \
    --defect break >/dev/null
cp "$W/1.pdb" "$W/models/ngk_0099.pdb"
python3 "$RG/bin/check_models.py" --work-dir "$W" --stage ngk \
    > "$T/ngk_break.log" 2>&1 || true
is "in-loop break refused at stage 2" \
   "$(awk -F'\t' '$1=="models/ngk_0099.pdb"{print $2}' "$W/ngk_report.tsv")" "no"
rm -f "${W:?}"/[0-9]*.pdb "${W:?}/models/ngk_0099.pdb"
rm -f "${W:?}"/[0-9]*.pdb
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode insert -n 1 >/dev/null
python3 "$RG/bin/check_models.py" --work-dir "$W" --stage insert >/dev/null 2>&1
[ -f "$W/insert_selected.pdb" ] && ok "insert_selected.pdb written" \
    || bad "insert_selected.pdb missing"

echo
echo "== check_models, stage ngk =="
rm -rf "${W:?}"/models
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode ngk -n 6 \
    --amplitude 0.0 >/dev/null
python3 "$RG/bin/check_models.py" --work-dir "$W" --stage ngk \
    > "$T/ngk.log" 2>&1
is "6 models valid" "$(awk -F'\t' 'NR>1 && $2=="yes"' "$W/ngk_report.tsv" | wc -l | tr -d ' ')" 6
has "scores read from beside the models" "-106.000" "$W/ngk_report.tsv"
is "both gaps in the spread report" "$(( $(wc -l < "$W/spread_report.tsv") - 1 ))" 2
has "identical models report zero spread" "0.00" "$W/spread_report.tsv"
# An empty model set is a failure, not an empty result.
rm -rf "${W:?}/models" "${W:?}/runs"
dies python3 "$RG/bin/check_models.py" --work-dir "$W" --stage ngk
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode ngk -n 6 \
    --amplitude 0.0 >/dev/null
python3 "$RG/bin/check_models.py" --work-dir "$W" --stage ngk >/dev/null 2>&1

echo
echo "== spread arithmetic =="
if python3 "$HERE/test_spread.py" > "$T/spread.log" 2>&1; then
    ok "all analytic spread cases"
else
    bad "spread arithmetic"; tail -8 "$T/spread.log"
fi

echo
echo "== promote =="
python3 "$RG/bin/promote.py" --work-dir "$W" --model "$W/models/ngk_0006.pdb" \
    --out "$T/out/fake.repaired.cif" > "$T/promote.log" 2>&1
has "seq_dif preserved" "_struct_ref_seq_dif." "$T/out/fake.repaired.cif"
has "assembly preserved" "_pdbx_struct_assembly." "$T/out/fake.repaired.cif"
has "scheme updated" "marked 5 residue(s) observed" "$T/promote.log"
# gemmi groups _atom_site rows into chain objects by contiguity. wwPDB files
# write every polymer before any ligand, so 6CT9's chain A arrives as two
# parts: protein, then (after the DNA) its zinc. promote must replace the
# protein part, leave the zinc part alone, and keep a zinc that shares the
# protein's part instead of dropping it with the protein.
for layout in after-polymers in-protein-part; do
    python3 "$HERE/make_fixture.py" "$T/zn_$layout.cif" --zinc "$layout" >/dev/null
    rm -rf "$T/zn_work_$layout"; cp -r "$W" "$T/zn_work_$layout"
    python3 - "$T/zn_work_$layout/provenance.json" "$T/zn_$layout.cif" <<'PYJ'
import json, sys
p = json.load(open(sys.argv[1])); p["source_cif"] = sys.argv[2]
json.dump(p, open(sys.argv[1], "w"))
PYJ
    if python3 "$RG/bin/promote.py" --work-dir "$T/zn_work_$layout" \
            --model "$T/zn_work_$layout/models/ngk_0006.pdb" \
            --out "$T/out/zn_$layout.cif" > "$T/zn_$layout.log" 2>&1; then
        ok "promote handles a zinc $layout"
    else
        bad "promote refused a zinc $layout"; tail -3 "$T/zn_$layout.log"
    fi
    is "zinc $layout: protein residues in chain A" "$(python3 -c "
import gemmi,sys
st=gemmi.make_structure_from_block(gemmi.cif.read('$T/out/zn_$layout.cif').sole_block())
print(sum(1 for c in st[0] if c.name=='A' for r in c
          if (gemmi.find_tabulated_residue(r.name) or 0) and
             gemmi.find_tabulated_residue(r.name).is_amino_acid()))")" 18
    is "zinc $layout: the zinc survives" "$(python3 -c "
import gemmi
st=gemmi.make_structure_from_block(gemmi.cif.read('$T/out/zn_$layout.cif').sole_block())
print(sum(1 for c in st[0] for r in c if r.name=='ZN'))")" 1
done

# An unchecked or failing model must not be promotable.
dies python3 "$RG/bin/promote.py" --work-dir "$W" \
    --model "$W/models/does_not_exist.pdb" --out "$T/out/nope.cif"

# The rebuilt spans travel with the file, in AUTHOR numbering: the only
# numbering prepare_structures.py preserves. The fixture's one merged loop is
# full pose 3-14; full pose 1 is auth 102 (101 is an unobserved N-terminal
# residue) and the chain is contiguous once repaired, so 3-14 is auth 104-115.
SIDE="$T/out/fake.repaired.cif.flexible.tsv"
is "sidecar written beside the promoted file" "$( [ -s "$SIDE" ] && echo yes)" yes
is "one span row for the one merged loop" "$(( $(wc -l < "$SIDE") - 1 ))" 1
is "span in author numbering" \
   "$(awk -F'\t' 'NR==2 {print $3"-"$4}' "$SIDE")" "104-115"
is "both gaps of the merged loop named" \
   "$(awk -F'\t' 'NR==2 {print $9}' "$SIDE")" \
   "fake_all_A_106_108,fake_all_A_112_113"
has "structures.tsv line carries flexible_auth" "auto		104-115" \
    "$T/promote.log"

# An undetermined gap needs --force AND a reason, and the reason is recorded.
cp "$W/spread_report.tsv" "$T/spread.bak"
awk -F'\t' 'BEGIN{OFS="\t"} NR==1 {for(i=1;i<=NF;i++) if($i=="verdict") v=i}
     NR>1 {$v="NOT determined by the data"} {print}' "$T/spread.bak" \
    > "$W/spread_report.tsv"
dies python3 "$RG/bin/promote.py" --work-dir "$W" \
    --model "$W/models/ngk_0006.pdb" --out "$T/out/forced.cif"
dies python3 "$RG/bin/promote.py" --work-dir "$W" \
    --model "$W/models/ngk_0006.pdb" --out "$T/out/forced.cif" --force
python3 "$RG/bin/promote.py" --work-dir "$W" --model "$W/models/ngk_0006.pdb" \
    --out "$T/out/forced.cif" --force \
    --force-reason "loops declared flexible in AICG2+" > "$T/forced.log" 2>&1
is "forced promotion recorded as forced" \
   "$(awk -F'\t' 'NR==2 {print $11}' "$T/out/forced.cif.flexible.tsv")" yes
is "and its reason recorded" \
   "$(awk -F'\t' 'NR==2 {print $12}' "$T/out/forced.cif.flexible.tsv")" \
   "loops declared flexible in AICG2+"
cp "$T/spread.bak" "$W/spread_report.tsv"

printf 'structure_id\tpdb_id\tchain\tcif_path\trepaired\tFAKE\tA\t%s\n' \
    "$T/out/fake.repaired.cif" >/dev/null
printf 'structure_id\tpdb_id\tchain\tcif_path\nrepaired\tFAKE\tA\t%s\n' \
    "$T/out/fake.repaired.cif" > "$T/s_repaired.tsv"
python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_repaired.tsv" \
    --out "$T/gaps_after.tsv" > "$T/after.log"
is "no internal gap left" \
   "$(awk -F'\t' 'NR>1 && $14=="internal"' "$T/gaps_after.tsv" | wc -l | tr -d ' ')" 0
is "two terminal runs remain" \
   "$(( $(wc -l < "$T/gaps_after.tsv") - 1 ))" 2

echo
echo "== prepare_structures accepts the promoted file =="
printf '>FAKE01 synthetic reference\nAGKMMSTVWYACDEFGHIKL\n' > "$T/reference.fasta"
if python3 "$REPO/bin/prepare_structures.py" --samplesheet "$T/s_repaired.tsv" \
        --reference "$T/reference.fasta" --out-dir "$T/prep" > "$T/prep.log" 2>&1; then
    has "18 of 20 residues observed" "obs=18/20" "$T/prep.log"
    has "one substitution reverted" "reverted=1" "$T/prep.log"
    crosscheck=$(python3 -c "
import json,sys
print(json.load(open('$T/prep/structure_preparation.json'))['structures'][0].get('crosscheck_agrees'))")
    is "deposited substitution record still cross-checks" "$crosscheck" "True"
    # genesis_cg_tool reads mmCIF with its own parser (parser_cif.jl), which
    # crashes on a blank line and needs an integer label_seq_id on every ATOM
    # row. The promoted chain comes from a PDB-format model with no
    # label_seq_id at all, so this is the case that broke the first real run.
    WT="$T/prep/structures/repaired.wt.cif"
    is "prepared mmCIF has no blank lines (genesis reader)" \
       "$(awk '/^;/ {t = !t; next} !t && NF == 0 {n++} END {print n + 0}' "$WT")" 0
    is "every ATOM row has an integer label_seq_id (genesis reader)" \
       "$(python3 -c "
import gemmi
t = gemmi.cif.read('$WT').sole_block().find('_atom_site.', ['group_PDB', 'label_seq_id'])
print(sum(1 for r in t if r[0] == 'ATOM' and not r[1].isdigit()))")" 0
else
    bad "prepare_structures.py rejected the promoted file"; tail -5 "$T/prep.log"
fi

echo
echo "== prepare_structures: flexible spans become bead indices =="
# aa_2_cg.jl takes the selection as BEAD indices: positions in the file it
# reads, one per residue, in file order. The repaired fixture chain is auth
# 102-119, so auth 104-115 must come out as beads 3-14 - an off-by-one here
# would make the wrong residues flexible with nothing to notice it.
is "prepared_structures.tsv written for the pipeline" \
   "$( [ -s "$T/prep/prepared_structures.tsv" ] && echo yes)" yes
is "no flexible_auth, no beads" \
   "$(awk -F'\t' 'NR==2 {print ($4=="" ? "empty" : $4)}' \
       "$T/prep/prepared_structures.tsv")" empty

printf 'structure_id\tpdb_id\tchain\tcif_path\trevert\tassembly\tflexible_auth\n' \
    > "$T/s_flex.tsv"
printf 'repaired\tFAKE\tA\t%s\tauto\t\t104-115\n' "$T/out/fake.repaired.cif" \
    >> "$T/s_flex.tsv"
python3 "$REPO/bin/prepare_structures.py" --samplesheet "$T/s_flex.tsv" \
    --reference "$T/reference.fasta" --out-dir "$T/prep_flex" \
    > "$T/prep_flex.log" 2>&1
PS="$T/prep_flex/prepared_structures.tsv"
is "auth 104-115 -> beads 3-14" "$(awk -F'\t' 'NR==2 {print $4}' "$PS")" "3-14"
is "18 protein beads recorded" "$(awk -F'\t' 'NR==2 {print $6}' "$PS")" 18
is "flexible_seq covers the 12 residues" \
   "$(awk -F'\t' 'NR==2 {print length($5)}' "$PS")" 12
is "and is their sequence" "$(awk -F'\t' 'NR==2 {print $5}' "$PS")" \
   "MMSTVWYACDEF"

# The same stray tab on the structures sheet prepare_structures reads.
sed '$ s/$/\t/' "$T/s_flex.tsv" > "$T/s_flex_tab.tsv"
dies python3 "$REPO/bin/prepare_structures.py" \
    --samplesheet "$T/s_flex_tab.tsv" --reference "$T/reference.fasta" \
    --out-dir "$T/prep_flex_tab"

# A value that disagrees with the spans promote.py recorded is refused.
sed 's/104-115$/104-114/' "$T/s_flex.tsv" > "$T/s_flex_bad.tsv"
dies python3 "$REPO/bin/prepare_structures.py" \
    --samplesheet "$T/s_flex_bad.tsv" --reference "$T/reference.fasta" \
    --out-dir "$T/prep_flex_bad"
# A range reaching a residue that is not in the file is refused, rather than
# applied to whatever residues remain. Remove the sidecar so this is tested on
# its own and not via the disagreement above.
mv "$T/out/fake.repaired.cif.flexible.tsv" "$T/side.bak"
sed 's/104-115$/100-105/' "$T/s_flex.tsv" > "$T/s_flex_gap.tsv"
dies python3 "$REPO/bin/prepare_structures.py" \
    --samplesheet "$T/s_flex_gap.tsv" --reference "$T/reference.fasta" \
    --out-dir "$T/prep_flex_gap"
sed 's/104-115$/110-105/' "$T/s_flex.tsv" > "$T/s_flex_back.tsv"
dies python3 "$REPO/bin/prepare_structures.py" \
    --samplesheet "$T/s_flex_back.tsv" --reference "$T/reference.fasta" \
    --out-dir "$T/prep_flex_back"
mv "$T/side.bak" "$T/out/fake.repaired.cif.flexible.tsv"

echo
echo "== make_inputs, short fixed run between two loops =="
# Two internal gaps five observed residues apart. At --flank 2 their loop spans
# leave ONE fixed residue between them, which is a single C-alpha: it pins a
# position and holds no orientation, so Remodel can close the loops by swinging
# the rest of the chain about it. That is what happened on 6CT9, where the
# segments past the hinge came back 50 and 58 A out with each one still
# internally rigid. --min-fixed counts the total and cannot see this.
python3 "$HERE/make_fixture.py" "$T/hinge.cif" --unobserved 6,7,13,14 >/dev/null
printf 'structure_id\tpdb_id\tchain\tcif_path\nhinge\tFAKE\tA\t%s\n' \
    "$T/hinge.cif" > "$T/s_hinge.tsv"
python3 "$RG/bin/find_gaps.py" --samplesheet "$T/s_hinge.tsv" \
    --out "$T/gaps_hinge.tsv" >/dev/null
is "both gaps eligible" \
   "$(awk -F'\t' 'NR>1 && $15=="yes"' "$T/gaps_hinge.tsv" | wc -l | tr -d ' ')" 2
dies python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps_hinge.tsv" \
    --out-dir "$T/jobs_hinge" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --min-fixed 6
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps_hinge.tsv" \
    --out-dir "$T/jobs_hinge" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --min-fixed 6 >"$T/hinge_refuse.log" 2>&1 || true
has "refusal names the run and both ways out" "merge-short-runs" \
    "$T/hinge_refuse.log"
has "refusal says stage 2 cannot undo it" "stage 2 cannot undo" \
    "$T/hinge_refuse.log"

# --merge-short-runs folds the starved run into one loop. That REBUILDS its
# observed residues, so it is opt-in rather than the default.
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps_hinge.tsv" \
    --out-dir "$T/jobs_merged" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --min-fixed 6 --merge-short-runs \
    >"$T/hinge_merge.log" 2>&1
is "merging leaves one loop, not two" \
   "$(grep -c '^LOOP ' "$T/jobs_merged/hinge/loops/all.loop")" 1
is "and it spans both gaps" \
   "$(awk '{print $2"-"$3}' "$T/jobs_merged/hinge/loops/all.loop")" "4-16"

# The bug this guards: --merge-short-runs merged the loop file and
# provenance.json but NOT the blueprint, which is what stage 1 actually reads.
# Remodel therefore still saw two loops with one fixed residue between them and
# closed them by rotating the rest of the chain about that single C-alpha. The
# loop-file assertions above all passed while this was broken, so they are not
# enough on their own.
if python3 "$HERE/check_blueprint_spans.py" \
        --work-dir "$T/jobs_merged/hinge" >"$T/bp_merged.log" 2>&1; then
    ok "merging reaches the blueprint, not just the loop file"
else
    bad "merged blueprint still disagrees with the loop spans"
    cat "$T/bp_merged.log"
fi
is "the residue between the gaps is mobile once merged" \
   "$(awk '$1==8 {print $3}' "$T/jobs_merged/hinge/insert.blueprint")" "L"

# Without merging, --min-fixed-run 1 permits the short run. Two loops and a
# fixed residue between them is then self-consistent, so the invariant must
# hold in that configuration too.
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps_hinge.tsv" \
    --out-dir "$T/jobs_unmerged" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --min-fixed 6 --min-fixed-run 1 \
    >"$T/hinge_unmerged.log" 2>&1
is "two loops without merging" \
   "$(grep -c '^LOOP ' "$T/jobs_unmerged/hinge/loops/all.loop")" 2
is "and that residue stays fixed" \
   "$(awk '$1==8 {print $3}' "$T/jobs_unmerged/hinge/insert.blueprint")" "."
if python3 "$HERE/check_blueprint_spans.py" \
        --work-dir "$T/jobs_unmerged/hinge" >"$T/bp_unmerged.log" 2>&1; then
    ok "unmerged blueprint and loop spans agree"
else
    bad "unmerged blueprint disagrees with the loop spans"
    cat "$T/bp_unmerged.log"
fi

echo
echo "== explain_drift, the three shapes of a fixed-set failure =="
# check_models reports one RMSD; this localises it. A hinge (segments rigid,
# rearranged) and a rebuilt scaffold (segments distorted) need opposite fixes,
# and a length mismatch means the number is an artefact of the pairing.
rm -f "${W:?}"/[0-9]*.pdb
python3 "$HERE/make_fake_models.py" --work-dir "$W" --mode insert -n 1 >/dev/null
python3 "$RG/bin/explain_drift.py" --work-dir "$W" >"$T/drift_clean.log" 2>&1
has "clean model needs no localising" "nothing to localise" "$T/drift_clean.log"
has "pairing is reported position-correct" "same residue identity" \
    "$T/drift_clean.log"

python3 "$HERE/make_hinge.py" --model "$W/1.pdb" --out "$T/hinge.pdb" \
    --from-residue 15 --degrees 40 >/dev/null
python3 "$RG/bin/explain_drift.py" --work-dir "$W" --model "$T/hinge.pdb" \
    >"$T/drift_hinge.log" 2>&1
has "rigid segments rearranged read as a hinge" "GEOMETRY, hinge" \
    "$T/drift_hinge.log"
has "and the hinge says stage 2 cannot repair it" "cannot repair it" \
    "$T/drift_hinge.log"

python3 "$HERE/make_hinge.py" --model "$W/1.pdb" --out "$T/short.pdb" \
    --drop-first >/dev/null
python3 "$RG/bin/explain_drift.py" --work-dir "$W" --model "$T/short.pdb" \
    >"$T/drift_short.log" 2>&1 || true
has "a short model is reported as a pairing artefact" "LENGTH:" \
    "$T/drift_short.log"

echo
echo "== make_inputs refuses to regenerate over a previous run's output =="
# The failure this prevents is silent. check_models.py globs [0-9]*.pdb, so a
# model built from the previous blueprint is graded against the new numbering
# and reports a drift failure identical to the one the change was meant to fix
# - on 6CT9 it reproduced 18.78 A and two centroid shifts to the digit, after a
# change that had in fact taken effect. Stage 2 reading a stale
# insert_selected.pdb is worse: nothing signals it at all.
ls "${W:?}"/1.pdb >/dev/null 2>&1 || python3 "$HERE/make_fake_models.py" \
    --work-dir "$W" --mode insert -n 1 >/dev/null
dies python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" \
    --out-dir "$T/jobs" --rosetta-db /DB --loopmodel-bin loopmodel \
    --remodel-bin remodel --min-fixed 6
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" --out-dir "$T/jobs" \
    --rosetta-db /DB --loopmodel-bin loopmodel --remodel-bin remodel \
    --min-fixed 6 >"$T/stale_refuse.log" 2>&1 || true
has "refusal names the stale model" "1.pdb" "$T/stale_refuse.log"
has "refusal warns about stage 2's input" "insert_selected.pdb" \
    "$T/stale_refuse.log"
has "refusal gives the removal command" "rm -rf" "$T/stale_refuse.log"

python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" --out-dir "$T/jobs" \
    --rosetta-db /DB --loopmodel-bin loopmodel --remodel-bin remodel \
    --min-fixed 6 --clean >"$T/stale_clean.log" 2>&1
has "--clean reports what it removed" "cleared" "$T/stale_clean.log"
is "and no model survives it" \
   "$(ls "${W:?}"/[0-9]*.pdb 2>/dev/null | wc -l | tr -d ' ')" 0
# A regenerated tree is clean, so a second run has nothing to refuse.
python3 "$RG/bin/make_inputs.py" --gaps "$T/gaps.tsv" --out-dir "$T/jobs" \
    --rosetta-db /DB --loopmodel-bin loopmodel --remodel-bin remodel \
    --min-fixed 6 >"$T/stale_again.log" 2>&1
ok "a freshly generated tree is not refused"

echo
echo "-- $PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ] || exit 1
