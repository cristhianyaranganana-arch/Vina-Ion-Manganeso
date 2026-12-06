#!/usr/bin/env bash
# Run the complete Vina-Ion-Metal test suite and log results.
set -uo pipefail

HERE=$(cd "$(dirname "$0")/.." && pwd)
BIN="$HERE/build_sandbox/vina"
LOGDIR=${LOGDIR:-/tmp/vim_logs}
mkdir -p "$LOGDIR"
PASS=0; FAIL=0; SKIP=0

run_cpp() {
  local name=$1; local src=$2
  local objs
  # BOOST_LIB overridable; default: autodetect a usable Boost (the original
  # absolute path pointed to the sandbox of the original environment - §8.2
  # reproducibility defect). Preference: $BOOST_LIB, then the sandbox-local
  # build (work/boost_local), then the first system directory carrying the
  # five shared libraries.
  local boost=${BOOST_LIB:-}
  if [ -z "$boost" ]; then
    for cand in /home/z/my-project/work/boost_local/usr/lib/x86_64-linux-gnu \
                /home/z/my-project/boost_install/lib \
                /usr/lib/x86_64-linux-gnu; do
      if [ -e "$cand/libboost_filesystem.so" ] || [ -e "$cand/libboost_filesystem.a" ]; then
        boost="$cand"; break
      fi
    done
  fi
  if [ -z "$boost" ]; then
    echo "FAIL(build): $name (no Boost libs found: set BOOST_LIB)"; FAIL=$((FAIL+1)); return
  fi
  local ext=${BOOST_EXT:-}
  if [ -z "$ext" ]; then
    if [ -e "$boost/libboost_filesystem.a" ]; then ext=".a"; else ext=".so"; fi
  fi
  objs=$(ls "$HERE/build_sandbox/obj/"*.o | grep -v main.o | grep -v split.o)
  if ! g++ -O2 -std=c++17 -I"$HERE/src/lib" -I/usr/include \
       -DBOOST_MATH_DISABLE_FLOAT128 -o "$HERE/build_sandbox/$name" \
       "$HERE/tests/$src" $objs \
       "$boost/libboost_filesystem$ext" "$boost/libboost_program_options$ext" \
       "$boost/libboost_serialization$ext" "$boost/libboost_system$ext" \
       "$boost/libboost_thread$ext" \
       -lpthread > "$LOGDIR/${name}_build.log" 2>&1; then
    echo "FAIL(build): $name (see $LOGDIR/${name}_build.log)"; FAIL=$((FAIL+1)); return
  fi
  if ("$HERE/build_sandbox/$name" 2>&1 | tee "$LOGDIR/${name}.log" | tail -1 | grep -q "PASS"); then
    echo "PASS: $name"; PASS=$((PASS+1))
  else
    echo "FAIL: $name (see $LOGDIR/${name}.log)"; FAIL=$((FAIL+1))
  fi
}

run_py() {
  local name=$1; shift
  if ("$@" 2>&1 | tee "$LOGDIR/${name}.log" | tail -1 | grep -q "PASS"); then
    echo "PASS: $name"; PASS=$((PASS+1))
  else
    echo "FAIL: $name (see $LOGDIR/${name}.log)"; FAIL=$((FAIL+1))
  fi
}

echo "== Vina-Ion-Metal 1.1 test suite =="

# 1) unit: energy accounting identities
run_cpp energy_accounting_test energy_accounting_test.cpp

# 2) unit: finite-difference gradient verification (9 fixtures)
run_cpp metal_gradient_test metal_gradient_test.cpp

# 3) integration: final-score metal inclusion (binary level)
run_py final_score_metal python3 "$HERE/tests/test_final_score_metal.py" "$BIN"

# 4) integration: unparametrized metal == standard Vina (byte-identical promise)
run_py unparametrized_metal python3 "$HERE/tests/test_unparametrized_metal.py" "$BIN" "$HERE"

# 5) integration: CN detection with chemical donor classes
run_py cn_detection python3 "$HERE/tests/test_cn_detection.py" "$BIN" "$HERE"

# 6) integration: metal site profiles + interaction profile export
run_py metal_profile python3 "$HERE/tests/test_metal_profile.py" "$BIN" "$HERE"

# 7) integration: multi-site coordinate attribution (D1 regression)
run_py multi_site_profile python3 "$HERE/tests/test_multi_site_profile.py" "$BIN" "$HERE"

# 8) integration: ligand donor chemistry via the Meeko REMARK SMILES graph
#    (D5 regression: classes, per-class target distances, fallback paths)
run_py donor_chemistry python3 "$HERE/tests/test_donor_chemistry.py" "$BIN" "$HERE"

# 9) integration: interaction taxonomy (7 levels), global sphere-geometry
#    metric (D7) and CN policy semantics (D6) - F5 regression
run_py taxonomy_geometry python3 "$HERE/tests/test_taxonomy_geometry.py" "$BIN" "$HERE"

# 11) integration: F6 ion-level per-class target distances for Mn2+ (class
#     table recovered from the MESPEUS 2024 dump, Harding lineage) +
#     profile/metal_params precedence + oxidation-state notice
run_py f6_class_targets python3 "$HERE/tests/test_f6_class_targets.py" "$BIN" "$HERE"

# 12) regression vs stock Vina 1.2.7. 1.1.7 (R3/§12 of the master order):
#     a SKIP (no reference binary) must be counted as SKIP, never as PASS -
#     exit 0 with a SKIP message is a real skip, not a success. The test
#     script exits: 0 (SKIP or BYTE_IDENTICAL), 1 (FAIL). Result text decides.
if bash "$HERE/tests/test_regression_no_metal.sh" "$BIN" > "$LOGDIR/regression_no_metal.log" 2>&1; then
  if grep -q "^SKIP" "$LOGDIR/regression_no_metal.log"; then
    echo "SKIP: regression_no_metal (no reference AutoDock Vina 1.2.7 binary: export VINA_REFERENCE_BIN)"; SKIP=$((SKIP+1))
  else
    echo "PASS: regression_no_metal ($(grep -m1 'RESULT' "$LOGDIR/regression_no_metal.log"))"
    PASS=$((PASS+1))
  fi
else
  echo "FAIL: regression_no_metal (see $LOGDIR/regression_no_metal.log)"; FAIL=$((FAIL+1))
fi

# 13) 1.1.7 (hallazgo E, §5.1/§5.2): chain filter in expected-residue
#     validation with homonymous residues in chains A and B
run_py chain_filter python3 "$HERE/tests/test_chain_filter.py" "$BIN"

# 14) 1.1.7-f (hallazgo F, §6.1): chemistry-first donor admission: a
#     chemically valid ligand donor typed N_P/O_P (XS non-donor) must be
#     recovered through its SMILES graph; non-donors and the no-SMILES
#     fallback must stay inert (inverse validation)
run_py chemistry_first python3 "$HERE/tests/test_chemistry_first.py" "$BIN"

# 15) 1.1.7-i (plan maestro V2 §3.1): the A/B imidazole experiment - the
#     pyridine-like N of the SAME ring is a donor, the pyrrolic [nH] is not
run_py imidazole_ab python3 "$HERE/tests/test_imidazole_ab.py" "$BIN"

# 16) 1.1.7-i (plan maestro V2 §3.3-3.4): sulfoxide/sulfone chemistry - the
#     O of S=O gets its own class (never carbonyl_O), the S of S=O never
#     thiol_S; DMSO, sulfone, sulfonamide, dimethyl sulfide, thiol, thioether
run_py so_chemistry python3 "$HERE/tests/test_so_chemistry.py" "$BIN"

# 17) 1.1.7-i (plan maestro V2 §4): the profile's smooth_weight and movable
#     CN must equal the engine's compact shell weight at every distance
#     (until 1.1.7-dev the profile reported the historical sigmoid: 4.76x
#     discrepancy at 3.0 A of a 3.1 A cutoff)
run_py profile_cn_consistency python3 "$HERE/tests/test_profile_cn_consistency.py" "$BIN"

# 18) 1.1.7-i (plan maestro V2 §7): the chemical validation matrix - every
#     donor group of the taxonomy, positive and negative controls
run_py donor_element_matrix python3 "$HERE/tests/test_donor_element_matrix.py" "$BIN"

echo ""
echo "== SUMMARY: $PASS passed, $FAIL failed, $SKIP skipped =="
[ "$FAIL" -eq 0 ]
