#!/usr/bin/env bash
# Reproducible verification script for self-interacting-boson-star-paper:
#   replay.sh cas [OUT_DIR]       -> 86 symbolic SymPy identities + archive diff
#   replay.sh bench [OUT_DIR]     -> -O2 benchmarks + 8 paired control/sabotage + audit + archive diff
#   replay.sh gap [OUT_DIR]       -> 12-shard -O2 M1 gap closure (Lam=0,1,2) + audit + archive diff
#   replay.sh corridor [OUT_DIR]  -> 8-shard -O2 uniform-rectangle corridor + audit + archive diff
#   replay.sh spot [OUT_DIR]      -> -O0 == -O2 byte-identity on bench 0,1,2 + sabotage + archive diff
#   replay.sh mpmath [OUT_DIR]    -> 28-digit mpmath cross-check + archive diff
#   replay.sh quick [OUT_DIR]     -> SHA256SUMS + cas + spot + mpmath (fast check)
#   replay.sh [all [OUT_DIR]]     -> SHA256SUMS + cas + spot + bench + gap + corridor + mpmath + diffs
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PAPER_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
MODE="${1:-all}"
case "$MODE" in
  cas|bench|gap|corridor|spot|mpmath|quick|all)
    OUT_DIR="${2:-$SCRIPT_DIR/build_replay}"
    ;;
  *)
    OUT_DIR="$MODE"
    MODE="all"
    ;;
esac
mkdir -p "$OUT_DIR"
CC=${CC:-gcc}
PYTHON=${PYTHON:-python3}
FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin"

audit_bin() {
  local b="$1" label="$2"
  local f q x bad_sym
  f=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 {print $2}' | grep -cE '^(vf(n?m)(add|sub))' || true)
  q=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 {print $2}' | grep -cE '^(v?sqrt[sp][sd]|fsqrt)\b' || true)
  x=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 {print $2}' | grep -cE '^(f(ld|st|add|sub|mul|div|ild|ist)[a-z0-9]*|fsin|fcos|fsincos|fptan|fpatan|fyl2x|fyl2xp1|f2xm1)\b' || true)
  # Verify zero external transcendental/algebraic math library symbols (only C99 fesetround from libm + libc/runtime)
  bad_sym=$(nm -u "$b" | awk '{print $NF}' | sed 's/@.*//' | grep -vE '^(__|_|(printf|fprintf|sprintf|snprintf|puts|putchar|fwrite|fflush|strcmp|strncmp|strlen|atoi|strtol|exit|abort|malloc|free|calloc|realloc|memcpy|memset|memmove|fesetround)$)' || true)
  local m=0
  if [ -n "$bad_sym" ]; then
    m=$(echo "$bad_sym" | wc -l)
    echo "${label}: unexpected external symbols: $bad_sym" >&2
  fi
  echo "${label}: FMA=$f hwsqrt=$q x87=$x bad_math_sym=$m" >&2
  [ "$f$q$x$m" = "0000" ]
}

build_O2() {
  if [ ! -x "$OUT_DIR/csw_turning_O2" ]; then
    $CC $FLAGS -O2 -o "$OUT_DIR/csw_turning_O2" "$SCRIPT_DIR/csw_turning_cert.c" -lm
    audit_bin "$OUT_DIR/csw_turning_O2" "csw_turning_O2"
  fi
}

build_O0() {
  if [ ! -x "$OUT_DIR/csw_turning_O0" ]; then
    $CC $FLAGS -O0 -o "$OUT_DIR/csw_turning_O0" "$SCRIPT_DIR/csw_turning_cert.c" -lm
    audit_bin "$OUT_DIR/csw_turning_O0" "csw_turning_O0"
  fi
}

check_sha256() {
  (cd "$PAPER_DIR" && sha256sum -c results/SHA256SUMS)
}

# Require all 8 paired tests in FILE: every good control accepted AND every sabotage mutant rejected.
check_sabotage() {
  local f="$1" paired
  if ! grep -q 'CTRL=PASS SAB=REJECTED (OK)$' "$f"; then echo "sabotage: no paired control in $f" >&2; return 1; fi
  if grep -qE 'CTRL=FAIL|SAB=UNEXPECTED PASS' "$f"; then echo "sabotage: control failed or mutant accepted in $f" >&2; return 1; fi
  paired=$(grep -cE '^  Test [1-8] \(.*\): +CTRL=PASS SAB=REJECTED \(OK\)$' "$f" || true)
  if [ "$paired" != "8" ]; then echo "sabotage: $paired of 8 paired tests in $f" >&2; return 1; fi
}

run_cas() {
  $PYTHON -B "$SCRIPT_DIR/derive_csw_identities.py" > "$OUT_DIR/derive_csw_identities.txt"
  tail -n 1 "$OUT_DIR/derive_csw_identities.txt" | grep -qx 'ALL SYMBOLIC CAS DERIVATIONS PASSED WITH EXACT ZERO RESIDUAL.'
  grep -c '  PASS \[' "$OUT_DIR/derive_csw_identities.txt" | grep -qx '86'
  if [ -f "$PAPER_DIR/results/derive_csw_identities.txt" ]; then
    cmp "$OUT_DIR/derive_csw_identities.txt" "$PAPER_DIR/results/derive_csw_identities.txt"
  fi
}

run_spot() {
  build_O0
  build_O2
  : > "$OUT_DIR/spot_O0.txt"
  : > "$OUT_DIR/spot_O2.txt"
  for bidx in 0 1 2; do
    "$OUT_DIR/csw_turning_O0" --bench-idx "$bidx" >> "$OUT_DIR/spot_O0.txt"
    "$OUT_DIR/csw_turning_O2" --bench-idx "$bidx" >> "$OUT_DIR/spot_O2.txt"
  done
  "$OUT_DIR/csw_turning_O0" --only-sabotage >> "$OUT_DIR/spot_O0.txt"
  "$OUT_DIR/csw_turning_O2" --only-sabotage >> "$OUT_DIR/spot_O2.txt"
  local h0 h2
  h0=$(sha256sum "$OUT_DIR/spot_O0.txt" | awk '{print $1}')
  h2=$(sha256sum "$OUT_DIR/spot_O2.txt" | awk '{print $1}')
  echo "spot -O0 == -O2 sha256: $h0 == $h2" >&2
  [ "$h0" = "$h2" ]
  cmp "$OUT_DIR/spot_O0.txt" "$OUT_DIR/spot_O2.txt"
  cp "$OUT_DIR/spot_O2.txt" "$OUT_DIR/results_spot.txt"
  grep -c '^ALL CERTIFICATIONS PASSED$' "$OUT_DIR/results_spot.txt" | grep -qx '4'
  check_sabotage "$OUT_DIR/results_spot.txt"
  if [ -f "$PAPER_DIR/results/results_spot.txt" ]; then
    cmp "$OUT_DIR/results_spot.txt" "$PAPER_DIR/results/results_spot.txt"
  fi
}

run_bench() {
  build_O2
  "$OUT_DIR/csw_turning_O2" --skip-slabs > "$OUT_DIR/results_bench.txt"
  tail -n 1 "$OUT_DIR/results_bench.txt" | grep -qx 'ALL CERTIFICATIONS PASSED'
  check_sabotage "$OUT_DIR/results_bench.txt"
  if [ -f "$PAPER_DIR/results/results_bench.txt" ]; then
    cmp "$OUT_DIR/results_bench.txt" "$PAPER_DIR/results/results_bench.txt"
  fi
}

run_gap() {
  local gshards=${GAP_SHARDS:-12}
  local jobs=${JOBS:-4}
  build_O2
  local pids=()
  for ((k=0; k<gshards; k++)); do
    "$OUT_DIR/csw_turning_O2" --only-gap --shard "$k" "$gshards" > "$OUT_DIR/gap_O2_s${k}.txt" &
    pids+=($!)
    if [ "${#pids[@]}" -ge "$jobs" ]; then
      wait "${pids[0]}"
      pids=("${pids[@]:1}")
    fi
  done
  for p in "${pids[@]}"; do
    wait "$p"
  done
  : > "$OUT_DIR/results_gap.txt"
  for ((k=0; k<gshards; k++)); do
    tail -n 1 "$OUT_DIR/gap_O2_s${k}.txt" | grep -qx 'ALL CERTIFICATIONS PASSED'
    cat "$OUT_DIR/gap_O2_s${k}.txt" >> "$OUT_DIR/results_gap.txt"
  done
  if [ -f "$PAPER_DIR/results/results_gap.txt" ] && [ "$gshards" -eq 12 ]; then
    cmp "$OUT_DIR/results_gap.txt" "$PAPER_DIR/results/results_gap.txt"
  fi
}

run_corridor() {
  local shards=${SHARDS:-8}
  local jobs=${JOBS:-4}
  build_O2
  local pids=()
  for ((k=0; k<shards; k++)); do
    "$OUT_DIR/csw_turning_O2" --only-slabs --shard "$k" "$shards" > "$OUT_DIR/cor_O2_s${k}.txt" &
    pids+=($!)
    if [ "${#pids[@]}" -ge "$jobs" ]; then
      wait "${pids[0]}"
      pids=("${pids[@]:1}")
    fi
  done
  for p in "${pids[@]}"; do
    wait "$p"
  done
  : > "$OUT_DIR/results_corridor.txt"
  for ((k=0; k<shards; k++)); do
    tail -n 1 "$OUT_DIR/cor_O2_s${k}.txt" | grep -qx 'ALL CERTIFICATIONS PASSED'
    cat "$OUT_DIR/cor_O2_s${k}.txt" >> "$OUT_DIR/results_corridor.txt"
  done
  if [ -f "$PAPER_DIR/results/results_corridor.txt" ] && [ "$shards" -eq 8 ]; then
    cmp "$OUT_DIR/results_corridor.txt" "$PAPER_DIR/results/results_corridor.txt"
  fi
}

run_mpmath() {
  $PYTHON -B "$SCRIPT_DIR/mpmath_crosscheck.py" > "$OUT_DIR/mpmath_crosscheck.txt"
  tail -n 1 "$OUT_DIR/mpmath_crosscheck.txt" | grep -qx 'ALL MPMATH CROSS-CHECKS PASSED'
  if [ -f "$PAPER_DIR/results/mpmath_crosscheck.txt" ]; then
    cmp "$OUT_DIR/mpmath_crosscheck.txt" "$PAPER_DIR/results/mpmath_crosscheck.txt"
  fi
}

case "$MODE" in
  cas)      run_cas ;;
  bench)    run_bench ;;
  gap)      run_gap ;;
  corridor) run_corridor ;;
  spot)     run_spot ;;
  mpmath)   run_mpmath ;;
  quick)
    check_sha256
    run_cas
    run_spot
    run_mpmath
    echo "QUICK REPLAY PASSED: SHA256SUMS, 86 CAS identities, FMA=0, -O0 == -O2 spot+sabotage, mpmath verified"
    ;;
  all)
    check_sha256
    run_cas
    run_spot
    run_bench
    run_gap
    run_corridor
    run_mpmath
    echo "FULL REPLAY PASSED: SHA256SUMS, 86 CAS identities, FMA=0, spot, bench+sabotage, gap, corridor, mpmath all match archive"
    ;;
esac
