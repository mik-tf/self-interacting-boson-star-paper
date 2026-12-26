#!/usr/bin/env bash
# Full deterministic -O0 == -O2 build, machine-code & symbol audit, benchmark +
# paired sabotage suite, 12-shard M1 gap closure, 8-slab uniform-rectangle
# corridor certification, mpmath cross-check, and SHA-256 archive verification.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PAPER_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
OUT_DIR="${1:-$SCRIPT_DIR/build_full}"
mkdir -p "$OUT_DIR"

# Run full replay (SHA256SUMS + CAS + -O0/-O2 audit + spot + bench + gap + corridor + mpmath + archive diffs)
bash "$SCRIPT_DIR/replay.sh" all "$OUT_DIR"

# Extended -O0 == -O2 verification across bench 3..8, corridor slab 0, and gap shard 0
for bidx in 3 4 5 6 7 8; do
  "$OUT_DIR/csw_turning_O0" --bench-idx "$bidx" > "$OUT_DIR/bench_O0_${bidx}.txt"
  "$OUT_DIR/csw_turning_O2" --bench-idx "$bidx" > "$OUT_DIR/bench_O2_${bidx}.txt"
  cmp "$OUT_DIR/bench_O0_${bidx}.txt" "$OUT_DIR/bench_O2_${bidx}.txt"
done
"$OUT_DIR/csw_turning_O0" --only-slabs --shard 0 8 > "$OUT_DIR/cor_O0_s0.txt"
cmp "$OUT_DIR/cor_O0_s0.txt" "$OUT_DIR/cor_O2_s0.txt"
"$OUT_DIR/csw_turning_O0" --only-gap --shard 0 12 > "$OUT_DIR/gap_O0_s0.txt"
cmp "$OUT_DIR/gap_O0_s0.txt" "$OUT_DIR/gap_O2_s0.txt"

echo "FULL -O0 == -O2 CERTIFICATION AND ARCHIVE VERIFICATION PASSED"
