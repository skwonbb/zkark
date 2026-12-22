#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
OUT="${OUT:-out/rq3}"
SW=nova/target/release/examples/geofence_sweep
mkdir -p "$OUT"
while read -r name stem file id; do
  s=data/sessions/${stem}_k8.json
  $SW "$s" data/rq3/${stem}_rq3.json 1.0 > "$OUT/${stem}_rq3_arc.csv"
  $SW "$s" data/policies/sweep/${stem}_sweep.json 1.0 > "$OUT/${stem}_sweep.csv"
done < scripts/data/flights.txt
python scripts/experiments/rq3_summary.py
