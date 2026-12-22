#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
OUT="${OUT:-out/policies}"
mkdir -p "$OUT/sweep" "$OUT/rq3" "$OUT/multizone"
while read -r name stem file id; do
  s=data/sessions/${stem}_k8.json
  python scripts/data/policies.py "$s" "$OUT/${stem}_pol.json" pol 1
  python scripts/data/policies.py "$s" "$OUT/sweep/${stem}_sweep.json" sweep 1 300
  python scripts/data/rq3_zones.py "$s" "$OUT/rq3/${stem}_rq3.json" "$OUT/rq3/${stem}_rq3.csv" 1 300 1.0
done < scripts/data/flights.txt
python scripts/data/multizone.py "$OUT/mc_4min_e021c8_pol.json" "$OUT/multizone/mc_4min_e021c8"
