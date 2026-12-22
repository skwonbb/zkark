#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
KS="${KS:-2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 20 24 28 32}"
mkdir -p data/sessions
while read -r name stem file id; do
  for k in $KS; do
    out=data/sessions/${stem}_k$k.json
    [ -f "$out" ] || python scripts/data/sessions.py "data/logs/$file" "$k" "$out"
  done
done < scripts/data/flights.txt
