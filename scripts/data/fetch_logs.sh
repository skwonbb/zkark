#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
mkdir -p data/logs
while read -r name stem file id; do
  [ -f "data/logs/$file" ] && continue
  echo "$name $id"
  curl -fL -o "data/logs/$file" "https://review.px4.io/download?log=$id"
done < scripts/data/flights.txt
