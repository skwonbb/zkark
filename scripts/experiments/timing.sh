#!/usr/bin/env bash
set -u
cd "$(dirname "$0")/../.."
SECTIONS="${1:-M6,M4,M2,M3,M3S,M1}"
OUT="${OUT:-out/timing}"
mkdir -p "$OUT"
REPS=10
GEO=nova/target/release/examples/session_geofence
MONO=nova/target/release/examples/zk_overhead
G16=groth16/target/release/examples/session_groth16
FL="fw_63min_52bdbc fw_20min_a2a9d9 p_f4b8f781 mc_4min_e021c8 mc_3min_abf090 f_49c36b77"
TMP=$(mktemp -d)

log() { echo "=== $(date '+%F %T') $*"; }
fold() {
  $GEO data/sessions/$1_k$2.json "$3" prove "$4" 1.0 "$5" $REPS 2>&1 | grep -v '^true$\|^false$'
}
g16() {
  $GEO data/sessions/$1_k8.json data/policies/$1_pol.json dump ipa 1.0 "$2" > "$TMP/geo_$1_$2.json" &&
  $G16 data/sessions/$1_k8.json "$2" 1.0 "$TMP/geo_$1_$2.json" $REPS 2>&1 | tail -1 | sed 's/^/G16 /'
}
mono() {
  $MONO data/sessions/$1_k8.json "$2" "$3" $REPS data/policies/$1_pol.json 2>&1 | grep -v '^true$\|^false$'
}

run_M6() {
  for M in 1 4 16; do for r in 1 2 3; do
    log "M6 MC1 zones=$M run $r"; fold mc_4min_e021c8 8 data/policies/multizone/mc_4min_e021c8_M$M.json ipa 0
  done; done
}
run_M4() {
  for f in mc_4min_e021c8 p_f4b8f781; do for k in 4 8 12 16; do
    log "M4 $f k=$k"; fold $f $k data/policies/${f}_pol.json ipa 0
  done; done
}
run_M2() {
  local f=fw_63min_52bdbc n=1024
  for be in ipa kzg; do log "M2 fold_$be N=$n"; fold $f 8 data/policies/${f}_pol.json $be $n; done
  for m in mono_kzg mono_kzg_zk mono_ipa mono_ipa_zk; do log "M2 $m N=$n"; mono $f $m $n; done
  log "M2 groth16 N=$n"; g16 $f $n
}
trend() {
  local f=fw_63min_52bdbc s=$1; shift
  for n in "$@"; do
    for be in ipa kzg; do log "$s fold_$be N=$n"; fold $f 8 data/policies/${f}_pol.json $be $n; done
    for m in mono_kzg_zk mono_ipa_zk; do log "$s $m N=$n"; mono $f $m $n; done
    log "$s groth16 N=$n"; g16 $f $n
  done
}
run_M3() { trend M3 256 512 2048; }
run_M3S() { trend M3S 32 64 128; }
run_M1() {
  for f in $FL; do for be in ipa kzg; do
    log "M1 $f fold_$be full"; fold $f 8 data/policies/${f}_pol.json $be 0
  done; done
}

for s in ${SECTIONS//,/ }; do
  log "START $s"; "run_$s" 2>&1 | tee "$OUT/$s.log"; log "END $s"
  grep '^CSV,' "$OUT/$s.log" | sed "s/^CSV,/$s,/" >> "$OUT/runs.csv"
  grep '^KEYS,' "$OUT/$s.log" >> "$OUT/mono_keys.csv"
  grep '^G16 ' "$OUT/$s.log" >> "$OUT/groth16.txt"
done
rm -rf "$TMP"
