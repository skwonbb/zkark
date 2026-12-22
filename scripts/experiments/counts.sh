#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
N=nova/target/release/examples
T=$(mktemp)
for f in fw_63min_52bdbc fw_20min_a2a9d9 p_f4b8f781 mc_4min_e021c8 mc_3min_abf090 f_49c36b77; do
  $N/eps_bound data/sessions/${f}_k8.json | tail -1
  $N/session_geofence data/sessions/${f}_k8.json data/policies/${f}_pol.json check
done
$N/step_breakdown data/sessions/mc_4min_e021c8_k8.json data/policies/mc_4min_e021c8_pol.json
$N/ko_cost
$N/session_geofence data/sessions/fw_63min_52bdbc_k8.json data/policies/fw_63min_52bdbc_pol.json dump ipa 1.0 256 > "$T"
STEP_BREAKDOWN=1 groth16/target/release/examples/session_groth16 data/sessions/fw_63min_52bdbc_k8.json 256 1.0 "$T" 1
rm -f "$T"
