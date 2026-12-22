# zkArc

Code and data for the paper "zkArc: Scalable Zero-Knowledge Geofence Compliance for Private UAV Trajectories".

## Layout

```
nova/       Rust crate: session circuit, Nova folding (IPA, HyperKZG) and monolithic Spartan back-ends
groth16/    Rust crate: the same relation in arkworks, Groth16 over BN254
scripts/
  data/         flight logs -> sessions, geofence policies, RQ3 zones
  experiments/  tolerance vs block size, acceleration bounds, RQ3, timing, constraint counts
  figures/      paper figures
data/
  policies/     geofence policies (*_pol.json), C sweep, multi-zone policies
  rq3/          RQ3 zones and baseline verdicts
  results/      measured results used in the paper
```

## Requirements

- Rust 1.89 for `nova/` and 1.80 for `groth16/` (pinned by `rust-toolchain.toml`)
- Python 3.12 with `pip install -r requirements.txt`
- bash and curl

## Flights

The six flights are public PX4 Flight Review logs, listed in `scripts/data/flights.txt`.

```
bash scripts/data/fetch_logs.sh   # downloads to data/logs/
bash scripts/data/build.sh        # sessions for k = 2..32 to data/sessions/
```

## Build and test

```
cd nova && cargo test --release && cargo build --release --examples && cd ..
cd groth16 && cargo test --release && cargo build --release --examples && cd ..
```

## Reproducing the paper

| Paper | Command | Output |
|---|---|---|
| Table IV (ρ, L_max, τ), Table V (slack), ε_fp | `bash scripts/experiments/counts.sh` | stdout |
| Table IV (a_max) | `python scripts/experiments/amax.py data/logs/<log>.ulg` | `data/results/amax.jsonl` |
| Fig. 6, Fig. 7 | `python scripts/experiments/tau_k.py` | `data/results/tau_k.csv` |
| Fig. 8 | `bash scripts/experiments/rq3.sh` | `out/rq3/` |
| Fig. 9 | `bash scripts/experiments/timing.sh` | `out/timing/` |
| Fig. 10, multi-zone cost | `bash scripts/experiments/counts.sh` | stdout |
| All figures | `bash scripts/figures/all.sh` | `figures/` |

The figures are drawn from the files in `data/`. Policies and RQ3 zones are generated with fixed seeds by
`bash scripts/data/policies.sh` (written to `out/policies/`).
Timing was measured on a desktop with 32 GB of RAM. Times depend on the machine, and constraint counts and proof sizes do not.
