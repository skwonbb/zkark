#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/../.."
mkdir -p figures
F=scripts/figures
python $F/cushion.py figures/cushion.pdf
python $F/margin.py figures/margin.pdf
python $F/paths.py figures/paths.pdf
python $F/tau_vs_k.py figures/tau_k.pdf
python $F/arith.py figures/arith.pdf
python $F/detection.py figures/detection.pdf
python $F/sweep.py figures/sweep.pdf
python $F/binding.py figures/binding.pdf
