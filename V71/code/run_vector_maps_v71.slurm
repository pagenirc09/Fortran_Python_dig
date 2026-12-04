#!/bin/bash
#SBATCH -J vector_v71
#SBATCH -A AST23035
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o vector_v71_%j.out
#SBATCH -e vector_v71_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
unset PYTHONPATH PYTHONHOME
source "$HOME/picenv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
results=${1:?Supply existing V7 output directory}; shift
code=${V71_CODE:-$PWD/v7_vector_revision}
out="vector_v71_${SLURM_JOB_ID}"
/usr/bin/time -v python -u "$code/replot_vectors_v71.py" "$results" --out "$out" "$@" 2>&1 | tee "$out.log"
