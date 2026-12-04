#!/bin/bash
#SBATCH -J turbulence_v71
#SBATCH -A AST23035
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o turbulence_v71_%j.out
#SBATCH -e turbulence_v71_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
unset PYTHONPATH PYTHONHOME
source "$HOME/picenv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
region=${1:-both}
if [[ $# -gt 0 ]]; then shift; fi
case "$region" in fixed|adaptive|both) ;; *) echo 'first argument: fixed, adaptive or both'; exit 2;; esac
config=${V7_CONFIG:-gamma15_full_evolution.json}
out="turbulence_v71_${region}_${SLURM_JOB_ID}"
echo "Host $(hostname) | config $config | region $region"
/usr/bin/time -v python -u "${V71_CODE:-$PWD/v7_vector_revision}/analyze_turbulence_reconnection_v7.py" "$config" --out "$out" --exploratory --region "$region" "$@" 2>&1 | tee "$out.log"
