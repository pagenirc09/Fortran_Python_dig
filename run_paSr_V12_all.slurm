#!/bin/bash
#SBATCH -J paSr_V12_all
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -A AST23035
#SBATCH -o paSr_V12_%j.out
#SBATCH -e paSr_V12_%j.err

set -euo pipefail

cd "$SCRATCH/Fortran_Python_dig"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MPLBACKEND=Agg

OUT="$SCRATCH/paSr_V12_full_001_010_${SLURM_JOB_ID}"

echo "Job ID: $SLURM_JOB_ID"
echo "Output: $OUT"
echo "Start: $(date)"

python -u plot_paSr_ncar_v12.py \
    --folder "$SCRATCH/3DdatapaSr" \
    --v4-results "$SCRATCH/paSr_V4_results_1255649" \
    --out "$OUT" \
    --nst 1 2 3 4 5 6 7 8 9 10 --scale global \
    --full-volume \
    --volume-x-min 100 \
    --domain-stride 4 \
    --axis-tick-step 200 \
    --horizontal-stretch 1.45 \
    --3d-palette reference \
    --3d-background black \
    --dpi 600 \
    --volume-resolution 1200 \
    --only-3d \
    --no-vtk-export

echo "Finished: $(date)"
