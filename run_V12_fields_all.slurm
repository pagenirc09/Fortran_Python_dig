#!/bin/bash
#SBATCH -J V12_fields
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -A AST23035
#SBATCH -o V12_fields_%x_%j.out
#SBATCH -e V12_fields_%x_%j.err

set -euo pipefail
cd "$SCRATCH/Fortran_Python_dig"
source "$HOME/picenv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
CASE="$1"
OUT="$SCRATCH/${CASE}_V12_fields_001_010_${SLURM_JOB_ID}"
python -u plot_paTr_fields_v12.py --folder "$SCRATCH/3Ddata${CASE}" --out "$OUT" --nst 1 2 3 4 5 6 7 8 9 10 --full-volume --volume-x-min 100 --domain-stride 4 --axis-tick-step 200 --horizontal-stretch 1.45 --3d-palette reference --3d-background black --scale global --dpi 600 --volume-resolution 1200 --glyph-count 10000 --overlay-count 2000 --only-3d --no-vtk-export
echo "Finished: $OUT"
echo "Finished: $(date)"
