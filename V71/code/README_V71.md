# V7.1 — in-plane magnetic-vector overlay revision

The original V7 input readers, turbulence calculations, current-sheet algorithm,
conditional work statistics, and field-line sampling are retained. This package
is a separate directory; it does not overwrite your working V7 scripts or job
1190886. The plotting-only workflow reuses the actual recorded ROI and front
from `time_metrics_v7.csv` and `settings.json`. It rereads the original PIC binary
fields and moments; the output archive by itself does not contain the vectors.
No FFT, structure functions, candidate classification, or field-line tracing is
repeated in plotting-only mode. It does recalculate the scalar maps and PVI.

## Manuscript conventions

Based on the R3 manuscript `1_Impact_sub_revR3.pdf`, Figure 2 and Figures 3–7, 9
captions use black (Bx,Bz) arrows on x–z cuts; Figure 8 uses black (By,Bz) arrows
on y–z cuts at x/Delta=1000. The physical center is y/Delta=381. These captions
were retrieved; original page artwork could not be materialized for exact
style matching. The coordinate labels here explicitly say **stored cells**;
physical-grid / ghost-cell mapping remains unverified. By default, the x–z cut
uses the original V7 ROI midpoint (stored index 381 for [231,531)); specify
`--plane-y` to change it, e.g. 380 if independently confirmed. Default YZ cut
is the plane of maximum transverse-averaged |J|, as in V7. Additional cuts
`--yz-x 1000` or `--yz-offsets -30 -70` are supported. Requested planes outside
an ROI are logged and skipped, never clipped or fabricated.

All arrows are black with a fine white halo, use the total centered B (not
fluctuations), and scale linearly with in-plane magnitude. XZ: horizontal Bx,
vertical Bz; YZ: horizontal By, vertical Bz. No out-of-plane component is
used in the arrows. Equal data aspect and half-cell pixel edges align fields
and arrows. PVI uses the common interior and its correct coordinates, with
blank excluded margins. Default vector scale is the 95th percentile of nonzero
in-plane magnitudes on that cut; the scale and physical reference length in
cells are printed and recorded. For direct magnitude comparisons across times,
choose one common `--vector-reference` in verified B units. Background limits
are per-panel 99th percentiles as in V7; they are not common across time.

## Vista — from simulation directory

```
unzip jet_turbulence_reconnection_v71_vectors.zip
python v7_vector_revision/test_v7.py
python v7_vector_revision/test_vectors_v71.py
python v7_vector_revision/test_replot_v71.py
```

Pilot using completed V7 geometry:

```
sbatch -A AST23035 v7_vector_revision/run_vector_maps_v71.slurm \
    turbulence_v7_both_1190886 --snapshots 006 010 --yz-x 1000
```

All ten snapshots, both regions, including a reproducible head-relative cut:

```
sbatch -A AST23035 v7_vector_revision/run_vector_maps_v71.slurm \
    turbulence_v7_both_1190886 --yz-x 1000 --yz-offsets -30
```

Use `--vector-stride 16` to reduce clutter, `--head-relative` for x-front axis,
`--no-component-maps` for only the six original diagnostics. Default arrow
spacing is 12 cells. Outputs go into `vector_v71_JOBID`, not the old directory.
The six-panel `maps_xz.png`, `maps_yz.png` contain |B|, |J|, Eparallel, JE, PVI,
jet density. Extra `magnetic_components_*.png` panels contain |B|, normal B,
Jx, both in-plane components separately and Ex. Each scalar panel includes the
same in-plane vectors. Extra YZ planes have suffix `_xNNNN`. Metadata JSON
records every actual plane and skipped plane. No vector overlays are added to
nonspatial curves. Full-run mode also retains V7 3D candidate-line plots.

For a new full run (not required for your existing results):

```
sbatch -A AST23035 v7_vector_revision/run_turbulence_reconnection_v71.slurm both
```

This uses `gamma15_full_evolution.json` by default, the same as the original V7
batch, or `V7_CONFIG` as before. Both runners use the existing picenv environment.

## Scientific limits

No normalization or physical-grid verification flags have been changed. The
field centering assumption remains as in the original settings. Projected
vectors are not three-dimensional field-line trajectories. A projected X-point
or island alone is not proof of reconnection. Synthetic tests are not a test
on Vista production files. Production runtime for this revision is unmeasured.
