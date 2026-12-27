# Study and source records

Constrained hybrid state–parameter filtering for behavioral epidemic modeling and retrospective forecasting

The publication analysis was locked on 4 November 2026. The corresponding original
code ZIP has SHA-256 `2a21f2162f090c202fd4f8b6eb1ec9522e1f3f67fd865f93c7c5d96fc753ace1`.
The 73 shared MATLAB files in `Function/` and the 27 scripts and drivers in `Methods/`
are unchanged from that release. Two top-level MATLAB files handle setup, validation
and execution in this package. The paper's figure notebook reads only the local
`Results/Reproduction` directory. The new layout leaves room for the forecast
axis title, the full Pakistan date labels and the policy color bar.

The 21 files in `Data/Frozen_Inputs/Expanded/` with extension `.mat` are the
common inputs used by the eight-method and sensitivity comparisons. The
neighboring CSV files document fit centers, protocols and numerical checks.
A separate country workflow runs the original estimation scripts. The two
experiments serve different purposes and their individual fits can differ.

The figures and table exports use five seeds for comparisons where specified.
Individual trajectories illustrate seed 123. Static LSM and persistence are
separate deterministic controls. A historical peak chosen after seeing the
wave is a retrospective origin. The 70% and peak-origin results should be
reported separately.

`Plotting_environment.txt` records the tested Python environment. Numerical
differences may occur across MATLAB solvers and platforms, especially in the
transport comparisons. See `NOTICE.md` and `Data/README.md` for attribution.

Use `python verify_package.py` from the extracted folder before editing
any files. The release manifest records the packaged bytes and excludes
itself and later outputs.
