# Inputs for the portable LHS–PRCC calculation

The portable PRCC driver uses five input files.

- `PRCC_Config.json` supplies design, solver, initialization and aggregation rules.
- `PRCC_Parameter_Bounds.csv` supplies four empirical pooled parameter ranges.
- `PRCC_Conditions.csv` supplies nine country–wave windows and initial conditions.
- `LHS_Design_Reconstructed.csv` supplies the shared 3,000-point reconstructed design.
- `Historical_Reported_PRCC.csv` supplies eight historical coefficient comparisons.

The original historical sample matrix was not saved. The reconstruction and
its limitations are documented in the configuration and each run manifest.
The inputs are fixed for all reproductions. See the package-root README
for commands.

The historical numerical diagnostics are included for comparison. The
shared design is reconstructed from the documented seed and bounds.
The full package already contains all inputs required by its main workflow.
