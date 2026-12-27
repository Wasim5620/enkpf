# Reproduce the AMM figures

**Constrained hybrid state–parameter filtering for behavioral epidemic modeling and retrospective forecasting**

Sajida Parveen, Wasim Abbas, Sangil Kim and Hyojung Lee

This folder generates the five main figures and five supplementary figures from saved numerical results. The package runs with Python alone. It does not fit models, run MATLAB, export manuscript tables or download data.

## Quick start

Extract the ZIP and open a terminal in the folder containing this README. Use Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
python generate_figures.py
```

On systems that use `python3`, substitute that name in both commands. The script executes the code cells in [Figures_Only.ipynb](Figures_Only.ipynb) and checks that it wrote ten PNG and ten PDF files. It creates the **Figures** folder next to the notebook. Rerunning replaces the generated plots with the same filenames.

For interactive use, open the notebook in Jupyter or VS Code, select the Python environment with the installed packages and choose **Run All**. Start in this directory and keep the seven files under `Results/` together. The notebook and command-line runner use the same plotting code.

## Output guide

| Figure | Content | Output name before the extension |
| --- | --- | --- |
| 1 | Fitting error relative to EnKF | `Expanded_Main_Fitting_RMSE` |
| 2 | Fourteen-day forecast error at 70% and peak origins | `Github_Forecast_Comparison` |
| 3 | Synthetic parameter recovery | `AMM_Synthetic_Parameter_Recovery` |
| 4 | Timing of protective behavior | `graphical_abstract` |
| 5 | Partial rank correlation coefficients | `Figure_Global_LHS_PRCC_QR` |
| S1 | Fitted trajectories in Korea | `Github_Supp_Fit_Korea` |
| S2 | Fitted trajectories in Japan | `Github_Supp_Fit_Japan` |
| S3 | Fitted trajectories in Pakistan | `Github_Supp_Fit_Pakistan` |
| S4 | Full forecasts from the selected peaks | `Github_Supp_Peak_FullRange` |
| S5 | Early tracking of recovered cases | `Github_Supp_Early_R` |

## What the files contain

The benchmark uses the saved 4 November 2026 run. The two MATLAB files consolidate the values used by the plots from 714 simulations and 12 deterministic control records. Each file contains a `Cases` structure indexed by country, wave and design. Rows of time-series arrays represent active cases followed by recovered cases. Each column represents a reporting date.

- `Fitting_Results.mat` contains observations, dates and 234 fits. Figure 1 uses five methods, nine waves and five seeds. Figures S1–S3 also use nine residual-corrected Frei–Künsch fits for the illustration seed.
- `Forecast_Results.mat` contains the first 14 forecast days for eight filters, five seeds and 12 origins, with static and persistence controls. It also holds the training curves, complete peak forecasts and interval endpoints used in S4 and the first 14 training dates used in S5. The selected first-wave origins are day 130 in Korea, day 56 in Japan and day 108 in Pakistan.
- `Synthetic_Recovery_Parameters.csv` holds the 480 parameter estimates for Figure 3.
- `Policy_Parameters.csv`, `Policy_Waves.csv` and `Policy_Impacts.csv` combine all three countries for Figure 4.
- `Reproduced_PRCC.csv` contains the eight coefficients and p-values used in Figure 5. They come from the 2 November reconstruction of the shared Latin hypercube design.

The notebook recalculates fitting and forecast errors from the stored series. Aggregate comparisons use seeds 0, 1, 123, 2026 and 202601. The trajectory illustrations use seed 123. This compact edition omits the individual job files, full ensemble histories, MATLAB simulation code and table exports. Keep the full analysis release for those tasks.

## Sources and verification

The study used public COVID-19 reports compiled by [Coronaboard](https://coronaboard.kr/en/) from its listed providers. Source documentation was consulted on 16 October 2026. The original download date was not recorded. Existing author and provider rights apply.

The reference rendering used Python 3.12.16, NumPy 2.3.5, pandas 3.0.1, SciPy 1.18.1 and Matplotlib 3.11.2. The ten PNG files matched the full study's reproduced plots byte for byte in this environment. Other software versions can change text placement or file metadata.
