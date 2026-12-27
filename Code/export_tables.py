"""Export AMM tables from the package's MATLAB runs and declared input files.

From the package directory:
    python Code/export_tables.py --root . --output-dir Tables_Reproduced

The output is numeric CSV in long format. All calculations use the explicit
Results/Reproduction directory. There is no fallback to historical score files.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.stats import chi2, norm, jarque_bera


COUNTRIES = {"Korea": "Korea", "Japan": "Japan", "Pakistan": "Pak"}
SEEDS = [0, 1, 123, 2026, 202601]
FILTERS = [
    "EnKF", "Residual_c9_a50", "Frei_Kuensch", "ETPF_ETKF_beta02_raw",
    "ETPF_ETKF_beta02_scaled", "Scaled_ParameterJitter",
    "Residual_Scaled_Transport", "Residual_Frei_Kuensch",
]
CONTROLS = ["Static_LSM", "Persistence"]
DEVELOPMENT = [FILTERS[i] for i in [1, 4, 5, 6, 7]]
ESTIMATORS = {
    "*_combinedLSM_PLE.m": "Static Q only",
    "*_combinedLSM_PLE2.m": "Static joint Q/R",
    "*_hybrid_LSM.m": "Full-wave matched filters",
    "*_enkf_PF_LSM.m": "Paired standalone PF/EnKF",
    "forecast_wave1*.m": "Peak-origin forecast",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def single(folder, pattern):
    hits = list(folder.glob(pattern))
    require(len(hits) == 1, f"Expected one {folder / pattern}, found {len(hits)}.")
    return hits[0]


def check_grid(frame, name, values, **dimensions):
    """Detect missing runs and duplicates before computing means or SDs."""
    expected = pd.MultiIndex.from_product(dimensions.values(), names=list(dimensions))
    actual = pd.MultiIndex.from_frame(frame[list(dimensions)])
    require(actual.is_unique and len(actual) == len(expected) and actual.isin(expected).all(),
            f"{name} has unexpected, duplicate or missing rows. Expected {len(expected)}, "
            f"found {len(actual)}. First missing keys: {expected.difference(actual)[:2].tolist()}")
    require(np.isfinite(frame[values].to_numpy(dtype=float)).all(), f"{name} contains nonfinite scores.")


def summarize(frame, keys, *metrics):
    """Average over seeds only after aggregation within each realization."""
    by = frame.groupby(keys, sort=False)
    require(by.Seed.nunique().eq(len(SEEDS)).all() and by.size().eq(len(SEEDS)).all(),
            f"Expected one observation per seed when summarizing {keys}.")
    result = by[list(metrics)].agg(["mean", "std"])
    result.columns = [f"{m}_{'Mean' if stat == 'mean' else 'SD'}" for m, stat in result.columns]
    result["Seeds"] = len(SEEDS)
    return result.reset_index()


def load_job(bench, name):
    path = bench / "jobs" / f"{name}.mat"
    return loadmat(path, variable_names=["completed"], simplify_cells=True)["completed"]


def benchmark_tables(bench):
    fit = pd.read_csv(bench / "FitScores.csv").query("Design == 'FullFit'").copy()
    joint = pd.read_csv(bench / "FitJointScores.csv").query("Design == 'FullFit'").copy()
    first = pd.read_csv(bench / "EarlyFitScores.csv").query(
        "Design == 'PeakForecast' and Outcome == 'R'").copy()
    forecasts = pd.read_csv(bench / "ForecastScores.csv")
    controls = pd.read_csv(bench / "ControlScores.csv")
    dims = dict(Country=list(COUNTRIES), Wave=[1, 2, 3], Method=FILTERS, Seed=SEEDS)
    check_grid(fit, "Full fits", ["SSE", "ObservationDays", "RMSE", "NRMSE"], **dims, Outcome=list("QR"))
    check_grid(joint, "Joint fits", ["JointPoissonNLL", "JointPoissonCriterion"], **dims)
    check_grid(first, "Early fits", ["RMSE"], Country=list(COUNTRIES), Wave=[1],
               Method=FILTERS[5:], Seed=SEEDS)
    require(first.ObservationDays.eq(14).all() and first.Period.eq("FittedFirst14").all(),
            "Unexpected early-fit period.")
    for data in [fit, joint, first, forecasts]:
        require(data.EnsembleSize.eq(200).all(), "Expected 200 ensemble members.")
    require(np.allclose(joint.JointPoissonCriterion, 2 * joint.JointPoissonNLL + 8),
            "Expected four nominal parameters per wave.")
    require(np.allclose(fit.RMSE**2, fit.SSE / fit.ObservationDays),
            "Inconsistent fitted RMSE and SSE.")

    # Tables 2, S6, S7. Shared boundary dates count in both declared windows.
    pooled = fit.groupby(["Country", "Outcome", "Method", "Seed"], as_index=False)[
        ["SSE", "ObservationDays"]].sum()
    pooled["RMSE"] = np.sqrt(pooled.SSE / pooled.ObservationDays)
    t2 = summarize(pooled[pooled.Method.isin(FILTERS[:5])], ["Country", "Outcome", "Method"], "RMSE")
    s6 = summarize(fit[fit.Method.isin(FILTERS[:5])], ["Country", "Wave", "Outcome", "Method"], "RMSE")
    sums = joint.groupby(["Country", "Method", "Seed"], as_index=False).JointPoissonCriterion.sum()
    s7 = summarize(sums, ["Country", "Method"], "JointPoissonCriterion")

    # Tables 3 and S9. Average the outcome-normalized scores with equal weight.
    # Controls are deterministic, with no sample SD or computational seed.
    methods = []
    peak = []
    origins = []
    for design, nwaves in [("Train70Forecast", 3), ("PeakForecast", 1)]:
        period_rows = forecasts[forecasts.Design == design]
        origin_rows = period_rows.query("Method == 'EnKF' and Outcome == 'Q' and Seed == 123 and Period == 'FullHeldOut'")
        for row in origin_rows.itertuples():
            job = load_job(bench, row.RunID)
            n = int(job["TrainDays"])
            dates = job["DateISO"]
            require(len(dates) == n + row.ObservationDays, f"Date count mismatch for {row.RunID}.")
            label = "70%" if nwaves == 3 else ("Peak 2" if row.Country == "Korea" else "Peak")
            origins.append((row.Country, row.Wave, label, dates[n - 1], n, len(dates) - n,
                            int(job["InitializerExitFlag"])))
        for period in ["First14Days", "FullHeldOut"]:
            if nwaves == 3 and period == "FullHeldOut":
                continue
            for is_control in [False, True]:
                source = controls if is_control else forecasts
                subset = source[(source.Design == design + ("Control" if is_control else "")) &
                                (source.Period == period)]
                grid = dict(Country=list(COUNTRIES), Wave=range(1, nwaves + 1),
                            Method=CONTROLS if is_control else FILTERS, Outcome=list("QR"))
                if not is_control:
                    grid["Seed"] = SEEDS
                check_grid(subset, design + " " + period, ["NRMSE", "RMSE", "TrainingRMS"], **grid)
                require(np.allclose(subset.NRMSE, subset.RMSE / subset.TrainingRMS),
                        f"Inconsistent forecast normalization in {design} {period}.")
                if period == "First14Days":
                    require(subset.ObservationDays.eq(14).all(), "Unexpected 14-day forecast length.")
                if is_control:
                    scores = subset.groupby("Method", as_index=False).NRMSE.mean()
                    scores = scores.rename(columns={"NRMSE": "NRMSE_Mean"}).assign(NRMSE_SD=np.nan, Seeds=0)
                else:
                    seed_scores = subset.groupby(["Method", "Seed"], as_index=False).NRMSE.mean()
                    scores = summarize(seed_scores, ["Method"], "NRMSE")
                    if design == "PeakForecast":
                        peak.append(seed_scores.assign(Period=period))
                methods.append(scores.assign(Design=design, Period=period))
    s8 = pd.DataFrame(origins, columns=["Country", "Wave", "Origin", "CutoffDate", "TrainDays",
                                        "TestDays", "InitializerExitFlag"])

    # S10A. Original methods did not export EarlyFitScores. Recover their
    # first 14 filtered values from the peak-origin analysis checkpoints.
    reference = []
    for country in COUNTRIES:
        for method in DEVELOPMENT[:2]:
            for seed in SEEDS:
                job = load_job(bench, f"{country}_W1_PeakForecast_{method}_S{seed}_N200")
                obs = job["Observations"][1, :14]
                est = job["Filter"]["TrainingMean"][1, :14]
                require(obs.shape == est.shape == (14,), "Expected 14 training dates.")
                reference.append((country, method, seed, np.sqrt(np.mean((obs - est) ** 2))))
    early = pd.DataFrame(reference, columns=["Country", "Method", "Seed", "RMSE"])
    early = pd.concat([early, first[early.columns]], ignore_index=True)
    check_grid(early, "Early R fit", ["RMSE"], Country=list(COUNTRIES), Method=DEVELOPMENT, Seed=SEEDS)
    s10a = summarize(early, ["Country", "Method"], "RMSE")
    macro = fit[fit.Method.isin(DEVELOPMENT)].groupby(["Method", "Seed"], as_index=False).NRMSE.mean()
    s10b = summarize(macro, ["Method"], "NRMSE")
    return {"Table_2_Pooled_Fit": t2, "Table_3_Forecasts": pd.concat(methods, ignore_index=True),
            "Table_S6_Wave_Fits": s6, "Table_S7_Poisson": s7, "Table_S8_Origins": s8,
            "Table_S9_Peak_by_Seed": pd.concat(peak, ignore_index=True),
            "Table_S10A_Early_R": s10a, "Table_S10B_Macro_Fit": s10b}


def sensitivity_table(scores_path):
    scores = pd.read_csv(scores_path)
    metrics = ["FittedRMSE", "FullPoissonCriterion", "ForecastNRMSE14"]
    require(scores.ForecastDays.eq(14).all() and scores.EnsembleSize.eq(200).all()
            and scores.Wave.eq(1).all(), "Unexpected sensitivity protocol.")
    rules = [f"Residual_c{c}_a{a}" for c in [3, 9, 27] for a in [25, 50, 75]]
    rules.extend(["EnKF_reference", "Gaussian_likelihood_a50", "Residual_logstable_c9_a50"])
    require(set(scores.Country) == set(COUNTRIES), "Unexpected sensitivity countries.")
    for country in COUNTRIES:
        configs = rules if country == "Pakistan" else rules + ["Tempered_Frei_Kuensch"]
        check_grid(scores[scores.Country == country], country + " weight sensitivity", metrics,
                   Configuration=configs, Outcome=list("QR"), Seed=SEEDS)
    return summarize(scores, ["Country", "Configuration", "Outcome"], *metrics)


def diagnostics(folder, country):
    # S3 uses the EnKF from the matched hybrid study, not the PF experiment.
    keys = [f"ens_his{i}" for i in range(1, 4)]
    histories = loadmat(single(folder, "*_workspace.mat"), variable_names=keys)
    for wave, name in enumerate(keys, start=1):
        history = histories[name]
        endpoint = history[:, :, -1] if history.ndim == 3 else history
        require(endpoint.shape == (9, 200), "Expected a 9 by 200 endpoint ensemble.")
        values = endpoint[5:, :].T
        require(np.isfinite(values).all() and (values.var(axis=0) > 0).all(), "Invalid endpoint.")
        # MATLAB jbtest's 5% critical statistic for a 200-member sample.
        n_reject = int((jarque_bera(values, axis=0).statistic > 5.6783).sum())
        n, p = values.shape
        centered = values - values.mean(axis=0)
        cov = np.cov(values, rowvar=False, ddof=1)
        scale = np.linalg.norm(cov, 2)
        inverse = np.linalg.pinv(cov, rcond=p * np.spacing(scale) / scale)
        distances = centered @ inverse @ centered.T
        skew = (distances**3).mean()
        kurt = (np.diag(distances)**2).mean()
        p_skew = chi2.sf(n * skew / 6, p * (p + 1) * (p + 2) / 6)
        p_kurt = 2 * norm.sf(abs(kurt - p * (p + 2)) / np.sqrt(8 * p * (p + 2) / n))
        yield (country, wave, n_reject, p_skew, p_kurt, min(p_skew, p_kurt) < .05)


def country_tables(root, runs):
    static, normality, particle, policies, initial = [], [], [], [], []
    for country, subdir in COUNTRIES.items():
        folder = runs / "CountryScripts" / subdir
        scripts = root / "Methods" / "CountryScripts" / subdir
        for pattern, workflow in ESTIMATORS.items():
            source = single(scripts, pattern).read_text(encoding="utf-8-sig", errors="replace")
            hits = re.findall(r"^\s*params1\s*=\s*\[([^\]]+)\]", source, flags=re.MULTILINE)
            require(len(hits) == 1, f"Missing or ambiguous first-wave guess in {pattern}.")
            guess = [float(v) for v in re.split(r"[,\s]+", hits[0].strip())]
            initial.append([country, workflow, *guess])
        row = [country]
        for group in ["Results_LSM1", "Results_LSM2"]:
            fit = pd.read_excel(single(folder / group, "*tables.xlsx"), sheet_name="RMSE")
            overall = fit.loc[fit.Wave == "Overall", ["RMSE_PLE", "RMSE_LSM"]]
            require(len(overall) == 1, f"Missing or repeated overall RMSE for {country} {group}.")
            row.extend(overall.iloc[0].tolist())
        static.append(row)
        normality.extend(diagnostics(folder / "Results_EnKPF_LSM", country))
        pf = pd.read_excel(single(folder / "Results_PF_LSM", "*tables.xlsx"),
                           sheet_name=["RMSE_Comparison", "PF_Degeneracy_Summary"])
        combined = pf["PF_Degeneracy_Summary"].merge(pf["RMSE_Comparison"], on="Wave", validate="1:1")
        combined["Wave"] = combined.Wave.str.replace("Wave ", "", regex=False).astype(int)
        combined.insert(0, "Country", country)
        particle.append(combined[["Country", "Wave", "RMSE_EnKF", "RMSE_PF", "Mean_Normalized_ESS",
                                  "Min_Normalized_ESS", "Mean_Unique_Parent_Particles"]])
        policy = pd.read_csv(folder / "Policy/xlsx/EnKPF_G_wave_policy_summary.csv")
        for label, fraction in [("Early", .1), ("Late", .3)]:
            require(np.allclose(policy[f"{label}_BetaF_Change_Percent"], 5) and
                    np.allclose(policy[f"{label}_Activation_Elapsed_Days"],
                                fraction * policy.Wave_Duration_Days),
                    f"Policy protocol mismatch in {country}.")
        policy.insert(0, "Country", country)
        policies.append(policy)
    pct = ["Early_Reduction_Percent", "Late_Reduction_Percent", "NoChange_Reduction_Percent"]
    s11 = pd.concat(policies)[["Country", "Wave", "Wave_Duration_Days", "Early_Activation_Elapsed_Days",
                               "Late_Activation_Elapsed_Days", *pct]]
    s4 = pd.concat(particle, ignore_index=True)
    s2 = pd.read_csv(root / "Data/Sensitivity/PRCC_Conditions.csv")[
        ["Country", "Wave", "Start_date", "End_date", "Duration_days", "Population", "Initial_Q", "Initial_R"]]
    s2["Country"] = s2.Country.replace({"South Korea": "Korea"})
    for name, data, scores in [("S2", s2, ["Duration_days", "Population", "Initial_Q", "Initial_R"]),
                               ("S4", s4, list(s4.columns[2:])), ("S11", s11, pct)]:
        check_grid(data, name, scores, Country=list(COUNTRIES), Wave=[1, 2, 3])
    s12 = pd.read_csv(root / "Data/Sensitivity/PRCC_Parameter_Bounds.csv")
    require(sorted(s12.Parameter.tolist()) == ["I_0", "beta", "beta_f", "mu_f"] and
            (s12.Lower < s12.Upper).all(), "Unexpected PRCC parameter bounds.")
    return {
        "Table_1_Static": pd.DataFrame(static, columns=["Country", "Q_PLE", "Q_LSM", "QR_PLE", "QR_LSM"]),
        "Table_4_Policy": s11.groupby("Country", as_index=False, sort=False)[pct].mean(),
        "Table_S1_Guesses": pd.DataFrame(initial, columns=["Country", "Workflow", "beta", "beta_f", "mu_f", "I_0"]),
        "Table_S2_Waves": s2,
        "Table_S3_EnKF": pd.DataFrame(normality, columns=["Country", "Wave", "JBRejectedOf4",
                                                          "MardiaSkewP", "MardiaKurtP", "JointRejected"]),
        "Table_S4_PF": s4, "Table_S11_Policy": s11, "Table_S12_PRCC_Bounds": s12,
    }


def export_tables(root: str | Path = ".", output_dir: str | Path = "Tables_Reproduced"):
    """Write tables below root unless output_dir is absolute. Return the CSV paths."""
    root = Path(root).resolve()
    output = root / output_dir
    runs = root / "Results/Reproduction"
    tables = benchmark_tables(runs / "Eight_Method_Benchmarks")
    tables["Table_S5_Weight_Sensitivity"] = sensitivity_table(runs / "Weight_Sensitivity/Scores.csv")
    tables.update(country_tables(root, runs))
    output.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, table in tables.items():
        order = []
        for key, labels in [("Design", ["Train70Forecast", "PeakForecast"]),
                            ("Period", ["First14Days", "FullHeldOut"]),
                            ("Origin", ["70%", "Peak 2", "Peak"]),
                            ("Country", list(COUNTRIES)), ("Wave", [1, 2, 3]),
                            ("Outcome", list("QR")), ("Method", FILTERS + CONTROLS), ("Seed", SEEDS)]:
            if key in table:
                table[key] = pd.Categorical(table[key], categories=labels, ordered=True)
                require(table[key].notna().all(), f"Unknown {key} in {name}.")
                order.append(key)
        if order:
            table = table.sort_values(order, kind="stable")
        path = output / f"{name}.csv"
        table.to_csv(path, index=False, float_format="%.15g")
        paths.append(path)
    return paths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--output-dir", type=Path, default=Path("Tables_Reproduced"))
    args = parser.parse_args()
    for path in export_tables(args.root, args.output_dir):
        print(f"Wrote {path.name}")
