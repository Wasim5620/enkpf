"""Common-design LHS sensitivity analysis for the manuscript figure.

The four-dimensional design is shared by all nine country/wave conditions.
Each response is the equally weighted mean of the nine terminal Q/N or R/N
values. This is model-response sensitivity over empirical parameter ranges;
it is neither a posterior-ensemble analysis nor an EnKF/EnKPF comparison.
"""

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.io import loadmat
from scipy.stats import qmc, rankdata, t as student_t


PARAMETERS = ("beta", "beta_f", "mu_f", "I_0")
PARAMETER_LABELS = (r"$\beta$", r"$\beta_f$", r"$\mu_f$", r"$I_0$")
OUTPUTS = ("Q/N", "R/N")

# MATLAB uses inclusive, one-based wave slices. Adjacent waves retain their
# common boundary observation, matching the country hybrid fitting scripts.
WAVE_CONFIG = {
    "South Korea": {
        "excel": "Coviddata-korea1.xlsx",
        "workspace": "Korea_EnKPF_G_workspace.mat",
        "recovered": "Rec_Acc",
        "population": 52e6,
        "rows": ((27, 204), (204, 296), (296, 391)),
    },
    "Japan": {
        "excel": "covid_data-japan1.xlsx",
        "workspace": "Jap_EnKPF_G_workspace.mat",
        "recovered": "RecAcc",
        "population": 12.58e7,
        "rows": ((50, 160), (160, 275), (275, 391)),
    },
    "Pakistan": {
        "excel": "covid_data-pak1.xlsx",
        "workspace": "Pak_EnKPF_G_workspace.mat",
        "recovered": "RecAcc",
        "population": 22.1e7,
        "rows": ((20, 230), (230, 375), (375, 480)),
    },
}


def _pooled_bounds(parameter_wide: pd.DataFrame) -> pd.DataFrame:
    required = {"Parameter", "EnKF", "EnKPF"}
    missing = required.difference(parameter_wide.columns)
    if missing:
        raise ValueError(f"Parameter data are missing columns: {sorted(missing)}")
    rows = []
    for parameter in PARAMETERS:
        values = parameter_wide.loc[
            parameter_wide["Parameter"] == parameter, ["EnKF", "EnKPF"]
        ].apply(pd.to_numeric, errors="coerce").to_numpy(float).ravel()
        if values.size == 0 or not np.isfinite(values).all():
            raise ValueError(f"Current estimates for {parameter} must all be finite.")
        lower, upper = float(values.min()), float(values.max())
        if lower < 0 or upper <= lower:
            raise ValueError(f"Invalid common LHS bounds for {parameter}: {lower}, {upper}")
        rows.append({"Parameter": parameter, "Lower": lower, "Upper": upper})
    return pd.DataFrame(rows)


def _load_conditions(project_root: Path, countries: Mapping[str, Path]):
    conditions, window_rows = [], []
    for country, config in WAVE_CONFIG.items():
        if country not in countries:
            raise KeyError(f"The country-directory mapping has no {country!r} entry.")
        excel_path = project_root / "Data" / config["excel"]
        workspace_path = (
            Path(countries[country]) / "Results" / "Results_EnKPF_LSM"
            / config["workspace"]
        )
        raw = pd.read_excel(excel_path)
        required = {"date", "Active_cases", config["recovered"]}
        if not required.issubset(raw.columns):
            raise ValueError(f"Required observation columns are missing from {excel_path}.")
        raw["date"] = pd.to_datetime(raw["date"], errors="raise")
        mat = loadmat(workspace_path, variable_names=["x_synthetic1", "x_synthetic2"])
        for wave, (first, last) in enumerate(config["rows"], start=1):
            observed = raw.iloc[first - 1:last]
            if len(observed) != last - first + 1:
                raise ValueError(f"The complete {country} Wave {wave} window is unavailable.")
            dates = observed["date"]
            if dates.isna().any():
                raise ValueError(f"Missing dates within {country} Wave {wave} in {excel_path}.")
            elapsed = dates.diff().iloc[1:]
            if not (elapsed == pd.Timedelta(days=1)).all():
                raise ValueError(f"{country} Wave {wave} requires consecutive daily dates.")
            q0 = float(pd.to_numeric(observed["Active_cases"], errors="raise").iloc[0])
            r0 = float(pd.to_numeric(observed[config["recovered"]], errors="raise").iloc[0])
            if not np.isfinite([q0, r0]).all() or min(q0, r0) < 0:
                raise ValueError(f"Invalid starting observations for {country} Wave {wave}.")
            previous_s = None
            if wave > 1:
                key = f"x_synthetic{wave - 1}"
                if key not in mat:
                    raise ValueError(f"{workspace_path.name} has no {key} prior trajectory.")
                previous = np.asarray(mat[key], dtype=float)
                if previous.ndim != 2 or previous.shape[0] < 2 or previous.shape[1] < 5:
                    raise ValueError(f"Unexpected {key} shape in {workspace_path.name}.")
                previous_s = float(previous[-1, 1])
                if not np.isfinite(previous_s) or previous_s < 0:
                    raise ValueError(f"Invalid preceding-wave susceptible state for {country}.")
            duration = int((dates.iloc[-1] - dates.iloc[0]).days)
            condition = {
                "country": country, "wave": wave,
                "population": float(config["population"]),
                "q0": q0, "r0": r0, "previous_s": previous_s,
                "duration": duration,
            }
            conditions.append(condition)
            window_rows.append({
                "Country": country, "Wave": wave,
                "Start_date": dates.iloc[0], "End_date": dates.iloc[-1],
                "Duration_days": duration, "Observation_days": len(observed),
                "Excel_first_row": first, "Excel_last_row": last,
                "Population": config["population"],
                "Initial_Q": q0, "Initial_R": r0,
                "Previous_terminal_S": previous_s,
                "Excel_source": str(excel_path.relative_to(project_root)),
                "MAT_source": str(workspace_path.relative_to(project_root)),
            })
    return conditions, pd.DataFrame(window_rows)


def _physical_summary(state: np.ndarray, context: str) -> tuple[float, float]:
    if state.ndim != 2 or state.shape[0] != 5 or not np.isfinite(state).all():
        raise RuntimeError(f"{context}: state array is not finite with shape (5, samples).")
    if (state[0] <= 0).any():
        raise RuntimeError(f"{context}: nonpositive population.")
    sf = state[0] - state[1:].sum(axis=0)
    # Allow floating-point ODE round-off, not substantive negative compartments.
    tolerance = np.maximum(1e-6, 1e-10 * state[0])
    if (state[1:] < -tolerance).any() or (sf < -tolerance).any():
        raise RuntimeError(
            f"{context}: a simulated state is physically inadmissible "
            f"(minimum compartment={state[1:].min():.6g}, minimum Sf={sf.min():.6g})."
        )
    return float(state[1:].min()), float(sf.min())


def _partial_rank_correlations(samples: np.ndarray, outputs: np.ndarray):
    n_samples, n_parameters = samples.shape
    degrees_of_freedom = n_samples - n_parameters - 1
    if degrees_of_freedom <= 0:
        raise ValueError("Too few LHS samples for the partial-correlation calculation.")
    x_rank = np.column_stack([rankdata(samples[:, i]) for i in range(n_parameters)])
    y_rank = np.column_stack([rankdata(outputs[:, i]) for i in range(outputs.shape[1])])
    coefficients = np.empty((n_parameters, outputs.shape[1]))
    p_values = np.empty_like(coefficients)
    for input_idx in range(n_parameters):
        other = [j for j in range(n_parameters) if j != input_idx]
        design = np.column_stack([np.ones(n_samples), x_rank[:, other]])
        x_resid = x_rank[:, input_idx] - design @ np.linalg.lstsq(
            design, x_rank[:, input_idx], rcond=None
        )[0]
        for output_idx in range(outputs.shape[1]):
            y_resid = y_rank[:, output_idx] - design @ np.linalg.lstsq(
                design, y_rank[:, output_idx], rcond=None
            )[0]
            denominator = float(np.linalg.norm(x_resid) * np.linalg.norm(y_resid))
            if not np.isfinite(denominator) or denominator <= 0:
                raise RuntimeError("A residual rank vector has zero or nonfinite variance.")
            coefficient = float(np.clip(x_resid @ y_resid / denominator, -1.0, 1.0))
            statistic = abs(coefficient) * np.sqrt(
                degrees_of_freedom / max(1 - coefficient ** 2, np.finfo(float).tiny)
            )
            coefficients[input_idx, output_idx] = coefficient
            p_values[input_idx, output_idx] = 2 * student_t.sf(statistic, degrees_of_freedom)
    return coefficients, p_values, degrees_of_freedom


def _make_figure(coefficients: np.ndarray, p_values: np.ndarray):
    colors = ("#0072B2", "#E69F00", "#009E73", "#CC79A7")
    with plt.rc_context({"font.size": 9, "axes.labelsize": 9,
                         "axes.titlesize": 10, "xtick.labelsize": 10,
                         "ytick.labelsize": 9}):
        figure, axes = plt.subplots(1, 2, figsize=(7, 3.4), sharey=True)
        for output_idx, (ax, label) in enumerate(zip(axes, ("Q", "R"))):
            values = coefficients[:, output_idx]
            bars = ax.bar(np.arange(4), values, color=colors, edgecolor="black", linewidth=0.5)
            ax.axhline(0, color="black", lw=0.8)
            ax.set_xticks(np.arange(4), PARAMETER_LABELS)
            ax.set_ylim(-1.17, 1.17)
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
            ax.set_title(f"{'AB'[output_idx]}  {label}", fontsize=10, fontweight="bold", loc="left")
            ax.set_ylabel("PRCC" if output_idx == 0 else "")
            ax.grid(axis="y", linestyle=":", alpha=0.45)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            for bar, coefficient, p_value in zip(bars, values, p_values[:, output_idx]):
                stars = ("***" if p_value < 0.001 else "**" if p_value < 0.01
                         else "*" if p_value < 0.05 else "")
                ax.text(bar.get_x() + bar.get_width() / 2,
                        coefficient + (0.04 if coefficient >= 0 else -0.04),
                        f"{coefficient:.2f}{stars}", ha="center",
                        va="bottom" if coefficient >= 0 else "top", fontsize=9)
        # Statistical annotations are defined in the notebook caption.
        figure.tight_layout(w_pad=1.7)
    return figure


def run_global_lhs_prcc(
    project_root: str | Path,
    countries: Mapping[str, Path],
    parameter_wide: pd.DataFrame,
    n_samples: int = 3000,
    seed: int = 2026,
) -> dict[str, Any]:
    """Recalculate one global sensitivity analysis from current source files.

    Returns ``table`` (8 coefficient rows), ``bounds`` (4 rows), ``windows``
    (9 rows), ``diagnostics`` (9 physical/solver checks), and ``figure``.
    Later-wave S starts from the preceding saved static trajectory, capped
    at N-Q-R-I0 for each common draw so that initial Sf cannot be negative.
    No fit method is selected or compared by this analysis.
    """
    if not isinstance(n_samples, (int, np.integer)) or n_samples <= 5:
        raise ValueError("n_samples must be an integer greater than five.")
    root = Path(project_root).resolve()
    bounds = _pooled_bounds(parameter_wide)
    design = qmc.LatinHypercube(d=len(PARAMETERS), rng=np.random.default_rng(seed))
    samples = qmc.scale(design.random(n_samples), bounds["Lower"], bounds["Upper"])
    conditions, windows = _load_conditions(root, countries)
    beta, beta_f, mu_f = samples[:, 0], samples[:, 1], samples[:, 2]

    def rhs(_time, packed):
        # These constants and equations match Functions_new/modeleq.m.
        n, susceptible, infectious, quarantine, recovered = packed.reshape(5, n_samples)
        sf = n - (susceptible + infectious + quarantine + recovered)
        birth, death = (5.9 / 1000) / 365, (5.7 / 1000) / 365
        rbeta, gamma, alpha, disease_death, delta = 0.02, 1 / 4, 1 / 14, 0.0221, 1 / 1000
        safe_n = np.maximum(n, 1.0)
        fear_term = -np.expm1(np.clip(-delta * quarantine, -700, 700))
        return np.vstack([
            birth * n - death * n - disease_death * quarantine,
            birth * n - beta * susceptible * infectious / safe_n
            - beta_f * susceptible * fear_term
            + mu_f * sf * (susceptible + recovered) / safe_n - death * susceptible,
            beta * susceptible * infectious / safe_n
            + rbeta * beta * sf * infectious / safe_n - (gamma + death) * infectious,
            gamma * infectious - (death + alpha + disease_death) * quarantine,
            alpha * quarantine - death * recovered,
        ]).ravel()

    terminal_outputs, diagnostic_rows = [], []
    for condition in conditions:
        country, wave = condition["country"], condition["wave"]
        population, q0, r0 = condition["population"], condition["q0"], condition["r0"]
        available = population - q0 - r0 - samples[:, 3]
        if (available < 0).any():
            raise ValueError(f"The common I0 range exceeds the available {country} Wave {wave} population.")
        previous_s = condition["previous_s"]
        susceptible = available if previous_s is None else np.minimum(previous_s, available)
        capped_members = 0 if previous_s is None else int((previous_s > available).sum())
        initial = np.vstack([
            np.full(n_samples, population), susceptible, samples[:, 3],
            np.full(n_samples, q0), np.full(n_samples, r0),
        ])
        minimum_initial, minimum_sf_initial = _physical_summary(initial, f"{country} Wave {wave} initial")
        print(f"Global LHS: {country}, Wave {wave}, {n_samples} common draws, {condition['duration']} days.")
        solution = solve_ivp(
            rhs, (0, condition["duration"]), initial.ravel(), t_eval=[condition["duration"]],
            rtol=2e-5, atol=1e-7, max_step=1.0,
        )
        if not solution.success or solution.y.shape != (5 * n_samples, 1):
            raise RuntimeError(f"Integration failed for {country} Wave {wave}: {solution.message}")
        terminal = solution.y[:, -1].reshape(5, n_samples)
        minimum_terminal, minimum_sf_terminal = _physical_summary(terminal, f"{country} Wave {wave} terminal")
        response = np.column_stack([terminal[3] / terminal[0], terminal[4] / terminal[0]])
        if not np.isfinite(response).all():
            raise RuntimeError(f"Nonfinite terminal outcomes for {country} Wave {wave}.")
        terminal_outputs.append(response)
        diagnostic_rows.append({
            "Country": country, "Wave": wave, "N_LHS": n_samples, "Seed": seed,
            "S_capped_members": capped_members,
            "Minimum_initial_compartment": minimum_initial, "Minimum_initial_Sf": minimum_sf_initial,
            "Minimum_terminal_compartment": minimum_terminal, "Minimum_terminal_Sf": minimum_sf_terminal,
            "Solver_success": bool(solution.success), "RHS_evaluations": solution.nfev,
            "Condition_weight": 1 / len(conditions),
        })
    outputs = np.mean(np.stack(terminal_outputs, axis=0), axis=0)
    coefficients, p_values, degrees_of_freedom = _partial_rank_correlations(samples, outputs)
    table = pd.DataFrame([
        {"Parameter": parameter, "Output": output, "PRCC": coefficients[i, j],
         "p_value": p_values[i, j], "N_LHS": n_samples, "Seed": seed,
         "Degrees_of_freedom": degrees_of_freedom}
        for i, parameter in enumerate(PARAMETERS) for j, output in enumerate(OUTPUTS)
    ])
    diagnostics = pd.DataFrame(diagnostic_rows)
    return {"table": table, "bounds": bounds, "windows": windows,
            "diagnostics": diagnostics, "figure": _make_figure(coefficients, p_values)}


def write_sensitivity_outputs(
    result: Mapping[str, Any],
    tables_dir: str | Path,
    tex_dir: str | Path,
    save_figure: Callable,
) -> dict[str, Path]:
    """Export the calculated tables and figure through notebook directories."""
    tables_dir, tex_dir = Path(tables_dir), Path(tex_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    tex_dir.mkdir(parents=True, exist_ok=True)
    stems = {"table": "global_LHS_PRCC", "bounds": "global_LHS_PRCC_parameter_bounds",
             "windows": "global_LHS_PRCC_wave_windows", "diagnostics": "global_LHS_PRCC_diagnostics"}
    paths = {}
    for key, stem in stems.items():
        path = tables_dir / f"{stem}.csv"
        result[key].to_csv(path, index=False)
        paths[key] = path
    tex_path = tex_dir / "global_LHS_PRCC.tex"
    result["table"].to_latex(
        tex_path, index=False, escape=True, float_format="%.5g",
        caption=("Global partial rank correlations from one common Latin hypercube design. "
                 "Responses are equal-weight means of normalized terminal outcomes over nine "
                 "country-wave conditions; p-values are unadjusted."),
        label="tab:global-lhs-prcc",
    )
    paths["tex"] = tex_path
    save_figure(result["figure"], "Figure_Global_LHS_PRCC_QR", dpi=600)
    return paths
