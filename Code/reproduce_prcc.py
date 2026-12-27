"""Reproduce the manuscript PRCC from compact, frozen CSV inputs.

The model equations, vectorized solve_ivp integration, physical checks and
rank-residual statistics preserve manuscript_sensitivity_original.py. This
driver replaces only its original machine-specific workbook/MAT discovery
with the already-exported condition/bounds tables. No MATLAB is required.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.integrate import solve_ivp
from scipy.stats import qmc

from manuscript_sensitivity_original import (
    PARAMETERS, OUTPUTS, _partial_rank_correlations, _physical_summary, _make_figure,
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(new_root: Path, prepare_only: bool = False, output_dir: Path | None = None) -> None:
    inputs = new_root / "Data" / "Sensitivity"
    output = output_dir if output_dir is not None else new_root / "Results" / "PRCC_Reproduction"
    output.mkdir(parents=True, exist_ok=True)
    config = json.loads((inputs / "PRCC_Config.json").read_text(encoding="utf-8"))
    bounds = pd.read_csv(inputs / "PRCC_Parameter_Bounds.csv")
    windows = pd.read_csv(inputs / "PRCC_Conditions.csv")
    assert list(bounds.Parameter) == list(PARAMETERS)
    n_samples, seed = config["n_samples"], config["seed"]
    design_path = inputs / "LHS_Design_Reconstructed.csv"
    regenerated = qmc.scale(
        qmc.LatinHypercube(d=4, rng=np.random.default_rng(seed)).random(n_samples),
        bounds.Lower, bounds.Upper,
    )
    if not design_path.exists():
        pd.DataFrame(regenerated, columns=PARAMETERS).to_csv(design_path, index=False, float_format="%.17g")
    samples = pd.read_csv(design_path, float_precision="round_trip").loc[:, list(PARAMETERS)].to_numpy(float)
    assert samples.shape == (n_samples, 4) and np.isfinite(samples).all()
    assert (samples >= bounds.Lower.to_numpy()).all() and (samples <= bounds.Upper.to_numpy()).all()
    manifest = {
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "pandas": pd.__version__, "n_samples": n_samples, "seed": seed,
        "design_status": "Reconstructed on 2026-10-25 from the original seed/config; original sample matrix was not saved. Bitwise identity with the historical design is unverified.",
        "design_regenerates_in_this_runtime": bool(np.array_equal(samples, regenerated)),
        "input_sha256": {p.name: sha256(p) for p in (inputs / "PRCC_Config.json", inputs / "PRCC_Parameter_Bounds.csv", inputs / "PRCC_Conditions.csv", design_path)},
        "source_sha256": {p.name: sha256(p) for p in (Path(__file__), Path(__file__).with_name("manuscript_sensitivity_original.py"))},
        "simulation_executed": not prepare_only,
    }
    (output / "PRCC_Reproduction_Manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    if prepare_only:
        print(f"Prepared {n_samples} common LHS rows; no model integrations executed. Design: {design_path}")
        return
    beta, beta_f, mu_f = samples[:, 0], samples[:, 1], samples[:, 2]

    def rhs(_time, packed):
        # Verbatim model expressions and ordering from the original source.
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

    terminal_outputs, diagnostic_rows, terminal_tables = [], [], []
    for condition in windows.itertuples(index=False):
        country, wave = condition.Country, int(condition.Wave)
        population, q0, r0 = condition.Population, condition.Initial_Q, condition.Initial_R
        available = population - q0 - r0 - samples[:, 3]
        if (available < 0).any():
            raise ValueError(f"Common I0 range exceeds {country} Wave {wave} population.")
        previous_s = None if pd.isna(condition.Previous_terminal_S) else condition.Previous_terminal_S
        susceptible = available if previous_s is None else np.minimum(previous_s, available)
        capped_members = 0 if previous_s is None else int((previous_s > available).sum())
        initial = np.vstack([
            np.full(n_samples, population), susceptible, samples[:, 3],
            np.full(n_samples, q0), np.full(n_samples, r0),
        ])
        min_initial, min_sf_initial = _physical_summary(initial, f"{country} Wave {wave} initial")
        duration = int(condition.Duration_days)
        print(f"LHS: {country}, Wave {wave}, {n_samples} common draws, {duration} days.", flush=True)
        solution = solve_ivp(rhs, (0, duration), initial.ravel(), t_eval=[duration],
                             rtol=2e-5, atol=1e-7, max_step=1.0)
        if not solution.success or solution.y.shape != (5 * n_samples, 1):
            raise RuntimeError(f"Integration failed for {country} Wave {wave}: {solution.message}")
        terminal = solution.y[:, -1].reshape(5, n_samples)
        min_terminal, min_sf_terminal = _physical_summary(terminal, f"{country} Wave {wave} terminal")
        response = np.column_stack([terminal[3] / terminal[0], terminal[4] / terminal[0]])
        if not np.isfinite(response).all():
            raise RuntimeError(f"Nonfinite terminal outcomes for {country} Wave {wave}.")
        terminal_outputs.append(response)
        terminal_tables.append(pd.DataFrame({"Country": country, "Wave": wave,
            "Sample": np.arange(1, n_samples + 1), "Q_over_N": response[:, 0], "R_over_N": response[:, 1]}))
        diagnostic_rows.append({"Country": country, "Wave": wave, "N_LHS": n_samples, "Seed": seed,
            "S_capped_members": capped_members,
            "Minimum_initial_compartment": min_initial, "Minimum_initial_Sf": min_sf_initial,
            "Minimum_terminal_compartment": min_terminal, "Minimum_terminal_Sf": min_sf_terminal,
            "Solver_success": bool(solution.success), "RHS_evaluations": solution.nfev,
            "Condition_weight": 1 / len(windows)})
    outputs = np.mean(np.stack(terminal_outputs, axis=0), axis=0)
    coefficients, p_values, df = _partial_rank_correlations(samples, outputs)
    table = pd.DataFrame([{"Parameter": parameter, "Output": label,
        "PRCC": coefficients[i, j], "p_value": p_values[i, j], "N_LHS": n_samples,
        "Seed": seed, "Degrees_of_freedom": df}
        for i, parameter in enumerate(PARAMETERS) for j, label in enumerate(OUTPUTS)])
    table.to_csv(output / "Reproduced_PRCC.csv", index=False)
    pd.concat(terminal_tables, ignore_index=True).to_csv(output / "Terminal_Responses_By_Condition.csv", index=False)
    pd.DataFrame(outputs, columns=["Mean_Q_over_N", "Mean_R_over_N"]).to_csv(output / "Equally_Aggregated_Responses.csv", index=False)
    pd.DataFrame(diagnostic_rows).to_csv(output / "Physical_Solver_Diagnostics.csv", index=False)
    historical = pd.read_csv(inputs / "Historical_Reported_PRCC.csv")
    comparison = table.merge(historical[["Parameter", "Output", "PRCC"]], on=["Parameter", "Output"], suffixes=("_reproduced", "_historical"))
    comparison["Difference"] = comparison.PRCC_reproduced - comparison.PRCC_historical
    comparison.to_csv(output / "Historical_Coefficient_Comparison.csv", index=False)
    figure = _make_figure(coefficients, p_values)
    figure.savefig(output / "Reproduced_PRCC.pdf", bbox_inches="tight")
    figure.savefig(output / "Reproduced_PRCC.png", dpi=300, bbox_inches="tight")
    manifest["maximum_coefficient_difference_from_historical"] = float(comparison.Difference.abs().max())
    (output / "PRCC_Reproduction_Manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(table.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--prepare-only", action="store_true", help="Prepare and verify LHS inputs without running ODE simulations.")
    parser.add_argument("--output-dir", type=Path, help="Save this run in a separate directory without replacing earlier reproductions.")
    args = parser.parse_args()
    run(args.root.resolve(), args.prepare_only, args.output_dir.resolve() if args.output_dir else None)
