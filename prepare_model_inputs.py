"""Prepare the daily forcing and fit the two parameter sets for FOEN gauge 2487.

First select the snow parameters using reference snow water equivalent (SWE).
Then hold them fixed while fitting runoff to observed discharge. Both steps
use the lumped catchment. The five-band experiment reuses both fits.
"""

from dataclasses import asdict
import json

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

from catchment_model import (
    BOUNDS,
    PERIODS,
    RECORD,
    Parameters,
    SnowParameters,
    calibration_loss,
    performance,
    simulate_runoff,
    snow_model,
)


SNOW_CALIBRATION = ("1998-10-01", "2009-09-30")
MELT_FACTORS = (0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 5.0)
RUNOFF_SEED = 2487


def prepare_forcing(source, destination):
    """Combine the two CAMELS-CH files by date and write one row per day.

    Precipitation, PET and specific discharge are in mm/day, temperature in °C,
    and SWE in mm. The unscaled CAMELS-CH basin precipitation drives both runs.
    PET comes from the PREVAH Penman–Monteith series in the simulation file.
    """
    obs = pd.read_csv(source / "CAMELS_CH_obs_based_2487.csv", parse_dates=["date"], index_col="date")
    sim = pd.read_csv(source / "CAMELS_CH_sim_based_2487.csv", parse_dates=["date"], index_col="date")
    dates = pd.date_range(*RECORD, freq="D")
    if not obs.index.equals(dates) or not sim.index.equals(dates):
        raise ValueError("Expected one CAMELS-CH row per day in date order in both source files.")

    # Keep the three meteorological inputs together, followed by the two
    # reference series used to calibrate and evaluate the simulations.
    forcing = obs[["precipitation(mm/d)", "temperature_mean(degC)", "discharge_spec(mm/d)", "swe(mm)"]].copy()
    forcing.insert(2, "pet(mm/d)", sim["pet_sim(mm/d)"])
    forcing.to_csv(destination, index_label="date")


def fit_snow(data, destination):
    """Return the snow settings with the lowest daily SWE RMSE (mm).

    The target is the model-based CAMELS-CH snow reference in hydrological
    years 1999–2009. Save every trial so the selection can be traced.
    """
    calibration = data.index.slice_indexer(*SNOW_CALIBRATION)
    reference = data.SWE_reference.iloc[calibration].to_numpy()
    if not np.isfinite(reference).all():
        raise ValueError("Reference SWE is incomplete in the snow calibration period.")
    # Start every candidate on 1 January 1981. Only the calibration days are scored.
    precipitation = data.P.iloc[:calibration.stop].to_numpy()
    temperature = data["T"].iloc[:calibration.stop].to_numpy()
    rows = []
    # Nine all-snow temperatures and ten degree-day factors give 90 trials.
    # The rain–snow transition spans 2 °C in each trial.
    for low in np.arange(-2.0, 2.1, 0.5):
        for factor in MELT_FACTORS:
            settings = SnowParameters(all_snow_c=float(low), all_rain_c=float(low + 2), melt_factor=factor)
            swe = snow_model(precipitation, temperature, settings)["SWE"][calibration]
            rmse = np.sqrt(np.mean((swe - reference) ** 2))
            rows.append({**asdict(settings), "calibration_RMSE_mm": rmse})
    trials = pd.DataFrame(rows).sort_values("calibration_RMSE_mm", kind="stable")
    trials.to_csv(destination / "snow_parameter_trials.csv", index=False)
    best = trials.iloc[0]
    return SnowParameters(float(best.all_snow_c), float(best.all_rain_c), float(best.melt_factor))


def _report_progress(intermediate_result):
    """Show the best loss every ten generations during differential evolution."""
    if intermediate_result.nit % 10 == 0:
        print(f"      Generation {intermediate_result.nit}, best loss {intermediate_result.fun:.6f}", flush=True)


def fit_runoff(data, snow_parameters, destination):
    """Fit six lumped runoff parameters and save both calibration records.

    Each trial runs from the start of the warm-up to the end of calibration.
    Only dates with observed discharge in 1983–2009 contribute to the loss.
    The CSV records the starting values, bounds and fitted values. The JSON
    file records the two calibration periods, seed, settings and final loss.
    """
    cal = data.index.slice_indexer(*PERIODS["Calibration"])
    forcing = data.iloc[:cal.stop]
    # Run the snow routine once. Every runoff candidate receives identical
    # catchment rainfall, melt and potential evapotranspiration.
    snow = snow_model(forcing.P.to_numpy(), forcing["T"].to_numpy(), snow_parameters)
    pet = forcing.PET.to_numpy()
    observed = data.Q_obs.iloc[cal].to_numpy()
    initial = Parameters()
    observed_days = int(np.isfinite(observed).sum())

    def objective(values):
        """Return the loss for one candidate in the six-dimensional search."""
        # Parameter order follows BOUNDS for both the search and the model.
        trial = Parameters(**dict(zip(BOUNDS, map(float, values))))
        q = simulate_runoff(snow["rainfall"], snow["melt"], pet, trial)["Q"]
        return calibration_loss(performance(q[cal], observed))

    print(f"      Using {observed_days:,} observed discharge days.", flush=True)
    fit = differential_evolution(
        objective,
        list(BOUNDS.values()),
        seed=RUNOFF_SEED,
        x0=[getattr(initial, name) for name in BOUNDS],
        popsize=8,
        maxiter=120,
        tol=1e-5,
        callback=_report_progress,
    )
    if not np.isfinite(fit.fun):
        raise ValueError("The calibration produced a non-finite objective value.")
    # Mark fits within 0.01% of either search limit for interpretation.
    rows = []
    for (name, (lower, upper)), value in zip(BOUNDS.items(), fit.x):
        tol = 1e-4 * (upper - lower)
        bound = "lower" if value - lower <= tol else "upper" if upper - value <= tol else ""
        rows.append({
            "parameter": name,
            "exercise_3": getattr(initial, name),
            "calibrated": value,
            "lower_bound": lower,
            "upper_bound": upper,
            "at_bound": bound,
        })
    pd.DataFrame(rows).to_csv(destination / "calibrated_parameters.csv", index=False)
    summary = {
        "snow_parameters": asdict(snow_parameters),
        "snow_calibration": SNOW_CALIBRATION,
        "runoff_calibration": PERIODS["Calibration"],
        "lumped_calibration_loss": float(fit.fun),
        "optimizer_evaluations": int(fit.nfev),
        "observed_calibration_days": observed_days,
        "seed": RUNOFF_SEED,
    }
    (destination / "calibration_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"      Final loss {fit.fun:.6f} after {fit.nfev:,} evaluations.", flush=True)
