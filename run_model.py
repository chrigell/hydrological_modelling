"""Run the entire Kleine Emme analysis from the source data in this folder.

Start here in VS Code or run "python run_model.py". The eight steps in
run_model follow the water from meteorological forcing to outlet discharge,
then evaluate the effect of modelling snow in five elevation bands.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import pandas as pd

from catchment_model import (
    PERIODS,
    load_bands,
    load_data,
    load_fit,
    simulate,
    simulate_snow,
)
from derive_elevation_bands import derive_elevation_bands
from model_evaluation import (
    annual_melt_out,
    discharge_residuals,
    discharge_scores,
    event_examples,
    event_summary,
    observed_peak_sample,
    period_water_balance,
    sensitivity_by_period,
    snow_sensitivity,
)
from prepare_and_calibrate import SNOW_CALIBRATION, fit_runoff, fit_snow, prepare_forcing


ROOT = Path(__file__).resolve().parent


def run_model(source, output, *, plots=True):
    """Run all eight steps and return the discharge scores for the terminal.

    source holds the original series and terrain. output is a fresh working
    directory. Every input table read below was created during this run.
    """
    print("[1/8] Preparing daily forcing and reference series for 1981-2020.", flush=True)
    prepare_forcing(source, output / "forcing_daily.csv")
    data = load_data(output / "forcing_daily.csv")

    print("[2/8] Deriving five elevation bands from the 10 m terrain grid.", flush=True)
    # Split the rounded 500–2,400 m range into five 380 m intervals. Bands
    # span equal heights but cover different areas. Cell counts set the weights.
    terrain = source / "terrain"
    band_map = derive_elevation_bands(terrain, output, return_map=plots)
    bands = load_bands(output / "elevation_bands.csv")

    print("[3/8] Fitting the lumped snow model to CAMELS-CH snow water equivalent.", flush=True)
    snow_parameters = fit_snow(data, output)

    print("[4/8] Calibrating six runoff parameters on the lumped catchment.", flush=True)
    fit_runoff(data, snow_parameters, output)
    fitted = load_fit(output / "calibrated_parameters.csv")

    print("[5/8] Simulating the lumped baseline and the five-band model.", flush=True)
    # Hold both fitted parameter sets fixed. Only the spatial representation
    # of snow changes, so we can isolate its effect on catchment discharge.
    snow, band_detail, checks = simulate_snow(data, bands, snow_parameters)
    runs = {name: simulate(data, series, fitted) for name, series in snow.items()}

    print("[6/8] Checking discharge, water balance, snow melt-out and peak flows.", flush=True)
    # Keep one copy of the forcing. Prefix the two sets of model outputs
    # so the same date and observed discharge apply to both simulations.
    daily = data.join([
        run.drop(columns=data.columns).add_prefix(f"{name}_") for name, run in runs.items()
    ])
    checks.update({
        "start": data.index[0].date().isoformat(),
        "end": data.index[-1].date().isoformat(),
        "days": len(data),
        "precipitation": "Unscaled daily catchment-average CAMELS-CH precipitation for gauge 2487",
        "shared_routing_time_days": fitted.routing_time,
    })
    scores = []
    balances = []
    for name, run in runs.items():
        scores.extend(discharge_scores(name, run))
        balances.extend(period_water_balance(name, run))
        checks[f"{name}_max_daily_balance_error_mm"] = float(run.water_balance_error.abs().max())

    # The winter ending in 2010 begins in October 2009. The continuous record
    # supplies that context, while observed peaks come from validation alone.
    melt = pd.DataFrame(annual_melt_out(daily))
    validation = daily.loc[slice(*PERIODS["Validation"])]
    peaks, threshold = observed_peak_sample(validation)
    examples = event_examples(validation, peaks)
    residuals, error_summary = discharge_residuals(validation, threshold)
    checks["observed_peak_threshold_mm_per_day"] = float(threshold)

    print("[7/8] Testing runoff and snow sensitivity in both models.", flush=True)
    rankings = []
    sensitivity_examples = []
    for name, run in runs.items():
        ranking, cases = sensitivity_by_period(name, data, snow[name], fitted, run)
        rankings.append(ranking)
        sensitivity_examples.extend(cases)

    snow_tests = snow_sensitivity(data, bands, snow_parameters, fitted, runs, SNOW_CALIBRATION)

    print("[8/8] Saving the input tables, fitted parameters and model results.", flush=True)
    (output / "run_checks.json").write_text(json.dumps(checks, indent=2) + "\n", encoding="utf-8")
    daily.to_csv(output / "daily_runs.csv")
    residuals.to_csv(output / "validation_residuals.csv", index_label="date")
    error_summary.to_csv(output / "residual_summary.csv", index=False)
    snow_tests.to_csv(output / "snow_sensitivity.csv", index=False)
    band_detail.to_csv(output / "snow_by_band.csv")
    scores = pd.DataFrame(scores)
    scores.to_csv(output / "discharge_scores.csv", index=False)
    pd.DataFrame(balances).to_csv(output / "water_balance.csv", index=False)
    runoff_tests = pd.concat(rankings, ignore_index=True)
    runoff_tests.to_csv(output / "parameter_sensitivity.csv", index=False)
    pd.DataFrame(sensitivity_examples).to_csv(output / "sensitivity_examples.csv", index=False)
    for filename, table in (
        ("melt_out_dates.csv", melt),
        ("peak_events.csv", peaks),
        ("peak_examples.csv", examples),
        ("peak_event_summary.csv", pd.DataFrame(event_summary(peaks))),
    ):
        table.to_csv(output / filename, index=False, date_format="%Y-%m-%d")
    if plots:
        # Keep the numerical workflow usable without importing Matplotlib.
        from model_plots import (
            plot_discharge,
            plot_elevation_bands,
            plot_runoff_sensitivity,
            plot_snow_sensitivity,
            plot_validation,
        )

        plot_elevation_bands(band_map, bands, terrain / "map_context_lv95.geojson",
                             output / "elevation_bands_map.pdf")
        plot_validation(daily, melt, examples, output / "validation_diagnostics.pdf")
        plot_discharge(residuals, threshold, output / "discharge_diagnostics.pdf")
        plot_runoff_sensitivity(runoff_tests, output / "runoff_sensitivity.pdf")
        plot_snow_sensitivity(snow_tests, output / "snow_sensitivity.pdf")
    return scores


def filesystem_path(path):
    """Allow long local and network paths in Windows course folders."""
    if os.name != "nt":
        return path
    absolute = os.path.abspath(path)
    if absolute.startswith(("\\\\?\\", "\\\\.\\")):
        return Path(absolute)
    if absolute.startswith("\\\\"):
        return Path("\\\\?\\UNC\\" + absolute[2:])
    return Path("\\\\?\\" + absolute)


def publish_results(staged, output):
    """Replace generated files together, preserving other files in the folder.

    Back up previous outputs until every replacement succeeds. This matters
    when a CSV from an earlier run is still open in a spreadsheet application.
    """
    output.mkdir(parents=True, exist_ok=True)
    # Exclusive creation prevents two simultaneous runs from mixing outputs.
    previous = output / ".emme-backup"
    previous.mkdir()
    installed = []
    try:
        for file in sorted(staged.iterdir()):
            target = output / file.name
            if target.is_file():
                target.replace(previous / file.name)
            file.replace(target)
            installed.append(target)
    except (OSError, KeyboardInterrupt):
        for target in installed:
            target.unlink()
        for backup in previous.iterdir():
            backup.replace(output / backup.name)
        previous.rmdir()
        raise
    shutil.rmtree(previous)


def main():
    """Resolve paths relative to this script and publish a completed run."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results", help="Choose a results folder.")
    parser.add_argument("--no-plots", action="store_true", help="Write the numerical outputs only.")
    # Older commands may pass this flag. Every run now starts from source data.
    parser.add_argument("--rebuild-inputs", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()

    source = filesystem_path(ROOT / "source_data")
    output = filesystem_path(args.output_dir.absolute())
    output.parent.mkdir(parents=True, exist_ok=True)
    # Stage a complete calculation beside the destination, on the same drive.
    # An interrupted calibration leaves the previous results available.
    with TemporaryDirectory(prefix=".emme-", dir=output.parent) as temporary:
        staged = Path(temporary)
        scores = run_model(source, staged, plots=not args.no_plots)
        publish_results(staged, output)

    validation = scores.loc[scores.period == "Validation"]
    columns = ["model", "days_scored", "KGE_2009", "NSE", "Nash_log", "bias_percent"]
    print("\nValidation 2010-2020")
    print(validation[columns].to_string(index=False, float_format=lambda value: f"{value:.3f}"))
    print(f"Outputs saved to {os.path.abspath(args.output_dir)}")


if __name__ == "__main__":
    main()
