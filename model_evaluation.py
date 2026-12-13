"""Evaluate the lumped and five-band simulations on matching dates.

This module compares daily specific discharge (mm/day), snow water equivalent
(mm), water balance and sensitivity. Timing differences are signed in days.
The model equations and common parameter bounds live in catchment_model.py.
"""

from dataclasses import replace
from functools import cache

import numpy as np
import pandas as pd

from catchment_model import (
    BOUNDS,
    INITIAL_SOIL,
    PERIODS,
    calibration_loss,
    performance,
    sensitivity,
    simulate,
    water_balance_summary,
)


MODELS = ("baseline", "banded")
SNOW_SERIES = ("reference", *MODELS)
SPRING_MONTHS = (4, 5, 6)
YEARS = range(2010, 2021)
PEAK_QUANTILE = 0.95
PEAK_HALF_WINDOW = pd.Timedelta(days=3)
PEAK_SEPARATION = pd.Timedelta(days=10)


def score_period(part):
    """Compute discharge scores on paired dates and the loss used in fitting.

    KGE (2009) is one minus the distance from perfect correlation,
    standard deviation ratio and mean ratio, all equal to one. KGE is
    evaluated separately from the calibration loss.
    """
    observed = part.Q_obs.to_numpy()
    simulated = part.Q.to_numpy()
    scores = performance(simulated, observed)
    mask = np.isfinite(observed)
    obs, sim = observed[mask], simulated[mask]
    components = np.array([
        np.corrcoef(obs, sim)[0, 1],
        sim.std() / obs.std(),
        sim.mean() / obs.mean(),
    ])
    scores["KGE_2009"] = 1 - np.linalg.norm(components - 1)
    scores["loss"] = calibration_loss(scores)
    return scores


def discharge_scores(model, simulation):
    """Score calibration, validation and the April–June subset of validation."""
    rows = []
    for name, (start, end) in PERIODS.items():
        period = simulation.loc[start:end]
        rows.append({"model": model, "period": name, "start": start, "end": end, **score_period(period)})
        if name == "Validation":
            # Score spring separately to assess the timing of snowmelt runoff.
            spring = period.loc[period.index.month.isin(SPRING_MONTHS)]
            rows.append({"model": model, "period": "Validation April–June", "start": start, "end": end,
                         **score_period(spring)})
    return rows


def period_water_balance(model, simulation):
    """Return P, actual ET, simulated Q, storage change and residual in mm.

    Use all simulated days. The calibration and validation periods inherit
    the combined snow, soil and routing storage from the preceding day.
    """
    storage = simulation[["SWE", "soil", "routing_storage"]].sum(axis=1)
    full_start, full_end = simulation.index[0], simulation.index[-1]
    rows = []
    for name, (start, end) in {"Full run": (full_start, full_end), **PERIODS}.items():
        previous_day = pd.Timestamp(start) - pd.Timedelta(days=1)
        initial_storage = INITIAL_SOIL if pd.Timestamp(start) == full_start else storage.loc[previous_day]
        terms = water_balance_summary(simulation.loc[start:end], initial_storage)
        rows.append({
            "model": model, "period": name, "start": terms["start"], "end": terms["end"], "days": terms["days"],
            "P_mm": terms["precipitation_mm"], "ET_mm": terms["simulated_evapotranspiration_mm"],
            "Q_mm": terms["simulated_discharge_mm"], "storage_change_mm": terms["storage_change_mm"],
            "residual_mm": terms["residual_mm"], "max_abs_daily_residual_mm": terms["max_abs_daily_residual_mm"],
        })
    return rows


def sensitivity_by_period(model, data, snow, fitted, reference):
    """Return one-at-a-time rankings and the two calibration examples in the report.

    Each perturbation changes one runoff parameter with the snow input fixed.
    Reuse each continuous run for both periods and rank the loss increases
    separately against the fitted run of this configuration.
    """
    # Cache only the scores. Repeated grid points and the two period summaries
    # can then share a simulation without keeping its daily arrays in memory.
    @cache
    def evaluate(parameters):
        """Score a single parameter combination on both observation periods."""
        trial = reference if parameters == fitted else simulate(data, snow, parameters)
        return {period: score_period(trial.loc[start:end]) for period, (start, end) in PERIODS.items()}

    tables = []
    for period in PERIODS:
        ranking = sensitivity(lambda params: evaluate(params)[period], fitted)
        ranking.insert(0, "rank", range(1, len(ranking) + 1))
        ranking.insert(0, "period", period)
        ranking.insert(0, "model", model)
        ranking["fitted_value"] = ranking.parameter.map(lambda name: getattr(fitted, name))
        tables.append(ranking)
    examples = []
    for parameter, value in (("routing_time", 0.0), ("drainage_fraction", BOUNDS["drainage_fraction"][1])):
        scores = evaluate(replace(fitted, **{parameter: value}))["Calibration"]
        examples.append({
            "model": model, "period": "Calibration", "parameter": parameter, "value": value, **scores,
        })
    return pd.concat(tables, ignore_index=True), examples


def snow_column(series):
    """Map a reference or simulation label to its SWE column in the daily table."""
    return "SWE_reference" if series == "reference" else f"{series}_SWE"


def melt_out(season, threshold_mm):
    """Find the first of seven consecutive days below a SWE threshold in mm.

    Start at the October–June snow maximum and search through September.
    The persistence criterion rules out short interruptions of the snow cover.
    """
    annual_peak = season.loc[:f"{season.index[-1].year}-06-30"].idxmax()
    below = season.loc[annual_peak:].lt(threshold_mm)
    sustained = below.rolling(7).sum().eq(7)
    if not sustained.any():
        raise ValueError(f"No seven-day melt-out after {annual_peak.date()} at {threshold_mm} mm.")
    # A rolling window is labelled by its last day. Report its first day.
    return sustained.idxmax() - pd.Timedelta(days=6)


def annual_melt_out(daily):
    """Compare the 11 snow seasons ending in 2010–2020 with CAMELS-CH SWE.

    Use 1 mm for the figure and 5 mm to check sensitivity to the definition.
    Negative differences indicate earlier melt-out than the model-based reference.
    """
    for year in YEARS:
        winter = daily.loc[f"{year - 1}-10-01":f"{year}-09-30"]
        for threshold in (1, 5):
            dates = {series: melt_out(winter[snow_column(series)], threshold) for series in SNOW_SERIES}
            yield {
                "season_end_year": year,
                "threshold_mm": threshold,
                **{f"{series}_date": day for series, day in dates.items()},
                **{f"{model}_days_from_reference": (dates[model] - dates["reference"]).days for model in MODELS},
            }


def peak_record(frame, observed_date):
    """Match each simulated maximum to the observed peak within the same window.

    Positive magnitude error (%) means overestimation. Positive timing error
    (days) means a late peak. A negative change in absolute error favours bands.
    """
    observed_peak = frame.at[observed_date, "Q_obs"]
    row = {
        "observed_peak_date": observed_date,
        "window_start": frame.index[0],
        "window_end": frame.index[-1],
        "observed_peak_mm_per_day": observed_peak,
        "april_to_june": observed_date.month in SPRING_MONTHS,
    }
    for model in MODELS:
        simulated = frame[f"{model}_Q"]
        peak_date = simulated.idxmax()
        peak = simulated.loc[peak_date]
        row.update({
            f"{model}_peak_date": peak_date,
            f"{model}_peak_mm_per_day": peak,
            f"{model}_peak_error_pct": 100 * (peak / observed_peak - 1),
            f"{model}_days_from_observed": (peak_date - observed_date).days,
        })
    row["change_in_abs_peak_error_pp"] = abs(row["banded_peak_error_pct"]) - abs(row["baseline_peak_error_pct"])
    return row


def observed_peak_sample(validation):
    """Select observed peaks at or above the validation 95th percentile.

    Require a complete seven-day window and ten days between events. Select
    larger peaks first so neither simulation influences event selection.
    Return the paired peaks and the discharge threshold in mm/day.
    """
    observed = validation["Q_obs"]
    threshold = observed.quantile(PEAK_QUANTILE)
    half_window_days = PEAK_HALF_WINDOW.days
    candidates = observed.iloc[half_window_days:-half_window_days]
    candidates = candidates.loc[candidates >= threshold]
    selected = []
    for date in candidates.sort_values(ascending=False, kind="stable").index:
        window = observed.loc[date - PEAK_HALF_WINDOW:date + PEAK_HALF_WINDOW]
        if date == window.idxmax() and all(abs(date - previous) >= PEAK_SEPARATION for previous in selected):
            selected.append(date)
    rows = [
        peak_record(validation.loc[date - PEAK_HALF_WINDOW:date + PEAK_HALF_WINDOW], date)
        for date in sorted(selected)
    ]
    return pd.DataFrame(rows), threshold


def event_summary(events):
    """Summarise changes in peak magnitude and timing for each observed event group."""
    for group, sample in (
        ("All selected peaks", events),
        ("April–June", events.loc[events["april_to_june"]]),
        ("Baseline overestimates", events.loc[events["baseline_peak_error_pct"] > 0]),
        ("Baseline underestimates", events.loc[events["baseline_peak_error_pct"] < 0]),
    ):
        change = sample["change_in_abs_peak_error_pp"]
        yield {
            "group": group,
            "events": len(sample),
            "banded_peak_lower": (sample["banded_peak_mm_per_day"] < sample["baseline_peak_mm_per_day"]).sum(),
            "banded_magnitude_closer": (change < -1e-9).sum(),
            "banded_magnitude_farther": (change > 1e-9).sum(),
            **{
                f"{model}_median_signed_peak_error_pct": sample[f"{model}_peak_error_pct"].median()
                for model in MODELS
            },
            **{
                f"{model}_mean_abs_peak_error_pct": sample[f"{model}_peak_error_pct"].abs().mean()
                for model in MODELS
            },
            **{
                f"{model}_median_abs_timing_error_days": sample[f"{model}_days_from_observed"].abs().median()
                for model in MODELS
            },
            **{
                f"{model}_timing_within_one_day": sample[f"{model}_days_from_observed"].abs().le(1).sum()
                for model in MODELS
            },
        }


def event_examples(validation, events):
    """Pair the largest peak with the original 6–21 June 2013 Exercise 4 window.

    The longer second window gives the report its event context. The full
    sample statistics use the same seven-day rule for all selected peaks.
    """
    largest = events.loc[events.observed_peak_mm_per_day.idxmax()]
    june = validation.loc["2013-06-06":"2013-06-21"]
    return pd.DataFrame([
        {"example": "Largest observed peak", **largest.to_dict()},
        {"example": "Exercise 4 event", **peak_record(june, june.Q_obs.idxmax())},
    ])


def plot_validation(daily, melt, examples, path):
    """Save the melt-out comparison and two discharge hydrographs as a single PDF."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 8.0, "pdf.fonttype": 42,
                         "axes.labelcolor": "#202d35", "axes.edgecolor": "#a5b6bd",
                         "axes.spines.top": False, "axes.spines.right": False}):
        styles = {
            "Q_obs": ("Observed discharge", "#202d35", "-", "D"),
            "baseline_Q": ("Exercise 4 baseline", "#96602d", "--", "s"),
            "banded_Q": ("Five bands", "#116c72", "-", "o"),
        }
        figure = plt.figure(figsize=(7.07, 3.25), facecolor="white")
        grid = figure.add_gridspec(2, 2, left=0.105, right=0.975, top=0.80, bottom=0.092,
                                  height_ratios=(0.74, 1), hspace=0.64, wspace=0.19)
        snow_axis = figure.add_subplot(grid[0, :])
        first_event = figure.add_subplot(grid[1, 0])
        second_event = figure.add_subplot(grid[1, 1], sharey=first_event)
        for axis in (snow_axis, first_event, second_event):
            axis.grid(axis="y", color="#e0e8eb", linewidth=0.65)
            axis.set_axisbelow(True)
            axis.tick_params(axis="both", length=2.8, width=0.65, labelsize=8.0)

        # Panel (a) uses days relative to the SWE reference. Observed discharge
        # appears only in the two event panels, which share a vertical scale.
        snow_axis.axhline(0, linewidth=0.75, color="#7e939d", zorder=1)
        one_mm = melt.loc[melt.threshold_mm.eq(1)]
        for model in MODELS:
            _, color, line, marker = styles[f"{model}_Q"]
            snow_axis.plot(one_mm.season_end_year, one_mm[f"{model}_days_from_reference"],
                           color=color, linestyle=line, marker=marker, linewidth=1.35, markersize=3.2)
        snow_axis.set_title("(a) Snow melt-out", loc="left", fontweight="bold", fontsize=9.1)
        snow_axis.set_ylabel("Days from\nSWE reference")
        snow_axis.set_xticks(list(YEARS)[::2])
        snow_axis.set_yticks([-80, -40, 0, 40])

        peak_limit = 1.09 * examples[["observed_peak_mm_per_day", "baseline_peak_mm_per_day",
                                    "banded_peak_mm_per_day"]].max().max()
        for letter, axis, example in zip(
            ("b", "c"), (first_event, second_event), examples.itertuples(index=False), strict=True
        ):
            window = daily.loc[example.window_start:example.window_end]
            axis.axvline(example.observed_peak_date, color="#84979f", linestyle=":", linewidth=0.85)
            for name, (label, color, line, marker) in styles.items():
                axis.plot(window.index, window[name], label=label, color=color,
                          linestyle=line, marker=marker, markersize=2.55, linewidth=1.4)
            date = example.observed_peak_date
            axis.set_title(f"({letter}) {date.day} {date:%B %Y} peak", loc="left", fontweight="bold", fontsize=9.1)
            axis.set_ylim(0, peak_limit)
            axis.yaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 2.5, 5, 10]))
            axis.set_xticks(window.index[::max(1, (len(window) - 1) // 4)])
            axis.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
        first_event.set_ylabel("Discharge\n(mm/day)")
        second_event.tick_params(labelleft=False)
        handles, labels = first_event.get_legend_handles_labels()
        figure.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.53, 0.995), ncol=3,
                      frameon=False, handlelength=2.4, columnspacing=1.8, fontsize=8.1)
        figure.savefig(path)
        plt.close(figure)
