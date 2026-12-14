"""Plot the catchment, discharge diagnostics and sensitivity of both models.

PDFs retain vector text and lines. Matching PNGs can go straight into slides.
The numerical analysis runs separately in model_evaluation.py.
"""

from datetime import date
import json

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from shapely.geometry import shape

from catchment_model import PERIODS
from model_evaluation import MODELS, YEARS


STYLES = {
    "Q_obs": ("Observed discharge", "#202d35", "-", "D"),
    "baseline_Q": ("Exercise 4 baseline", "#96602d", "--", "s"),
    "banded_Q": ("Five bands", "#116c72", "-", "o"),
}
PLOT_STYLE = {
    "font.family": "DejaVu Sans", "font.size": 8.0, "pdf.fonttype": 42,
    "axes.labelcolor": "#202d35", "axes.edgecolor": "#a5b6bd",
    "axes.spines.top": False, "axes.spines.right": False,
}


def save_figure(figure, path):
    """Export at fixed dimensions so the PDF and slide image match."""
    try:
        figure.savefig(path, dpi=320)
        figure.savefig(path.with_suffix(".png"), dpi=320)
    finally:
        plt.close(figure)


def plot_validation(daily, melt, examples, path):
    """Show snow timing and the two selected discharge events."""
    with plt.rc_context(PLOT_STYLE):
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
            _, color, line, marker = STYLES[f"{model}_Q"]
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
            for name, (label, color, line, marker) in STYLES.items():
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
        save_figure(figure, path)


def style_axes(axes):
    """Keep guide lines behind the observations and ticks readable in print."""
    for axis in axes.flat:
        axis.set_axisbelow(True)
        axis.grid(color="#e0e8eb", linewidth=0.55)
        axis.tick_params(length=2.8, width=0.65, labelsize=8.0)


def plot_discharge(pairs, threshold, path):
    """Plot each paired validation day without shifting or matching peaks.

    Columns have identical limits. The upper reference is exact agreement.
    Below, residuals are simulated minus observed, plotted against observed
    discharge. The dotted line marks the observed 95th percentile.
    """
    observed = pairs.Q_obs
    maximum = pairs[["Q_obs", "baseline_Q", "banded_Q"]].max().max()
    limit = 5 * np.ceil(1.03 * maximum / 5)
    errors = pairs[["baseline_residual", "banded_residual"]]
    bound = max(5, 5 * np.ceil(1.03 * errors.abs().max().max() / 5))

    with plt.rc_context(PLOT_STYLE):
        figure, axes = plt.subplots(2, 2, figsize=(7.07, 5.73), sharex=True, sharey="row",
                                    height_ratios=(1.8, 1))
        figure.subplots_adjust(left=0.102, right=0.976, bottom=0.136, top=0.938,
                               wspace=0.20, hspace=0.11)
        style_axes(axes)
        for column, model in enumerate(MODELS):
            top, bottom = axes[:, column]
            label, colour, _, _ = STYLES[f"{model}_Q"]
            residual = pairs[f"{model}_residual"]
            top.set_title(label, loc="left", color=colour, fontweight="bold", fontsize=9.5)
            # Leave room for the marker radius close to zero flow.
            top.set(xlim=(-0.01 * limit, limit), ylim=(-0.01 * limit, limit))
            top.set_aspect("equal", adjustable="box")
            top.plot([0, limit], [0, limit], "--", color="#344854", linewidth=0.95)
            top.text(0.045, 0.91, f"RMSE {np.sqrt((residual ** 2).mean()):.2f} mm/day",
                     transform=top.transAxes, color="#344854", va="top")
            bottom.set(ylim=(-bound, bound), xlabel="Observed discharge (mm/day)")
            bottom.axhline(0, color="#344854", linewidth=0.95)
            bottom.axvline(threshold, color="#526570", linestyle=":", linewidth=1)
            for axis, values in ((top, pairs[f"{model}_Q"]), (bottom, residual)):
                # Small translucent dots show overlapping days. Rasterise only
                # the point cloud, leaving labels and guides as PDF vectors.
                axis.scatter(observed, values, s=7, color=colour, linewidths=0,
                             alpha=0.48, rasterized=True, zorder=3)
                axis.yaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 5, 10]))
            bottom.xaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 5, 10]))
        axes[0, 0].set_ylabel("Simulated discharge (mm/day)")
        axes[1, 0].set_ylabel("Residual (mm/day)")
        figure.text(0.51, 0.021,
                    f"{pairs.index[0].year}–{pairs.index[-1].year}, {len(pairs):,} days. "
                    "Residual = simulated − observed. "
                    f"Dotted lines mark the 95th percentile ({threshold:.2f} mm/day).",
                    ha="center", color="#425865", fontsize=7.7)
        save_figure(figure, path)


def plot_snow_sensitivity(trials, path):
    """Show local responses around the shared fit using calibration data only.

    The central marker in each panel is the unchanged parameter set. Connect
    the three evaluated settings for readability, without fitting a curve.
    """
    calibration = trials.loc[trials.period.eq("Calibration")]
    with plt.rc_context(PLOT_STYLE):
        figure, axes = plt.subplots(2, 2, figsize=(7.07, 4.15), sharex="col", sharey="row")
        figure.subplots_adjust(left=0.109, right=0.976, bottom=0.177, top=0.835,
                               wspace=0.16, hspace=0.16)
        style_axes(axes)
        for col, control in enumerate(("transition", "melt_factor")):
            for model in MODELS:
                selection = calibration.loc[
                    calibration.model.eq(model) & calibration.varied.isin(["reference", control])
                ]
                label, colour, line, marker = STYLES[f"{model}_Q"]
                if control == "transition":
                    part = selection.sort_values("all_snow_c")
                    x = part.all_snow_c - part.loc[part.varied.eq("reference"), "all_snow_c"].item()
                    ticks = [f"{v:+.1f}" if v else "0" for v in x]
                else:
                    part = selection.sort_values("melt_factor")
                    x = part.melt_factor
                    ticks = [f"{v:.2f}" for v in x]
                for axis, metric in zip(axes[:, col], ("SWE_RMSE_mm", "NSE"), strict=True):
                    axis.plot(x, part[metric], label=label, color=colour, linestyle=line,
                              marker=marker, markersize=4, linewidth=1.3)
                    axis.margins(x=0.11, y=0.16)
                    axis.set_xticks(x, ticks)
                    axis.yaxis.set_major_locator(MaxNLocator(4))
        axes[0, 0].set_title("Rain–snow transition", loc="left", fontweight="bold", fontsize=9.3)
        axes[0, 1].set_title("Degree-day melt factor", loc="left", fontweight="bold", fontsize=9.3)
        axes[0, 0].set_ylabel("SWE RMSE (mm)")
        axes[1, 0].set_ylabel("Discharge NSE")
        axes[1, 0].set_xlabel("Shift of both thresholds (°C)")
        axes[1, 1].set_xlabel("Melt factor (mm per °C per day)")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        figure.legend(handles, labels, loc="upper center", frameon=False, ncol=2)
        example = calibration.iloc[0]
        figure.text(0.51, 0.021,
                    f"SWE calibration {date.fromisoformat(example.SWE_start):%b %Y}–"
                    f"{date.fromisoformat(example.SWE_end):%b %Y}. "
                    f"Discharge calibration {example.Q_start[:4]}–{example.Q_end[:4]}. "
                    "Centre points show the original fit.",
                    ha="center", color="#425865", fontsize=7.9)
        save_figure(figure, path)


def plot_runoff_sensitivity(trials, path):
    """Compare the worst loss increases within the six tested parameter ranges."""
    labels = {
        "routing_time": "Routing time",
        "drainage_fraction": "Drainage fraction",
        "evaporation_limit": "Soil ET threshold",
        "soil_capacity": "Soil capacity",
        "runoff_exponent": "Runoff exponent",
        "interception": "Interception limit",
    }
    # Each configuration is scored relative to its own unperturbed run.
    # Pair by name, since the two rankings need not have the same order.
    calibration = trials.loc[trials.period.eq("Calibration")]
    losses = calibration.pivot(index="parameter", columns="model", values="max_loss_increase")
    losses = losses.sort_values("baseline", ascending=False)
    if set(losses.index) != set(labels) or not np.isfinite(losses[list(MODELS)].to_numpy()).all():
        raise ValueError("Expected six paired runoff sensitivities for the calibration period.")
    start, end = PERIODS["Calibration"]
    rows = np.arange(len(losses))
    with plt.rc_context(PLOT_STYLE):
        figure, axis = plt.subplots(figsize=(7.8, 4.35))
        figure.subplots_adjust(left=0.235, right=0.978, bottom=0.21, top=0.857)
        axis.set_axisbelow(True)
        axis.grid(axis="x", color="#dae4e8", linewidth=0.6)
        for model, offset in zip(MODELS, (-0.17, 0.17), strict=True):
            label, colour, _, _ = STYLES[f"{model}_Q"]
            bars = axis.barh(rows + offset, losses[model], height=0.29, label=label, color=colour)
            axis.bar_label(bars, fmt="%.3f", padding=4, fontsize=9, color=colour,
                           bbox=dict(facecolor="white", edgecolor="none", pad=0.5))

        axis.set_yticks(rows, [labels[key] for key in losses.index])
        axis.set_ylim(len(rows) - 0.46, -0.54)
        axis.set_xlim(0, 1.14 * losses.to_numpy().max())
        axis.xaxis.set_major_locator(MaxNLocator(6, steps=[1, 2, 5, 10]))
        axis.tick_params(axis="y", labelsize=9.5, length=0, pad=8, colors="#202d35")
        axis.tick_params(axis="x", labelsize=8.5, length=3, colors="#425865")
        axis.set_xlabel("Maximum increase in calibration loss (ΔL)", fontsize=10, labelpad=5)
        figure.text(0.027, 0.931, "Runoff sensitivity", fontsize=12, fontweight="bold",
                    color="#202d35", va="center")
        figure.legend(loc="center right", bbox_to_anchor=(0.985, 0.931), ncol=2,
                      frameon=False, fontsize=9.5, handlelength=1.5, columnspacing=1.5)
        figure.text(0.5, 0.035, f"{start[:4]}–{end[:4]}   ·   One parameter varied at a time. "
                    "Larger values indicate a greater decline in fit.",
                    ha="center", fontsize=8.5, color="#425865")
        save_figure(figure, path)


def draw_map_scale(axis, west, south, north):
    """Draw a grid north arrow and a 5 km scale bar in projected metres."""
    x, y = west + 300, north - 1000
    axis.text(x, y, "N", ha="center", fontsize=9, fontweight="bold", color="#203a45")
    axis.fill([x - 470, x, x + 470, x], [y - 2500, y - 385, y - 2500, y - 2010],
              color="#203a45", linewidth=0)
    x, y = west, south + 880
    for i, fill in enumerate(("#203a45", "white")):
        axis.add_patch(Rectangle((x + 2500 * i, y), 2500, 295, facecolor=fill,
                                 edgecolor="#203a45", linewidth=0.85))
    axis.text(x, y - 270, "0", ha="center", va="top", fontsize=8.5, color="#203a45")
    axis.text(x + 5000, y - 270, "5 km", ha="center", va="top", fontsize=8.5, color="#203a45")


def draw_band_key(figure, bands, colours):
    """Use the same low-to-high order and area weights as elevation_bands.csv."""
    key = figure.add_axes([0.553, 0.11, 0.41, 0.396])
    key.set(xlim=(0, 1), ylim=(-0.52, len(bands) + 0.58))
    key.set_axis_off()
    for x, title, align in [(0, "Band", "left"), (0.657, "Elevation (m)", "right"),
                            (1, "Area", "right")]:
        key.text(x, len(bands), title, ha=align, va="center", fontsize=9.4,
                 fontweight="bold", color="#203a45")
    key.axhline(len(bands) - 0.5, linewidth=0.8, color="#9db1ba")
    for i, (band, colour) in enumerate(zip(bands.itertuples(), colours, strict=True)):
        y = len(bands) - 1 - i
        key.add_patch(Rectangle((0, y - 0.27), 0.07, 0.54, color=colour, linewidth=0))
        key.text(0.112, y, str(i + 1), va="center", fontsize=10, color="#203a45")
        key.text(0.657, y, f"{band.lower_elevation_m:,}–{band.upper_elevation_m:,}",
                 ha="right", va="center", fontsize=10, color="#203a45")
        key.text(1, y, f"{band.area_fraction:.1%}", ha="right", va="center",
                 fontsize=10, color="#203a45")


def plot_elevation_bands(band_map, bands, context_path, path):
    """Map the actual 10 m cell assignments and area fractions used for snow.

    The gauge and the Swiss outline provide context only. Both are already
    in LV95 metres, so plotting works offline without a GIS dependency.
    """
    grid, extent, catchment, summary = band_map
    context = json.loads(context_path.read_text(encoding="utf-8"))
    features = {feature["id"]: feature for feature in context["features"]}
    country = shape(features["switzerland"]["geometry"])
    gauge = features["gauge"]
    point = gauge["geometry"]["coordinates"]
    colours = ["#ffe2a2", "#a4d2a3", "#40a59b", "#286185", "#271d49"]
    if not np.array_equal(np.bincount(grid.ravel())[1:], bands.grid_cells):
        raise ValueError("Mapped cell counts do not match the model's elevation bands.")

    with plt.rc_context(PLOT_STYLE):
        figure = plt.figure(figsize=(7.4, 5.25), facecolor="white")
        axis = figure.add_axes([0.012, 0.081, 0.524, 0.903])
        # Keep categorical cells intact, with a transparent background.
        palette = ListedColormap(["none", *colours])
        axis.imshow(grid, origin="lower", extent=extent, interpolation="none",
                    cmap=palette, vmin=-0.5, vmax=len(colours) + 0.5)
        axis.plot(*catchment.exterior.xy, color="#203a45", linewidth=0.68)
        west, east, south, north = extent
        axis.set(xlim=(west - 1100, east + 2600), ylim=(south - 1000, north + 1000))
        axis.set_aspect("equal")
        axis.set_axis_off()
        # Retain the published gauge position even though the basin outline
        # ends about 140 m away. No model data are shifted to align the layers.
        axis.plot(*point, "o", markersize=6.5, markeredgewidth=1.15,
                  markeredgecolor="white", color="#9f3e24", zorder=4)
        axis.annotate(f"FOEN {gauge['properties']['gauge_id']}", xy=point,
                      xytext=(east + 2100, north - 200), ha="right", fontsize=8.6,
                      color="#823419", fontweight="bold",
                      arrowprops=dict(arrowstyle="-", color="#9f3e24", lw=0.85))
        draw_map_scale(axis, west, south, north)

        figure.text(0.554, 0.924, "Kleine Emme", color="#202d35", fontsize=15, fontweight="bold")
        figure.text(0.554, 0.866, f"{gauge['properties']['name']}, Switzerland",
                    fontsize=9.8, color="#425865")
        figure.text(0.554, 0.815, f"{summary['raster_area_km2']:.1f} km²   ·   "
                    f"{summary['dem_min_m']:,.0f}–{summary['dem_max_m']:,.0f} m a.s.l.",
                    fontsize=10, color="#425865")
        # The locator uses the same catchment polygon as the main map.
        inset = figure.add_axes([0.555, 0.54, 0.407, 0.238])
        inset.fill(*country.exterior.xy, facecolor="#e2ebee", edgecolor="#6d8490", linewidth=0.7)
        inset.fill(*catchment.exterior.xy, facecolor="#9f3e24", edgecolor="#9f3e24", linewidth=0.6)
        inset.set_aspect("equal")
        inset.set_axis_off()

        draw_band_key(figure, bands, colours)
        figure.text(0.5, 0.029, "Swiss LV95   ·   swissALTIRegio 10 m (swisstopo)   ·   "
                    "CAMELS-CH boundary   ·   FOEN gauge   ·   Natural Earth inset",
                    ha="center", color="#4b6470", fontsize=7.2)
        save_figure(figure, path)
