"""Daily snow, soil and routing equations for the Kleine Emme, FOEN 2487.

Fluxes are depths in mm/day, stores are end-of-day depths in mm and air
temperature is in °C. Both configurations use the same functions. The snow
routine runs once at the catchment mean or once per elevation band.
"""

from dataclasses import dataclass, fields, replace
from math import exp, expm1

import numpy as np
import pandas as pd


RECORD = ("1981-01-01", "2020-12-31")
# The first two years initialise the stores. All later periods start with
# the water carried forward from the preceding day.
PERIODS = {
    "Calibration": ("1983-01-01", "2009-12-31"),
    "Validation": ("2010-01-01", "2020-12-31"),
}
INITIAL_SOIL = 100.0  # mm on 1 January 1981. Snow and routing start empty.
# Defaults for direct use of the snow functions. The main program passes
# the settings selected from the SWE trials to both simulations.
SNOW_MIN, SNOW_MAX, MELT_FACTOR = -0.5, 1.5, 0.75
LAPSE_RATE_C_PER_KM = 6.0
SNOW_FIELDS = ("snowfall", "rainfall", "melt", "SWE")
BALANCE_TOLERANCE_MM = 1e-8


@dataclass(frozen=True)
class SnowParameters:
    """Thresholds in °C and degree-day melt factor in mm per °C per day."""

    all_snow_c: float = SNOW_MIN
    all_rain_c: float = SNOW_MAX
    melt_factor: float = MELT_FACTOR


@dataclass(frozen=True)
class Parameters:
    """Runoff parameters. The Exercise 3 values initialise the lumped fit."""

    soil_capacity: float = 200.0  # mm
    runoff_exponent: float = 2.0  # Dimensionless sensitivity to soil wetness.
    drainage_fraction: float = 0.03  # Fraction of stored soil water draining per day.
    interception: float = 1.5  # mm/day of rain available for canopy evaporation.
    evaporation_limit: float = 0.4  # Fraction of capacity at which soil ET can reach PET.
    routing_time: float = 0.5  # Effective response time of the routing store in days.


# Exercise 4 search ranges for the effective runoff parameters.
BOUNDS = {
    "soil_capacity": (100.0, 500.0),
    "runoff_exponent": (0.5, 5.0),
    "drainage_fraction": (0.005, 0.12),
    "interception": (0.0, 3.0),
    "evaporation_limit": (0.2, 1.0),
    "routing_time": (0.0, 3.0),
}


def load_data(path):
    """Return the prepared daily table indexed by date, with model field names.

    Precipitation P, temperature T and potential evapotranspiration PET drive
    every step. Q_obs and SWE_reference are targets for fitting and evaluation.
    Missing discharge observations are retained so storage evolves through gaps.
    """
    columns = {
        "precipitation(mm/d)": "P",
        "temperature_mean(degC)": "T",
        "pet(mm/d)": "PET",
        "discharge_spec(mm/d)": "Q_obs",
        "swe(mm)": "SWE_reference",
    }
    data = pd.read_csv(path, usecols=["date", *columns], parse_dates=["date"])
    data = data.set_index("date").rename(columns=columns).apply(pd.to_numeric, errors="raise")
    expected = pd.date_range(*RECORD, freq="D")
    if not data.index.equals(expected):
        raise ValueError("Expected every day from 1981 to 2020 in order, without duplicates.")
    if not np.isfinite(data[["P", "T", "PET"]]).all().all():
        raise ValueError("Precipitation, temperature and PET must be complete and finite.")
    if np.isinf(data.to_numpy()).any() or (data.drop(columns="T") < 0).any().any():
        raise ValueError("Water depths must be nonnegative and infinity is invalid.")
    return data


def snow_model(precipitation, temperature, parameters=SnowParameters()):
    """Return daily snowfall, rainfall, melt (mm/day) and snow water equivalent (mm).

    The inputs are aligned daily arrays of precipitation (mm/day) and air
    temperature (°C). Each call starts with an empty snow store. Snowfall
    varies linearly between the all-snow and all-rain temperature thresholds.
    """
    low, high = parameters.all_snow_c, parameters.all_rain_c
    fraction = np.clip((high - temperature) / (high - low), 0, 1)
    snowfall = precipitation * fraction
    # The degree-day melt threshold is 0 °C, independent of the phase thresholds.
    potential_melt = parameters.melt_factor * np.maximum(temperature, 0)
    melt, swe = np.empty(len(snowfall)), np.empty(len(snowfall))
    storage = 0.0
    for i, (snow, potential) in enumerate(zip(snowfall, potential_melt)):
        available = storage + snow  # Today's snowfall is also available to melt.
        melt[i] = min(available, potential)
        storage = available - melt[i]
        swe[i] = storage
    return {"snowfall": snowfall, "rainfall": precipitation - snowfall, "melt": melt, "SWE": swe}


def route_runoff(runoff, response_time):
    """Return outlet discharge (mm/day) and end-of-day routing storage (mm).

    Generated runoff is uniform during each day. For a positive response
    time in days, integrate dS/dt = inflow - S / response_time analytically.
    At zero days the store empties immediately and all inflow leaves that day.
    """
    storage = np.zeros(len(runoff))
    if response_time == 0:
        return runoff.copy(), storage
    discharge = np.empty(len(runoff))
    # The two terms in the storage update are retained water from yesterday
    # and the fraction of today's inflow still in transit at midnight.
    decay = exp(-1 / response_time)
    inflow_factor = response_time * (-expm1(-1 / response_time))
    previous = 0.0
    for i, inflow in enumerate(runoff.tolist()):
        remaining = decay * previous + inflow_factor * inflow
        discharge[i] = previous + inflow - remaining  # Outflow follows conservation.
        storage[i] = previous = remaining
    return discharge, storage


def simulate_runoff(rainfall, melt, pet, p):
    """Apply one catchment-wide soil and routing model to daily inputs in mm/day.

    The fitted parameters p control interception, soil storage, runoff and
    routing. The returned dictionary contains all daily fluxes and stores.
    The direct_runoff column includes overflow, also reported separately so
    that the contribution from capacity exceedance can be inspected.
    """
    # Intercepted rain evaporates on the same day, limited by available rain,
    # canopy capacity and atmospheric demand. Melt reaches the ground directly.
    interception_et = np.minimum(np.minimum(rainfall, p.interception), pet)
    throughfall = rainfall - interception_et
    liquid = throughfall + melt
    remaining_pet = pet - interception_et
    soil, quick, overflow, soil_et, drainage = np.empty((5, len(liquid)))
    storage = INITIAL_SOIL
    capacity, exponent = p.soil_capacity, p.runoff_exponent
    et_threshold = p.evaporation_limit * capacity
    for i, (water, demand) in enumerate(zip(liquid.tolist(), remaining_pet.tolist())):
        # Wetter soil diverts a larger share of incoming water to direct runoff.
        # Use the soil moisture at the start of the day for this partition.
        direct = water * (storage / capacity) ** exponent
        storage += water - direct
        spill = max(storage - capacity, 0)
        storage -= spill

        # Below the moisture threshold the soil can meet only part of the
        # remaining PET. Drain a fraction of the water left after evaporation.
        evaporation = min(storage, demand * min(storage / et_threshold, 1.0))
        storage -= evaporation
        drained = p.drainage_fraction * storage
        storage -= drained
        soil[i], quick[i], overflow[i], soil_et[i], drainage[i] = (
            storage, direct + spill, spill, evaporation, drained)

    generated = quick + drainage
    q, routing_storage = route_runoff(generated, p.routing_time)
    return {
        "throughfall": throughfall,
        "interception_ET": interception_et,
        "soil_ET": soil_et,
        "ET": interception_et + soil_et,
        "soil": soil,
        "direct_runoff": quick,
        "overflow": overflow,
        "drainage": drainage,
        "Q_generated": generated,
        "routing_storage": routing_storage,
        "Q": q,
    }


def simulate(data, snow, parameters):
    """Combine catchment snow fluxes and runoff into a checked daily time series.

    Supply a single snow simulation or the area-weighted band results. Water
    conservation uses simulated outlet discharge, including on ungauged days.
    """
    runoff = simulate_runoff(snow["rainfall"], snow["melt"], data.PET.to_numpy(), parameters)
    result = pd.DataFrame({**snow, **runoff}, index=data.index)
    stores = result[["SWE", "soil", "routing_storage"]].sum(axis=1).to_numpy()
    # A positive storage change removes water from the day's available outflow.
    change = np.diff(stores, prepend=INITIAL_SOIL)
    balance = data.P - result.Q - result.ET - change
    if (not np.isfinite(result.to_numpy()).all() or (result < -1e-10).any().any()
            or (result.soil > parameters.soil_capacity + 1e-10).any()
            or (result.ET > data.PET + 1e-10).any()):
        raise ValueError("A store or flux is outside its physical bounds.")
    if balance.abs().max() > BALANCE_TOLERANCE_MM or abs(balance.sum()) > BALANCE_TOLERANCE_MM:
        raise ValueError("The water balance does not close.")
    return data.join(result.assign(water_balance_error=balance))


def water_balance_summary(result, initial_storage=INITIAL_SOIL):
    """Sum water depths (mm) over a continuous period and compute its residual.

    initial_storage is the combined snow, soil and routing water immediately
    before the first day. Storage change is ending storage minus this value.
    """
    precipitation, evaporation, discharge = result[["P", "ET", "Q"]].sum()
    storage_change = result[["SWE", "soil", "routing_storage"]].iloc[-1].sum() - initial_storage
    return {
        "start": result.index[0].date(), "end": result.index[-1].date(), "days": len(result),
        "precipitation_mm": precipitation,
        "simulated_evapotranspiration_mm": evaporation,
        "simulated_discharge_mm": discharge,
        "storage_change_mm": storage_change,
        "residual_mm": precipitation - evaporation - discharge - storage_change,
        "max_abs_daily_residual_mm": result.water_balance_error.abs().max(),
    }


def performance(simulated, observed):
    """Score daily specific discharge on dates with an observed value.

    NSE and Nash-log are dimensionless. The logarithmic score gives more
    weight to relative errors at lower flows. Positive bias (%) means that
    simulated volume exceeds observed volume.
    """
    valid = np.isfinite(observed)
    sim, obs = simulated[valid], observed[valid]
    if len(obs) < 2 or np.any(obs <= 0) or np.any(sim <= 0) or not np.isfinite(sim).all():
        raise ValueError("Nash-log needs finite positive discharge on scored days.")

    def efficiency(s, o):
        """Compare squared errors with the error of using the observed mean."""
        variance = np.sum((o - o.mean()) ** 2)
        if variance == 0:
            raise ValueError("NSE is undefined for constant observed discharge.")
        return 1 - np.sum((s - o) ** 2) / variance

    return {
        "days_scored": len(obs),
        "NSE": efficiency(sim, obs),
        "Nash_log": efficiency(np.log(sim), np.log(obs)),
        "bias_percent": 100 * np.sum(sim - obs) / np.sum(obs),
    }


def calibration_loss(scores):
    """Weight both efficiencies equally and penalise absolute fractional volume bias."""
    return 1 - (scores["NSE"] + scores["Nash_log"]) / 2 + abs(scores["bias_percent"]) / 100


def sensitivity(evaluate, fitted):
    """Rank parameters by the largest increase in loss from the fitted run.

    evaluate takes a Parameters instance and returns scores for one period.
    The other five parameters stay fixed. Results depend on the tested bounds.
    """
    fitted_loss = calibration_loss(evaluate(fitted))
    rows = []
    for name, (lower, upper) in BOUNDS.items():
        # Include the fitted value once, even if it is already a grid point.
        values = np.unique(np.r_[np.linspace(lower, upper, 11), getattr(fitted, name)])
        scores = pd.DataFrame(evaluate(replace(fitted, **{name: value})) for value in map(float, values))
        loss = scores.apply(calibration_loss, axis=1)
        row = {"parameter": name, "lower_bound": lower, "upper_bound": upper,
               "max_loss_increase": loss.max() - fitted_loss, "worst_value": values[loss.idxmax()]}
        for metric in ("NSE", "Nash_log", "bias_percent"):
            row[f"{metric}_min"], row[f"{metric}_max"] = scores[metric].min(), scores[metric].max()
        rows.append(row)
    return pd.DataFrame(rows).sort_values("max_loss_increase", ascending=False)


def load_fit(path):
    """Read the six fitted values at full precision and verify the search bounds."""
    table = pd.read_csv(path, index_col="parameter", float_precision="round_trip")
    if not table.index.is_unique or set(table.index) != {f.name for f in fields(Parameters)}:
        raise ValueError("The fitted parameter table must contain one value for each Exercise 4 parameter.")
    values = table["calibrated"].to_dict()
    for name, value in values.items():
        lower, upper = BOUNDS[name]
        if not np.isfinite(value) or not lower <= value <= upper:
            raise ValueError(f"Invalid fitted value for {name}.")
    return Parameters(**values)


def load_bands(path):
    """Read the terrain table and check that the fractions conserve catchment area."""
    bands = pd.read_csv(path, float_precision="round_trip")
    numeric = bands[["area_km2", "area_fraction", "mean_elevation_m"]].to_numpy()
    if not np.isfinite(numeric).all() or (numeric <= 0).any() or not bands["band"].is_unique:
        raise ValueError("Each band needs its own name, a positive area and a finite elevation.")
    weights = bands["area_fraction"]
    if not np.isclose(weights.sum(), 1, rtol=0, atol=1e-12):
        raise ValueError("The band area fractions must sum to one.")
    if not np.allclose(weights, bands["area_km2"] / bands["area_km2"].sum(), rtol=0, atol=1e-12):
        raise ValueError("The band fractions must agree with the band areas.")
    return bands


def simulate_band_snow(data, bands, lapse_rate=LAPSE_RATE_C_PER_KM, *, snow_parameters=SnowParameters()):
    """Return catchment snow series, daily results by band and conservation checks.

    Each band receives the basin precipitation depth. The lapse rate is the
    temperature decrease in °C per km of elevation gain. Only the snow processes
    vary by band. Weight depths by area before using the common runoff routine.
    """
    precipitation = data.P.to_numpy()
    temperature = data["T"].to_numpy()
    weights = bands["area_fraction"]
    # Centring the offsets here preserves the original daily basin temperature.
    reference_elevation = float(np.dot(weights, bands["mean_elevation_m"]))
    offsets = -(lapse_rate / 1000) * (bands["mean_elevation_m"] - reference_elevation)
    aggregated = {name: np.zeros(len(data)) for name in SNOW_FIELDS}
    per_band = []
    max_snow_error = 0.0
    for i, band in enumerate(bands.itertuples(index=False)):
        band_temperature = temperature + offsets.iloc[i]
        snow = snow_model(precipitation, band_temperature, snow_parameters)
        # Check each band before averaging so errors cannot cancel across bands.
        delta_swe = np.diff(snow["SWE"], prepend=0.0)
        residual = precipitation - snow["rainfall"] - snow["melt"] - delta_swe
        max_snow_error = max(max_snow_error, float(np.max(np.abs(residual))))
        for name in SNOW_FIELDS:
            aggregated[name] += band.area_fraction * snow[name]
        per_band.append(pd.DataFrame(
            {"band": band.band, "temperature_c": band_temperature, **snow},
            index=data.index,
        ))

    if max_snow_error > BALANCE_TOLERANCE_MM:
        raise ValueError("A band snow balance failed to close.")
    phase_error = float(np.max(np.abs(aggregated["rainfall"] + aggregated["snowfall"] - precipitation)))
    if phase_error > BALANCE_TOLERANCE_MM:
        raise ValueError("Area-weighted rain and snowfall must equal catchment precipitation.")
    mean_offset = float(np.dot(weights, offsets))
    if abs(mean_offset) > 1e-10:
        raise ValueError("Temperature offsets must preserve the area-weighted mean.")

    return aggregated, pd.concat(per_band), {
        "lapse_rate_c_per_km": lapse_rate,
        "reference_elevation_m": reference_elevation,
        "mean_temperature_offset_c": mean_offset,
        "max_band_snow_balance_error_mm": max_snow_error,
        "max_precipitation_partition_error_mm": phase_error,
        "temperature_offsets_c": dict(zip(bands["band"], offsets)),
    }


def simulate_snow(data, bands, settings):
    """Apply shared snow settings to one store and to five elevation bands.

    Use this same pair of simulations for the main comparison and sensitivity
    tests. Both return the catchment depths needed by the runoff routine.
    """
    baseline = snow_model(data.P.to_numpy(), data["T"].to_numpy(), settings)
    banded, detail, checks = simulate_band_snow(data, bands, snow_parameters=settings)
    return {"baseline": baseline, "banded": banded}, detail, checks
