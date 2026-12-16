# Kleine Emme rainfall–runoff model

[Python code](run_model.py) and [input data](source_data/) for Group 1’s **Applied Hydrology and Modelling project** on the Kleine Emme catchment in Switzerland.

**Authors:** Dominik Häfliger, Elia Michlig, Andreas Redzic and Christian Wenger

We developed, calibrated and validated a [conceptual rainfall–runoff model](catchment_model.py) to simulate daily discharge at Werthenstein-Chappelboden (FOEN 2487). We compared discharge and the water balance for a lumped baseline and a version with five elevation bands.

## Data Availability

All [input data](source_data/) are included. The model runs offline after installation.

- [CAMELS-CH v0.9](https://doi.org/10.5281/zenodo.15025258) (Höge et al., 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) supplies the daily series for 1981–2020. Both simulations use unscaled catchment-average precipitation, air temperature and potential evapotranspiration. Observed discharge and modelled snow water equivalent serve as references.
- We extracted the [catchment boundary](source_data/terrain/basin_2487_lv95.geojson) for gauge 2487 from the [CAMELS-CH polygons](https://github.com/camels-ch/camels-ch-resources/blob/e9f5826fcc0eed5a314c97546054568b26591fe6/catchment_shape_file.zip).
- The [five elevation bands](derive_elevation_bands.py) were derived from the 10 m [swissALTIRegio](https://www.swisstopo.admin.ch/en/height-model-swissaltiregio) digital elevation model provided by swisstopo. See [terrain data and attribution](source_data/terrain/README.md) for details.

## Usage

Download or clone this repository. In VS Code, open the folder containing `run_model.py` and select a Python 3.12 interpreter.

**Run the model** from the VS Code terminal. The [main script](run_model.py) prepares the inputs and runs the complete analysis.

```sh
# Install the packages on the first run only
python -m pip install numpy==2.3.5 pandas==2.2.3 scipy==1.17.0 matplotlib==3.10.8 shapely==2.1.2

python run_model.py
```

After a two-year warm-up, we [calibrated the lumped model](prepare_and_calibrate.py) in two steps. We fitted the snow parameters to modelled snow water equivalent (SWE, October 1998 to September 2009) and the six runoff parameters to observed discharge (1983–2009, 9,406 observations from 1 April 1984 onwards).

We ran the full model twice with the same calibrated parameters. The baseline uses the catchment-average temperature and a single snow store. The five-band version calculates the rain–snow split, snow accumulation and melt separately at each elevation. It then computes separate area-weighted averages for rainfall and melt. In each run, the model recalculates interception, evapotranspiration, soil water storage, runoff generation and routing for the whole catchment.

## Results

The [evaluation](model_evaluation.py) saves tables in `results/`. The [plotting script](model_plots.py) saves five figures in the same folder, each as a PDF for print and a PNG for slides.

- **Catchment map.** `elevation_bands_map.pdf` shows the five elevation bands, their area shares and gauge 2487. The map uses the same 10 m cells as `elevation_bands.csv`.
- **Daily discharge.** `discharge_diagnostics.pdf` compares both simulations with gauge readings on the same days in 2010–2020. Residuals are simulated minus observed discharge in mm/day. `validation_residuals.csv` lists daily values and `residual_summary.csv` separates days below and at or above the observed 95th percentile.
- **Snow and peak flows.** `validation_diagnostics.pdf` shows melt-out dates and two hydrographs. The peak analysis matches each selected peak within three days. `discharge_scores.csv` and `water_balance.csv` give performance and water balance by period.
- **Runoff sensitivity.** `runoff_sensitivity.pdf` compares the six runoff parameters using the calibration rows of `parameter_sensitivity.csv`. Each bar shows the largest increase in loss (ΔL) relative to that model’s original run when varying one parameter across its tested range.
- **Snow sensitivity.** For `snow_sensitivity.csv`, we shift both rain–snow thresholds together by ±0.5 °C or vary the melt factor by ±0.25 mm per °C per day, keeping the runoff parameters fixed. The table includes calibration and validation. `snow_sensitivity.pdf` shows the calibration results. These tests do not change the fitted model.

## Interactive Model Explorer

[**Open the interactive explorer**](https://chrigell.github.io/hydrological_modelling/) · [Download for offline use (ZIP)](https://chrigell.github.io/hydrological_modelling/Kleine_Emme_Explore_a_Day.zip)

Choose any of the 4,018 validation days (2010–2020) to compare snowmelt, discharge and the water balance in both models. The explorer uses saved results and runs without Python.

To use it offline, extract the ZIP and open `Kleine_Emme_Explore_a_Day.html` in your browser. The same file is in [supplement/](supplement/).

## Citation

Häfliger, D., Michlig, E., Redzic, A. and Wenger, C. (2026) *Kleine Emme rainfall–runoff model* [Python code]. Applied Hydrology and Modelling, University of Bern. [GitHub repository](https://github.com/chrigell/hydrological_modelling).

## License and Disclaimer

We developed this model for a university course and share the code so others can reproduce the analysis. The code is provided without warranty. The input data retain their original terms of use.

**AI use disclosure:** We used ChatGPT to help write, debug and document the Python code, check the simulation results and build the interactive explorer.

<a href="https://github.com/chrigell/hydrological_modelling">Code</a> © 2026 by Dominik Häfliger, Elia Michlig, Andreas Redzic and Christian Wenger is licensed under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a><img src="https://mirrors.creativecommons.org/presskit/icons/cc.svg" alt="" style="max-width: 1em;max-height:1em;margin-left: .2em;"><img src="https://mirrors.creativecommons.org/presskit/icons/by.svg" alt="" style="max-width: 1em;max-height:1em;margin-left: .2em;">
