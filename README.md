# Kleine Emme rainfall–runoff model

[Python code](catchment_model.py) and [input data](source_data/) for Group 1’s **Applied Hydrology and Modelling project** on the Kleine Emme catchment in Switzerland.

**Authors:** Dominik Häfliger, Elia Michlig, Andreas Redzic and Christian Wenger

We developed, calibrated and validated a conceptual rainfall–runoff model to simulate daily discharge at Werthenstein-Chappelboden (FOEN 2487). The model represents snow accumulation and melt, canopy interception, evapotranspiration, soil water storage, runoff generation and routing.

## Data Availability

All [input data](source_data/) are included. The model runs offline after installation.

- [CAMELS-CH v0.9](https://doi.org/10.5281/zenodo.15025258) (Höge et al., 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) supplies the daily series for 1981–2020. Both simulations use unscaled catchment-average precipitation, air temperature and potential evapotranspiration. Observed discharge and modelled snow water equivalent serve as references.
- We extracted the [catchment boundary](source_data/terrain/basin_2487_lv95.geojson) for gauge 2487 from the [CAMELS-CH polygons](https://github.com/camels-ch/camels-ch-resources/blob/e9f5826fcc0eed5a314c97546054568b26591fe6/catchment_shape_file.zip). The [elevation script](derive_elevation_bands.py) uses the 10 m [swissALTIRegio](https://www.swisstopo.admin.ch/en/height-model-swissaltiregio) grid to calculate each band's area and mean elevation.

<details>
<summary>swissALTIRegio sources and credits</summary>

The [terrain inventory](source_data/terrain/terrain_sources.json) lists the nine tiles from 1 June 2026, their download links and checksums. We recompressed the original XYZ files without changing the values.

- Bundesamt für Landestopografie swisstopo.
- Tarquini, S., Isola, I., Favalli, M., Battistini, A. and Dotta, G. (2023). [TINITALY, a digital elevation model of Italy with a 10 meters cell size](https://doi.org/10.13127/tinitaly/1.1), version 1.1. Istituto Nazionale di Geofisica e Vulcanologia (INGV).
- DGM Österreich, [geoland.at](https://www.geoland.at/).
- DGM1, [Bayerische Vermessungsverwaltung](https://www.geodaten.bayern.de/).
- DGM1 Baden-Württemberg, [LGL](https://www.lgl-bw.de/), dl-de/by-2-0.
- RGEAlti, Institut National de l’information géographique et forestière, [données originales](https://geoservices.ign.fr/rgealti#telechargement5m), mise à jour de juillet 2023.

</details>

## Usage

Download or clone this repository. In VS Code, open the folder containing `README.md` and select a Python 3.12 interpreter.

**Run the model** from the VS Code terminal. The [main script](run_final_model.py) prepares the inputs and runs the complete analysis.

```sh
# Install the packages on the first run only
python -m pip install numpy==2.3.5 pandas==2.2.3 scipy==1.17.0 matplotlib==3.10.8 shapely==2.1.2

python run_final_model.py
```

After a two-year warm-up, we [calibrated runoff](prepare_model_inputs.py) over 1983–2009 and [validated the model](model_evaluation.py) against observed discharge over 2010–2020. We also checked the water balance and assessed parameter sensitivity. In a final experiment, we compared one catchment-wide snow store with five elevation bands, keeping the calibrated parameters fixed.

**View the results** in `results/`. The terminal displays the validation scores. The main outputs are `validation_diagnostics.pdf`, `discharge_scores.csv`, `water_balance.csv` and `parameter_sensitivity.csv`.

## Citation

Häfliger, D., Michlig, E., Redzic, A. and Wenger, C. (2026) *Kleine Emme rainfall–runoff model* [Python code]. Applied Hydrology and Modelling, University of Bern. [GitHub repository](https://github.com/chrigell/hydrological_modelling).

## License and Disclaimer

We developed this model for a university course and share the code so others can reproduce the analysis. The code is provided without warranty. The input data retain their original terms of use.

**AI use disclosure:** We used ChatGPT to help write, debug and document the Python code and check the simulation results.

<a href="https://github.com/chrigell/hydrological_modelling">Code</a> © 2026 by Dominik Häfliger, Elia Michlig, Andreas Redzic and Christian Wenger is licensed under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a><img src="https://mirrors.creativecommons.org/presskit/icons/cc.svg" alt="" style="max-width: 1em;max-height:1em;margin-left: .2em;"><img src="https://mirrors.creativecommons.org/presskit/icons/by.svg" alt="" style="max-width: 1em;max-height:1em;margin-left: .2em;">
