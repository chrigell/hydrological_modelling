# Terrain data and attribution

The [elevation script](../../derive_elevation_bands.py) uses the 10 m [swissALTIRegio](https://www.swisstopo.admin.ch/en/height-model-swissaltiregio) grid to calculate the mean elevation and area share of each of the five elevation bands. Only grid cells whose centres fall inside the [Kleine Emme catchment](basin_2487_lv95.geojson) enter the calculation.

The [terrain inventory](terrain_sources.json) lists the nine tiles dated 1 June 2026, their download links and checksums. We recompressed the original XYZ files without changing the values.

## swissALTIRegio sources and credits

These credits cover the full swissALTIRegio dataset, which extends into neighbouring countries.

- Bundesamt für Landestopografie swisstopo.
- Tarquini, S., Isola, I., Favalli, M., Battistini, A. and Dotta, G. (2023). [TINITALY, a digital elevation model of Italy with a 10 meters cell size](https://doi.org/10.13127/tinitaly/1.1), version 1.1. Istituto Nazionale di Geofisica e Vulcanologia (INGV).
- DGM Österreich, [geoland.at](https://www.geoland.at/).
- DGM1, [Bayerische Vermessungsverwaltung](https://www.geodaten.bayern.de/).
- DGM1 Baden-Württemberg, [LGL](https://www.lgl-bw.de/), dl-de/by-2-0.
- RGEAlti, Institut National de l’information géographique et forestière, [données originales](https://geoservices.ign.fr/rgealti#telechargement5m), mise à jour de juillet 2023.
