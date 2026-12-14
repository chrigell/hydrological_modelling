# Terrain data and attribution

The [elevation script](../../derive_elevation_bands.py) uses the 10 m [swissALTIRegio](https://www.swisstopo.admin.ch/en/height-model-swissaltiregio) grid to calculate the mean elevation and area share of each of the five elevation bands. Only grid cells whose centres fall inside the [Kleine Emme catchment](basin_2487_lv95.geojson) enter the calculation.

The [terrain inventory](terrain_sources.json) lists the nine tiles dated 1 June 2026, their download links and checksums. We recompressed the original XYZ files without changing the values.

## Catchment map

The [map layers](map_context_lv95.geojson) are used only for plotting. The inset shows the catchment within Switzerland using the [Natural Earth 1:50m country outline](https://github.com/nvkelso/natural-earth-vector/blob/9380cca83db5f9aef52d5e762765100745f84b27/geojson/ne_50m_admin_0_countries.geojson) ([public domain](https://www.naturalearthdata.com/about/terms-of-use/)). We extracted Switzerland, converted the coordinates to Swiss LV95 (EPSG:2056) and rounded them to metres.

The [FOEN station record for 2020](https://www.hydrodaten.admin.ch/documents/Jahrestabellen/2487Q_20.pdf) places gauge 2487 at 2,647,870 m east and 1,209,510 m north, about 142 m outside the CAMELS-CH polygon. We kept both geometries as supplied. Only the polygon determines which terrain cells enter the model.

## swissALTIRegio sources and credits

These credits cover the full swissALTIRegio dataset, which extends into neighbouring countries.

- Bundesamt für Landestopografie swisstopo.
- Tarquini, S., Isola, I., Favalli, M., Battistini, A. and Dotta, G. (2023). [TINITALY, a digital elevation model of Italy with a 10 meters cell size](https://doi.org/10.13127/tinitaly/1.1), version 1.1. Istituto Nazionale di Geofisica e Vulcanologia (INGV).
- DGM Österreich, [geoland.at](https://www.geoland.at/).
- DGM1, [Bayerische Vermessungsverwaltung](https://www.geodaten.bayern.de/).
- DGM1 Baden-Württemberg, [LGL](https://www.lgl-bw.de/), dl-de/by-2-0.
- RGEAlti, Institut National de l’information géographique et forestière, [données originales](https://geoservices.ign.fr/rgealti#telechargement5m), mise à jour de juillet 2023.
