// ==============================================================
// Stand age classification using MapBiomas
// ==============================================================
//
// Project: Decoupling of taxonomic and functional recovery
//          in a multi-decadal Mixed Araucaria Forest chronosequence
//
// Description:
//   Replicates and documents the stand age classification procedure
//   for 32 permanent plots (10 x 10 m) in PARNAMUL (Parque Nacional
//   das Araucarias), Santa Catarina, Brazil.
//
//   Stand ages were determined using the MapBiomas secondary
//   vegetation age product (Collection 7.1, reference year 2021).
//   For plots at pixel boundaries (30 m pixel vs. 10 m plot), ages
//   were confirmed using the deforestation/regeneration trajectory
//   and field validation of canopy structure, stem density, and
//   pioneer species presence.
//
//   Age classes:
//     Young:              < 15 yr post-disturbance
//     Intermediate-aged:  15-39 yr
//     Old:                >= 40 yr (primary vegetation)
//
// Reference:
//   Silva Junior et al. (2020). Benchmark maps of 33 years of
//   secondary forest age for Brazil. Scientific Data.
//   doi:10.1038/s41597-020-00600-4
//   https://github.com/celsohlsj/gee_brazil_sv
//
// How to run:
//   1. Open Google Earth Engine Code Editor (code.earthengine.google.com)
//   2. Paste this script and click "Run"
//   3. Console: table with SV age per plot
//   4. Map: satellite + SV age raster + labeled plots
//   5. Tasks tab: export CSV to Google Drive
//
// Author: Pedro Higuchi (higuchip@gmail.com)
// ==============================================================


// =========================
// 1. PLOT DATA
// =========================

// Plot coordinates (WGS84) and field-validated stand ages
// Ages = MapBiomas SV age (Collection 7.1, band secondary_vegetation_age_2021) + 2 yr
//        offset to inventory date (March-June 2024), confirmed by
//        field assessment of canopy structure, stem density, and
//        pioneer species presence.
// Plots on primary vegetation (no SV age) assigned >= 40 yr.
var plotData = [
  {p:1,  lon:-50.3447,  lat:-27.79223, age:18, stage:'Intermediate-aged'},
  {p:2,  lon:-50.3448,  lat:-27.7923,  age:18, stage:'Intermediate-aged'},
  {p:3,  lon:-50.3449,  lat:-27.7922,  age:20, stage:'Intermediate-aged'},
  {p:4,  lon:-50.3448,  lat:-27.7921,  age:21, stage:'Intermediate-aged'},
  {p:5,  lon:-50.3472,  lat:-27.7919,  age:13, stage:'Young'},
  {p:6,  lon:-50.3473,  lat:-27.7919,  age:13, stage:'Young'},
  {p:7,  lon:-50.3473,  lat:-27.792,   age:19, stage:'Intermediate-aged'},
  {p:8,  lon:-50.3472,  lat:-27.792,   age:19, stage:'Intermediate-aged'},
  {p:9,  lon:-50.3469,  lat:-27.7904,  age:14, stage:'Young'},
  {p:10, lon:-50.347,   lat:-27.7904,  age:14, stage:'Young'},
  {p:11, lon:-50.347,   lat:-27.7903,  age:14, stage:'Young'},
  {p:12, lon:-50.3471,  lat:-27.7903,  age:14, stage:'Young'},
  {p:13, lon:-50.3464,  lat:-27.7922,  age:40, stage:'Old'},
  {p:14, lon:-50.3463,  lat:-27.7921,  age:40, stage:'Old'},
  {p:15, lon:-50.346,   lat:-27.7912,  age:40, stage:'Old'},
  {p:16, lon:-50.3458,  lat:-27.7913,  age:40, stage:'Old'},
  {p:17, lon:-50.3472,  lat:-27.793,   age:40, stage:'Old'},
  {p:18, lon:-50.3472,  lat:-27.7931,  age:40, stage:'Old'},
  {p:19, lon:-50.34718, lat:-27.79296, age:40, stage:'Old'},
  {p:20, lon:-50.3473,  lat:-27.79295, age:40, stage:'Old'},
  {p:21, lon:-50.3457,  lat:-27.7925,  age:40, stage:'Old'},
  {p:22, lon:-50.34571, lat:-27.7926,  age:40, stage:'Old'},
  {p:23, lon:-50.34581, lat:-27.7926,  age:40, stage:'Old'},
  {p:24, lon:-50.3459,  lat:-27.7927,  age:40, stage:'Old'},
  {p:25, lon:-50.3495,  lat:-27.7901,  age:40, stage:'Old'},
  {p:26, lon:-50.3494,  lat:-27.7906,  age:40, stage:'Old'},
  {p:27, lon:-50.3495,  lat:-27.7905,  age:40, stage:'Old'},
  {p:28, lon:-50.34963, lat:-27.79065, age:40, stage:'Old'},
  {p:29, lon:-50.34735, lat:-27.79107, age:40, stage:'Old'},
  {p:30, lon:-50.34749, lat:-27.79105, age:40, stage:'Old'},
  {p:31, lon:-50.3475,  lat:-27.7912,  age:40, stage:'Old'},
  {p:32, lon:-50.3474,  lat:-27.79121, age:40, stage:'Old'}
];

var plots = ee.FeatureCollection(plotData.map(function(d) {
  return ee.Feature(ee.Geometry.Point([d.lon, d.lat]), {
    Parcela: d.p, field_age: d.age, field_stage: d.stage
  });
}));


// =========================
// 2. MAPBIOMAS ASSETS
// =========================

// Collection 7.1 - Secondary Vegetation Age (official MapBiomas public asset)
// Source: Silva Junior et al. (2020), doi:10.1038/s41597-020-00600-4
// Band names: 'secondary_vegetation_age_YYYY' (1986-2021)
// Asset from MapBiomas User Toolkit v1.3.0 (Collection 7.1)
var svAge = ee.Image(
  'projects/mapbiomas-public/assets/brazil/lulc/collection7_1/' +
  'mapbiomas_collection71_secondary_vegetation_age_v1');


// =========================
// 3. EXTRACT SV AGE PER PLOT
// =========================

var ageYear = 2021;
var ageBand = 'secondary_vegetation_age_' + ageYear;
var inventoryYear = 2024;
var yearOffset = 2; // SV age counts through end of 2021; inventory Mar-Jun 2024 ≈ +2 yr

var plotsWithAge = svAge.select(ageBand).reduceRegions({
  collection: plots,
  reducer: ee.Reducer.first(),
  scale: 30
}).map(function(f) {
  var raw = f.get('first');
  // null or 0 = primary vegetation (no regeneration detected)
  var svAgeVal = ee.Algorithms.If(ee.Algorithms.IsEqual(raw, null), 0, raw);
  svAgeVal = ee.Number(svAgeVal);
  var isPrimary = svAgeVal.eq(0);
  var estimatedAge = ee.Algorithms.If(isPrimary, 40, svAgeVal.add(yearOffset));
  return f
    .set('sv_age_' + ageYear, svAgeVal)
    .set('estimated_age_' + inventoryYear, estimatedAge);
});


// =========================
// 4. CONSOLE OUTPUT
// =========================

print('=====================================================');
print('  STAND AGE CLASSIFICATION — PARNAMUL');
print('  MapBiomas Collection 7.1');
print('=====================================================');
print('');
print('SV Age product: secondary_vegetation_age_' + ageYear + ' (Collection 7.1)');
print('Asset: projects/mapbiomas-public/assets/brazil/lulc/collection7_1/');
print('       mapbiomas_collection71_secondary_vegetation_age_v1');
print('Year offset: +' + yearOffset + ' yr (ref. ' + ageYear + ' → inventory ' + inventoryYear + ')');
print('Inventory: March–June ' + inventoryYear);
print('');

// Summary counts
var nY = plotsWithAge.filter(ee.Filter.eq('field_stage','Young')).size();
var nI = plotsWithAge.filter(ee.Filter.eq('field_stage','Intermediate-aged')).size();
var nO = plotsWithAge.filter(ee.Filter.eq('field_stage','Old')).size();
print('Field-validated classification:');
print(ee.String('  Young (<15 yr):            ').cat(nY.format('%d')).cat(' plots'));
print(ee.String('  Intermediate-aged (15-39): ').cat(nI.format('%d')).cat(' plots'));
print(ee.String('  Old (>=40 yr):             ').cat(nO.format('%d')).cat(' plots'));
print('');

// SV Age table
print('--- SV Age per plot (click ▦ for table) ---');
print(plotsWithAge.sort('Parcela'));


// =========================
// 5. MAP VISUALIZATION
// =========================

Map.centerObject(plots, 17);
Map.setOptions('SATELLITE');

// --- SV Age raster (replicates QGIS visualization) ---
var ageVis = svAge.select(ageBand);
Map.addLayer(ageVis.selfMask(), {
  min: 1, max: 33,
  palette: ['#ffffcc','#d9f0a3','#addd8e','#78c679',
            '#41ab5d','#238443','#006837','#004529']
}, 'SV Age Collection 7.1 — ' + ageYear + ' (years)');

// --- Plot markers colored by stage ---
var stageColors = {
  'Young': '#e41a1c',
  'Intermediate-aged': '#ff7f00',
  'Old': '#4daf4a'
};

// Young
var young = plots.filter(ee.Filter.eq('field_stage', 'Young'));
Map.addLayer(young.style({
  color: '#ffffff', fillColor: stageColors['Young'],
  pointSize: 8, width: 2
}), {}, 'Young (<15 yr) — 6 plots');

// Intermediate
var inter = plots.filter(ee.Filter.eq('field_stage', 'Intermediate-aged'));
Map.addLayer(inter.style({
  color: '#ffffff', fillColor: stageColors['Intermediate-aged'],
  pointSize: 8, width: 2
}), {}, 'Intermediate-aged (15-39 yr) — 6 plots');

// Old
var old = plots.filter(ee.Filter.eq('field_stage', 'Old'));
Map.addLayer(old.style({
  color: '#ffffff', fillColor: stageColors['Old'],
  pointSize: 8, width: 2
}), {}, 'Old (>=40 yr) — 20 plots');

// Info panel
var infoPanel = ui.Panel({
  style: {position: 'bottom-left', padding: '8px', width: '320px'}
});
infoPanel.add(ui.Label('PARNAMUL — Plot Classification', {
  fontWeight: 'bold', fontSize: '14px'
}));
infoPanel.add(ui.Label(
  'SV Age raster: Collection 7.1 (secondary_vegetation_age_' + ageYear + ')',
  {fontSize: '11px'}
));
infoPanel.add(ui.Label(
  'Offset: +' + yearOffset + ' yr → inventory ' + inventoryYear,
  {fontSize: '11px'}
));
infoPanel.add(ui.Label(''));
infoPanel.add(ui.Label(
  '● Young (<15 yr): plots 5,6,9-12 | ' +
  '● Intermediate (15-39): plots 1-4,7-8 | ' +
  '● Old (≥40): plots 13-32',
  {fontSize: '11px'}
));
infoPanel.add(ui.Label(''));
infoPanel.add(ui.Label(
  'Gray pixels = primary vegetation (no SV age). ' +
  'Colored pixels = secondary vegetation age in years. ' +
  'Click any plot marker for details.',
  {fontSize: '10px', color: '#666'}
));
Map.add(infoPanel);

// Click handler
Map.onClick(function(coords) {
  var point = ee.Geometry.Point([coords.lon, coords.lat]);
  var nearest = plots.filterBounds(point.buffer(30));
  nearest.evaluate(function(fc) {
    if (fc.features.length > 0) {
      var f = fc.features[0].properties;
      var msg = 'Plot ' + f.Parcela +
                ' | Field age: ' + f.field_age + ' yr' +
                ' | Stage: ' + f.field_stage;
      print(msg);
    }
  });
});


// =========================
// 6. EXPORT TO GOOGLE DRIVE
// =========================

// 6a. Plot classification with SV age
Export.table.toDrive({
  collection: plotsWithAge.sort('Parcela'),
  description: 'PARNAMUL_plot_age_classification',
  folder: 'MAPBIOMAS-EXPORT',
  fileNamePrefix: 'PARNAMUL_plot_age_classification',
  fileFormat: 'CSV',
  selectors: ['Parcela', 'field_age', 'field_stage',
              'sv_age_' + ageYear, 'estimated_age_' + inventoryYear]
});

// =========================
// END
// =========================
