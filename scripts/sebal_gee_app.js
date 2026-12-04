/*******************************************************************************
 * SEBAL — évapotranspiration réelle journalière à 30 m — application Google Earth Engine
 *
 * Surface Energy Balance Algorithm for Land (Bastiaanssen et al., 1998 ; Bastiaanssen, 2000 ;
 * Allen et al., 2007, 2011), même chaîne que scripts/sebal_marahoue.py (version automatique) :
 *   Rn  = (1 − α) Rs↓ + RL↓ − RL↑ − (1 − ε0) RL↓
 *   G   = Rn (Ts − 273,15)/α (0,0038 α + 0,0074 α²)(1 − 0,98 NDVI⁴)  (eau : 0,5 Rn)
 *   H   = ρ cp dT / rah, dT = a + b Ts, calage interne par un pixel froid (H = 0) et un
 *         pixel chaud (LE = 0), corrections de stabilité de Monin-Obukhov (itérations)
 *   EF  = (Rn − G − H)/(Rn − G) ;  ET24 = 86 400 EF Rn24 / λ ,  Rn24 = (1 − α)Rs24 − 110 τ24
 *
 * Données
 *   Landsat 8 et 9 Collection 2 niveau 2 (réflectance de surface et température de surface
 *   ST_B10, déjà corrigée de l'atmosphère et de l'émissivité ASTER GED)
 *   Météo : ERA5-Land horaire (Ta, vent 10 m ramené à 2 m, Rs à l'heure du passage) et
 *           somme journalière de Rs ; ETo FAO-56 calculée avec ERA5-Land journalier
 *   Occupation du sol (affichage) : ESA WorldCover v200
 *
 * Écarts avec la version Python
 *   - Météo ERA5-Land (≈ 9 km) au lieu de NASA POWER (0,5°) ; résolution native 30 m.
 *   - Pixels d'ancrage : mêmes percentiles (NDVI ≥ p95 et Ts ≤ p20 de ce groupe ; NDVI ≤ p10
 *     et Ts ≥ p80), calculés par reduceRegion à 90 m pour rester dans les quotas.
 *   Script NON TESTÉ dans le Code Editor au moment de sa rédaction (pas d'accès Earth Engine
 *   sur le poste) : vérifier une date contre la page web avant tout usage.
 *
 * Utilisation
 *   1. Coller dans le Code Editor (code.earthengine.google.com) → Run.
 *   2. Choisir la zone (Marahoué par défaut, GAUL niveau 1), une période, puis
 *      « Chercher les images » et une date dans la liste.
 *   3. Apps → New App pour publier.
 ******************************************************************************/

// ============================ PARAMÈTRES ===================================
var CFG = {
  cloudMax: 40,                 // % de nuages d'une scène (CLOUD_COVER)
  minClear: 0.30,               // part dégagée minimale de la zone
  coldNdviPct: 95, coldTsPct: 20,
  hotNdviPct: 10, hotTsPct: 80, waterNdvi: 0.10,
  contrastMin: 6,               // K ; en dessous : brume, date rejetée
  zBlend: 200, zMet: 2, zomStation: 0.015, z1: 0.1, z2: 2,
  iterations: 8,
  anchorScale: 90
};
var K = 0.41, SIGMA = 5.67e-8, CP = 1004, G0 = 9.81;
var ET_VIS = {min: 0, max: 5, palette: ['#a50026', '#f46d43', '#fee08b', '#d9ef8b', '#66bd63', '#1a9850', '#006837', '#08306b']};
var EF_VIS = {min: 0, max: 1, palette: ['#8c510a', '#d8b365', '#f6e8c3', '#c7eae5', '#5ab4ac', '#01665e']};
var LST_VIS = {min: 20, max: 45, palette: ['#313695', '#74add1', '#ffffbf', '#f46d43', '#a50026']};
var NDVI_VIS = {min: 0, max: 0.9, palette: ['#a6611a', '#dfc27d', '#f5f5f5', '#80cdc1', '#018571']};

// ============================ ZONE ==========================================
var gaul1 = ee.FeatureCollection('FAO/GAUL/2015/level1');
var zone = gaul1.filter(ee.Filter.and(ee.Filter.eq('ADM0_NAME', "Côte d'Ivoire"),
                                      ee.Filter.stringContains('ADM1_NAME', 'Marahou'))).geometry();

// ============================ LANDSAT =======================================
function prepare(img) {
  var qa = img.select('QA_PIXEL');
  var cloud = qa.bitwiseAnd(30).gt(0)                           // bits 1-4
    .or(qa.rightShift(8).bitwiseAnd(3).eq(3));                  // confiance nuage haute
  var sr = img.select(['SR_B2', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7']).multiply(2.75e-5).add(-0.2);
  var ts = img.select('ST_B10').multiply(0.00341802).add(149.0).rename('Ts');
  return sr.addBands(ts).updateMask(cloud.not())
    .copyProperties(img, ['system:time_start', 'CLOUD_COVER', 'SPACECRAFT_ID']);
}

function collection(start, end) {
  var c8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2');
  var c9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2');
  return c8.merge(c9).filterBounds(zone).filterDate(start, end)
    .filter(ee.Filter.lt('CLOUD_COVER', CFG.cloudMax)).map(prepare);
}

// Mosaïque des scènes d'un même jour (lignes adjacentes)
function dayMosaic(col, dateStr) {
  var d = ee.Date(dateStr);
  var sub = col.filterDate(d, d.advance(1, 'day'));
  return ee.Image(sub.mosaic().set('system:time_start', ee.Image(sub.first()).get('system:time_start'))
    .clip(zone));
}

// ============================ MÉTÉO (ERA5-Land) =============================
function meteo(img) {
  var t = ee.Date(img.get('system:time_start'));
  var h = ee.ImageCollection('ECMWF/ERA5_LAND/HOURLY')
    .filterDate(t.advance(-1, 'hour'), t.advance(1, 'hour'));
  var pt = zone.centroid(1000);
  var hr = ee.Image(h.mean());
  var day0 = ee.Date.fromYMD(t.get('year'), t.get('month'), t.get('day'));
  var day = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR').filterDate(day0, day0.advance(1, 'day')).first();
  var vals = hr.select(['temperature_2m', 'u_component_of_wind_10m', 'v_component_of_wind_10m',
                        'surface_pressure'])
    .addBands(ee.Image(day).select(['surface_solar_radiation_downwards_sum', 'temperature_2m_max',
                                    'temperature_2m_min', 'dewpoint_temperature_2m']))
    .reduceRegion(ee.Reducer.mean(), pt.buffer(10000), 9000);
  // Rs à l'heure du passage : différence des cumuls horaires ERA5-Land (J m-2 depuis 0 h)
  var acc = ee.ImageCollection('ECMWF/ERA5_LAND/HOURLY').filterDate(t.advance(-1, 'hour'), t.advance(1, 'hour'))
    .select('surface_solar_radiation_downwards').toList(2);
  var rsInst = ee.Image(acc.get(1)).subtract(ee.Image(acc.get(0))).divide(3600)
    .reduceRegion(ee.Reducer.mean(), pt.buffer(10000), 9000).get('surface_solar_radiation_downwards');
  return ee.Dictionary(vals).set('rs_inst', rsInst);
}

// ============================ SEBAL =========================================
function psi(L, z) {
  // renvoie [psi_m, psi_h] ; L image
  var x = ee.Image(1).subtract(ee.Image(16 * z).divide(L)).pow(0.25);
  var unst = L.lt(0);
  var psim = x.add(1).divide(2).log().multiply(2).add(x.pow(2).add(1).divide(2).log())
    .subtract(x.atan().multiply(2)).add(Math.PI / 2);
  var psih = x.pow(2).add(1).divide(2).log().multiply(2);
  var stab = ee.Image(-5 * z).divide(L);
  return [psim.where(unst.not(), stab).clamp(-5, 5).unmask(0),
          psih.where(unst.not(), stab).clamp(-5, 5).unmask(0)];
}

function sebal(img, met) {
  met = ee.Dictionary(met);
  var t = ee.Date(img.get('system:time_start'));
  var doy = t.getRelative('day', 'year').add(1);
  var ndvi = img.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
  var savi = img.expression('1.5*(n-r)/(n+r+0.5)', {n: img.select('SR_B5'), r: img.select('SR_B4')});
  var alb = img.expression('0.356*b2+0.130*b4+0.373*b5+0.085*b6+0.072*b7-0.0018', {
    b2: img.select('SR_B2'), b4: img.select('SR_B4'), b5: img.select('SR_B5'),
    b6: img.select('SR_B6'), b7: img.select('SR_B7')}).clamp(0.02, 0.6).rename('albedo');
  var lai = ee.Image(0.69).subtract(savi).divide(0.59).max(1e-3).log().multiply(-1 / 0.91).clamp(0, 6);
  var water = ndvi.lt(0);
  var eps0 = ee.Image(0.95).add(lai.multiply(0.01)).where(lai.gte(3), 0.98).where(water, 0.985);
  var ts = img.select('Ts');

  // rayonnement solaire instantané
  var ta = ee.Number(met.get('temperature_2m'));
  var u10 = ee.Number(met.get('u_component_of_wind_10m')).hypot(ee.Number(met.get('v_component_of_wind_10m')));
  var u2 = u10.multiply(4.87).divide(Math.log(67.8 * 10 - 5.42)).max(0.5);      // FAO-56 éq. 47
  var pk = ee.Number(met.get('surface_pressure')).divide(1000);
  var lat = zone.centroid(1000).coordinates().getNumber(1).multiply(Math.PI / 180);
  var lon = zone.centroid(1000).coordinates().getNumber(0);
  var dr = doy.multiply(2 * Math.PI / 365).cos().multiply(0.033).add(1);
  var de = doy.multiply(2 * Math.PI / 365).subtract(1.39).sin().multiply(0.409);
  var b = doy.subtract(81).multiply(2 * Math.PI / 364);
  var eot = b.multiply(2).sin().multiply(0.1645).subtract(b.cos().multiply(0.1255)).subtract(b.sin().multiply(0.025));
  var hsol = t.getFraction('day').multiply(24).add(lon.divide(15)).add(eot);
  var w = hsol.subtract(12).multiply(Math.PI / 12);
  var cz = lat.sin().multiply(de.sin()).add(lat.cos().multiply(de.cos()).multiply(w.cos()));
  var raInst = cz.multiply(1367).multiply(dr);
  // Rs instantané de ciel clair, τsw = 0,75 + 2·10⁻⁵ z (comme la version Python) ;
  // le rayonnement ERA5-Land (met.rs_inst) n'est gardé qu'à titre indicatif.
  var rs = raInst.multiply(0.755);
  var tau = rs.divide(raInst).max(0.3).min(0.85);
  var rlIn = tau.log().multiply(-1).pow(0.09).multiply(0.85 * SIGMA).multiply(ta.pow(4));
  var rn = ee.Image(1).subtract(alb).multiply(rs).add(rlIn)
    .subtract(eps0.multiply(SIGMA).multiply(ts.pow(4)))
    .subtract(ee.Image(1).subtract(eps0).multiply(rlIn)).rename('Rn');
  var g = rn.multiply(ts.subtract(273.15)).divide(alb)
    .multiply(alb.multiply(0.0038).add(alb.pow(2).multiply(0.0074)))
    .multiply(ee.Image(1).subtract(ndvi.pow(4).multiply(0.98)))
    .where(water, rn.multiply(0.5)).max(0).rename('G');
  var disp = rn.subtract(g);

  // pixels d'ancrage
  var land = ndvi.gt(CFG.waterNdvi).and(disp.gt(0)).and(ts.gt(ta.subtract(4)));
  var st = ee.Image.cat(ndvi, ts, disp).updateMask(land);
  var pNdvi = st.select('NDVI').reduceRegion(ee.Reducer.percentile([CFG.hotNdviPct, CFG.coldNdviPct]),
    zone, CFG.anchorScale, null, null, false, 1e9);
  var coldPool = st.updateMask(ndvi.gte(ee.Number(pNdvi.get('NDVI_p' + CFG.coldNdviPct))));
  var hotPool = st.updateMask(ndvi.lte(ee.Number(pNdvi.get('NDVI_p' + CFG.hotNdviPct))));
  var tsColdThr = coldPool.select('Ts').reduceRegion(ee.Reducer.percentile([CFG.coldTsPct]), zone, CFG.anchorScale, null, null, false, 1e9).values().get(0);
  var tsHotThr = hotPool.select('Ts').reduceRegion(ee.Reducer.percentile([CFG.hotTsPct]), zone, CFG.anchorScale, null, null, false, 1e9).values().get(0);
  var cold = coldPool.updateMask(ts.lte(ee.Number(tsColdThr)))
    .reduceRegion(ee.Reducer.mean(), zone, CFG.anchorScale, null, null, false, 1e9);
  var hot = hotPool.updateMask(ts.gte(ee.Number(tsHotThr)))
    .addBands(savi.rename('SAVI')).reduceRegion(ee.Reducer.mean(), zone, CFG.anchorScale, null, null, false, 1e9);
  var tsC = ee.Number(cold.get('Ts')), tsH = ee.Number(hot.get('Ts'));
  var dispH = ee.Number(hot.get('Rn'));   // (Rn − G) moyen au pixel chaud (disp garde le nom 'Rn')

  // vent au niveau de mélange
  var ustSt = u2.multiply(K).divide(Math.log(CFG.zMet / CFG.zomStation));
  var u200 = ustSt.multiply(Math.log(CFG.zBlend / CFG.zomStation)).divide(K);
  var zom = savi.multiply(5.62).add(-5.809).exp().clamp(0.005, 2).where(water, 0.0005);
  var zomH = ee.Number(hot.get('SAVI')).multiply(5.62).add(-5.809).exp().max(0.005);
  var lnz = Math.log(CFG.z2 / CFG.z1);

  // itérations (pixel chaud en nombres, image entière en images)
  var state = ee.Dictionary({pmH: 0, phH: 0, a: 0, b: 0});
  var psim200 = ee.Image(0), psih2 = ee.Image(0), psih01 = ee.Image(0), hImg = ee.Image(0);
  for (var i = 0; i < CFG.iterations; i++) {
    var ustH = u200.multiply(K).divide(zomH.pow(-1).multiply(CFG.zBlend).log().subtract(state.getNumber('pmH')));
    var rahH = ee.Number(lnz).subtract(state.getNumber('phH')).divide(ustH.multiply(K)).max(1);
    var rhoH = pk.multiply(1000).divide(tsH.multiply(287.05));
    var dtH = dispH.multiply(rahH).divide(rhoH.multiply(CP));
    var bb = dtH.divide(tsH.subtract(tsC));
    var aa = bb.multiply(tsC).multiply(-1);
    var ust = ee.Image(u200).multiply(K).divide(ee.Image(CFG.zBlend).divide(zom).log().subtract(psim200));
    var rah = ee.Image(lnz).subtract(psih2).add(psih01).divide(ust.multiply(K)).clamp(1, 500);
    var dT = ts.multiply(bb).add(aa);
    var rho = ee.Image(pk.multiply(1000)).divide(ts.subtract(dT).multiply(287.05));
    hImg = rho.multiply(CP).multiply(dT).divide(rah);
    var L = rho.multiply(-CP).multiply(ust.pow(3)).multiply(ts).divide(hImg.multiply(K * G0)).where(hImg.abs().lt(1e-3), 1e6);
    psim200 = psi(L, CFG.zBlend)[0];
    psih2 = psi(L, CFG.z2)[1];
    psih01 = psi(L, CFG.z1)[1];
    var LH = rhoH.multiply(-CP).multiply(ustH.pow(3)).multiply(tsH).divide(dispH.multiply(K * G0));
    var xH = function (z) { return ee.Number(1).subtract(ee.Number(16 * z).divide(LH)).pow(0.25); };
    var x200 = xH(CFG.zBlend), x2 = xH(CFG.z2), x01 = xH(CFG.z1);
    var pmH = x200.add(1).divide(2).log().multiply(2).add(x200.pow(2).add(1).divide(2).log())
      .subtract(x200.atan().multiply(2)).add(Math.PI / 2);
    var phH = x2.pow(2).add(1).divide(2).log().multiply(2).subtract(x01.pow(2).add(1).divide(2).log().multiply(2));
    state = ee.Dictionary({pmH: pmH.max(-5).min(5), phH: phH.max(-5).min(5), a: aa, b: bb});
  }
  var h = hImg.max(0).min(disp).rename('H');
  var le = disp.subtract(h).rename('LE');
  var ef = le.divide(disp).clamp(0, 1).rename('EF');
  var lam = ts.subtract(273.15).multiply(-0.00236).add(2.501).multiply(1e6);
  var rs24 = ee.Number(met.get('surface_solar_radiation_downwards_sum')).divide(86400);
  var ws = lat.tan().multiply(-1).multiply(de.tan()).acos();
  var ra24 = ee.Number(1367 / Math.PI).multiply(dr).multiply(
    ws.multiply(lat.sin()).multiply(de.sin()).add(lat.cos().multiply(de.cos()).multiply(ws.sin())));
  var tau24 = rs24.divide(ra24);
  var rn24 = ee.Image(1).subtract(alb).multiply(rs24).subtract(tau24.multiply(110));
  var et24 = ef.multiply(rn24).multiply(86400).divide(lam).max(0).rename('ET24');
  return ee.Image.cat(et24, ef, ndvi, alb, ts.subtract(273.15).rename('LST_C'), rn, g, h, le)
    .set({ts_cold: tsC, ts_hot: tsH, contrast: tsH.subtract(tsC)});
}

// ============================ INTERFACE =====================================
var panel = ui.Panel({style: {width: '380px', padding: '8px'}});
ui.root.insert(0, panel);
function title(t) { return ui.Label(t, {fontWeight: 'bold', fontSize: '15px', margin: '14px 8px 4px'}); }
function note(t) { return ui.Label(t, {fontSize: '11px', color: '#5d6a62', margin: '2px 8px'}); }

panel.add(ui.Label('SEBAL — ET réelle journalière à 30 m', {fontSize: '20px', fontWeight: 'bold', margin: '6px 8px 2px'}));
panel.add(note('Landsat 8/9 C2 L2 + ERA5-Land. Bilan d\'énergie de surface (Bastiaanssen et al., 1998), ' +
  'calage interne par pixels froid et chaud choisis automatiquement.'));

panel.add(title('1. Zone'));
var assetBox = ui.Textbox({placeholder: 'Asset de limites (facultatif ; Marahoué par défaut)', style: {stretch: 'horizontal'}});
panel.add(assetBox);

panel.add(title('2. Période'));
var startBox = ui.Textbox({value: '2025-11-01', style: {width: '110px'}});
var endBox = ui.Textbox({value: '2026-04-30', style: {width: '110px'}});
panel.add(ui.Panel([ui.Label('du'), startBox, ui.Label('au'), endBox], ui.Panel.Layout.flow('horizontal')));
var dateSelect = ui.Select({placeholder: 'Dates disponibles', style: {stretch: 'horizontal'}});
var statusLabel = ui.Label('', {fontSize: '12px', margin: '0 8px', whiteSpace: 'pre-wrap'});
var searchBtn = ui.Button({label: 'Chercher les images', onClick: chercher});
panel.add(searchBtn).add(dateSelect).add(statusLabel);

panel.add(title('3. Couche'));
var layerSelect = ui.Select({items: ['ET journalière (mm/j)', 'Fraction évaporative', 'LST (°C)', 'NDVI'],
  value: 'ET journalière (mm/j)', style: {stretch: 'horizontal'}});
panel.add(layerSelect);
var statsPanel = ui.Panel();
panel.add(title('4. Résultats')).add(statsPanel);
panel.add(note('Limites : ancrages automatiques (vérifier la plausibilité des Ts froide/chaude) ; ' +
  'peu d\'images en saison des pluies (nuages) ; météo d\'un seul point de la zone. ' +
  'Version automatique et validation contre FAO WaPOR v3 : dépôt sebal-marahoue.'));

var col = null, current = null;

function majZone() {
  var id = assetBox.getValue();
  if (id) { zone = ee.FeatureCollection(id).geometry(); }
  Map.centerObject(zone, 9);
  Map.layers().reset([ui.Map.Layer(ee.Image().paint(ee.FeatureCollection([ee.Feature(zone)]), 0, 2), {palette: ['000000']}, 'Zone')]);
}

function chercher() {
  majZone();
  statusLabel.setValue('Recherche des images…');
  col = collection(startBox.getValue(), endBox.getValue());
  col.aggregate_array('system:time_start').evaluate(function (ts) {
    if (!ts || !ts.length) { statusLabel.setValue('Aucune image.'); return; }
    var days = {};
    ts.forEach(function (t) { days[new Date(t).toISOString().slice(0, 10)] = true; });
    var items = Object.keys(days).sort();
    dateSelect.items().reset(items);
    statusLabel.setValue(items.length + ' dates. Choisir une date.');
  });
}

dateSelect.onChange(function (d) {
  if (!d) return;
  statusLabel.setValue('Calcul SEBAL du ' + d + '…');
  var img = dayMosaic(col, d);
  var met = meteo(img);
  current = sebal(img, met);
  afficher();
  var region = current.select(['ET24', 'EF', 'NDVI', 'LST_C']).reduceRegion(ee.Reducer.mean(), zone, 120, null, null, false, 1e9);
  ee.Dictionary(region).combine(ee.Dictionary({ts_cold: current.get('ts_cold'), ts_hot: current.get('ts_hot'),
    contrast: current.get('contrast')})).evaluate(function (r, err) {
    statsPanel.clear();
    if (err) { statusLabel.setValue('Erreur : ' + err); return; }
    statusLabel.setValue('');
    if (r.contrast < CFG.contrastMin) {
      statsPanel.add(ui.Label('Attention : contraste thermique ' + r.contrast.toFixed(1) +
        ' K (< ' + CFG.contrastMin + ' K) — brume ou nuages résiduels, résultat peu fiable.', {color: '#b2182b'}));
    }
    statsPanel.add(ui.Label('ET moyenne : ' + r.ET24.toFixed(2) + ' mm/j'));
    statsPanel.add(ui.Label('EF moyenne : ' + r.EF.toFixed(2) + ' ; NDVI : ' + r.NDVI.toFixed(2) + ' ; LST : ' + r.LST_C.toFixed(1) + ' °C'));
    statsPanel.add(ui.Label('Pixel froid : ' + (r.ts_cold - 273.15).toFixed(1) + ' °C ; pixel chaud : ' + (r.ts_hot - 273.15).toFixed(1) + ' °C'));
  });
});

layerSelect.onChange(afficher);

function afficher() {
  if (!current) return;
  var v = layerSelect.getValue();
  var lyr = v.indexOf('ET') === 0 ? [current.select('ET24'), ET_VIS] :
    v.indexOf('Fraction') === 0 ? [current.select('EF'), EF_VIS] :
    v.indexOf('LST') === 0 ? [current.select('LST_C'), LST_VIS] : [current.select('NDVI'), NDVI_VIS];
  Map.layers().set(1, ui.Map.Layer(lyr[0], lyr[1], v));
}

Map.setOptions('HYBRID');
majZone();
