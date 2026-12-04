"""
Évapotranspiration réelle (ET) par le modèle SEBAL sur la Marahoué (Côte d'Ivoire),
à partir de Landsat 8/9 (Collection 2, niveau 2), mise à jour chaque mois.

Version automatique de l'application Earth Engine « SEBAL Marahoué » (sebal_gee_app.js),
sur le modèle des pages SMADI et semis : calcul planifié sur GitHub Actions, page
statique sur GitHub Pages, résultats agrégés gardés dans le dépôt.
Données sans compte : Landsat C2 L2 sur Microsoft Planetary Computer (STAC),
météo NASA POWER (heure du passage et journée).

SEBAL (Bastiaanssen et al., 1998 ; Bastiaanssen, 2000 ; Allen et al., 2007/2011)
    Rn = (1 − α) Rs↓ + RL↓ − RL↑ − (1 − ε0) RL↓
    G  = Rn × (Ts − 273,15)/α × (0,0038 α + 0,0074 α²)(1 − 0,98 NDVI⁴)
    H  = ρ cp dT / rah,  dT = a + b Ts  (calage interne : pixels froid H = 0, chaud LE = 0)
         rah et u* corrigés de la stabilité (Monin-Obukhov, itérations)
    LE = Rn − G − H ;  EF = LE / (Rn − G)
    ET24 = 86 400 × EF × Rn24 / λ ,  Rn24 = (1 − α) Rs24 − 110 τ24  (Bastiaanssen, 2000)

Déroulement
  1. Recherche STAC des scènes Landsat 8/9 (chemin 197, lignes 055-056) ; une date = les
     deux lignes, reprojetées sur une grille UTM 30N de 60 m (aperçu COG de niveau 0).
  2. Masque nuages/ombres (QA_PIXEL bits 1-4) ; dates gardées si ≥ MIN_CLAIR de la région
     est dégagée.
  3. SEBAL pixel par pixel, sélection automatique des pixels d'ancrage (percentiles NDVI/Ts,
     d'après Allen et al., 2013).
  4. Sorties : produits 60 m par date dans cache_sebal_60m/ (local, hors dépôt) ;
     agrégats 240 m dans cache_sebal/ (dans le dépôt) ; docs/sebal_marahoue.json (page)
     et docs/serie_sebal_marahoue.csv (une ligne par date).

Variables d'environnement
  OUTDIR       dossier de sortie (défaut ../docs)
  DEBUT        première date (défaut 2013-04-01)
  MAX_SCENES   limite du nombre de nouvelles dates traitées (essais)
  RES          résolution de calcul en m (60 par défaut ; 30 = pleine résolution, lent)
"""

import concurrent.futures as cf
import csv
import datetime as dt
import json
import math
import os
import sys
import time
import urllib.request

import numpy as np

for _s in (sys.stdout, sys.stderr):
    try:
        _s.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass

import rasterio
from rasterio import features
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.warp import reproject, transform_geom

ICI = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(ICI, "cache_sebal")            # agrégats 240 m + météo (dans le dépôt)
CACHE60 = os.path.join(ICI, "cache_sebal_60m")      # produits pleine grille (local)
OUTDIR = os.path.abspath(os.path.join(ICI, os.environ.get("OUTDIR", "../docs")))
ZONE_FICHIER = os.path.join(ICI, "marahoue.geojson")

# ============================ PARAMÈTRES ======================================
CFG = {
    "crs": "EPSG:32630",
    "res": float(os.environ.get("RES", 60)),
    "agg": 4,                       # facteur d'agrégation pour la page (60 m × 4 = 240 m)
    "debut": os.environ.get("DEBUT", "2013-04-01"),
    "nuages_max_scene": 40,         # % nuages STAC d'une ligne (filtre grossier)
    "min_clair": 0.30,              # part minimale de la région dégagée pour garder la date
    "z_ref": 250.0,                 # altitude moyenne (m) pour la pression
    "z_blend": 200.0,               # hauteur de mélange (m)
    "z_meteo": 2.0,                 # hauteur du vent NASA POWER (m)
    "zom_station": 0.015,           # rugosité au point météo (savane rase / gazon, m)
    "z1": 0.1, "z2": 2.0,           # hauteurs de dT (m)
    # pixels d'ancrage (Allen et al., 2013, simplifié)
    "froid_ndvi_pct": 95, "froid_ts_pct": 20,
    "chaud_ndvi_pct": 10, "chaud_ts_pct": 80, "ndvi_eau": 0.10,
    "iterations": 12,
    "contraste_min": 6.0,           # écart Ts chaud − froid minimal (K) ; en dessous : brume, date écartée
    "nb_cartes": 12,                # dernières dates cartographiées dans la page
}
LAT0, LON0 = 6.98, -5.92            # centre de la région (point NASA POWER)
SIGMA, K, G0, CP = 5.67e-8, 0.41, 9.81, 1004.0
BANDES = {"blue": "B2", "red": "B4", "nir08": "B5", "swir16": "B6", "swir22": "B7",
          "lwir11": "ST", "qa_pixel": "QA"}
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ============================ GRILLE ==========================================
def grille():
    gj = json.load(open(ZONE_FICHIER, encoding="utf-8"))
    geom = gj["features"][0]["geometry"]
    g = transform_geom("EPSG:4326", CFG["crs"], geom)
    xs, ys = [], []

    def parcours(c):
        if isinstance(c[0], (int, float)):
            xs.append(c[0]); ys.append(c[1])
        else:
            for e in c:
                parcours(e)
    parcours(g["coordinates"])
    r, a = CFG["res"], CFG["agg"]
    pas = r * a                                       # bornes alignées sur la grille agrégée
    x0 = math.floor(min(xs) / pas) * pas - pas
    y1 = math.ceil(max(ys) / pas) * pas + pas
    nx = int(math.ceil((max(xs) + pas - x0) / pas)) * a
    ny = int(math.ceil((y1 - (min(ys) - pas)) / pas)) * a
    tr = from_origin(x0, y1, r, r)
    masque = features.rasterize([(g, 1)], out_shape=(ny, nx), transform=tr, fill=0,
                                dtype="uint8").astype(bool)
    return {"transform": tr, "shape": (ny, nx), "masque": masque, "geom_utm": g,
            "geom_wgs": geom}


# ============================ SCÈNES ==========================================
def chercher_scenes(geom_wgs):
    import planetary_computer as pc
    import pystac_client
    cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)
    fin = dt.date.today().isoformat()
    s = cat.search(collections=["landsat-c2-l2"], intersects=geom_wgs,
                   datetime=f"{CFG['debut']}/{fin}",
                   query={"eo:cloud_cover": {"lt": CFG["nuages_max_scene"]},
                          "platform": {"in": ["landsat-8", "landsat-9"]}})
    par_date = {}
    for it in s.items():
        d = it.datetime.date().isoformat()
        par_date.setdefault(d, []).append(it)
    return dict(sorted(par_date.items()))


def lire_bande(href, grid, resampling):
    """Lit un COG Landsat sur la grille (aperçu le plus proche de la résolution voulue)."""
    kw = {}
    if CFG["res"] >= 59:
        kw["OVERVIEW_LEVEL"] = 0 if CFG["res"] < 119 else 1
    dst = np.zeros(grid["shape"], dtype=np.uint16)
    for essai in range(4):
        try:
            with rasterio.Env(GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="3",
                              GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
                with rasterio.open(href, **kw) as src:
                    reproject(source=rasterio.band(src, 1), destination=dst,
                              dst_transform=grid["transform"], dst_crs=CFG["crs"],
                              src_nodata=0, dst_nodata=0, resampling=resampling)
            return dst
        except Exception as e:  # coupure réseau : on réessaie
            log("   lecture échouée, essai", essai + 1, str(e)[:120])
            time.sleep(5 * (essai + 1))
    raise RuntimeError("lecture impossible : " + href[:100])


def lire_date(items, grid):
    import planetary_computer as pc
    taches = []
    for it in items:
        for nom, code in BANDES.items():
            rs = Resampling.nearest if code == "QA" else Resampling.average
            # signature renouvelée à chaque date : les jetons SAS expirent au bout d'environ 1 h
            href = pc.sign(it.assets[nom].href.split("?")[0])
            taches.append((code, href, rs))
    out = {}
    with cf.ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(lire_bande, h, grid, rs): code for code, h, rs in taches}
        for f in cf.as_completed(futs):
            code = futs[f]
            a = f.result()
            if code in out:                       # mosaïque des deux lignes
                out[code] = np.where(out[code] == 0, a, out[code])
            else:
                out[code] = a
    return out


# ============================ MÉTÉO (NASA POWER) ===============================
def power(url, fichier):
    if os.path.exists(fichier):
        return json.load(open(fichier, encoding="utf-8"))
    for essai in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                d = json.loads(r.read().decode())
            json.dump(d, open(fichier, "w", encoding="utf-8"))
            return d
        except Exception as e:
            log("   NASA POWER indisponible, essai", essai + 1, e)
            time.sleep(10 * (essai + 1))
    raise RuntimeError("NASA POWER indisponible")


def meteo_journaliere():
    """Série journalière au centre de la région (2013 → aujourd'hui), relue si incomplète."""
    os.makedirs(CACHE, exist_ok=True)
    f = os.path.join(CACHE, "power_journalier.json")
    fin = (dt.date.today() - dt.timedelta(days=5)).strftime("%Y%m%d")
    if os.path.exists(f):
        d = json.load(open(f, encoding="utf-8"))
        if max(d["properties"]["parameter"]["T2M"]) < fin[:8] and \
                os.path.getmtime(f) < time.time() - 86400 * 7:
            os.remove(f)
    url = ("https://power.larc.nasa.gov/api/temporal/daily/point?parameters="
           "T2M,T2M_MAX,T2M_MIN,RH2M,WS2M,ALLSKY_SFC_SW_DWN,CLRSKY_SFC_SW_DWN,PRECTOTCORR,PS"
           f"&community=AG&longitude={LON0}&latitude={LAT0}&start=20130101&end={fin}"
           "&format=JSON&time-standard=UTC")
    return power(url, f)["properties"]["parameter"]


def meteo_horaire(date):
    os.makedirs(os.path.join(CACHE, "power_horaire"), exist_ok=True)
    j = date.replace("-", "")
    f = os.path.join(CACHE, "power_horaire", j + ".json")
    url = ("https://power.larc.nasa.gov/api/temporal/hourly/point?parameters="
           "T2M,RH2M,WS2M,ALLSKY_SFC_SW_DWN,PS"
           f"&community=AG&longitude={LON0}&latitude={LAT0}&start={j}&end={j}"
           "&format=JSON&time-standard=UTC")
    return power(url, f)["properties"]["parameter"]


def ra_journalier(lat, doy):
    """Rayonnement extraterrestre journalier (MJ m-2 j-1), FAO-56 éq. 21."""
    phi = math.radians(lat)
    dr = 1 + 0.033 * math.cos(2 * math.pi * doy / 365)
    de = 0.409 * math.sin(2 * math.pi * doy / 365 - 1.39)
    ws = math.acos(-math.tan(phi) * math.tan(de))
    return 24 * 60 / math.pi * 0.0820 * dr * (ws * math.sin(phi) * math.sin(de)
                                              + math.cos(phi) * math.cos(de) * math.sin(ws))


def cos_zenith(lat, lon, quand):
    doy = quand.timetuple().tm_yday
    b = 2 * math.pi * (doy - 81) / 364
    eot = 0.1645 * math.sin(2 * b) - 0.1255 * math.cos(b) - 0.025 * math.sin(b)
    heure_sol = quand.hour + quand.minute / 60 + lon / 15 + eot
    w = math.pi / 12 * (heure_sol - 12)
    de = 0.409 * math.sin(2 * math.pi * doy / 365 - 1.39)
    phi = math.radians(lat)
    return math.sin(phi) * math.sin(de) + math.cos(phi) * math.cos(de) * math.cos(w), doy


def eto_fao56(tmax, tmin, rh, u2, rs, ra, z=CFG["z_ref"]):
    """ETo journalière Penman-Monteith FAO-56 (mm/j). rs, ra en MJ m-2 j-1."""
    tm = (tmax + tmin) / 2
    p = 101.3 * ((293 - 0.0065 * z) / 293) ** 5.26
    gam = 0.000665 * p
    es = (0.6108 * math.exp(17.27 * tmax / (tmax + 237.3))
          + 0.6108 * math.exp(17.27 * tmin / (tmin + 237.3))) / 2
    ea = es * rh / 100
    delta = 4098 * 0.6108 * math.exp(17.27 * tm / (tm + 237.3)) / (tm + 237.3) ** 2
    rso = (0.75 + 2e-5 * z) * ra
    rns = 0.77 * rs
    rnl = 4.903e-9 * ((tmax + 273.16) ** 4 + (tmin + 273.16) ** 4) / 2 * \
        (0.34 - 0.14 * math.sqrt(max(ea, 0))) * (1.35 * min(rs / rso, 1) - 0.35)
    rn = rns - rnl
    return (0.408 * delta * rn + gam * 900 / (tm + 273) * u2 * (es - ea)) / \
        (delta + gam * (1 + 0.34 * u2))


def meteo_scene(date, heure_utc, jour):
    """Météo à l'heure du passage (interpolée) et journalière."""
    h = meteo_horaire(date)
    j = date.replace("-", "")

    def interp(p):
        t0 = int(heure_utc)
        f = heure_utc - t0
        v0 = h[p].get(f"{j}{t0:02d}", -999)
        v1 = h[p].get(f"{j}{t0 + 1:02d}", -999)
        if v0 < -900 or v1 < -900:
            return v0 if v0 > -900 else v1
        return v0 * (1 - f) + v1 * f
    # le rayonnement horaire POWER est la moyenne de l'heure qui commence : heure 10 ≈ 10 h 30
    rs_h = h["ALLSKY_SFC_SW_DWN"].get(f"{j}{int(heure_utc - 0.5):02d}", -999)
    rs_h2 = h["ALLSKY_SFC_SW_DWN"].get(f"{j}{int(heure_utc + 0.5):02d}", -999)
    fr = (heure_utc - 0.5) - int(heure_utc - 0.5)
    rs_inst = rs_h * (1 - fr) + rs_h2 * fr if rs_h > -900 and rs_h2 > -900 else max(rs_h, rs_h2)
    # unité POWER horaire : MJ m-2 h-1 → W m-2 (gardé pour diagnostic et analyse de sensibilité)
    rs_power = rs_inst * 1e6 / 3600 if rs_inst > -900 else -999.0
    m = {"ta": interp("T2M"), "rh": interp("RH2M"), "u2": interp("WS2M"),
         "p": interp("PS"), "rs_power_wm2": rs_power}
    k = j
    m["rs24_mj"] = jour["ALLSKY_SFC_SW_DWN"][k]
    m["tmax"], m["tmin"] = jour["T2M_MAX"][k], jour["T2M_MIN"][k]
    m["rh24"], m["u24"] = jour["RH2M"][k], jour["WS2M"][k]
    m["pluie"] = jour["PRECTOTCORR"][k]
    # NASA POWER publie le rayonnement (CERES) avec plusieurs semaines de retard : la date sera
    # traitée à un passage ultérieur
    if min(m["rs24_mj"], m["tmax"], m["tmin"], m["rh24"], m["u24"], m["ta"], m["u2"]) < -900:
        raise RuntimeError("météo NASA POWER pas encore disponible pour " + date)
    return m


# ============================ SEBAL ===========================================
def psi_stab(L, z):
    """Fonctions de correction de stabilité (Paulson 1970 ; Webb 1970) : ψm(z), ψh(z)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        x = np.where(L < 0, (1 - 16 * z / L) ** 0.25, 1.0)
        psim = np.where(L < 0, 2 * np.log((1 + x) / 2) + np.log((1 + x ** 2) / 2)
                        - 2 * np.arctan(x) + math.pi / 2,
                        np.where(L > 0, -5 * z / L, 0.0))
        psih = np.where(L < 0, 2 * np.log((1 + x ** 2) / 2),
                        np.where(L > 0, -5 * z / L, 0.0))
    psim = np.clip(np.nan_to_num(psim), -5, 5)
    psih = np.clip(np.nan_to_num(psih), -5, 5)
    return psim, psih


def sebal(b, met, quand, valide):
    """Applique SEBAL sur les pixels valides. b : bandes brutes (uint16)."""
    sr = {c: np.where(valide, b[c] * 2.75e-5 - 0.2, np.nan) for c in ("B2", "B4", "B5", "B6", "B7")}
    # réflectances nulles ou négatives (ombres, bords d'eau, saturation) : NDVI non physique, exclu
    valide = valide & (sr["B2"] > 0) & (sr["B4"] > 0) & (sr["B5"] > 0)
    sr = {c: np.where(valide, v, np.nan) for c, v in sr.items()}
    ts = np.where(valide, b["ST"] * 0.00341802 + 149.0, np.nan)
    red, nir = sr["B4"], sr["B5"]
    with np.errstate(invalid="ignore", divide="ignore"):
        ndvi = (nir - red) / (nir + red)
        savi = 1.5 * (nir - red) / (nir + red + 0.5)
        alb = 0.356 * sr["B2"] + 0.130 * sr["B4"] + 0.373 * sr["B5"] + \
            0.085 * sr["B6"] + 0.072 * sr["B7"] - 0.0018          # Liang (2001)
        alb = np.clip(alb, 0.02, 0.6)
        lai = np.clip(-np.log(np.clip((0.69 - savi) / 0.59, 1e-3, None)) / 0.91, 0, 6)
    eau = ndvi < 0
    eps0 = np.where(eau, 0.985, np.where(lai < 3, 0.95 + 0.01 * lai, 0.98))

    # rayonnement
    cz, doy = cos_zenith(LAT0, LON0, quand)
    dr = 1 + 0.033 * math.cos(2 * math.pi * doy / 365)
    ra_inst = 1367 * cz * dr
    # Rs instantané de ciel clair, τsw = 0,75 + 2·10⁻⁵ z (Allen et al., 2007 ; SEBAL classique) :
    # les dates retenues sont dégagées sur la région. Variante (sensibilité) : rayonnement
    # « tous ciels » NASA POWER à l'heure du passage (met["rs_mesure"] = True).
    rs = (0.75 + 2e-5 * CFG["z_ref"]) * ra_inst
    if met.get("rs_mesure") and met.get("rs_power_wm2", -999) > 50:
        rs = min(met["rs_power_wm2"], rs * 1.05)
    rs *= met.get("rs_facteur", 1.0)
    tau = min(max(rs / ra_inst, 0.3), 0.85)
    ta = met["ta"] + 273.15
    rl_in = 0.85 * (-math.log(tau)) ** 0.09 * SIGMA * ta ** 4            # Allen et al. (2007)
    rl_out = eps0 * SIGMA * ts ** 4
    rn = (1 - alb) * rs + rl_in - rl_out - (1 - eps0) * rl_in
    with np.errstate(invalid="ignore"):
        g = np.where(eau, 0.5 * rn,
                     rn * (ts - 273.15) / alb * (0.0038 * alb + 0.0074 * alb ** 2)
                     * (1 - 0.98 * ndvi ** 4))
    g = np.clip(g, 0, None)
    disp = rn - g

    # rugosité et vent
    zom = np.clip(np.exp(-5.809 + 5.62 * savi), 0.005, 2.0)               # Bastiaanssen (2000)
    zom = np.where(eau, 0.0005, zom)
    u_etoile_st = K * max(met["u2"], 0.5) / math.log(CFG["z_meteo"] / CFG["zom_station"])
    u200 = u_etoile_st * math.log(CFG["z_blend"] / CFG["zom_station"]) / K
    p_kpa = met["p"] if met["p"] > 50 else 101.3 * ((293 - 0.0065 * CFG["z_ref"]) / 293) ** 5.26

    # pixels d'ancrage
    # Ts nettement sous l'air (> 4 K) : reste de nuage ou de brume non masqué, hors ancrage
    terre = valide & ~eau & (ndvi > CFG["ndvi_eau"]) & np.isfinite(ts) & (disp > 0) & (ts > ta - 4)
    nv = ndvi[terre]
    seuil_f = np.nanpercentile(nv, CFG["froid_ndvi_pct"])
    pool_f = terre & (ndvi >= seuil_f)
    froid = pool_f & (ts <= np.nanpercentile(ts[pool_f], CFG["froid_ts_pct"]))
    seuil_c = np.nanpercentile(nv, CFG["chaud_ndvi_pct"])
    pool_c = terre & (ndvi <= seuil_c)
    chaud = pool_c & (ts >= np.nanpercentile(ts[pool_c], CFG["chaud_ts_pct"]))
    ts_f, ts_c = float(np.nanmean(ts[froid])), float(np.nanmean(ts[chaud]))
    if ts_c - ts_f < CFG["contraste_min"]:
        raise ValueError(f"contraste thermique insuffisant ({ts_c - ts_f:.1f} K)")
    disp_c = float(np.nanmean(disp[chaud]))
    zom_c = float(np.nanmean(zom[chaud]))

    # itérations de stabilité (sur toute l'image, valeurs moyennes au pixel chaud)
    psim200 = np.zeros_like(ts); psih2 = np.zeros_like(ts); psih01 = np.zeros_like(ts)
    pm_c, ph2_c, ph01_c = 0.0, 0.0, 0.0
    lnz = math.log(CFG["z2"] / CFG["z1"])
    for _ in range(CFG["iterations"]):
        ust_c = K * u200 / (math.log(CFG["z_blend"] / zom_c) - pm_c)
        rah_c = max((lnz - ph2_c + ph01_c) / (ust_c * K), 1.0)
        rho_c = 1000 * p_kpa / (287.05 * ts_c)
        dt_c = disp_c * rah_c / (rho_c * CP)
        bb = dt_c / (ts_c - ts_f)
        aa = -bb * ts_f
        ust = K * u200 / (np.log(CFG["z_blend"] / zom) - psim200)
        rah = np.clip((lnz - psih2 + psih01) / (ust * K), 1.0, 500.0)
        dT = aa + bb * ts
        rho = 1000 * p_kpa / (287.05 * (ts - dT))
        h = rho * CP * dT / rah
        with np.errstate(divide="ignore", invalid="ignore"):
            L = -rho * CP * ust ** 3 * ts / (K * G0 * h)
        L = np.where(np.abs(h) < 1e-3, 1e6, L)
        psim200, _ = psi_stab(L, CFG["z_blend"])
        _, psih2 = psi_stab(L, CFG["z2"])
        _, psih01 = psi_stab(L, CFG["z1"])
        # mêmes corrections au pixel chaud (valeurs moyennes)
        hc = disp_c
        Lc = -rho_c * CP * ust_c ** 3 * ts_c / (K * G0 * hc)
        pm_c = float(psi_stab(np.array(Lc), CFG["z_blend"])[0])
        ph2_c = float(psi_stab(np.array(Lc), CFG["z2"])[1])
        ph01_c = float(psi_stab(np.array(Lc), CFG["z1"])[1])

    h = np.clip(h, 0, disp)
    le = disp - h
    with np.errstate(invalid="ignore", divide="ignore"):
        ef = np.clip(le / disp, 0, 1)
    lam = (2.501 - 0.00236 * (ts - 273.15)) * 1e6
    rs24 = met["rs24_mj"] * 1e6 / 86400
    ra24 = ra_journalier(LAT0, doy) * 1e6 / 86400
    tau24 = rs24 / ra24
    rn24 = (1 - alb) * rs24 - 110 * tau24
    et24 = np.clip(86400 * ef * rn24 / lam, 0, None)
    et24 = np.where(valide, et24, np.nan)
    ancrages = {"ts_froid": ts_f, "ts_chaud": ts_c, "dT_chaud": dt_c, "a": aa, "b": bb,
                "rah_chaud": rah_c, "u200": u200, "rs_inst": rs, "tau": tau,
                "rs_power": float(met.get("rs_power_wm2", -999)),
                "rn_moy": float(np.nanmean(rn[valide])), "g_moy": float(np.nanmean(g[valide])),
                "h_moy": float(np.nanmean(h[valide])), "le_moy": float(np.nanmean(le[valide])),
                "n_froid": int(froid.sum()), "n_chaud": int(chaud.sum()),
                "ndvi_froid": float(np.nanmean(ndvi[froid])), "ndvi_chaud": float(np.nanmean(ndvi[chaud])),
                "alb_chaud": float(np.nanmean(alb[chaud])), "rn24": float(np.nanmean(rn24[valide]))}
    return {"et24": et24, "ef": np.where(valide, ef, np.nan), "ndvi": ndvi, "lst": ts,
            "albedo": alb, "rn": rn, "g": g, "h": h}, ancrages


# ============================ STOCKAGE =========================================
def enregistrer_60m(date, p):
    os.makedirs(CACHE60, exist_ok=True)
    np.savez_compressed(
        os.path.join(CACHE60, f"sebal_{date}.npz"),
        et24=np.nan_to_num(p["et24"] * 100, nan=65535).clip(0, 65535).astype(np.uint16),
        ef=np.nan_to_num(p["ef"] * 200, nan=255).clip(0, 255).astype(np.uint8),
        ndvi=np.nan_to_num(p["ndvi"] * 100, nan=-128).clip(-128, 127).astype(np.int8),
        lst=np.nan_to_num((p["lst"] - 250) * 100, nan=65535).clip(0, 65535).astype(np.uint16),
        albedo=np.nan_to_num(p["albedo"] * 250, nan=255).clip(0, 255).astype(np.uint8))


def agreger(a, f):
    ny, nx = a.shape
    with np.errstate(invalid="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmean(a.reshape(ny // f, f, nx // f, f), axis=(1, 3))


def enregistrer_240m(date, p):
    f = CFG["agg"]
    np.savez_compressed(
        os.path.join(CACHE, "scenes", f"sebal240_{date}.npz"),
        et24=np.nan_to_num(agreger(p["et24"], f) * 100, nan=65535).clip(0, 65535).astype(np.uint16),
        ef=np.nan_to_num(agreger(p["ef"], f) * 200, nan=255).clip(0, 255).astype(np.uint8),
        ndvi=np.nan_to_num(agreger(np.where(np.isfinite(p["et24"]), p["ndvi"], np.nan), f) * 100,
                           nan=-128).clip(-128, 127).astype(np.int8),
        lst=np.nan_to_num((agreger(np.where(np.isfinite(p["et24"]), p["lst"], np.nan), f) - 250) * 100,
                          nan=65535).clip(0, 65535).astype(np.uint16))


def charger_240m(date):
    d = np.load(os.path.join(CACHE, "scenes", f"sebal240_{date}.npz"))
    et = d["et24"].astype(float); et[et == 65535] = np.nan
    ef = d["ef"].astype(float); ef[ef == 255] = np.nan
    nd = d["ndvi"].astype(float); nd[nd == -128] = np.nan
    ls = d["lst"].astype(float); ls[ls == 65535] = np.nan
    return et / 100, ef / 200, nd / 100, ls / 100 + 250


# ============================ PROGRAMME ========================================
def main():
    os.makedirs(os.path.join(CACHE, "scenes"), exist_ok=True)
    os.makedirs(OUTDIR, exist_ok=True)
    grid = grille()
    log("Grille", grid["shape"], f"{CFG['res']:.0f} m ; pixels région :", int(grid["masque"].sum()))
    jour = meteo_journaliere()

    fich_scenes = os.path.join(CACHE, "scenes.json")
    connues = json.load(open(fich_scenes, encoding="utf-8")) if os.path.exists(fich_scenes) else {}
    dates = chercher_scenes(grid["geom_wgs"])
    log(len(dates), "dates Landsat trouvées ;", len(connues), "déjà traitées ou écartées")
    nouvelles = [d for d in dates if d not in connues]
    if os.environ.get("MAX_SCENES"):
        nouvelles = nouvelles[: int(os.environ["MAX_SCENES"])]

    for i, date in enumerate(nouvelles):
        items = dates[date]
        t0 = time.time()
        quand = items[0].datetime.replace(tzinfo=None)
        heure = quand.hour + quand.minute / 60
        try:
            b = lire_date(items, grid)
            qa = b["QA"]
            # bits 1-4 : nuage dilaté, cirrus, nuage, ombre ; bits 8-9 = 3 : nuage (confiance haute)
            nuage = ((qa & 0b11110) > 0) | (((qa >> 8) & 3) == 3)
            valide = grid["masque"] & (qa > 0) & ~nuage & (b["ST"] > 0) & (b["B4"] > 0) & (b["B5"] > 0)
            part = valide.sum() / grid["masque"].sum()
            if part < CFG["min_clair"]:
                connues[date] = {"statut": "écartée", "clair": round(float(part), 3)}
                log(f"[{i + 1}/{len(nouvelles)}] {date} écartée : {part:.0%} dégagé")
                continue
            met = meteo_scene(date, heure, jour)
            p, anc = sebal(b, met, quand, valide)
            enregistrer_60m(date, p)
            enregistrer_240m(date, p)
            doy = quand.timetuple().tm_yday
            eto = eto_fao56(met["tmax"], met["tmin"], met["rh24"], met["u24"],
                            met["rs24_mj"], ra_journalier(LAT0, doy))
            v = p["et24"][valide]
            connues[date] = {
                "statut": "ok", "clair": round(float(part), 3),
                "capteur": items[0].properties["platform"], "heure_utc": round(heure, 2),
                "scenes": [it.id for it in items],
                "et_moy": round(float(np.nanmean(v)), 3), "et_med": round(float(np.nanmedian(v)), 3),
                "et_p10": round(float(np.nanpercentile(v, 10)), 3),
                "et_p90": round(float(np.nanpercentile(v, 90)), 3),
                "ef_moy": round(float(np.nanmean(p["ef"][valide])), 3),
                "ndvi_moy": round(float(np.nanmean(p["ndvi"][valide])), 3),
                "lst_moy": round(float(np.nanmean(p["lst"][valide])), 2),
                "albedo_moy": round(float(np.nanmean(p["albedo"][valide])), 3),
                "eto": round(eto, 3), "meteo": {k: round(float(x), 3) for k, x in met.items()},
                "ancrages": {k: round(float(x), 4) for k, x in anc.items()},
            }
            log(f"[{i + 1}/{len(nouvelles)}] {date} : {part:.0%} dégagé, ET moy "
                f"{connues[date]['et_moy']:.2f} mm/j (ETo {eto:.2f}), "
                f"Ts froid/chaud {anc['ts_froid']:.1f}/{anc['ts_chaud']:.1f} K, "
                f"{time.time() - t0:.0f} s")
        except RuntimeError as e:          # lecture réseau impossible : on réessaiera au prochain passage
            log(f"[{i + 1}/{len(nouvelles)}] {date} non lue (réseau) : {str(e)[:80]}")
        except Exception as e:
            connues[date] = {"statut": "erreur", "message": str(e)[:200]}
            log(f"[{i + 1}/{len(nouvelles)}] {date} erreur : {e}")
        if i % 5 == 4 or i == len(nouvelles) - 1:
            json.dump(connues, open(fich_scenes, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    json.dump(connues, open(fich_scenes, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    produits(grid, connues, jour)


# ============================ PRODUITS POUR LA PAGE ============================
def saison(date):
    """Saison sèche de l'année hydrologique : nov.(a−1) → avr.(a) étiquetée a."""
    d = dt.date.fromisoformat(date)
    return d.year + 1 if d.month >= 11 else d.year


def produits(grid, connues, jour):
    import base64
    ok = sorted(d for d, v in connues.items() if v.get("statut") == "ok")
    f = CFG["agg"]
    masque = grid["masque"].reshape(grid["shape"][0] // f, f, grid["shape"][1] // f, f).mean(axis=(1, 3)) > 0.5
    ny, nx = masque.shape
    tr = grid["transform"]
    t240 = [tr.a * f, tr.c, tr.f, tr.e * f]

    def enc(a, lo, hi):
        """Carte en 8 bits (0–254 entre lo et hi, 255 = sans donnée), compressée (zlib) puis base64."""
        import zlib
        q = np.where(np.isfinite(a) & masque, np.round((a - lo) / (hi - lo) * 254), 255).clip(0, 255).astype(np.uint8)
        return {"lo": lo, "hi": hi, "b64": base64.b64encode(zlib.compress(q.tobytes(), 9)).decode()}

    # composites de saison sèche (médiane de l'ET des dates de nov. à avr.)
    comp = {}
    for d in ok:
        m = dt.date.fromisoformat(d).month
        if m in (11, 12, 1, 2, 3, 4):
            comp.setdefault(saison(d), []).append(d)
    cartes_saison = {}
    pile_tout = []
    for s, ds in sorted(comp.items()):
        pile = np.stack([charger_240m(d)[0] for d in ds])
        pile_tout.append(pile)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(pile, axis=0)
        cartes_saison[str(s)] = {"n": len(ds), "et": enc(med, 0, 6),
                                 "moy": round(float(np.nanmean(med[masque])), 3)}
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        clim = np.nanmedian(np.concatenate(pile_tout), axis=0) if pile_tout else None

    cartes = []
    for d in ok[-CFG["nb_cartes"]:]:
        et, ef, nd, ls = charger_240m(d)
        cartes.append({"date": d, "et": enc(et, 0, 6), "ef": enc(ef, 0, 1), "ndvi": enc(nd, -0.2, 1),
                       "lst": enc(ls - 273.15, 15, 60)})
    serie = [{"date": d, **{k: connues[d][k] for k in ("clair", "et_moy", "et_med", "et_p10",
                                                     "et_p90", "ef_moy", "ndvi_moy", "lst_moy",
                                                     "albedo_moy", "eto", "capteur")},
              "ts_froid": connues[d]["ancrages"]["ts_froid"],
              "ts_chaud": connues[d]["ancrages"]["ts_chaud"]} for d in ok]
    par_mois = {}
    for s in serie:
        par_mois.setdefault(int(s["date"][5:7]), []).append(s["et_moy"])
    nb = {"total": len(connues), "ok": len(ok),
          "ecartees": sum(1 for v in connues.values() if v.get("statut") == "écartée"),
          "erreurs": sum(1 for v in connues.values() if v.get("statut") == "erreur")}
    sortie = {
        "genere": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "methode": "SEBAL (Bastiaanssen et al., 1998), Landsat 8/9 C2 L2, NASA POWER",
        "grille": {"crs": CFG["crs"], "res": CFG["res"] * f, "nx": nx, "ny": ny, "t": t240},
        "contour_utm": grid["geom_utm"]["coordinates"],
        "nb_dates": nb, "derniere": serie[-1] if serie else None,
        "serie": serie,
        "climatologie_mois": {m: {"n": len(v), "moy": round(float(np.mean(v)), 3)}
                              for m, v in sorted(par_mois.items())},
        "saisons": cartes_saison,
        "climatologie_saison_seche": enc(clim, 0, 6) if clim is not None else None,
        "cartes": cartes,
    }
    json.dump(sortie, open(os.path.join(OUTDIR, "sebal_marahoue.json"), "w", encoding="utf-8"),
              ensure_ascii=False, separators=(",", ":"))
    with open(os.path.join(OUTDIR, "serie_sebal_marahoue.csv"), "w", newline="", encoding="utf-8") as fc:
        w = csv.writer(fc)
        cles = ["date", "capteur", "clair", "et_moy", "et_med", "et_p10", "et_p90", "ef_moy",
                "ndvi_moy", "lst_moy", "albedo_moy", "eto", "ts_froid", "ts_chaud"]
        w.writerow(cles)
        for s in serie:
            w.writerow([s[k] for k in cles])
    json.dump({"date": serie[-1]["date"] if serie else None,
               "et_moy": serie[-1]["et_moy"] if serie else None, "nb_dates": nb["ok"]},
              open(os.path.join(OUTDIR, "resume_sebal.json"), "w", encoding="utf-8"))
    log("Page :", nb, "dernière date :", serie[-1]["date"] if serie else "-")


if __name__ == "__main__":
    main()
