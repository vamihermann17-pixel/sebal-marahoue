"""
Validation et analyses de l'ET SEBAL (Marahoué) — produit validation/validation_sebal.json.

1. Comparaison à FAO WaPOR v3 (L1-AETI-D, 300 m, moyenne journalière de la décade) :
   l'ET SEBAL 60 m de chaque date est moyennée sur la grille WaPOR (≥ 50 % de pixels
   valides par cellule) et comparée à la décade qui contient la date.
2. ET par classe d'occupation du sol ESA WorldCover v200 (2021, 10 m → classe majoritaire à 60 m).
3. Parc national de la Marahoué (OSM way 267307530) : ET et NDVI dans le parc, dans un
   anneau de 0 à 5 km autour, et dans le reste de la région, par saison sèche.
4. Cohérence physique : ET/ETo (FAO-56, NASA POWER), pixels d'ancrage, échantillonnage.

Entrées : cache_sebal/scenes.json et cache_sebal_60m/ (produits par sebal_marahoue.py).
"""
import datetime as dt
import json
import math
import os
import sys
import warnings

import numpy as np
import rasterio
from rasterio import features
from rasterio.enums import Resampling
from rasterio.warp import reproject, transform_geom, transform_bounds
from rasterio.windows import from_bounds

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sebal_marahoue as S  # noqa: E402

warnings.simplefilter("ignore", RuntimeWarning)
ICI = S.ICI
SORTIE = os.path.join(ICI, "..", "validation")
WAPOR = ("https://storage.googleapis.com/fao-gismgr-wapor-3-data/DATA/WAPOR-3/MAPSET/"
         "L1-AETI-D/WAPOR-3.L1-AETI-D.{a}-{m:02d}-D{d}.tif")
CLASSES_WC = {10: "Tree cover", 20: "Shrubland", 30: "Grassland", 40: "Cropland",
              50: "Built-up", 60: "Bare/sparse", 80: "Water", 90: "Wetland"}


def charger60(date):
    z = np.load(os.path.join(S.CACHE60, f"sebal_{date}.npz"))
    et = z["et24"].astype(float); et[z["et24"] == 65535] = np.nan
    nd = z["ndvi"].astype(float); nd[z["ndvi"] == -128] = np.nan
    ef = z["ef"].astype(float); ef[z["ef"] == 255] = np.nan
    ls = z["lst"].astype(float); ls[z["lst"] == 65535] = np.nan
    return et / 100, nd / 100, ef / 200, ls / 100 + 250


def stats(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 10:
        return None
    r = float(np.corrcoef(x, y)[0, 1])
    pente, ordo = np.polyfit(y, x, 1)
    return {"n": int(len(x)), "r": round(r, 3), "biais": round(float(np.mean(x - y)), 3),
            "rmse": round(float(np.sqrt(np.mean((x - y) ** 2))), 3),
            "mae": round(float(np.mean(np.abs(x - y))), 3),
            "moy_sebal": round(float(x.mean()), 3), "moy_ref": round(float(y.mean()), 3),
            "pente": round(float(pente), 3), "ordonnee": round(float(ordo), 3)}


# ------------------------------------------------------------------ WaPOR
def grille_wapor(grid):
    l, b, r, t = transform_bounds(S.CFG["crs"], "EPSG:4326",
                                  *rasterio.transform.array_bounds(*grid["shape"], grid["transform"])[::1])
    return l, b, r, t


def comparer_wapor(grid, ok):
    l, b, r, t = grille_wapor(grid)
    res = []
    paires_x, paires_y, paires_date = [], [], []
    cache_w = {}
    for date in ok:
        d = dt.date.fromisoformat(date)
        dek = 1 if d.day <= 10 else 2 if d.day <= 20 else 3
        url = WAPOR.format(a=d.year, m=d.month, d=dek)
        if d.year < 2018:
            pass
        try:
            if url not in cache_w:
                with rasterio.open("/vsicurl/" + url) as src:
                    win = from_bounds(l, b, r, t, src.transform).round_offsets().round_lengths()
                    w = src.read(1, window=win).astype(float)
                    w[w == src.nodata] = np.nan
                    w *= 0.1
                    tw = src.window_transform(win)
                cache_w[url] = (w, tw)
            w, tw = cache_w[url]
        except Exception as e:
            print(date, "WaPOR indisponible", str(e)[:80])
            continue
        et, *_ = charger60(date)
        cible = np.full(w.shape, np.nan)
        # part de pixels SEBAL valides dans chaque cellule WaPOR
        val = np.isfinite(et).astype("float32")
        frac = np.zeros(w.shape, dtype="float32")
        reproject(val, frac, src_transform=grid["transform"], src_crs=S.CFG["crs"],
                  dst_transform=tw, dst_crs="EPSG:4326", resampling=Resampling.average)
        reproject(np.nan_to_num(et, nan=-1).astype("float32"), cible, src_transform=grid["transform"],
                  src_crs=S.CFG["crs"], src_nodata=-1, dst_transform=tw, dst_crs="EPSG:4326",
                  dst_nodata=np.nan, resampling=Resampling.average)
        cible[frac < 0.5] = np.nan
        st = stats(cible.ravel(), w.ravel())
        if st:
            st["date"] = date
            st["decade"] = f"{d.year}-{d.month:02d}-D{dek}"
            res.append(st)
            m = np.isfinite(cible) & np.isfinite(w)
            paires_x.append(cible[m]); paires_y.append(w[m]); paires_date.append(np.full(m.sum(), d.month))
            print(date, "WaPOR", st["n"], "r", st["r"], "biais", st["biais"], "rmse", st["rmse"])
    if not res:
        return {}
    x = np.concatenate(paires_x); y = np.concatenate(paires_y); mo = np.concatenate(paires_date)
    xm = np.array([s["moy_sebal"] for s in res]); ym = np.array([s["moy_ref"] for s in res])
    # échantillon de paires pour la figure (densité)
    rng = np.random.default_rng(1)
    idx = rng.choice(len(x), size=min(20000, len(x)), replace=False)
    par_mois = {int(m_): stats(x[mo == m_], y[mo == m_]) for m_ in np.unique(mo)}
    return {"par_date": res, "pixels": stats(x, y), "moyennes_region": stats(xm, ym),
            "par_mois": par_mois,
            "r_median_par_date": round(float(np.median([s["r"] for s in res])), 3),
            "echantillon": {"sebal": np.round(x[idx], 2).tolist(), "wapor": np.round(y[idx], 2).tolist()}}


# ------------------------------------------------------------------ WorldCover
def worldcover(grid):
    f = os.path.join(S.CACHE60, "worldcover_60m.npy")
    if os.path.exists(f):
        return np.load(f)
    import planetary_computer as pc
    import pystac_client
    cat = pystac_client.Client.open(S.STAC, modifier=pc.sign_inplace)
    items = list(cat.search(collections=["esa-worldcover"], intersects=grid["geom_wgs"],
                            query={"esa_worldcover:product_version": {"eq": "2.0.0"}}).items())
    wc = np.zeros(grid["shape"], dtype=np.uint8)
    for it in items:
        dst = np.zeros(grid["shape"], dtype=np.uint8)
        with rasterio.open(it.assets["map"].href, OVERVIEW_LEVEL=1) as src:
            reproject(rasterio.band(src, 1), dst, dst_transform=grid["transform"], dst_crs=S.CFG["crs"],
                      src_nodata=0, dst_nodata=0, resampling=Resampling.mode)
        wc = np.where(wc == 0, dst, wc)
    np.save(f, wc)
    return wc


# ------------------------------------------------------------------ Parc
def zones_parc(grid):
    gj = json.load(open(os.path.join(ICI, "parc_marahoue.geojson"), encoding="utf-8"))
    from shapely.geometry import shape, mapping
    g = transform_geom("EPSG:4326", S.CFG["crs"], gj["features"][0]["geometry"])
    p = shape(g)
    parc = features.rasterize([(mapping(p), 1)], out_shape=grid["shape"],
                              transform=grid["transform"]).astype(bool)
    anneau = features.rasterize([(mapping(p.buffer(5000).difference(p)), 1)], out_shape=grid["shape"],
                                transform=grid["transform"]).astype(bool)
    anneau &= grid["masque"]
    reste = grid["masque"] & ~parc & ~anneau
    return {"parc": parc & grid["masque"], "anneau_5km": anneau, "reste": reste}, p.area / 1e6


def main():
    os.makedirs(SORTIE, exist_ok=True)
    grid = S.grille()
    scenes = json.load(open(os.path.join(S.CACHE, "scenes.json"), encoding="utf-8"))
    ok = sorted(d for d, v in scenes.items() if v.get("statut") == "ok")
    print(len(ok), "dates valides")
    out = {"genere": dt.datetime.now().strftime("%Y-%m-%d %H:%M"), "nb_dates_ok": len(ok)}

    # échantillonnage
    st = {"ok": 0, "écartée": 0, "erreur": 0}
    for v in scenes.values():
        st[v["statut"]] = st.get(v["statut"], 0) + 1
    out["statuts"] = st
    out["erreurs"] = {d: v["message"] for d, v in scenes.items() if v["statut"] == "erreur"}
    mois = {m: 0 for m in range(1, 13)}
    mois_tout = {m: 0 for m in range(1, 13)}
    for d, v in scenes.items():
        mois_tout[int(d[5:7])] += 1
        if v["statut"] == "ok":
            mois[int(d[5:7])] += 1
    out["dates_ok_par_mois"] = mois
    out["dates_trouvees_par_mois"] = mois_tout
    out["dates_ok_par_annee"] = {}
    for d in ok:
        out["dates_ok_par_annee"][d[:4]] = out["dates_ok_par_annee"].get(d[:4], 0) + 1

    # cohérence physique
    etrf = np.array([scenes[d]["et_moy"] / scenes[d]["eto"] for d in ok])
    out["et_sur_eto"] = {"med": round(float(np.median(etrf)), 3), "p10": round(float(np.percentile(etrf, 10)), 3),
                         "p90": round(float(np.percentile(etrf, 90)), 3)}
    anc = {k: [scenes[d]["ancrages"][k] for d in ok] for k in
           ("ts_froid", "ts_chaud", "dT_chaud", "rah_chaud", "ndvi_froid", "ndvi_chaud", "alb_chaud", "u200")}
    out["ancrages"] = {k: {"med": round(float(np.median(v)), 3), "min": round(float(np.min(v)), 3),
                           "max": round(float(np.max(v)), 3)} for k, v in anc.items()}
    out["contraste_ts"] = {"med": round(float(np.median(np.array(anc["ts_chaud"]) - np.array(anc["ts_froid"]))), 2)}
    tp = []
    for d in ok:
        tp.append(scenes[d]["meteo"]["ta"] + 273.15 - scenes[d]["ancrages"]["ts_froid"])
    out["ta_moins_ts_froid"] = {"med": round(float(np.median(tp)), 2), "min": round(float(min(tp)), 2),
                                "max": round(float(max(tp)), 2)}

    # pixel-level ET/ETo et parts de pixels au-delà de 1,2 ETo
    fr12, frneg = [], []
    for d in ok:
        et, *_ = charger60(d)
        v = et[np.isfinite(et)]
        fr12.append(float(np.mean(v > 1.2 * scenes[d]["eto"])))
        frneg.append(float(np.mean(v < 0.05)))
    out["part_pixels_et_sup_1_2_eto"] = {"med": round(float(np.median(fr12)), 4), "max": round(float(max(fr12)), 4)}
    out["part_pixels_et_nulle"] = {"med": round(float(np.median(frneg)), 4)}

    # WorldCover et parc
    wc = worldcover(grid)
    zones, aire_parc = zones_parc(grid)
    out["parc_km2"] = round(aire_parc, 1)
    wc_reg = wc[grid["masque"]]
    out["worldcover_parts"] = {CLASSES_WC.get(int(c), str(c)): round(float(np.mean(wc_reg == c)), 4)
                               for c in np.unique(wc_reg) if c in CLASSES_WC}
    out["worldcover_parts_parc"] = {CLASSES_WC.get(int(c), str(c)): round(float(np.mean(wc[zones["parc"]] == c)), 4)
                                    for c in np.unique(wc[zones["parc"]]) if c in CLASSES_WC}

    par_classe = {CLASSES_WC[c]: [] for c in CLASSES_WC}
    par_zone = {}
    seche = [d for d in ok if int(d[5:7]) in (11, 12, 1, 2, 3, 4)]
    for d in ok:
        et, nd, ef, ls = charger60(d)
        for c, nom in CLASSES_WC.items():
            m = (wc == c) & np.isfinite(et)
            if m.sum() > 500:
                par_classe[nom].append((d, float(np.nanmean(et[m])), float(np.nanmean(ef[m]))))
        s = S.saison(d) if d in seche else None
        rec = {"date": d, "saison": s}
        for z, m in zones.items():
            mm = m & np.isfinite(et)
            if mm.sum() > 0.2 * m.sum():
                rec[z] = {"et": round(float(np.nanmean(et[mm])), 3), "ndvi": round(float(np.nanmean(nd[mm])), 3),
                          "lst": round(float(np.nanmean(ls[mm])), 2), "clair": round(float(mm.sum() / m.sum()), 3)}
        par_zone[d] = rec
    out["et_par_classe"] = {k: {"n_dates": len(v), "et_med": round(float(np.median([x[1] for x in v])), 3),
                                "et_moy": round(float(np.mean([x[1] for x in v])), 3),
                                "ef_med": round(float(np.median([x[2] for x in v])), 3)}
                            for k, v in par_classe.items() if v}
    # même dates pour toutes les classes principales : écart arbres − cultures, arbres − savane
    def ecart(a, b):
        da = {x[0]: x[1] for x in par_classe[a]}; db = {x[0]: x[1] for x in par_classe[b]}
        com = sorted(set(da) & set(db))
        dif = np.array([da[d] - db[d] for d in com])
        return {"n": len(com), "med": round(float(np.median(dif)), 3), "moy": round(float(dif.mean()), 3),
                "part_positive": round(float(np.mean(dif > 0)), 3)} if com else None
    out["ecarts_classes"] = {"arbres_moins_cultures": ecart("Tree cover", "Cropland"),
                             "arbres_moins_herbacees": ecart("Tree cover", "Grassland"),
                             "cultures_moins_herbacees": ecart("Cropland", "Grassland")}
    out["par_zone_date"] = par_zone

    # parc : par saison sèche (médiane des dates où les trois zones sont vues)
    saisons = {}
    for d, rec in par_zone.items():
        if rec["saison"] and all(z in rec for z in zones):
            saisons.setdefault(rec["saison"], []).append(rec)
    out["parc_par_saison"] = {}
    for s, recs in sorted(saisons.items()):
        out["parc_par_saison"][s] = {"n": len(recs), **{
            z: {"et": round(float(np.median([r[z]["et"] for r in recs])), 3),
                "ndvi": round(float(np.median([r[z]["ndvi"] for r in recs])), 3)} for z in zones}}
    dif = [r["parc"]["et"] - r["reste"]["et"] for recs in saisons.values() for r in recs]
    dif_a = [r["parc"]["et"] - r["anneau_5km"]["et"] for recs in saisons.values() for r in recs]
    out["parc_ecart"] = {"parc_moins_reste": {"n": len(dif), "med": round(float(np.median(dif)), 3),
                                              "part_positive": round(float(np.mean(np.array(dif) > 0)), 3)},
                         "parc_moins_anneau": {"n": len(dif_a), "med": round(float(np.median(dif_a)), 3),
                                               "part_positive": round(float(np.mean(np.array(dif_a) > 0)), 3)}}
    # tendance de l'écart parc − anneau (pente de Sen par décennie) sur les saisons ≥ 2 dates
    ss = sorted(s for s, v in out["parc_par_saison"].items() if v["n"] >= 2)
    if len(ss) >= 5:
        y = np.array([out["parc_par_saison"][s]["parc"]["et"] - out["parc_par_saison"][s]["anneau_5km"]["et"] for s in ss])
        yn = np.array([out["parc_par_saison"][s]["parc"]["ndvi"] for s in ss])
        x = np.array(ss, dtype=float)
        pentes = [(y[j] - y[i]) / (x[j] - x[i]) for i in range(len(x)) for j in range(i + 1, len(x))]
        pentes_n = [(yn[j] - yn[i]) / (x[j] - x[i]) for i in range(len(x)) for j in range(i + 1, len(x))]
        out["parc_tendance"] = {"saisons": ss, "pente_ecart_et_decennie": round(float(np.median(pentes)) * 10, 3),
                                "pente_ndvi_parc_decennie": round(float(np.median(pentes_n)) * 10, 3)}

    # WaPOR
    out["wapor"] = comparer_wapor(grid, ok)
    json.dump(out, open(os.path.join(SORTIE, "validation_sebal.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("par_zone_date", "wapor")},
                     ensure_ascii=False, indent=1)[:4000])
    # résumé pour la page web
    if out["wapor"]:
        json.dump({"genere": out["genere"], "wapor": {k: out["wapor"][k] for k in
                   ("pixels", "moyennes_region", "r_median_par_date")}},
                  open(os.path.join(ICI, "..", "docs", "validation_resume.json"), "w", encoding="utf-8"),
                  ensure_ascii=False)
    w = out["wapor"]
    if w:
        print("WaPOR pixels", w["pixels"], "\nmoyennes", w["moyennes_region"])


if __name__ == "__main__":
    main()
