"""
Sensibilité de l'ET SEBAL aux réglages du calage automatique et à la météo (Marahoué).

Sur 10 dates réparties dans la série (statut « ok »), les bandes Landsat sont relues une fois
et SEBAL est relancé pour chaque variante :
  - percentiles des pixels d'ancrage (NDVI et Ts, froid et chaud) ;
  - vent (± 30 %), rayonnement instantané (± 10 %), température de l'air (± 2 K) ;
  - rugosité (formule SAVI vs zom = 0,018 LAI de METRIC, bornée à 0,005 m).
Sortie : validation/sensibilite_sebal.json — écart relatif de l'ET moyenne de la région et
écart quadratique moyen pixel à pixel par rapport au réglage de base.
"""
import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sebal_marahoue as S  # noqa: E402

VARIANTES = {
    "base": {},
    "froid_ndvi_p90": {"cfg": {"froid_ndvi_pct": 90}},
    "froid_ndvi_p98": {"cfg": {"froid_ndvi_pct": 98}},
    "froid_ts_p10": {"cfg": {"froid_ts_pct": 10}},
    "froid_ts_p30": {"cfg": {"froid_ts_pct": 30}},
    "chaud_ndvi_p5": {"cfg": {"chaud_ndvi_pct": 5}},
    "chaud_ndvi_p20": {"cfg": {"chaud_ndvi_pct": 20}},
    "chaud_ts_p70": {"cfg": {"chaud_ts_pct": 70}},
    "chaud_ts_p90": {"cfg": {"chaud_ts_pct": 90}},
    "vent_-30%": {"met": {"u2": 0.7}},
    "vent_+30%": {"met": {"u2": 1.3}},
    "rs_inst_-10%": {"met_set": {"rs_facteur": 0.9}},
    "rs_inst_+10%": {"met_set": {"rs_facteur": 1.1}},
    "rs_inst_power": {"met_set": {"rs_mesure": True}},
    "ta_-2K": {"met_add": {"ta": -2}},
    "ta_+2K": {"met_add": {"ta": 2}},
}


def main():
    grid = S.grille()
    jour = S.meteo_journaliere()
    scenes = json.load(open(os.path.join(S.CACHE, "scenes.json"), encoding="utf-8"))
    ok = sorted(d for d, v in scenes.items() if v.get("statut") == "ok")
    choix = [ok[int(i)] for i in np.linspace(0, len(ok) - 1, 10)]
    dates = S.chercher_scenes(grid["geom_wgs"])
    cfg0 = copy.deepcopy(S.CFG)
    res = {k: {"rel_moy": [], "rmsd": []} for k in VARIANTES}
    for date in choix:
        items = dates[date]
        quand = items[0].datetime.replace(tzinfo=None)
        b = S.lire_date(items, grid)
        qa = b["QA"]
        nuage = ((qa & 0b11110) > 0) | (((qa >> 8) & 3) == 3)
        valide = grid["masque"] & (qa > 0) & ~nuage & (b["ST"] > 0) & (b["B4"] > 0) & (b["B5"] > 0)
        met0 = S.meteo_scene(date, quand.hour + quand.minute / 60, jour)
        base = None
        for nom, v in VARIANTES.items():
            S.CFG.clear(); S.CFG.update(copy.deepcopy(cfg0)); S.CFG.update(v.get("cfg", {}))
            met = dict(met0)
            for k, f in v.get("met", {}).items():
                met[k] = met[k] * f
            met.update(v.get("met_set", {}))
            for k, a in v.get("met_add", {}).items():
                met[k] = met[k] + a
            try:
                p, _ = S.sebal(b, met, quand, valide)
            except Exception as e:
                print(date, nom, "échec", e)
                continue
            et = p["et24"]
            if nom == "base":
                base = et
            m = np.isfinite(et) & np.isfinite(base)
            res[nom]["rel_moy"].append(float(np.nanmean(et[m]) / np.nanmean(base[m]) - 1))
            res[nom]["rmsd"].append(float(np.sqrt(np.nanmean((et[m] - base[m]) ** 2))))
        print(date, {k: round(v["rel_moy"][-1] * 100, 1) for k, v in res.items() if v["rel_moy"]})
    S.CFG.clear(); S.CFG.update(cfg0)
    out = {"dates": choix, "variantes": {k: {
        "ecart_rel_moy_pct": round(float(np.mean(v["rel_moy"])) * 100, 2),
        "ecart_rel_abs_max_pct": round(float(np.max(np.abs(v["rel_moy"]))) * 100, 2),
        "rmsd_mm_j": round(float(np.mean(v["rmsd"])), 3), "n": len(v["rel_moy"])}
        for k, v in res.items() if v["rel_moy"]}}
    os.makedirs(os.path.join(S.ICI, "..", "validation"), exist_ok=True)
    json.dump(out, open(os.path.join(S.ICI, "..", "validation", "sensibilite_sebal.json"), "w",
                        encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps(out["variantes"], ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
