# Évapotranspiration réelle (SEBAL) — Marahoué (Côte d'Ivoire)

Page web (après publication) : https://vamihermann17-pixel.github.io/sebal-marahoue/

Évapotranspiration réelle journalière (ET, mm/j) à 60 m, calculée par le modèle de bilan
d'énergie **SEBAL** à chaque passage Landsat 8/9 dégagé depuis avril 2013, sur le modèle des pages
SMADI et semis : un calcul planifié sur GitHub Actions (le 14 de chaque mois), une page statique sur
GitHub Pages, des résultats agrégés gardés dans le dépôt. **Aucun compte ni clé** : les images
Landsat viennent du Microsoft Planetary Computer et la météo de NASA POWER.

## Ce que montre la page
- La **dernière date Landsat** : ET moyenne de la région, rapport ET/ETo, fraction évaporative.
- Une **carte à 240 m** (moyenne des pixels de 60 m) : ET, fraction évaporative, NDVI ou LST des
  12 dernières dates ; ET médiane de chaque saison sèche (nov.–avr.) ou de toutes les saisons.
- La **série** des 126 dates retenues avec l'ETo FAO-56 du jour, les saisons sèches, le nombre de
  dates par mois, et la comparaison avec FAO WaPOR v3.

## Méthode (scripts/sebal_marahoue.py)
1. Recherche STAC des scènes Landsat 8/9 Collection 2 niveau 2 (chemin 197, lignes 055-056,
   nuages < 40 %) ; mosaïque des deux lignes sur une grille UTM 30N de 60 m.
2. Masque nuages/ombres (QA_PIXEL) ; date gardée si ≥ 30 % de la région est dégagée.
3. SEBAL : albédo (Liang, 2001), NDVI, SAVI, LAI, émissivité ; Rn avec Rs de ciel clair
   (τ = 0,75 + 2·10⁻⁵ z) ; G ; H calé par un pixel froid (NDVI ≥ p95, Ts ≤ p20 de ce groupe ;
   H = 0) et un pixel chaud (NDVI ≤ p10, Ts ≥ p80 ; LE = 0), correction de stabilité
   (Monin-Obukhov, 12 itérations) ; date rejetée si l'écart Ts chaud − froid < 6 K (brume).
4. ET24 = 86 400 × EF × Rn24 / λ, avec Rn24 = (1 − α) Rs24 − 110 τ24 (Bastiaanssen, 2000).
5. Sorties : `docs/sebal_marahoue.json` (page), `docs/serie_sebal_marahoue.csv` (une ligne par
   date), `scripts/cache_sebal/` (agrégats 240 m et météo, dans le dépôt). Les produits à 60 m
   restent sur le PC (`scripts/cache_sebal_60m/`, hors dépôt, ≈ 1 Go).

Paramètres : bloc `CFG` en tête du script. Pour une autre zone : remplacer
`scripts/marahoue.geojson` (un polygone EPSG:4326) et, si besoin, le point météo `LAT0, LON0`
et le chemin Landsat (filtre STAC).

Application Earth Engine équivalente (ERA5-Land, 30 m) : `scripts/sebal_gee_app.js` — **non testée
dans le Code Editor** au moment de sa rédaction.

## Lancer sur un PC
```
python -m pip install -r requirements.txt
cd scripts
python sebal_marahoue.py          # premier calcul : ≈ 2 h 30 (150 dates)
python validation_sebal.py        # WaPOR v3, WorldCover, parc national
python sensibilite_sebal.py       # sensibilité (10 dates)
```
Puis ouvrir la page via un petit serveur : `python -m http.server -d docs`.

## Publication
`publier.ps1` (après avoir créé le dépôt vide `sebal-marahoue` sur GitHub), puis
**Settings → Pages → Source : GitHub Actions** et **Actions → Mise à jour de l'ET SEBAL → Run
workflow**. Aucun secret à configurer.

## Validation
Voir [VALIDATION.md](VALIDATION.md).

## Limites
Presque aucune image de juin à septembre (nuages) : pas de bilan annuel. Météo d'un seul point
NASA POWER. Pas de mesure de flux au sol : la comparaison avec WaPOR v3 est une inter-comparaison
de modèles. NASA POWER publie le rayonnement avec plusieurs semaines de retard : les dates
récentes sont traitées aux passages suivants.

## Sources
USGS Landsat 8/9 C2 L2 (Microsoft Planetary Computer) ; NASA POWER ; FAO WaPOR v3 ; ESA WorldCover
v200 ; limites geoBoundaries ; Parc national de la Marahoué : © contributeurs OpenStreetMap (ODbL).
Bastiaanssen W.G.M. et al. (1998), J. Hydrol. 212–213, 198–212 ; Allen R.G. et al. (2007),
J. Irrig. Drain. Eng. 133, 380–394.
