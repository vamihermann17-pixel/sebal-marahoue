# Validation de l'ET SEBAL — Marahoué (calcul du 2 décembre 2026)

Scripts : `scripts/validation_sebal.py` (→ `validation/validation_sebal.json`) et
`scripts/sensibilite_sebal.py` (→ `validation/sensibilite_sebal.json`). Aucune mesure de flux
(tour à covariance turbulente, lysimètre) n'existe dans la région : on juge la cohérence physique,
la stabilité, les contrastes attendus et l'accord avec un autre produit, pas l'exactitude absolue.

## 1. Images disponibles (avril 2013 – octobre 2026)
- 150 dates Landsat 8/9 (chemin 197) avec au moins une ligne < 40 % de nuages ; 126 retenues,
  19 écartées (< 30 % de la région dégagée), 3 rejetées pour contraste thermique < 6 K (brume),
  1 illisible dans l'archive (2022-04-01), 1 en attente du rayonnement NASA POWER (2026-10-29).
- 107 dates (85 %) de novembre à avril ; **aucune en juillet-août**, une en juin, une en septembre.
  → Pas de bilan annuel possible avec Landsat dans ce climat.

## 2. Cohérence physique
| Indicateur | Valeur (médiane ; extrêmes) |
|---|---|
| Ts pixel froid | 29,8 °C (25,2–35,1) ; NDVI 0,81 |
| Ts pixel chaud | 41,2 °C (33,8–53,1) ; NDVI 0,39 ; albédo 0,16 |
| Écart Ts chaud − froid | 11,4 K (6,4–20,1) |
| Air − Ts froid | +1,6 K (−6,5 à +3,9) |
| ET régionale | 3,40 mm/j en moyenne (2,43–4,40) |
| ET / ETo (FAO-56) | 0,79 (p10 0,63 ; p90 0,91) ; mini en février (0,67) |
| Pixels ET > 1,2 ETo | 0,6 % par date (max 11 %) |

## 3. Sensibilité (10 dates, 2013–2026)
Écart moyen de l'ET régionale par rapport au réglage de base :
percentiles du pixel chaud ±2,6 à ±3,8 % ; du pixel froid −2,0 à +1,5 % ; vent ±30 % : +2,5/−1,8 % ;
rayonnement instantané ±10 % ou « tous ciels » POWER : < 0,2 % ; température de l'air −2 K : −0,9 %,
+2 K : +3,1 % (jusqu'à +10,8 % sur une date, via le filtre « Ts > Ta − 4 K » du pixel froid).

## 4. Contrastes attendus
- ET médiane par classe WorldCover : arbres 3,60 ; arbustes 3,15 ; herbacées 2,75 ; « cultures »
  (0,2 % de la région) 1,87 ; bâti 1,62 ; eau 5,02 mm/j. Arbres > herbacées sur 126/126 dates.
- Parc national (partie dans la région, 735 km²) : ET > anneau 0–5 km sur 96 % des dates de
  saison sèche (+0,27 mm/j médian) ; ≈ égale au reste de la région (qui inclut les forêts du sud-est).

## 5. Comparaison avec FAO WaPOR v3 (AETI décadaire, 300 m, 2018–2026, 91 dates)
| | n | r | Biais (mm/j) | RMSD (mm/j) |
|---|---|---|---|---|
| Pixels 300 m, toutes dates | 5,4 M | 0,46 | +0,05 | 0,90 |
| Moyennes régionales par date | 91 | 0,21 | −0,01 | 0,47 |
Corrélation spatiale par date : médiane 0,52 (p10 0,24 ; p90 0,77) ; meilleure en janvier (0,65),
faible en avril, septembre, octobre. Lecture : bon accord sur la moyenne et la géographie.
En mm/j, les moyennes régionales varient peu ensemble d'une date à l'autre (r = 0,21), surtout à
cause des écarts d'ETo entre les deux produits : rapportées à l'ETo du jour (ET/ETo), elles
suivent la même dynamique (r = 0,63 ; 0,78 pour SEBAL et 0,79 pour WaPOR en moyenne).

## 6. Ce qui reste à faire
Une tour de flux (ou une campagne de scintillométrie) en savane guinéenne, implantée d'après les
cartes de saison sèche, permettrait une vraie validation.
