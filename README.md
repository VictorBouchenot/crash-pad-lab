# crash-pad-lab

**Comment quelques centimètres de mousse peuvent-ils réduire la force subie par un grimpeur qui tombe ?**

Simulateur Python (intégration RK4 écrite à la main) de la chute d'un grimpeur sur un crash pad : 17 mousses (mesures publiées et fiches techniques), empilements multicouches, 6 façons de tomber, 10 hauteurs de 0,5 à 5 m, 3 masses. Chaque paramètre a sa source, et le modèle est comparé à une mesure publiée.

[Animation de l'impact (mp4, ralenti x60)](figures/chute.mp4)

![Postures](figures/2_postures_3m.png)
![Hauteurs](figures/3_hauteurs.png)
![Matériaux](figures/4_materiaux_10cm.png)

## La physique en une formule

L'énergie de la chute, m·g·(h + d), doit être absorbée sur une distance d (mousse + déformation du corps) :

**F_moy ≈ m·g·(h + d) / d**

Plus d est grand, plus la force moyenne baisse. Le pic dépend ensuite de la loi de la mousse (élastique, plateau, densification), de l'aire de contact et du corps.

## Ce que montre la simulation (70 kg, pad PU ouvert 13 cm, pic en × poids du corps)

| Chute | Sol dur 1 m | Pad 1 m | Sol dur 3 m | Pad 3 m |
|---|---|---|---|---|
| Debout | 5,3 | 4,7 | 24,5 | 20,7 |
| Roulé | 5,0 | 5,0 | 13,3 | 8,2 |
| Assis (arrière) | 10,6 | 10,1 | 20,6 | 12,6 |
| Dos (hypothèse) | 59 | 22 | 107 | 28 |
| À plat (hypothèse) | 62 | 50 | 108 | 56 |

- Debout et de faible hauteur, le pad change peu : les jambes absorbent déjà l'énergie.
- Plus on tombe de haut, plus la posture compte : rouler divise le pic par environ 1,8 sur sol dur à 3 m, et le pad le fait encore baisser.
- Quand le corps freine mal (dos, assis), le pad apporte le plus. Ces deux cas sont les moins bien sourcés pour le dos et à plat.
- Dans une enquête sur 245 chutes ayant causé une blessure en bloc (Beurienne et al., 2025), 73 % des réceptions se font sur les pieds, 6 % dos ou ventre contre le pad, 5 % sur les fesses : les postures où le pad compte le plus sont aussi les plus rares.
- **L'aire de contact a un effet en U** (figure 7) : à 3 m, le pic vaut 20,7 / 17,5 / 12,0 / 11,5 / 14,7 / 23,7 / 24,1 × le poids pour 0,023 / 0,035 / 0,05 / 0,07 / 0,1 / 0,2 / 0,4 m². Petite aire : la mousse est écrasée jusqu'au fond. Grande aire : la force de plateau σ·A devient plus grande que la force que le corps peut absorber, et le pad se comporte comme un sol rigide.
- **L'ordre des couches** compte seulement si la charge s'étale dans la mousse (angle de 30°, figure 6) : à 3 m, une couche ferme fine dessus donne environ 10,8 contre 16 en dessous.
- Au dessus de 2 m, le pic est surtout fixé par la course maximale du corps : les résultats y sont très sensibles à ce paramètre.

## Validation

Chute assise sur 4,5 / 7,5 / 10,5 cm de mousse EVA (Sran & Robinovitch, Spine 2008) : atténuation mesurée du pic de 15 / 21 / 25 %, sol rigide 6027 N (modèle : 6261 N). Le modèle donne des atténuations du même ordre (par exemple 19 / 27 / 33 % pour un contact de 0,2 m de côté, 11 / 17 / 22 % pour 0,3 m), mais l'aire de contact de l'étude n'est pas connue : on obtient une fourchette, pas un accord exact (figure 8, `results_validation.csv`). Avec une EVA rigide (EVA 80), le modèle prévoit seulement 1 à 2 %.

![Validation](figures/8_validation.png)

## Modèle

- **Mousse** : loi en 3 régimes (élastique, plateau, densification), soit par paramètres (E, plateau, densification), soit par points de contrainte-déformation d'une fiche technique. Déformation de densification : ε_D = 1 − 1,4·ρ/ρ_solide (Gibson & Ashby). Facteur de vitesse 1,6 sur le plateau (Nature Communications 2025).
- **Empilement** : couches en série, avec un sol de raideur 4e5 N/m, une aire de contact a × b et un angle d'étalement θ de la charge dans l'épaisseur (`src/stack.py`).
- **Corps** : ressort de raideur k avec une course maximale puis une butée, par posture (`data/postures.csv`).
- **Chute** : bilan d'énergie m·g·(h+x) = W(x), vérifié par l'intégration RK4 (`src/fall.py`, `tests/`, 23 tests).

## Sources des paramètres

Détail ligne par ligne : `data/materials.csv` et `data/postures.csv`.

| Donnée | Source |
|---|---|
| EVA 80 à 180 kg/m³ : E, plateau, densification | Chen et al., Polymers 16(1):34, 2023. https://doi.org/10.3390/polym16010034 |
| Polyurée, TPU, EVA 220 : E, plateau | Ramirez & Gupta, 2018. https://arxiv.org/abs/1810.03705 |
| Mousses PU de crash pad (28 et 24 kg/m³) : contrainte transmise, aire des pieds 0,231 × 0,10 m | Beurienne et al., Multidisciplinary Biomechanics Journal, 2025. https://doi.org/10.46298/mbj.14560 |
| Plastazote LD24, LD33, LD45, LD60 et Evazote EV50 : contrainte à 25 et 50 % (ISO 7214) | Fiches Zotefoams (PIS-A004, A013, A016, A037) et LD33 https://www.foamparts.com/wp-content/uploads/2018/10/ld33.pdf ; les autres sous https://www.zotefoams.com/wp-content/uploads/2025/03/ |
| Raideur debout : pic de force = 0,49·√h(cm) + 0,37 poids | Niu et al., BioMed Res Int 2014. https://pmc.ncbi.nlm.nih.gov/articles/PMC4160626/ |
| Raideur selon la posture (temps de réception) | Dai et al., J Hum Kinet 72:15-28, 2020. https://doi.org/10.2478/hukin-2019-0123 |
| Chute assise : raideur 180,5 kN/m, fraction de masse 0,295, mesures sur mousse | Sran & Robinovitch, Spine 2008. https://pubmed.ncbi.nlm.nih.gov/18670338/ ; Sran et al. https://pmc.ncbi.nlm.nih.gov/articles/PMC3438202/ |
| Facteur de vitesse du plateau | Nature Communications 2025. https://www.nature.com/articles/s41467-025-60300-8 |
| Housse et air piégé (non modélisés) | Beurienne et al., Results in Engineering, 2025. https://doi.org/10.1016/j.rineng.2025.107218 |
| Fréquence des postures de réception (enquête sur 245 blessés) | Beurienne et al., Front. Sports Act. Living 7:1609133, 2025. https://doi.org/10.3389/fspor.2025.1609133 |

## Hypothèses et limites

- Les pads PU sont **calibrés** sur la contrainte transmise publiée : calibrés, pas validés. Les autres mousses sont des mesures d'échantillons ou de fiches, souvent plus denses que celles d'un pad.
- Raideur debout calibrée sur 5,9 × le poids à 128 cm (contrôle à 182 cm : 6,8 contre 7,0 avec la formule publiée).
- Sans source trouvée : raideur du corps et aire de contact pour les chutes à plat et sur le dos, course maximale des jambes, butée du corps, angle d'étalement.
- Modèle 1D, sans housse ni air piégé, un seul impact. Les forces sont des ordres de grandeur, pas des seuils de blessure.

## Lancer

```
pip install numpy matplotlib pytest
PYTHONPATH=. python make_figures.py
PYTHONPATH=. python animate.py   # nécessite ffmpeg
pytest
```
