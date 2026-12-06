"""Comparaison avec une mesure publiee : chute arriere sur le siege sur mousse EVA de 4.5, 7.5 et 10.5 cm.

Sran & Robinovitch, Spine 2008;33(17):1856-62 (https://pubmed.ncbi.nlm.nih.gov/18670338/) : 11 hommes lachent d'une inclinaison
de 15 degres ; pic de force verticale 5099, 4788, 4544 N (mousse EVA 4.5, 7.5, 10.5 cm), 6027 N estime sur sol rigide.
Vitesse d'impact 3.5 m/s (Sran et al., modele, https://pmc.ncbi.nlm.nih.gov/articles/PMC3438202/), masse moyenne 80.7 kg.
La densite de l'EVA utilisee n'est pas donnee : on encadre avec plusieurs mousses de nos donnees. Aire de contact : hypothese.
"""
import csv
from src.scenarios import load_materials, load_postures, evaluate

MEASURED = {0.045: 5099.0, 0.075: 4788.0, 0.105: 4544.0}
BARE = 6027.0


def run(theta=0.0, side=0.30):
    mats, post = load_materials(), load_postures()
    p = dict(post["seant"], contact=(side, side))
    h = 3.5 ** 2 / (2 * 9.81)
    m = 80.7
    bare = evaluate(None, p, m, h, theta)["pic_N"]
    rows = [{"cas": "sol rigide", "epaisseur_cm": 0, "mesure_N": BARE, "modele_N": round(bare), "att_mesure_pct": 0, "att_modele_pct": 0}]
    for mid in ("EVA80", "XPE24", "XPE33", "EVZ50"):
        for t, meas in MEASURED.items():
            f = evaluate([(mats[mid], t)], p, m, h, theta)["pic_N"]
            rows.append({"cas": mid, "epaisseur_cm": round(t * 100, 1), "mesure_N": meas, "modele_N": round(f),
                         "att_mesure_pct": round(100 * (1 - meas / BARE)), "att_modele_pct": round(100 * (1 - f / bare))})
    return rows


if __name__ == "__main__":
    rows = run()
    with open("results_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)
