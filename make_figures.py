import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from src.foam import load_materials
from src.scenarios import (run_grid, run_materials, run_masses, load_postures, stacks_catalog, evaluate, HEIGHTS, MASS, MASSES)
import validation

plt.rcParams.update({"font.size": 15, "axes.grid": True, "grid.alpha": .3})
mats, post = load_materials(), load_postures()
grid, mrows, masses = run_grid(mats, post), run_materials(mats, post), run_masses(mats, post)
PN = {"debout": "debout", "jambes_raides": "jambes\nraides", "roule": "roulé", "seant": "assis\n(arrière)", "plat": "à plat*", "dos": "dos*"}


def save(rows, name):
    with open(name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


save(grid, "results_grille.csv"); save(mrows, "results_materiaux.csv"); save(masses, "results_masses.csv")
save(validation.run(), "results_validation.csv")


def get(posture, stack, h, key="pic_BW"):
    return next(r[key] for r in grid if r["posture"] == posture and r["empilement"] == stack and r["hauteur_m"] == h)


def out(fig, name):
    fig.tight_layout(); fig.savefig(f"figures/{name}.png", dpi=130); plt.close(fig)


# 1. lois
fig, ax = plt.subplots(figsize=(9, 6.5))
eps = np.linspace(0, 0.95, 400)
for mid in ("EVA80", "EVA180", "PUA170", "PU28O", "PU24F", "XPE33", "XPE60", "EVZ50"):
    m = mats[mid]; ax.plot(eps, [m.stress(e) / 1e3 for e in eps], label=m.nom.replace(" (housse)", "").replace("PU crash pad cellules", "PU pad"), lw=2.5)
ax.set_ylim(0, 600); ax.set_xlabel("Déformation"); ax.set_ylabel("Contrainte (kPa)")
ax.set_title("Lois des mousses (sources: README)"); ax.legend(fontsize=10.5, ncol=2)
out(fig, "1_lois_mousses")

# 2. postures a 3 m
names = ["sol dur", "PU ouvert 13 cm", "PU ouvert 20 cm", "PU ferme 3 / PU ouvert 10 cm"]
fig, ax = plt.subplots(figsize=(10, 6.5)); w = 0.2; pids = list(post)
for i, n in enumerate(names):
    ax.bar(np.arange(len(pids)) + (i - 1.5) * w, [get(p, n, 3.0) for p in pids], w, label=n)
ax.set_xticks(range(len(pids))); ax.set_xticklabels([PN[p] for p in pids], fontsize=13)
ax.set_ylabel("Pic de force (× poids du corps)"); ax.set_title("Chute de 3 m, 70 kg, par posture\n(* = hypothèses sans source)", fontsize=14); ax.legend(fontsize=11)
out(fig, "2_postures_3m")

# 3. hauteurs, debout
fig, axs = plt.subplots(1, 2, figsize=(13, 6), sharey=False)
for ax, post_id, ttl in ((axs[0], "debout", "Réception debout"), (axs[1], "roule", "Réception roulée")):
    for n in ["sol dur", "PU ouvert 10 cm", "PU ouvert 20 cm", "2 pads PU ouvert 13+13 cm"]:
        ax.plot(HEIGHTS, [get(post_id, n, h) for h in HEIGHTS], "--o" if n == "sol dur" else "-o", lw=2.5, ms=6, label=n)
    ax.set_xlabel("Hauteur de chute (m)"); ax.set_title(ttl, fontsize=14)
axs[0].set_ylabel("Pic de force (× poids du corps)"); axs[0].legend(fontsize=10)
out(fig, "3_hauteurs")

# 4. materiaux
rows = sorted([r for r in mrows if r["hauteur_m"] == 3.0], key=lambda r: r["pic_BW"])
fig, ax = plt.subplots(figsize=(10, 8.5))
lab = lambda r: r["nom"].replace(" (housse)", "").replace("PU crash pad ", "PU pad ").replace(" (PE reticule)", "")
ax.barh([lab(r) for r in rows], [r["pic_BW"] for r in rows], color=["tab:red" if r["fond_atteint"] else "tab:blue" for r in rows])
ax.set_xlabel("Pic de force (× poids du corps)"); ax.set_title("10 cm de chaque mousse, chute de 3 m, debout\n(rouge = mousse en fin de course)", fontsize=14)
out(fig, "4_materiaux_10cm")

# 5. empilements
cat = list(stacks_catalog(mats))
fig, axs = plt.subplots(1, 2, figsize=(14, 8), sharey=True)
for ax, (pid, h, ttl) in zip(axs, (("debout", 4.0, "Debout, 4 m"), ("roule", 4.0, "Roulé, 4 m"))):
    vals = [get(pid, n, h) for n in cat]
    order = np.argsort(vals)
    ax.barh([cat[i] for i in order], [vals[i] for i in order], color="tab:blue"); ax.set_title(ttl, fontsize=14)
    ax.set_xlabel("Pic (× poids)")
out(fig, "5_empilements")

# 6. ordre des couches (variante avec etalement de la charge)
pairs = [("PU ferme 3 / PU ouvert 10 cm", "PU ouvert 10 / PU ferme 3 cm", "mousse ferme 3 cm"), ("PE LD33 2 / PU ouvert 11 cm", "PU ouvert 11 / PE LD33 2 cm", "PE LD33 2 cm")]
cats = stacks_catalog(mats)
fig, axs = plt.subplots(1, 2, figsize=(13, 6.5), sharey=True)
for ax, (top, bot, nm) in zip(axs, pairs):
    xs = np.arange(3); w = 0.2
    for j, (stk, th, lab) in enumerate(((top, 0.0, "fine dessus, colonne droite"), (bot, 0.0, "fine dessous, colonne droite"),
                                        (top, 30.0, "fine dessus, étalement 30°"), (bot, 30.0, "fine dessous, étalement 30°"))):
        ax.bar(xs + (j - 1.5) * w, [evaluate(cats[stk], post["debout"], MASS, h, th)["pic_BW"] for h in (3.0, 4.0, 5.0)], w, label=lab)
    ax.set_xticks(xs); ax.set_xticklabels(["3 m", "4 m", "5 m"]); ax.set_title(f"{nm} + PU ouvert", fontsize=13)
axs[0].set_ylabel("Pic (× poids), debout"); axs[0].legend(fontsize=9.5)
out(fig, "6_ordre_couches")

# 7. sensibilites
p = post["debout"]; fig, axs = plt.subplots(2, 2, figsize=(13, 10))
areas = [0.0231, 0.035, 0.05, 0.07, 0.1, 0.2, 0.4]
for th in (0, 30):
    axs[0, 0].plot(areas, [evaluate(cats["PU ouvert 13 cm"], dict(p, contact=(a ** .5, a ** .5)), MASS, 3.0, th)["pic_BW"] for a in areas], "o-", lw=2.5, label=f"étalement {th}°")
axs[0, 0].set_xlabel("Aire de contact (m²)"); axs[0, 0].set_ylabel("Pic (× poids)"); axs[0, 0].set_title("Aire de contact (pad 13 cm, 3 m)", fontsize=13); axs[0, 0].legend(fontsize=11)
xbs = [0.5, 0.65, 0.8, 1.0, 1.2]
axs[0, 1].plot(xbs, [evaluate(cats["PU ouvert 13 cm"], dict(p, xb=x), MASS, 3.0)["pic_BW"] for x in xbs], "o-", lw=2.5)
axs[0, 1].set_xlabel("Course max. des jambes (m)"); axs[0, 1].set_title("Course du corps", fontsize=13)
rfs = [1.0, 1.3, 1.6, 2.0]
for n in ("PU ouvert 13 cm", "PU ouvert 20 cm"):
    axs[1, 0].plot(rfs, [evaluate(cats[n], p, MASS, 3.0, rate_factor=r)["pic_BW"] for r in rfs], "o-", lw=2.5, label=n)
axs[1, 0].set_xlabel("Facteur de vitesse sur la contrainte"); axs[1, 0].set_ylabel("Pic (× poids)"); axs[1, 0].set_title("Effet de la vitesse de déformation", fontsize=13); axs[1, 0].legend(fontsize=11)
for m in MASSES:
    axs[1, 1].plot(HEIGHTS, [next(r["pic_N"] for r in masses if r["posture"] == "debout" and r["empilement"] == "PU ouvert 13 cm" and r["masse_kg"] == m and r["hauteur_m"] == h) / 1e3 for h in HEIGHTS], "o-", lw=2.5, label=f"{int(m)} kg")
axs[1, 1].set_xlabel("Hauteur (m)"); axs[1, 1].set_ylabel("Pic (kN)"); axs[1, 1].set_title("Masse du grimpeur (pad 13 cm)", fontsize=13); axs[1, 1].legend(fontsize=11)
fig.suptitle("Sensibilité aux hypothèses (posture debout)", fontsize=15)
out(fig, "7_sensibilite")

# 8. validation
vr = validation.run()
fig, ax = plt.subplots(figsize=(9, 6.5))
th = [4.5, 7.5, 10.5]
ax.plot(th, [round(100 * (1 - m / validation.BARE)) for m in validation.MEASURED.values()], "ks-", lw=3, ms=10, label="mesure (Sran 2008)")
for cas, col in (("EVZ50", "tab:blue"), ("XPE24", "tab:orange"), ("XPE33", "tab:green"), ("EVA80", "tab:red")):
    ax.plot(th, [r["att_modele_pct"] for r in vr if r["cas"] == cas], "o--", lw=2, color=col, label=f"modèle {cas}")
for side, ls in ((0.2, ":"), (0.4, ":")):
    ax.plot(th, [r["att_modele_pct"] for r in validation.run(0.0, side) if r["cas"] == "EVZ50"], ls, color="tab:purple", lw=2, label=f"EVZ50, contact {side*side:.2f} m²")
ax.set_xlabel("Épaisseur de mousse EVA (cm)"); ax.set_ylabel("Réduction du pic de force (%)")
ax.set_title("Chute arrière sur le siège : modèle contre mesure", fontsize=14); ax.legend(fontsize=9.5)
out(fig, "8_validation")
print("ok")
