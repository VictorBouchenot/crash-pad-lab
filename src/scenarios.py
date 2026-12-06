"""Grille de scenarios : materiaux, empilements, postures, hauteurs, masses."""
import csv
import os

from .foam import load_materials, DATA, G
from .stack import Stack
from .fall import analyse

MASS = 70.0
K_FLOOR = 4.0e5   # N/m, plancher rigide (Sran et al. 2008 : 400 kN/m), en serie avec le corps
THETA = 0.0    # etalement de la charge: 0 = colonne droite (hypothese de Beurienne et al. 2025) ; variante 30 deg dans les figures
HEIGHTS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
MASSES = [50.0, 70.0, 90.0]


def load_postures():
    out = {}
    with open(os.path.join(DATA, "postures.csv"), newline="") as f:
        for r in csv.DictReader(f):
            out[r["id"]] = {"nom": r["nom"], "k": float(r["k_corps_N_par_m"]),
                            "contact": (float(r["a_contact_m"]), float(r["b_contact_m"])),
                            "xb": float(r["course_corps_max_m"]), "frac": float(r["fraction_masse"]),
                            "statut": r["statut"], "source": r["source"]}
    return out


def stacks_catalog(mats):
    m = mats
    return {
        "PU ouvert 10 cm": [(m["PU28O"], 0.10)],
        "PU ouvert 13 cm": [(m["PU28O"], 0.13)],
        "PU ouvert 20 cm": [(m["PU28O"], 0.20)],
        "PU ferme 13 cm": [(m["PU24F"], 0.13)],
        "2 pads PU ouvert 13+13 cm": [(m["PU28O"], 0.13), (m["PU28O"], 0.13)],
        "PU ferme 3 / PU ouvert 10 cm": [(m["PU24F"], 0.03), (m["PU28O"], 0.10)],
        "PU ouvert 10 / PU ferme 3 cm": [(m["PU28O"], 0.10), (m["PU24F"], 0.03)],
        "PE LD33 2 / PU ouvert 11 cm": [(m["XPE33"], 0.02), (m["PU28O"], 0.11)],
        "PU ouvert 11 / PE LD33 2 cm": [(m["PU28O"], 0.11), (m["XPE33"], 0.02)],
        "PE LD60 3 / PU ouvert 10 cm": [(m["XPE60"], 0.03), (m["PU28O"], 0.10)],
        "EVA 106 2 / PU ouvert 11 cm": [(m["EVA106"], 0.02), (m["PU28O"], 0.11)],
        "EVA 180 2 / PU ouvert 11 cm": [(m["EVA180"], 0.02), (m["PU28O"], 0.11)],
        "Polyuree 170 2 / PU ouvert 11 cm": [(m["PUA170"], 0.02), (m["PU28O"], 0.11)],
        "PU ferme 5 / PU ouvert 8 cm": [(m["PU24F"], 0.05), (m["PU28O"], 0.08)],
    }


def make_stack(layers, p, theta=THETA, **kw):
    k = 1.0 / (1.0 / p["k"] + 1.0 / K_FLOOR)
    return Stack(layers, p["contact"], k, p["xb"], theta_deg=theta, **kw)


def evaluate(layers, p, mass, h, theta=THETA, **kw):
    """Une simulation. layers=None : sol dur (corps seul)."""
    mats = None
    st = make_stack(layers if layers else [(_dummy(), 1e-9)], p, theta, **kw)
    r = analyse(st, mass * p["frac"], h, mass_ref=mass)
    if not layers:
        r["fond_atteint"] = False
    return r


_D = []
def _dummy():
    if not _D:
        _D.append(load_materials()["PU28O"])
    return _D[0]


def _flat(r):
    return {k: r[k] for k in r if k != "deformations_couches"}


def run_grid(mats=None, postures=None, mass=MASS, theta=THETA):
    mats = mats or load_materials()
    postures = postures or load_postures()
    cat = stacks_catalog(mats)
    rows = []
    for pid, p in postures.items():
        for name, layers in [("sol dur", None)] + list(cat.items()):
            for h in HEIGHTS:
                rows.append({"posture": pid, "empilement": name, "masse_kg": mass, **_flat(evaluate(layers, p, mass, h, theta))})
    return rows


def run_materials(mats=None, postures=None, thickness=0.10, posture="debout", mass=MASS, heights=(2.0, 3.0, 4.0), theta=THETA):
    mats = mats or load_materials()
    p = (postures or load_postures())[posture]
    rows = []
    for mid, mat in mats.items():
        for h in heights:
            rows.append({"materiau": mid, "nom": mat.nom, "epaisseur_m": thickness, "posture": posture, "masse_kg": mass,
                         **_flat(evaluate([(mat, thickness)], p, mass, h, theta))})
    return rows


def run_masses(mats=None, postures=None, theta=THETA):
    mats = mats or load_materials()
    postures = postures or load_postures()
    rows = []
    for pid in ("debout", "dos"):
        for m in MASSES:
            for name, layers in (("sol dur", None), ("PU ouvert 13 cm", [(mats["PU28O"], 0.13)])):
                for h in HEIGHTS:
                    rows.append({"posture": pid, "empilement": name, "masse_kg": m, **_flat(evaluate(layers, postures[pid], m, h, theta))})
    return rows
