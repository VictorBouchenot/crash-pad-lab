"""Loi contrainte-deformation d'une mousse (compression uniaxiale, quasi-statique).

3 regimes : elastique (pente E) jusqu'a eps_y = sigma_pl / E, plateau legerement
croissant jusqu'a eps_D (densification), puis croissance exponentielle.
Les parametres E, sigma_pl, eps_D viennent de data/materials.csv (avec leur source).
Regularisation numerique (hypotheses) : pente du plateau ALPHA, raideur de densification R_DENS.
"""
import csv
import math
import os

import numpy as np

G = 9.81
ALPHA = 0.5     # croissance relative du plateau avec la deformation (hypothese, rend la loi inversible)
R_DENS = 14.0   # raideur exponentielle de la densification (hypothese)
EPS_MAX = 0.98
DATA = os.path.join(os.path.dirname(__file__), "..", "data")

W_REF = 3.7e4   # J/m3, energie a absorber dans Beurienne et al. 2025


class Material:
    """Mousse : courbe sigma(eps) tabulee sur une grille fine.

    Deux facons de la definir :
    - Material(id, nom, sigma_pl, E, eps_D)      : 3 regimes parametriques (articles)
    - Material.from_points(..., points, eps_D)   : points (eps, sigma) d'une fiche technique,
      prolonges par la pente du dernier segment jusqu'a eps_D, puis densification exponentielle.
    """

    def __init__(self, id, nom, sigma_pl, E, eps_D, densite=None, statut="", source="", points=None):
        self.id, self.nom, self.densite, self.statut, self.source = id, nom, densite, statut, source
        self.eps_D = eps_D
        self._eps = np.linspace(0.0, EPS_MAX, 4000)
        if points is None:
            self.sigma_pl, self.E = sigma_pl, E
            self.eps_y = sigma_pl / E
            self._sig = np.array([self._param_stress(e) for e in self._eps])
        else:
            pts = [(0.0, 0.0)] + list(points)
            pe, ps = zip(*pts)
            slope = (ps[-1] - ps[-2]) / (pe[-1] - pe[-2])
            s_d = ps[-1] + slope * max(0.0, eps_D - pe[-1])
            sig = []
            for e in self._eps:
                if e <= pe[-1]:
                    sig.append(float(np.interp(e, pe, ps)))
                elif e <= eps_D:
                    sig.append(ps[-1] + slope * (e - pe[-1]))
                else:
                    sig.append(s_d * math.exp(R_DENS * (e - eps_D)))
            self._sig = np.array(sig)
            self.E = ps[1] / pe[1]
            self.sigma_pl = float(np.interp(0.25, pe, ps))   # contrainte a 25 % de deformation
            self.eps_y = pe[1]

    @classmethod
    def from_points(cls, id, nom, points, eps_D, densite=None, statut="", source=""):
        return cls(id, nom, None, None, eps_D, densite, statut, source, points=points)

    def _param_stress(self, eps):
        if eps <= 0.0:
            return 0.0
        if eps < self.eps_y:
            return self.E * eps
        if eps < self.eps_D:
            return self.sigma_pl * (1.0 + ALPHA * (eps - self.eps_y))
        s_d = self.sigma_pl * (1.0 + ALPHA * (self.eps_D - self.eps_y))
        return s_d * math.exp(R_DENS * (eps - self.eps_D))

    def stress(self, eps):
        if eps <= 0.0:
            return 0.0
        return float(np.interp(eps, self._eps, self._sig))

    def strain_for_stress(self, sigma):
        """Inverse de stress() (la loi est strictement croissante)."""
        return np.interp(sigma, self._sig, self._eps)

    def energy_density(self, eps):
        """Energie absorbee par unite de volume jusqu'a eps (J/m3)."""
        e = self._eps[self._eps <= eps]
        s = self._sig[: len(e)]
        return float(np.trapz(s, e)) if len(e) > 1 else 0.0


def densification_strain(rho, rho_s):
    """eps_D = 1 - 1.4 rho/rho_s (Gibson & Ashby 1997). Retrouve les eps_D mesures de Chen et al. 2023 pour l'EVA."""
    return min(EPS_MAX - 0.02, 1.0 - 1.4 * rho / rho_s)


def _calibrate_pu(target_stress, eps_D=0.80, eps_y=0.05):
    """Trouve sigma_pl tel que la contrainte atteinte quand l'energie absorbee vaut W_REF egale target_stress."""
    lo, hi = 6e4, 5e5  # branche 'plateau' (la contrainte a W_REF croit avec sigma_pl)
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        m = Material("x", "x", mid, mid / eps_y, eps_D)
        # energie cumulee -> deformation ou W_REF est atteinte
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (m._sig[1:] + m._sig[:-1]) * np.diff(m._eps))])
        e_w = float(np.interp(W_REF, cum, m._eps))
        s_w = m.stress(e_w)
        if s_w < target_stress:
            lo = mid
        else:
            hi = mid
    return mid


def load_materials():
    mats = {}
    with open(os.path.join(DATA, "materials.csv"), newline="") as f:
        for r in csv.DictReader(f):
            rho = float(r["densite_kg_m3"])
            if r["eps_densification"]:
                eps_D = float(r["eps_densification"])
            else:
                eps_D = densification_strain(rho, float(r["rho_solide_kg_m3"]))
            if r["points_eps_kPa"]:
                pts = [(float(a), float(b) * 1e3) for a, b in (p.split(":") for p in r["points_eps_kPa"].split(";"))]
                mats[r["id"]] = Material.from_points(r["id"], r["nom"], pts, eps_D, rho, r["statut"], r["source"])
                continue
            if r["sigma_plateau_MPa"] == "CALIBRE":
                target = 1.0e5 if r["id"] == "PU28O" else 1.4e5
                sp = _calibrate_pu(target, eps_D)
                E = sp / 0.05
            else:
                sp = float(r["sigma_plateau_MPa"]) * 1e6
                E = float(r["E_MPa"]) * 1e6
            mats[r["id"]] = Material(r["id"], r["nom"], sp, E, eps_D, rho, r["statut"], r["source"])
    return mats
