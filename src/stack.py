"""Empilement de couches de mousse en serie + corps (ressort) : courbe force-enfoncement.

Hypothese 1D : meme force F dans toutes les couches (aire de contact constante).
Consequence : l'ordre des couches ne change pas la courbe (dans la realite, une couche
rigide au dessus etale la charge ; non modelise).
"""
import numpy as np

from .foam import G


class Stack:
    """layers : liste de (Material, epaisseur_m) de haut en bas.
    contact : (a, b) cote du rectangle de contact en surface (m) ou un nombre (aire en m2, carre).
    theta_deg : angle d'etalement de la charge dans la mousse (0 = colonne droite).
    L'aire sollicitee au milieu de la couche i est (a + 2 z tan(theta)) (b + 2 z tan(theta)), z = profondeur.
    k_body : raideur du corps (N/m)."""

    def __init__(self, layers, contact, k_body, x_body_max=1e9, theta_deg=0.0, rate_factor=1.0, f_max=2.0e5, n=6000):
        if not isinstance(contact, (tuple, list)):
            contact = (float(contact) ** 0.5, float(contact) ** 0.5)
        self.layers, self.contact, self.k_body, self.x_body_max = layers, tuple(contact), k_body, x_body_max
        self.theta_deg = theta_deg
        self.rate_factor = rate_factor
        a, b = self.contact
        self.area = a * b
        tan = np.tan(np.radians(theta_deg))
        z, self.layer_areas = 0.0, []
        for _, th in layers:
            zm = z + 0.5 * th
            self.layer_areas.append((a + 2 * zm * tan) * (b + 2 * zm * tan))
            z += th
        self.F = np.linspace(0.0, f_max, n)
        self.x_layers = [t * m.strain_for_stress(self.F / A / rate_factor) for (m, t), A in zip(layers, self.layer_areas)]
        self.x_body = self._body(self.F)
        self.x = sum(self.x_layers) + self.x_body
        # travail cumule W(x) = integrale F dx
        self.W = np.concatenate([[0.0], np.cumsum(0.5 * (self.F[1:] + self.F[:-1]) * np.diff(self.x))])

    def _body(self, F):
        """Enfoncement du corps : ressort k jusqu'a course_max, puis butee (30 k)."""
        f_b = self.k_body * self.x_body_max
        return np.where(F <= f_b, F / self.k_body, self.x_body_max + (F - f_b) / (30.0 * self.k_body))

    @property
    def thickness(self):
        return sum(t for _, t in self.layers)

    def force(self, x):
        return float(np.interp(x, self.x, self.F))

    def energy_peak(self, mass, height):
        """Solution exacte de m g (h + x) = W(x) (bilan d'energie)."""
        e = mass * G * (height + self.x) - self.W
        # e decroit avec x ; on cherche son zero
        i = int(np.argmax(e <= 0.0))
        if e[i] > 0.0:
            raise ValueError("f_max trop faible")
        x0, x1, e0, e1 = self.x[i - 1], self.x[i], e[i - 1], e[i]
        return x0 + (x1 - x0) * e0 / (e0 - e1)

    def layer_strains(self, force):
        return [float(m.strain_for_stress(force / A / self.rate_factor)) for (m, _), A in zip(self.layers, self.layer_areas)]

    def body_bottomed(self, force):
        return force > self.k_body * self.x_body_max
