"""Chute libre puis impact : integration RK4 (ecrite a la main) sur la courbe F(x) de l'empilement."""
import math

from .foam import G
from .stack import Stack


def impact_speed(height):
    if height < 0:
        raise ValueError("height doit etre positif")
    return math.sqrt(2.0 * G * height)


def simulate(stack, mass, height, dt=2e-4, t_max=2.0):
    """x = enfoncement du centre de gravite depuis le contact ; m x'' = m g - F(x)."""
    v0 = impact_speed(height)
    x, v, t = 0.0, v0, 0.0
    peak = 0.0

    def acc(x_):
        return G - stack.force(x_) / mass

    while t < t_max:
        k1x, k1v = v, acc(x)
        k2x, k2v = v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x)
        k3x, k3v = v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x)
        k4x, k4v = v + dt * k3v, acc(x + dt * k3x)
        x += dt / 6.0 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v += dt / 6.0 * (k1v + 2 * k2v + 2 * k3v + k4v)
        t += dt
        peak = max(peak, stack.force(x))
        if v <= 0.0:
            break
    return {"x_max": x, "peak_force": peak, "duration": t, "v0": v0}


def analyse(stack, mass, height, mass_ref=None):
    """Resultats complets (solution energetique exacte, verifiee par RK4 dans les tests)."""
    mass_ref = mass_ref or mass
    x = stack.energy_peak(mass, height)
    f = stack.force(x)
    strains = stack.layer_strains(f)
    bottom = any(e >= m.eps_D for (m, _), e in zip(stack.layers, strains))
    return {
        "hauteur_m": height,
        "vitesse_impact_m_s": impact_speed(height),
        "x_max_m": x,
        "pic_N": f,
        "pic_BW": f / (mass_ref * G),
        "force_moyenne_N": mass * G * (height + x) / x,
        "contrainte_pic_kPa": f / stack.area / 1e3,
        "fond_atteint": bottom,
        "corps_en_butee": bool(stack.body_bottomed(f)),
        "deformations_couches": strains,
    }


def trajectory(stack, mass, height, mass_ref=None, dt=2e-4, t_max=2.0):
    """Meme integration RK4 que simulate(), avec les series temporelles (pour l'animation et les courbes F(t))."""
    v0 = impact_speed(height)
    x, v, t = 0.0, v0, 0.0
    ts, xs, fs = [0.0], [0.0], [0.0]

    def acc(x_):
        return G - stack.force(x_) / mass

    while t < t_max:
        k1x, k1v = v, acc(x)
        k2x, k2v = v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x)
        k3x, k3v = v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x)
        k4x, k4v = v + dt * k3v, acc(x + dt * k3x)
        x += dt / 6.0 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v += dt / 6.0 * (k1v + 2 * k2v + 2 * k3v + k4v)
        t += dt
        ts.append(t); xs.append(x); fs.append(stack.force(x))
        if v <= 0.0:
            break
    return ts, xs, fs
