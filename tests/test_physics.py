"""Tests du simulateur crash-pad-lab."""
import math

import numpy as np
import pytest

from src.foam import G, W_REF, load_materials, Material
from src.stack import Stack
from src.fall import analyse, simulate, impact_speed
from src.foam import densification_strain
from src.scenarios import (load_postures, run_grid, run_materials, run_masses, make_stack, evaluate, stacks_catalog,
                           HEIGHTS, MASS, K_FLOOR)

MATS = load_materials()
POST = load_postures()


def test_impact_speed():
    assert impact_speed(0.0) == 0.0
    assert abs(impact_speed(1.0) - math.sqrt(2 * G)) < 1e-12
    assert abs(impact_speed(4.0) - 2 * impact_speed(1.0)) < 1e-12


def test_material_table_values_are_the_published_ones():
    # Chen et al. 2023, tables 1 et 3 (EVA) ; Ramirez & Gupta 2018, table 1 (polyuree)
    assert abs(MATS["EVA106"].sigma_pl - 0.1894e6) < 1
    assert abs(MATS["EVA106"].E - 5.3702e6) < 1
    assert abs(MATS["EVA106"].eps_D - 0.8438) < 1e-9
    assert abs(MATS["PUA170"].sigma_pl - 0.17e6) < 1 and abs(MATS["PUA170"].E - 1.17e6) < 1


def test_stress_regimes_and_continuity():
    m = MATS["EVA106"]
    assert m.stress(0.0) == 0.0 and m.stress(-0.1) == 0.0
    assert abs(m.stress(0.5 * m.eps_y) - m.E * 0.5 * m.eps_y) < 1e-6
    assert m.stress(m.eps_y + 1e-9) == pytest.approx(m.stress(m.eps_y - 1e-9), rel=1e-3)
    assert m.stress(m.eps_D + 0.1) > 2 * m.stress(m.eps_D - 0.01)
    # monotone
    s = [m.stress(e) for e in np.linspace(0, 0.95, 200)]
    assert all(b >= a for a, b in zip(s, s[1:]))


def test_inverse_law():
    m = MATS["PU28O"]
    for eps in (0.02, 0.3, 0.7, 0.9):
        assert m.strain_for_stress(m.stress(eps)) == pytest.approx(eps, abs=2e-3)


def test_pu_calibration_reproduces_beurienne_transmitted_stress():
    # a W = 3.7e4 J/m3 la contrainte transmise vaut 1.0e5 Pa (ouvert) et 1.4e5 Pa (ferme) par construction
    for mid, target in (("PU28O", 1.0e5), ("PU24F", 1.4e5)):
        m = MATS[mid]
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (m._sig[1:] + m._sig[:-1]) * np.diff(m._eps))])
        e = float(np.interp(W_REF, cum, m._eps))
        assert m.stress(e) == pytest.approx(target, rel=2e-3)


def _stack(layers, posture="debout", theta=0.0):
    return make_stack(layers, POST[posture], theta)


def test_densification_formula_matches_measured_eva():
    # Gibson & Ashby 1 - 1.4 rho/rho_s retrouve les eps_D mesures par Chen et al. 2023 (rho_s = 950)
    for rho, eps in ((80, 0.8821), (95, 0.8600), (106, 0.8438), (124, 0.8173), (180, 0.7347)):
        assert densification_strain(rho, 950.0) == pytest.approx(eps, abs=0.003)


def test_datasheet_materials_reproduce_the_published_points():
    m = MATS["XPE33"]   # fiche LD33 : 69 kPa a 25 pct, 137 kPa a 50 pct
    assert m.stress(0.25) == pytest.approx(69e3, rel=1e-3)
    assert m.stress(0.50) == pytest.approx(137e3, rel=1e-3)
    assert MATS["XPE60"].stress(0.50) == pytest.approx(204e3, rel=1e-3)
    assert MATS["EVZ50"].stress(0.25) == pytest.approx(50e3, rel=1e-3)


def test_energy_balance_exact():
    st = _stack([(MATS["PU28O"], 0.13)])
    for h in (1.0, 3.0):
        x = st.energy_peak(MASS, h)
        assert MASS * G * (h + x) == pytest.approx(float(np.interp(x, st.x, st.W)), rel=1e-6)


def test_rk4_matches_energy_solution():
    st = _stack([(MATS["PU28O"], 0.13)])
    for h in (1.0, 2.0, 3.0):
        rk = simulate(st, MASS, h)
        ex = analyse(st, MASS, h)
        assert rk["x_max"] == pytest.approx(ex["x_max_m"], rel=2e-2)
        assert rk["peak_force"] == pytest.approx(ex["pic_N"], rel=3e-2)


def test_mean_force_formula():
    r = analyse(_stack([(MATS["PU24F"], 0.13)]), MASS, 3.0)
    assert r["force_moyenne_N"] == pytest.approx(MASS * G * (3.0 + r["x_max_m"]) / r["x_max_m"], rel=1e-9)
    assert r["pic_N"] >= r["force_moyenne_N"]


def test_ground_calibration_matches_literature_at_128cm():
    # Niu et al. 2014 : PvGRF = 0.49 sqrt(DH_cm) + 0.37 -> 5.9 BW a 128 cm (calibration)
    p = dict(POST["debout"], k=POST["debout"]["k"], xb=1e9)
    st = Stack([(MATS["PU28O"], 1e-9)], p["contact"], p["k"], 1e9)
    assert analyse(st, 70.0, 1.28)["pic_BW"] == pytest.approx(5.9, abs=0.05)
    assert analyse(st, 70.0, 1.82)["pic_BW"] == pytest.approx(0.49 * math.sqrt(182) + 0.37, rel=0.10)


def test_seated_fall_on_rigid_floor_matches_published_6027N():
    # Sran & Robinovitch 2008 : 6027 N estime sur sol rigide (3.5 m/s, masse moyenne 80.7 kg)
    h = 3.5 ** 2 / (2 * G)
    f = evaluate(None, POST["seant"], 80.7, h)["pic_N"]
    assert f == pytest.approx(6027.0, rel=0.06)


def test_seated_fall_foam_attenuation_is_bracketed_by_measurements():
    # mesure: 15, 21, 25 % d'attenuation pour 4.5, 7.5, 10.5 cm d'EVA. Le modele (mousse douce) doit etre
    # dans le meme ordre de grandeur et croitre avec l'epaisseur.
    h = 3.5 ** 2 / (2 * G)
    bare = evaluate(None, POST["seant"], 80.7, h)["pic_N"]
    att = [1 - evaluate([(MATS["EVZ50"], t)], POST["seant"], 80.7, h)["pic_N"] / bare for t in (0.045, 0.075, 0.105)]
    assert att[0] < att[1] < att[2]
    assert all(0.05 < a < 0.35 for a in att)


def test_posture_stiffness_ordering_from_landing_times():
    assert POST["jambes_raides"]["k"] > POST["debout"]["k"] > POST["roule"]["k"]
    assert POST["jambes_raides"]["k"] / POST["debout"]["k"] == pytest.approx((335 / 224) ** 2, rel=1e-3)


def test_pad_never_worse_than_ground():
    for pid, p in POST.items():
        for h in (1.0, 3.0, 5.0):
            ground = evaluate(None, p, MASS, h)["pic_N"]
            for t in (0.05, 0.10, 0.20):
                assert evaluate([(MATS["PU28O"], t)], p, MASS, h)["pic_N"] <= ground * 1.001, (pid, h, t)


def test_thicker_pad_never_increases_peak():
    for pid, p in POST.items():
        for h in (1.0, 3.0, 5.0):
            peaks = [evaluate([(MATS["PU28O"], t)], p, MASS, h)["pic_N"] for t in (0.05, 0.10, 0.20)]
            assert peaks[0] >= peaks[1] * 0.999 >= peaks[2] * 0.998, (pid, h, peaks)


def test_higher_fall_higher_peak():
    pk = [evaluate([(MATS["PU28O"], 0.13)], POST["debout"], MASS, h)["pic_N"] for h in HEIGHTS]
    assert all(b >= a for a, b in zip(pk, pk[1:]))


def test_heavier_climber_higher_force():
    f = lambda m: evaluate([(MATS["PU28O"], 0.13)], POST["debout"], m, 3.0)["pic_N"]
    assert f(90.0) > f(70.0) > f(50.0)


def test_series_stack_equals_one_layer_when_no_spreading():
    a = make_stack([(MATS["PU28O"], 0.13), (MATS["PU28O"], 0.13)], POST["debout"], theta=0.0)
    b = make_stack([(MATS["PU28O"], 0.26)], POST["debout"], theta=0.0)
    assert analyse(a, MASS, 3.0)["pic_N"] == pytest.approx(analyse(b, MASS, 3.0)["pic_N"], rel=1e-4)


def test_layer_order_matters_only_with_load_spreading():
    top_stiff = [(MATS["XPE60"], 0.03), (MATS["PU28O"], 0.10)]
    top_soft = [(MATS["PU28O"], 0.10), (MATS["XPE60"], 0.03)]
    f = lambda L, th: analyse(_stack(L, theta=th), MASS, 3.0)["pic_N"]
    assert f(top_stiff, 0.0) == pytest.approx(f(top_soft, 0.0), rel=1e-4)
    assert f(top_stiff, 30.0) != pytest.approx(f(top_soft, 30.0), rel=1e-3)


def test_spreading_increases_layer_areas_with_depth():
    st = _stack([(MATS["PU28O"], 0.05), (MATS["PU28O"], 0.05)], theta=30.0)
    assert st.layer_areas[1] > st.layer_areas[0] > st.area


def test_contact_area_sensitivity_is_not_monotonic_because_of_bottoming_out():
    # petite aire: la mousse arrive en fin de course ; grande aire: la force du plateau (sigma x A) monte
    p = POST["debout"]
    pk, fond = [], []
    for a in (0.0231, 0.05, 0.1, 0.2, 0.4):
        r = evaluate([(MATS["PU28O"], 0.13)], dict(p, contact=(a ** 0.5, a ** 0.5)), MASS, 3.0, theta=0.0)
        pk.append(r["pic_BW"]); fond.append(r["fond_atteint"])
    assert fond[0] and not fond[-1]
    assert min(pk) < pk[0] and min(pk) < pk[-1]   # pic minimal pour une aire intermediaire (courbe en U)


def test_grid_is_complete_and_finite():
    rows = run_grid()
    n_stacks = len(stacks_catalog(MATS)) + 1
    assert len(rows) == len(POST) * n_stacks * len(HEIGHTS)
    assert all(math.isfinite(r["pic_N"]) and r["pic_N"] > 0 for r in rows)
    assert len(run_materials()) == len(MATS) * 3
    assert len(run_masses()) == 2 * 3 * 2 * len(HEIGHTS)
