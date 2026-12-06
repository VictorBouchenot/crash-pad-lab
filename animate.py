"""Animation de l'impact (ralenti) : posture x pad, avec la force en fonction du temps. Sortie : figures/chute.mp4"""
import os
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from src.foam import load_materials
from src.scenarios import load_postures, make_stack, stacks_catalog
from src.fall import trajectory, analyse

MASS, H = 70.0, 3.0
mats, post = load_materials(), load_postures()
layers = stacks_catalog(mats)["PU ouvert 13 cm"]
CASES = [("debout", "Debout"), ("roule", "Roulé"), ("seant", "Assis (arrière)")]
COL = {"debout": "#1f77b4", "roule": "#2ca02c", "seant": "#d62728"}

runs = []
for pid, name in CASES:
    p = post[pid]
    st = make_stack(layers, p)
    m = MASS * p["frac"]
    ts, xs, fs = trajectory(st, m, H, mass_ref=MASS)
    ts, xs, fs = np.array(ts), np.array(xs), np.array(fs)
    xb = st._body(fs)                       # compression du corps
    xp = xs - xb                            # compression de la mousse
    runs.append(dict(pid=pid, name=name, st=st, t=ts, x=xs, f=fs, xb=xb, xp=xp, peak=fs.max() / (MASS * 9.81)))

T = max(r["t"][-1] for r in runs)
SLOW = 60.0                                 # ralenti
fps = 30
n = int(T * SLOW * fps) + 30
os.makedirs("/tmp/anim", exist_ok=True)
PAD = sum(t for _, t in layers)
for i in range(n):
    t = min(i / (fps * SLOW), T)
    fig = plt.figure(figsize=(7.2, 9.0), dpi=150)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1], hspace=0.28, wspace=0.12)
    for k, r in enumerate(runs):
        ax = fig.add_subplot(gs[0, k])
        j = min(np.searchsorted(r["t"], t), len(r["t"]) - 1)
        pad_h = PAD - r["xp"][j]
        y = 0.0
        # couches de mousse (reparties selon leur deformation relative)
        fr = r["st"].layer_strains(r["f"][j])
        for (m_, th), e in zip(layers, fr):
            h_ = th * (1 - e)
            ax.add_patch(Rectangle((0.1, y), 0.8, h_, color="#f2c14e" if m_.id == "PU28O" else "#9a6b3a", ec="k", lw=0.8))
            y += h_
        pad_top = y
        body_h = 0.30 * max(0.12, 1.0 - r["xb"][j] / r["st"].x_body_max * 0.85)
        ground = r["x"][j]
        # position verticale du corps : avant contact (t<0) pas dessine ; ici contact des le debut
        ax.add_patch(Rectangle((0.2, pad_top), 0.6, max(body_h, 0.02), color=COL[r["pid"]], alpha=0.85, ec="k"))
        ax.add_patch(Rectangle((0.0, -0.03), 1.0, 0.03, color="k"))
        ax.set_xlim(0, 1); ax.set_ylim(-0.05, 0.62); ax.axis("off")
        ax.set_title(r["name"], fontsize=11)
        ax.text(0.5, 0.56, f"F = {r['f'][j]/(MASS*9.81):.1f} x poids", ha="center", fontsize=10)
    ax2 = fig.add_subplot(gs[1, :])
    for r in runs:
        ax2.plot(r["t"] * 1e3, r["f"] / (MASS * 9.81), color=COL[r["pid"]], lw=2, label=f"{r['name']} (pic {r['peak']:.0f})")
        j = min(np.searchsorted(r["t"], t), len(r["t"]) - 1)
        ax2.plot(r["t"][j] * 1e3, r["f"][j] / (MASS * 9.81), "o", color=COL[r["pid"]], ms=8)
    ax2.axvline(t * 1e3, color="gray", lw=1)
    ax2.set_xlabel("Temps depuis le contact (ms)"); ax2.set_ylabel("Force (x poids du corps)"); ax2.legend(fontsize=9); ax2.grid(alpha=.3)
    fig.suptitle(f"Impact après une chute de {H:.0f} m, 70 kg, pad PU 13 cm\n(ralenti x{int(SLOW)} ; modèle, voir README)", fontsize=11)
    fig.savefig(f"/tmp/anim/f{i:04d}.png"); plt.close(fig)
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", "/tmp/anim/f%04d.png", "-pix_fmt", "yuv420p", "-vf", "scale=1080:-2", "figures/chute.mp4"], check=True)
print("frames", n)
