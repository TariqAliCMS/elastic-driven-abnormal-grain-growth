import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
from grain_energy import (elastic_energy, boundary_energy, elastic_energy_numerical,
                          critical_strain)

FIG = os.path.join(ROOT, "docs", "figures")
RES = os.path.join(ROOT, "results")
os.makedirs(FIG, exist_ok=True)
os.makedirs(RES, exist_ok=True)

plt.rcParams.update({"font.size": 18, "axes.titlesize": 18, "axes.labelsize": 19,
                     "legend.fontsize": 15, "lines.linewidth": 3.0, "axes.linewidth": 1.4,
                     "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.frameon": False})

NU = 0.34
E_BETA = 70.5e9
R_ALPHA = 1600e-9
R0 = 400e-9
BLUE, RED, GOLD, GREY = "#1f3b57", "#c0392b", "#e69f00", "#7f8c8d"


def fig_model():
    fig, ax = plt.subplots(figsize=(6.4, 6.4))
    ax.add_patch(Circle((0, 0), 1.0, color="#d6e4f0", ec=BLUE, lw=3))
    ax.add_patch(Circle((0, 0), 0.42, color="#f6d7a7", ec=GOLD, lw=3))
    ax.text(0, 0.13, "β  soft grain\n$E_β$", ha="center", va="center", fontsize=17)
    ax.text(0, 0.62, "α  matrix grain\n$E_α > E_β$", ha="center", va="center", fontsize=16)
    ax.annotate("", xy=(0.42 * np.cos(-0.6), 0.42 * np.sin(-0.6)), xytext=(0, 0),
                arrowprops=dict(arrowstyle="->", lw=2.5, color="k"))
    ax.text(0.2, -0.36, "R", fontsize=18, fontweight="bold")
    ax.annotate("", xy=(np.cos(-2.3), np.sin(-2.3)), xytext=(0, 0),
                arrowprops=dict(arrowstyle="->", lw=2.5, color="k"))
    ax.text(-0.52, -0.5, "$R_α$", fontsize=18)
    for t in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        ax.add_patch(FancyArrowPatch((1.08 * np.cos(t), 1.08 * np.sin(t)),
                                     (1.33 * np.cos(t), 1.33 * np.sin(t)),
                                     arrowstyle="-|>", mutation_scale=20, color=RED, lw=2.5))
    ax.text(0, -1.5, "imposed strain ε on the outer boundary", ha="center", color=RED, fontsize=16)
    ax.set_xlim(-1.55, 1.55); ax.set_ylim(-1.65, 1.45); ax.set_aspect("equal"); ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "model.png"), dpi=150)
    plt.close(fig)


def fig_validation():
    x = np.linspace(0, 1, 41)
    fig, ax = plt.subplots(figsize=(7.6, 5.8))
    rows, worst = [], 0.0
    for ratio, col in ((1.2, BLUE), (1.5, GOLD), (2.0, RED)):
        Ea = ratio * E_BETA
        q = elastic_energy(x * R_ALPHA, R_ALPHA, Ea, E_BETA, NU, 0.005)
        qn = np.array([elastic_energy_numerical(xx * R_ALPHA, R_ALPHA, Ea, E_BETA, NU, 0.005) for xx in x])
        worst = max(worst, np.max(np.abs(q - qn) / qn))
        ax.plot(x, q / q[0], "-", color=col, label=f"closed form, $E_α/E_β$ = {ratio}")
        ax.plot(x[::4], qn[::4] / q[0], "o", color=col, mfc="white", mew=2.5, ms=9)
        rows += [(ratio, xx, a, b) for xx, a, b in zip(x, q, qn)]
    ax.plot([], [], "o", color="k", mfc="white", mew=2.5, ms=9, label="numerical Lamé solve")
    ax.set_xlabel("soft-grain size  $R / R_α$")
    ax.set_ylabel("elastic energy  $Q(R) / Q(0)$")
    ax.set_xlim(0, 1); ax.grid(alpha=0.3); ax.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "validation.png"), dpi=150)
    plt.close(fig)
    with open(os.path.join(RES, "validation.csv"), "w") as f:
        f.write("E_alpha_over_E_beta,R_over_R_alpha,Q_closed_form_J_per_m,Q_numerical_J_per_m\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]:.4f},{r[2]:.10e},{r[3]:.10e}\n")
    return worst


def fig_energy(ratio=1.7, gamma=0.5):
    Ea = ratio * E_BETA
    ec = float(critical_strain(R0, R_ALPHA, Ea, E_BETA, NU, gamma))
    x = np.linspace(0.02, 1.0, 400); R = x * R_ALPHA
    fig, ax = plt.subplots(figsize=(7.6, 5.8))
    for f, col, lab in ((0.7, BLUE, "0.7 $ε_c$"), (1.0, GOLD, "$ε_c$"), (1.3, RED, "1.3 $ε_c$")):
        e = f * ec
        tot = elastic_energy(R, R_ALPHA, Ea, E_BETA, NU, e) + boundary_energy(R, gamma)
        ref = elastic_energy(R0, R_ALPHA, Ea, E_BETA, NU, e) + boundary_energy(R0, gamma)
        ax.plot(x, (tot - ref) * 1e6, color=col, label=f"ε = {lab}")
    ax.axvline(R0 / R_ALPHA, color=GREY, ls="--", lw=2)
    ax.axhline(0, color=GREY, lw=1)
    ax.text(R0 / R_ALPHA + 0.02, 0.45, "$R_0$", color=GREY, fontsize=17, transform=ax.get_xaxis_transform())
    ax.set_xlabel("soft-grain size  $R / R_α$")
    ax.set_ylabel("total energy change  (µJ/m)")
    ax.set_xlim(0, 1); ax.grid(alpha=0.3); ax.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "energy_vs_size.png"), dpi=150)
    plt.close(fig)
    return ec


def fig_map_3d():
    from PIL import Image
    g = np.linspace(0.05, 1.0, 60); r = np.linspace(1.1, 2.0, 60)
    G, Rr = np.meshgrid(g, r)
    EC = 100 * np.vectorize(lambda gg, rr: float(critical_strain(R0, R_ALPHA, rr * E_BETA, E_BETA, NU, gg)))(G, Rr)

    def draw(azim, size=(8.4, 6.8)):
        fig = plt.figure(figsize=size)
        ax = fig.add_subplot(111, projection="3d")
        surf = ax.plot_surface(G, Rr, EC, cmap="viridis", rstride=1, cstride=1, linewidth=0.2,
                               edgecolor=(1, 1, 1, 0.3), antialiased=True, vmin=0, vmax=EC.max())
        ax.set_zlim(0, EC.max() * 1.02)
        ax.set_xlabel("γ  (J/m²)", labelpad=14)
        ax.set_ylabel("$E_α / E_β$", labelpad=14)
        ax.zaxis.set_rotate_label(False)
        ax.set_zlabel("$ε_c$ (%)", labelpad=12, rotation=90)
        ax.view_init(elev=26, azim=azim)
        ax.set_box_aspect((1, 1, 0.8))
        cb = fig.colorbar(surf, ax=ax, shrink=0.6, pad=0.1)
        cb.set_label("critical strain $ε_c$ (%)")
        fig.subplots_adjust(left=0.0, right=0.95, bottom=0.04, top=0.98)
        return fig

    fig = draw(135)
    fig.savefig(os.path.join(FIG, "critical_strain_3d.png"), dpi=150)
    plt.close(fig)
    frames = []
    for az in np.linspace(135, 495, 36, endpoint=False):
        fig = draw(az, size=(7.0, 5.7))
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
        plt.close(fig)
    pal = frames[0].quantize(colors=255, method=Image.Quantize.MEDIANCUT)
    q = [fr.quantize(palette=pal, dither=Image.Dither.NONE) for fr in frames]
    q[0].save(os.path.join(FIG, "critical_strain_3d.gif"), save_all=True, append_images=q[1:],
              duration=110, loop=0)


def fig_lines():
    r = np.linspace(1.05, 2.0, 200)
    fig, ax = plt.subplots(figsize=(7.6, 5.8))
    for gamma, col in ((0.1, "#5dade2"), (0.25, BLUE), (0.5, GOLD), (1.0, RED)):
        ec = [float(critical_strain(R0, R_ALPHA, rr * E_BETA, E_BETA, NU, gamma)) for rr in r]
        ax.plot(r, 100 * np.array(ec), color=col, label=f"γ = {gamma} J/m²")
    ax.set_xlabel("stiffness ratio  $E_α / E_β$")
    ax.set_ylabel("critical strain  $ε_c$  (%)")
    ax.set_ylim(0, None); ax.grid(alpha=0.3); ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "critical_strain_curves.png"), dpi=150)
    plt.close(fig)


def table():
    gammas = [0.1, 0.25, 0.5, 0.75, 1.0]
    ratios = [1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0]
    with open(os.path.join(RES, "critical_strain.csv"), "w") as f:
        f.write("gamma_J_per_m2," + ",".join(f"ratio_{r}" for r in ratios) + "\n")
        for g in gammas:
            f.write(f"{g}," + ",".join(f"{float(critical_strain(R0, R_ALPHA, r * E_BETA, E_BETA, NU, g)):.6f}" for r in ratios) + "\n")
    s1 = float(critical_strain(R0, R_ALPHA, 1.5 * E_BETA, E_BETA, NU, 0.1))
    s4 = float(critical_strain(R0, R_ALPHA, 1.5 * E_BETA, E_BETA, NU, 0.4))
    return s4 / s1


if __name__ == "__main__":
    fig_model()
    worst = fig_validation()
    ec = fig_energy()
    fig_map_3d()
    fig_lines()
    scale = table()
    E = E_BETA
    q_hom = elastic_energy(0.5 * R_ALPHA, R_ALPHA, E, E, NU, 0.005)
    q_uni = np.pi * R_ALPHA**2 * E * 0.005**2 / ((1 + NU) * (1 - 2 * NU))
    print(f"closed form vs numerical Lame: max relative difference {worst:.1e}")
    print(f"homogeneous limit: Q = {q_hom:.6e}, uniform-strain energy = {q_uni:.6e}")
    print(f"critical strain, E_alpha/E_beta = 1.7, gamma = 0.5 J/m^2: {100 * ec:.3f} %")
    print(f"sqrt(gamma) scaling: eps_c(0.4)/eps_c(0.1) = {scale:.4f} (expected 2)")
