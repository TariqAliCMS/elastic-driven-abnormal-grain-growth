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
                          critical_strain, critical_strain_exact, fields)

FIG = os.path.join(ROOT, "docs", "figures")
RES = os.path.join(ROOT, "results")
os.makedirs(FIG, exist_ok=True)
os.makedirs(RES, exist_ok=True)

plt.rcParams.update({"font.size": 18, "axes.titlesize": 18, "axes.labelsize": 19,
                     "legend.fontsize": 15, "lines.linewidth": 3.0, "axes.linewidth": 1.4,
                     "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.frameon": False})

NU = 0.34
E_BETA = 70.5e9
R_ALPHA = 3200e-9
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


def fig_fields(ratio=1.7, strain=0.003):
    Ea = ratio * E_BETA
    r = np.linspace(0, R_ALPHA, 800)
    u, srr, stt = fields(r, R0, R_ALPHA, Ea, E_BETA, NU, strain)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.6))
    ax[0].plot(r / R_ALPHA, u / (strain * R_ALPHA), color=BLUE)
    ax[0].plot(r / R_ALPHA, r / R_ALPHA, "--", color=GREY, lw=2, label="uniform strain")
    ax[0].set_ylabel("displacement  $u / (ε R_α)$"); ax[0].legend(loc="upper left")
    ax[1].plot(r / R_ALPHA, srr / 1e6, color=RED, label="$σ_{rr}$")
    ax[1].plot(r / R_ALPHA, stt / 1e6, color=GOLD, label="$σ_{θθ}$")
    ax[1].set_ylabel("stress  (MPa)"); ax[1].legend(loc="center right")
    for a in ax:
        a.axvspan(0, R0 / R_ALPHA, color="#f6d7a7", alpha=0.5)
        a.text(0.5 * R0 / R_ALPHA, 0.06, "β", transform=a.get_xaxis_transform(), ha="center", fontsize=18)
        a.text(0.6, 0.06, "α", transform=a.get_xaxis_transform(), ha="center", fontsize=18)
        a.set_xlabel("$r / R_α$"); a.set_xlim(0, 1); a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "analytical_fields.png"), dpi=150)
    plt.close(fig)


def load_simulation():
    d = np.loadtxt(os.path.join(RES, "simulated_critical_strain.csv"), delimiter=",", skiprows=1)
    th = np.array([float(critical_strain_exact(R0, R_ALPHA, r * E_BETA, E_BETA, NU, g)) for g, r, _ in d])
    return d[:, 0], d[:, 1], d[:, 2], th


def fig_map_3d(gs, rs, es):
    import shutil
    import subprocess
    import tempfile
    from matplotlib.colors import LightSource, Normalize
    from matplotlib import cm
    g = np.linspace(0.05, 4.6, 120); r = np.linspace(1.1, 2.0, 120)
    G, Rr = np.meshgrid(g, r)
    EC = 100 * critical_strain_exact(R0, R_ALPHA, Rr * E_BETA, E_BETA, NU, G)
    norm = Normalize(vmin=0, vmax=EC.max())
    cmap = plt.get_cmap("turbo")

    def draw(azim, size=(9.0, 7.2), legend=True):
        fig = plt.figure(figsize=size, facecolor="white")
        ax = fig.add_subplot(111, projection="3d", facecolor="white")
        ls = LightSource(azdeg=azim + 90, altdeg=55)
        rgb = ls.shade(EC, cmap=cmap, norm=norm, blend_mode="soft", vert_exag=0.3, fraction=0.25)
        ax.plot_surface(G, Rr, EC, facecolors=rgb, rstride=1, cstride=1, linewidth=0,
                        antialiased=False, shade=False, alpha=0.92)
        ax.plot_wireframe(G, Rr, EC, rstride=15, cstride=15, color="white", linewidth=0.6, alpha=0.6)
        ax.scatter(gs, rs, 100 * es, s=34, color="white", edgecolor="black", linewidth=1.2,
                   depthshade=False, label="simulation", zorder=10)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((1, 1, 1, 0))
            axis._axinfo["grid"].update(color=(0.82, 0.82, 0.82, 1), linewidth=0.8)
        ax.set_zlim(0, EC.max() * 1.02)
        ax.set_xlabel("γ  (J/m²)", labelpad=16)
        ax.set_ylabel("$E_α / E_β$", labelpad=16)
        ax.zaxis.set_rotate_label(False)
        ax.set_zlabel("$ε_c$ (%)", labelpad=12, rotation=90)
        ax.view_init(elev=26, azim=azim)
        ax.set_box_aspect((1, 1, 0.8))
        sm = cm.ScalarMappable(norm=norm, cmap=cmap)
        cb = fig.colorbar(sm, ax=ax, shrink=0.58, pad=0.1)
        cb.set_label("analytical $ε_c$ (%)")
        if legend:
            ax.legend(loc="upper left", fontsize=15, frameon=False)
        fig.subplots_adjust(left=0.0, right=0.95, bottom=0.04, top=0.98)
        return fig

    fig = draw(135)
    fig.savefig(os.path.join(FIG, "critical_strain_3d.png"), dpi=200, facecolor="white")
    plt.close(fig)
    tmp = tempfile.mkdtemp(dir=os.path.join(ROOT, "docs"))
    try:
        for k, az in enumerate(np.linspace(135, 495, 72, endpoint=False)):
            fig = draw(az, size=(8.0, 6.4))
            fig.savefig(os.path.join(tmp, f"f{k:03d}.png"), dpi=105, facecolor="white")
            plt.close(fig)
        out = os.path.join(FIG, "critical_strain_3d.gif")
        pal = os.path.join(tmp, "palette.png")
        src = ["-framerate", "6", "-i", os.path.join(tmp, "f%03d.png")]
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error"] + src +
                       ["-vf", "palettegen=max_colors=256:stats_mode=full", pal], check=True)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error"] + src +
                       ["-i", pal, "-lavfi", "paletteuse=dither=sierra2_4a", "-loop", "0", out], check=True)
    finally:
        shutil.rmtree(tmp)


def fig_compare(gs, rs, es):
    r = np.linspace(1.05, 2.05, 200)
    fig, ax = plt.subplots(figsize=(7.8, 6.0))
    cols = {0.075: "#3498db", 0.625: "#16a085", 1.57: "#e69f00", 4.45: "#c0392b"}
    for gamma, col in cols.items():
        th = [float(critical_strain_exact(R0, R_ALPHA, rr * E_BETA, E_BETA, NU, gamma)) for rr in r]
        ax.plot(r, 100 * np.array(th), color=col, label=f"γ = {gamma} J/m²")
        m = np.isclose(gs, gamma)
        ax.plot(rs[m], 100 * es[m], "o", color=col, mfc="white", mew=2.5, ms=10)
    ax.plot([], [], "-", color="k", label="analytical")
    ax.plot([], [], "o", color="k", mfc="white", mew=2.5, ms=10, label="simulation")
    ax.set_xlabel("stiffness ratio  $E_α / E_β$")
    ax.set_ylabel("critical strain  $ε_c$  (%)")
    ax.set_ylim(0, None); ax.set_xlim(1.05, 2.05); ax.grid(alpha=0.3); ax.legend(loc="upper right", ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "simulation_vs_analytical.png"), dpi=150)
    plt.close(fig)


def fig_parity(gs, rs, es, th):
    fig, ax = plt.subplots(figsize=(6.8, 6.4))
    lim = [0, 100 * max(es.max(), th.max()) * 1.05]
    ax.fill_between(lim, [0.98 * lim[0], 0.98 * lim[1]], [1.02 * lim[0], 1.02 * lim[1]], color=GREY, alpha=0.18, label="± 2 %")
    ax.plot(lim, lim, "-", color="k", lw=2, label="perfect agreement")
    sc = ax.scatter(100 * th, 100 * es, c=gs, cmap="turbo", s=70, edgecolor="black", linewidth=0.8, zorder=5)
    cb = fig.colorbar(sc, ax=ax); cb.set_label("γ  (J/m²)")
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
    ax.set_xlabel("analytical  $ε_c$  (%)"); ax.set_ylabel("simulation  $ε_c$  (%)")
    ax.grid(alpha=0.3); ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "parity.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig_model()
    worst = fig_validation()
    ec = fig_energy()
    fig_fields()
    num = np.array([float(critical_strain(R0, R_ALPHA, rr * E_BETA, E_BETA, NU, gg)) for gg in (0.075, 1.0, 4.45) for rr in (1.1, 1.5, 2.0)])
    exa = np.array([float(critical_strain_exact(R0, R_ALPHA, rr * E_BETA, E_BETA, NU, gg)) for gg in (0.075, 1.0, 4.45) for rr in (1.1, 1.5, 2.0)])
    gs, rs, es, th = load_simulation()
    fig_map_3d(gs, rs, es)
    fig_compare(gs, rs, es)
    fig_parity(gs, rs, es, th)
    dev = 100 * (es - th) / th
    with open(os.path.join(RES, "simulation_vs_analytical.csv"), "w") as f:
        f.write("gamma_J_per_m2,E_alpha_over_E_beta,critical_strain_simulation,critical_strain_analytical,difference_percent\n")
        for row in zip(gs, rs, es, th, dev):
            f.write("%g,%g,%.6f,%.6f,%+.2f\n" % row)
    E = E_BETA
    q_hom = elastic_energy(0.5 * R_ALPHA, R_ALPHA, E, E, NU, 0.005)
    q_uni = np.pi * R_ALPHA**2 * E * 0.005**2 / ((1 + NU) * (1 - 2 * NU))
    print(f"closed form vs numerical Lame: max relative difference {worst:.1e}")
    print(f"homogeneous limit: Q = {q_hom:.6e}, uniform-strain energy = {q_uni:.6e}")
    print(f"closed-form critical strain vs numerical derivative: max relative difference {np.max(np.abs(exa / num - 1)):.1e}")
    print(f"critical strain, E_alpha/E_beta = 1.7, gamma = 0.5 J/m^2: {100 * ec:.3f} %")
    print(f"simulation vs analytical: mean {dev.mean():+.2f} %, rms {np.sqrt((dev**2).mean()):.2f} %, max |diff| {np.abs(dev).max():.2f} % over {len(dev)} cases")
