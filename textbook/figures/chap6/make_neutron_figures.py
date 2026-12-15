# -*- coding: utf-8 -*-
"""生成第6章中子输运有限体积与稳定性示意图（SVG）。

用法：python make_neutron_figures.py [PNG预览目录]
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

OUT = Path(__file__).resolve().parent
PREVIEW = Path(sys.argv[1]) if len(sys.argv) > 1 else None

plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "path",
    "svg.hashsalt": "chap6-neutron",
    "axes.unicode_minus": False,
})

INK, NAVY, TEAL = "#243642", "#0d3f60", "#137c8b"
GRID, ORANGE, PURPLE, GREY = "#9bb2c0", "#d66b38", "#7b5ea7", "#6b7f8c"
FILL_P, FILL_N = "#d6eef2", "#f3f6f8"


def P(x, y):
    return np.array([x, y], float)


def arrow(ax, p, q, color=ORANGE, lw=2.0, style="-|>", ms=14, z=6, ls="-"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=ms, color=color, lw=lw,
                                 zorder=z, shrinkA=0, shrinkB=0, ls=ls))


def text(ax, p, s, color=INK, size=11, ha="center", va="center", box=False, z=9):
    bbox = dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.9) if box else None
    ax.text(p[0], p[1], s, color=color, fontsize=size, ha=ha, va=va, bbox=bbox, zorder=z)


def bare(ax):
    ax.set_aspect("equal")
    ax.axis("off")


def save(fig, name):
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight", metadata={"Date": None})
    if PREVIEW:
        PREVIEW.mkdir(parents=True, exist_ok=True)
        fig.savefig(PREVIEW / f"{name}.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 图6.2-1
def fig_control_volume():
    fig, ax = plt.subplots(figsize=(9.2, 6.0))
    bare(ax)
    v = [P(0, 0), P(4.0, -0.3), P(4.6, 2.9), P(0.5, 3.2)]
    ax.add_patch(Polygon(v, closed=True, fc=FILL_P, ec=NAVY, lw=2.0, zorder=2))
    c = sum(v) / 4
    nb_shift = []
    omega = P(0.82, 0.57)
    omega /= np.linalg.norm(omega)
    names = ["$f_1$", "$f_2$", "$f_3$", "$f_4$"]
    nb = ["$N_1$", "$N_2$", "$N_3$", "$N_4$"]
    for i in range(4):
        a, b = v[i], v[(i + 1) % 4]
        m = 0.5 * (a + b)
        d = b - a
        n = P(d[1], -d[0])
        n /= np.linalg.norm(n)
        mu = float(omega @ n)
        col = TEAL if mu > 0 else ORANGE
        ax.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=4.0, zorder=3, solid_capstyle="round")
        arrow(ax, m, m + 0.95 * n, color=GREY, lw=1.6)
        t = d / np.linalg.norm(d)
        text(ax, m + 1.13 * n, r"$\mathbf{n}_%d$" % (i + 1), color=GREY, size=12)
        text(ax, m - 0.30 * n + 0.45 * t, names[i], color=col, size=12, box=True)
        nbp = m + 1.55 * n - 0.95 * t
        text(ax, nbp, nb[i], color=GREY, size=13)
        label = r"出射面 $\mu_{m,f}>0$" "\n" r"$\psi_f=\psi_P$" if mu > 0 else r"入射面 $\mu_{m,f}<0$" "\n" r"$\psi_f=\psi_N$"
        off = {0: P(0.95, -0.55), 1: P(1.35, -0.55), 2: P(1.3, 0.62), 3: P(-1.45, -0.35)}[i]
        text(ax, m + off, label, color=col, size=10.5)
    ax.plot(*c, "o", color=NAVY, ms=7, zorder=5)
    text(ax, c + P(0, -0.38), r"$P$：$\psi_{g,m,P},\ V_P$", color=NAVY, size=12)
    arrow(ax, c + P(-1.35, -0.05), c + P(-1.35, -0.05) + 1.15 * omega, color=PURPLE, lw=3.0, ms=18)
    text(ax, c + P(-0.75, 0.82), r"飞行方向 $\boldsymbol{\Omega}_m$", color=PURPLE, size=12)
    ax.set_xlim(-2.7, 7.3)
    ax.set_ylim(-2.2, 5.1)
    save(fig, "nfvm-01-control-volume")


# ---------------------------------------------------------------- 图6.2-2
def fig_sweep():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.6))
    for ax in axes:
        bare(ax)
    for ax, (sx, sy), title in [(axes[0], (1, 1), r"(a) $\mu_x>0,\ \mu_y>0$：从左下角起扫"),
                                (axes[1], (-1, 1), r"(b) $\mu_x<0,\ \mu_y>0$：从右下角起扫")]:
        n = 4
        cmap = plt.get_cmap("GnBu")
        for i in range(n):
            for j in range(n):
                ii = i if sx > 0 else n - 1 - i
                level = ii + j + 1
                ax.add_patch(Rectangle((i, j), 1, 1, fc=cmap(0.12 + 0.09 * level), ec=NAVY, lw=1.2))
                text(ax, P(i + 0.5, j + 0.5), str(level), color=INK, size=13)
        start = P(-0.55, -0.55) if sx > 0 else P(4.55, -0.55)
        arrow(ax, start, start + P(1.35 * sx, 1.35 * sy) * 0.55, color=PURPLE, lw=3.0, ms=18)
        for k in range(n):
            x0 = -0.55 if sx > 0 else 4.55
            arrow(ax, P(x0, k + 0.5), P(x0 + 0.45 * sx, k + 0.5), color=ORANGE, lw=1.6, ms=10)
            arrow(ax, P(k + 0.5, -0.55), P(k + 0.5, -0.08), color=ORANGE, lw=1.6, ms=10)
        text(ax, P(2, 4.45), title, size=12)
        ax.set_xlim(-0.9, 4.9)
        ax.set_ylim(-0.9, 4.8)
    save(fig, "nfvm-02-sweep-order")


# ---------------------------------------------------------------- 图6.2-3
def fig_schemes():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9), sharey=True)
    x = np.linspace(0, 1, 200)
    for ax, tau, tag in [(axes[0], 1.0, "(a)"), (axes[1], 4.0, "(b)")]:
        ax.plot(x, np.exp(-tau * x), color=INK, lw=2.2, label="精确解 / 指数格式")
        step = 1 / (1 + tau)
        ax.plot([0, 0, 1], [1, step, step], color=TEAL, lw=2.0, label="一阶迎风（阶梯）")
        out = (1 - tau / 2) / (1 + tau / 2)
        ax.plot([0, 1], [1, out], color=ORANGE, lw=2.0, ls="--", label="菱形差分")
        ax.plot(1, out, "o", color=ORANGE, ms=7)
        ax.plot(1, step, "s", color=TEAL, ms=6)
        ax.plot(1, np.exp(-tau), "D", color=INK, ms=6)
        ax.axhline(0, color=GREY, lw=0.8)
        ax.set_title(r"%s 单元光学厚度 $\tau=%g$" % (tag, tau), fontsize=12)
        ax.set_xlabel(r"沿飞行方向 $s/h$（左端为入流面）")
        ax.spines[["top", "right"]].set_visible(False)
        ax.annotate(r"$\psi_{\rm out}=%.3f$" % out, (1, out), xytext=(-92, -22) if tau < 2 else (-118, -4),
                    textcoords="offset points", color=ORANGE, fontsize=10.5)
    axes[0].set_ylabel(r"$\psi/\psi_{\rm in}$（无源 $q=0$）")
    axes[0].legend(frameon=False, fontsize=10, loc="upper right")
    axes[0].set_ylim(-0.45, 1.08)
    save(fig, "nfvm-03-cell-schemes")


# ---------------------------------------------------------------- 图6.2-4
def fig_interface():
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    dP, dN, DP, DN = 1.6, 1.4, 1.0, 4.0
    phiP, phiN = 3.0, 1.0
    phif = (DP / dP * phiP + DN / dN * phiN) / (DP / dP + DN / dN)
    ax.add_patch(Rectangle((-2 * dP, 0), 2 * dP, 3.7, fc=FILL_P, ec="none"))
    ax.add_patch(Rectangle((0, 0), 2 * dN, 3.7, fc="#fde6cf", ec="none"))
    ax.axvline(0, color=NAVY, lw=2.4)
    ax.plot([-dP, 0, dN], [phiP, phif, phiN], color=INK, lw=2.4, label="通量连续时的分段线性分布")
    ax.plot([-dP, dN], [phiP, phiN], color=GREY, lw=1.4, ls=":", label="跨界面直接连线（忽略材料跳变）")
    for x, y, s in [(-dP, phiP, r"$\phi_P$"), (dN, phiN, r"$\phi_N$"), (0, phif, r"$\phi_f$")]:
        ax.plot(x, y, "o", color=NAVY, ms=8, zorder=5)
        text(ax, P(x + 0.22, y + 0.2), s, color=NAVY, size=13)
    text(ax, P(-2.45, 1.0), r"单元 $P$" "\n" r"$D_P$（小）" "\n" "梯度陡", size=11.5)
    text(ax, P(2.1, 2.2), r"单元 $N$" "\n" r"$D_N=4D_P$" "\n" "梯度缓", size=11.5)
    arrow(ax, P(-0.55, 0.55), P(0.55, 0.55), color=ORANGE, lw=2.8, ms=18)
    text(ax, P(0, 0.86), r"$J_n$（两侧相同）", color=ORANGE, size=11.5, box=True)
    for a, b, s in [(-dP, 0, r"$d_{Pf}$"), (0, dN, r"$d_{Nf}$")]:
        arrow(ax, P(a, 0.2), P(b, 0.2), color=GREY, lw=1.2, style="<|-|>", ms=10)
        text(ax, P(0.5 * (a + b), 0.36), s, color=GREY, size=12)
    ax.set_xlim(-2 * dP, 2 * dN)
    ax.set_ylim(0, 3.7)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylabel(r"$\phi$")
    ax.legend(frameon=False, fontsize=10, loc="upper right")
    save(fig, "nfvm-04-interface-diffusion")


# ---------------------------------------------------------------- 图6.4-1
def fig_boundary():
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    bare(ax)
    ax.add_patch(Rectangle((0, 0), 3.4, 3.0, fc=FILL_P, ec=NAVY, lw=2.0))
    ax.plot([3.4, 3.4], [-0.3, 3.3], color=INK, lw=4)
    for y in np.linspace(-0.2, 3.1, 12):
        ax.plot([3.4, 3.62], [y, y + 0.2], color=INK, lw=1)
    ax.plot(1.4, 1.5, "o", color=NAVY, ms=8)
    text(ax, P(1.4, 1.12), r"$\phi_P,\ D_P$", color=NAVY, size=13)
    ax.plot(3.4, 1.5, "o", color=INK, ms=9, mfc="white", mew=2, zorder=8)
    text(ax, P(3.05, 1.12), r"$\phi_b$", size=13)
    arrow(ax, P(1.4, 0.45), P(3.4, 0.45), color=GREY, style="<|-|>", lw=1.3, ms=10)
    text(ax, P(2.4, 0.68), r"$d_{Pb}$", color=GREY, size=12)
    arrow(ax, P(2.75, 2.45), P(4.6, 2.45), color=TEAL, lw=2.8, ms=18)
    text(ax, P(5.35, 2.45), r"出射偏流 $J^+$", color=TEAL, size=12)
    arrow(ax, P(4.6, 1.95), P(2.75, 1.95), color=ORANGE, lw=2.8, ms=18)
    text(ax, P(5.35, 1.95), r"入射偏流 $J^-$", color=ORANGE, size=12)
    text(ax, P(1.55, 3.35), r"边界单元 $P$（面积 $A_b$）", size=12)
    text(ax, P(5.9, 0.85), "真空：$J^-=0$\n返照：$J^-=\\beta J^+$\n反射：$J_n=0$\n给定入射：$J^-=\\bar J^-$", size=11.5)
    text(ax, P(2.3, -0.55), r"$J_n=J^+-J^-=\dfrac{D_P}{d_{Pb}}(\phi_P-\phi_b)$", size=12.5)
    ax.set_xlim(-0.3, 7.2)
    ax.set_ylim(-1.0, 3.7)
    save(fig, "nfvm-05-boundary-partial-current")


# ---------------------------------------------------------------- 图6.6-1
def fig_time_amplification():
    fig, ax = plt.subplots(figsize=(8.4, 4.2))
    z = np.linspace(-12, 0, 600)
    ax.plot(z, np.exp(z), color=INK, lw=2.2, label=r"精确解 $e^{z}$")
    ax.plot(z, 1 / (1 - z), color=TEAL, lw=2.2, label="后向 Euler")
    ax.plot(z, (1 + z / 2) / (1 - z / 2), color=ORANGE, lw=2.2, ls="--", label="Crank–Nicolson")
    zf = np.linspace(-2, 0, 100)
    ax.plot(zf, 1 + zf, color=PURPLE, lw=1.8, ls=":", label="前向 Euler（$z<-2$ 失稳）")
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(-2, color=GREY, lw=0.8, ls=":")
    ax.set_xlim(-12, 0)
    ax.set_ylim(-1.05, 1.08)
    ax.set_xlabel(r"$z=\lambda\,\Delta t$（衰减模态 $y'=\lambda y,\ \lambda<0$）")
    ax.set_ylabel("单步放大因子 $R(z)$")
    ax.text(-11.6, -0.9, "刚性模态：CN 放大因子趋于 $-1$（正负交替振荡）", color=ORANGE, fontsize=10.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=10, loc="upper left")
    save(fig, "nfvm-06-time-amplification")


# ---------------------------------------------------------------- 图6.6-2
def spectral(c, lam):
    a = np.arctan(lam) / lam
    si = c * a
    dsa = c * np.abs(a * (1 + lam ** 2 / 3) - 1) / (1 - c + lam ** 2 / 3)
    return si, dsa


def fig_iteration():
    fig, ax = plt.subplots(figsize=(8.4, 4.2))
    lam = np.logspace(-2, 2, 500)
    for c, ls in [(0.99, "-"), (0.8, "--")]:
        si, dsa = spectral(c, lam)
        ax.plot(lam, si, color=ORANGE, lw=2.2, ls=ls, label="源迭代，$c=%g$" % c)
        ax.plot(lam, dsa, color=TEAL, lw=2.2, ls=ls, label="源迭代 + DSA，$c=%g$" % c)
    ax.axhline(0.2247, color=GREY, lw=1, ls=":")
    ax.text(0.011, 0.245, "0.2247（DSA 在 $c=1$ 时的上界）", color=GREY, fontsize=10)
    ax.set_xscale("log")
    ax.set_xlim(1e-2, 1e2)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"误差的空间波数 $\lambda/\Sigma_t$（左：长波；右：短波）")
    ax.set_ylabel(r"单次迭代误差放大因子 $|\omega|$")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=10, loc="center right")
    save(fig, "nfvm-07-source-iteration-spectrum")


if __name__ == "__main__":
    fig_control_volume()
    fig_sweep()
    fig_schemes()
    fig_interface()
    fig_boundary()
    fig_time_amplification()
    fig_iteration()
    lam = np.logspace(-3, 3, 20000)
    for c in (0.8, 0.99, 1.0 - 1e-9):
        si, dsa = spectral(c, lam)
        print(f"c={c:.3f}: rho_SI={si.max():.4f} rho_DSA={dsa.max():.4f}")
