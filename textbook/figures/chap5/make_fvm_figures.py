# -*- coding: utf-8 -*-
"""生成第5章 5.2 节的中位对偶有限体积示意图（SVG）。

用法：python make_fvm_figures.py [PNG预览目录]
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon

OUT = Path(__file__).resolve().parent
PREVIEW = Path(sys.argv[1]) if len(sys.argv) > 1 else None

plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "path",
    "svg.hashsalt": "chap5-fvm",
    "axes.unicode_minus": False,
})

INK, NAVY, TEAL = "#243642", "#0d3f60", "#137c8b"
GRID, ORANGE, PURPLE, GREY = "#9bb2c0", "#d66b38", "#7b5ea7", "#6b7f8c"
FILLS = ["#d6eef2", "#fde6cf", "#e3dcf2", "#dcefd8", "#fbdde2"]


def P(x, y):
    return np.array([x, y], float)


def mid(p, q):
    return 0.5 * (p + q)


def centroid(pts):
    x, y = np.array(pts).T
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    area = cr.sum() / 2
    return P(((x + np.roll(x, -1)) * cr).sum(), ((y + np.roll(y, -1)) * cr).sum()) / (6 * area)


def area_vector(p, q):
    """逆时针边界上线段 p->q 的外法向有向面积矢量 (dy, -dx)。"""
    d = q - p
    return P(d[1], -d[0])


def new_fig(w, h, ncols=1, **kw):
    fig, ax = plt.subplots(1, ncols, figsize=(w, h), **kw)
    axes = np.atleast_1d(ax)
    for a in axes:
        a.set_aspect("equal")
        a.axis("off")
    return fig, (axes if ncols > 1 else axes[0])


def poly(ax, pts, fc="none", ec=GRID, lw=1.4, ls="-", z=1, alpha=1.0):
    ax.add_patch(Polygon(np.array(pts), closed=True, fc=fc, ec=ec, lw=lw, ls=ls, zorder=z, alpha=alpha))


def line(ax, p, q, color=INK, lw=1.4, ls="-", z=3):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=color, lw=lw, ls=ls, zorder=z, solid_capstyle="round")


def arrow(ax, p, q, color=ORANGE, lw=2.0, z=6, style="-|>", rad=0.0, ms=14):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=ms, color=color, lw=lw,
                                 zorder=z, shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))


def dot(ax, p, color=NAVY, size=6, hollow=False, marker="o", z=7):
    ax.plot(*p, marker=marker, ms=size, mfc="white" if hollow else color, mec=color, mew=1.4, ls="none", zorder=z)


def text(ax, p, s, color=INK, size=11, ha="center", va="center", box=False, weight="normal", z=9):
    bbox = dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85) if box else None
    ax.text(p[0], p[1], s, color=color, fontsize=size, ha=ha, va=va, zorder=z, bbox=bbox, weight=weight)


def save(fig, name):
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    if PREVIEW:
        fig.savefig(PREVIEW / f"{name}.png", bbox_inches="tight", pad_inches=0.08, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- 图1 对偶控制体
def fig_dual_cell():
    fig, (ax, bx) = new_fig(12, 5.6, 2, gridspec_kw={"width_ratios": [1.35, 1]})
    a = P(0, 0)
    ring = [P(2.1, -0.1), P(2.2, 1.6), P(0.5, 1.9), P(-1.6, 1.4), P(-2.0, -0.3), P(-0.9, -1.8), P(1.2, -1.7)]
    cells = [[a, ring[0], ring[1], ring[2]], [a, ring[2], ring[3]], [a, ring[3], ring[4]],
             [a, ring[4], ring[5], ring[6]], [a, ring[6], ring[0]]]
    for k, c in enumerate(cells):
        poly(ax, c, ec=GRID, lw=1.6)
        xc, mp, mm = centroid(c), mid(a, c[1]), mid(a, c[-1])
        poly(ax, [a, mp, xc, mm], fc=FILLS[k], ec="none", z=2)
        line(ax, mp, xc, TEAL, 2.8, z=4)
        line(ax, xc, mm, TEAL, 2.8, z=4)
        line(ax, a, mp, GREY, 1.2, "--")
        dot(ax, mp, TEAL, 6, hollow=True)
        dot(ax, xc, TEAL, 6, marker="s")
        text(ax, centroid([a, mp, xc, mm]), rf"$\Omega_{{a,{k + 1}}}$", NAVY, 12)
        out = centroid(c)
        text(ax, out + 0.55 * (out - a) / np.linalg.norm(out - a), rf"$\Omega_{k + 1}$", GREY, 12)
    for p in ring:
        dot(ax, p, GRID, 7)
    dot(ax, a, NAVY, 9)
    text(ax, P(0.22, -0.2), r"$a$", NAVY, 14, weight="bold", box=True)
    xc1, mp1 = centroid(cells[0]), mid(a, ring[0])
    ax.annotate(r"单元形心 $\mathbf{x}_c$", xy=xc1, xytext=(2.55, 0.55), fontsize=11, color=TEAL,
                arrowprops=dict(arrowstyle="-", color=TEAL, lw=0.8), zorder=9)
    ax.annotate(r"边中点 $\mathbf{m}$", xy=mp1, xytext=(2.4, -0.8), fontsize=11, color=TEAL,
                arrowprops=dict(arrowstyle="-", color=TEAL, lw=0.8), zorder=9)
    ax.set_xlim(-2.4, 3.6)
    ax.set_ylim(-2.2, 2.3)
    ax.set_title(r"(a) 节点 $a$ 的控制体 $\Omega_a=\cup_e\,\Omega_{a,e}$（粗线为内部对偶面 $\Gamma_{a,e}$）",
                 fontsize=12.5, color=NAVY)

    tri = [P(0, 0), P(2.4, 0.2), P(0.9, 2.0)]
    quad = [P(3.1, 0.0), P(5.5, 0.0), P(5.9, 2.0), P(3.5, 2.0)]
    for elem in (tri, quad):
        n = len(elem)
        xc = centroid(elem)
        for i in range(n):
            v = elem[i]
            poly(bx, [v, mid(v, elem[(i + 1) % n]), xc, mid(v, elem[i - 1])], fc=FILLS[i], ec=TEAL, lw=1.6)
            text(bx, centroid([v, mid(v, elem[(i + 1) % n]), xc, mid(v, elem[i - 1])]), f"{i + 1}", NAVY, 12)
        poly(bx, elem, ec=INK, lw=1.6, z=3)
        for i, v in enumerate(elem):
            dot(bx, v)
            d = (v - xc) / np.linalg.norm(v - xc)
            text(bx, v + 0.23 * d, f"{i + 1}", INK, 11)
        dot(bx, xc, TEAL, 6, marker="s")
    text(bx, P(1.15, -0.65), "三角形：三块面积相等\n" + r"$|\Omega_{a,e}|=A_e/3$", INK, 11.5)
    text(bx, P(4.5, -0.65), "平行四边形：四块面积相等\n" + r"$|\Omega_{a,e}|=A_e/4$", INK, 11.5)
    bx.set_xlim(-0.4, 6.3)
    bx.set_ylim(-1.1, 2.6)
    bx.set_title("(b) 单个原始单元被划分为若干子控制体", fontsize=12.5, color=NAVY)
    fig.tight_layout(w_pad=1.0)
    save(fig, "fvm-01-dual-control-volume")


# ---------------------------------------------------------------- 图2 子控制体与有向面积
def fig_sub_volume():
    fig, ax = new_fig(8.6, 6.4)
    q = [P(0, 0), P(5.0, 0.3), P(5.6, 3.9), P(0.9, 3.3)]
    a, b, c, d = q
    xc, mp, mm = centroid(q), mid(a, b), mid(a, d)
    poly(ax, q, ec=GRID, lw=1.8)
    line(ax, mid(b, c), xc, GRID, 1.2, ":")
    line(ax, mid(c, d), xc, GRID, 1.2, ":")
    poly(ax, [a, mp, xc, mm], fc=FILLS[0], ec="none", z=2)
    line(ax, a, mp, PURPLE, 2.4, "--")
    line(ax, mm, a, PURPLE, 2.4, "--")
    line(ax, mp, xc, TEAL, 3.2)
    line(ax, xc, mm, TEAL, 3.2)
    # 逆时针走向
    for p0, p1, col in ((a, mp, PURPLE), (mp, xc, TEAL), (xc, mm, TEAL), (mm, a, PURPLE)):
        arrow(ax, p0 + 0.66 * (p1 - p0), p0 + 0.74 * (p1 - p0), col, 1.0, ms=18)
    for k, (p0, p1) in enumerate(((mp, xc), (xc, mm)), start=1):
        xs, A = mid(p0, p1), area_vector(p0, p1)
        arrow(ax, xs, xs + 0.55 * A)
        dot(ax, xs, ORANGE, 7, marker="D")
        off = P(0.62, 0.12) if k == 1 else P(0.05, 0.3)
        text(ax, xs + 0.55 * A + off, rf"$\mathbf{{A}}_{{s_{k}}}$", ORANGE, 14)
        off = P(-0.4, -0.05) if k == 1 else P(0.05, -0.3)
        text(ax, xs + off, rf"$\mathbf{{x}}_{{s_{k}}}$", ORANGE, 12.5, box=True)
    for p in (b, c, d):
        dot(ax, p, GRID, 8)
    dot(ax, a, NAVY, 10)
    for p in (mp, mm):
        dot(ax, p, TEAL, 8, hollow=True)
    dot(ax, xc, TEAL, 8, marker="s")
    text(ax, a + P(-0.22, -0.22), r"$a$", NAVY, 15, weight="bold")
    text(ax, b + P(0.45, -0.15), r"$a{+}1$", INK, 12.5)
    text(ax, c + P(0.3, 0.2), r"$a{+}2$", INK, 12.5)
    text(ax, d + P(-0.3, 0.2), r"$a{-}1$", INK, 12.5)
    text(ax, mp + P(0.1, -0.32), r"$\mathbf{m}_{a+}$", TEAL, 13)
    text(ax, mm + P(-0.45, 0.05), r"$\mathbf{m}_{a-}$", TEAL, 13)
    text(ax, xc + P(0.33, 0.25), r"$\mathbf{x}_c$", TEAL, 13)
    text(ax, centroid([a, mp, xc, mm]) + P(-0.2, -0.1), r"$\Omega_{a,e}$", NAVY, 15)
    text(ax, P(3.95, 2.45), r"$\Omega_e$  $(\rho_{0e},c_{0e},\mathbf{M}_e)$", GREY, 11.5)
    line(ax, P(-0.5, -0.85), P(0.1, -0.85), TEAL, 3.2)
    text(ax, P(0.22, -0.85), r"内部对偶面 $\Gamma_{a,e}=s_1\cup s_2$（需要计算通量）", INK, 11, ha="left")
    line(ax, P(-0.5, -1.25), P(0.1, -1.25), PURPLE, 2.4, "--")
    text(ax, P(0.22, -1.25), "内部半边（相邻单元贡献相互抵消，不必计算）", INK, 11, ha="left")
    ax.set_xlim(-1.1, 6.3)
    ax.set_ylim(-1.5, 4.4)
    save(fig, "fvm-02-subvolume-area-vector")


# ---------------------------------------------------------------- 图3 通量抵消
def fig_cancellation():
    fig, (ax, bx) = new_fig(12, 4.8, 2)
    a, b, c = P(0, 0), P(4, 0), P(1.8, 3.2)
    tri = [a, b, c]
    xc, mab, mca, mbc = centroid(tri), mid(a, b), mid(c, a), mid(b, c)
    poly(ax, [a, mab, xc, mca], fc=FILLS[0], ec="none")
    poly(ax, [b, mbc, xc, mab], fc=FILLS[1], ec="none")
    poly(ax, tri, ec=INK, lw=1.5, z=3)
    line(ax, xc, mca, GREY, 1.2, "--")
    line(ax, xc, mbc, GREY, 1.2, "--")
    line(ax, mab, xc, TEAL, 3.4)
    xs, A = mid(mab, xc), area_vector(mab, xc)
    arrow(ax, xs + P(0, 0.12), xs + P(0, 0.12) + 0.95 * A, NAVY)
    arrow(ax, xs - P(0, 0.12), xs - P(0, 0.12) - 0.95 * A, ORANGE)
    text(ax, xs + P(1.35, 0.3), r"$\mathbf{A}_{s}^{(a)}$", NAVY, 13)
    text(ax, xs + P(-1.05, -0.38), r"$\mathbf{A}_{s}^{(b)}=-\mathbf{A}_{s}^{(a)}$", ORANGE, 13, box=True)
    for p, s, off in ((a, r"$a$", P(-0.2, -0.15)), (b, r"$b$", P(0.2, -0.15)), (c, r"$c$", P(0, 0.25))):
        dot(ax, p)
        text(ax, p + off, s, NAVY, 14)
    dot(ax, xc, TEAL, 7, marker="s")
    text(ax, P(1.05, 1.05), r"$\Omega_{a,e}$", NAVY, 13)
    text(ax, P(3.05, 0.35), r"$\Omega_{b,e}$", ORANGE, 13)
    text(ax, P(2, -0.6), r"$\mathbf{F}(\mathbf{x}_s)\cdot\mathbf{A}_s^{(a)}+\mathbf{F}(\mathbf{x}_s)\cdot\mathbf{A}_s^{(b)}=0$", INK, 12.5)
    ax.set_xlim(-0.5, 4.5)
    ax.set_ylim(-0.95, 3.6)
    ax.set_title("(a) 同一单元、相邻节点：局部通量守恒", fontsize=12.5, color=NAVY)

    a, b, l, r = P(0, 0), P(0, 3.0), P(-2.6, 1.2), P(2.6, 1.6)
    e1, e2 = [a, b, l], [a, r, b]
    m, gap = mid(a, b), 0.16
    for elem, other, fc, sgn, name in ((e1, l, FILLS[0], -1, "e_1"), (e2, r, FILLS[1], 1, "e_2")):
        shift = P(sgn * gap, 0)
        poly(bx, [p + shift for p in elem], ec=INK, lw=1.4, z=3)
        xc = centroid(elem)
        sub = [p + shift for p in (a, mid(a, other), xc, m)]
        poly(bx, sub, fc=fc, ec="none", z=2)
        line(bx, sub[1], sub[2], TEAL, 2.8)
        line(bx, sub[2], sub[3], TEAL, 2.8)
        line(bx, a + shift, m + shift, PURPLE, 3.0, "--")
        dot(bx, a + shift)
        dot(bx, b + shift)
        dot(bx, other + shift, GRID)
        text(bx, centroid(sub) + P(0, 0.12), rf"$\Omega_{{a,{name}}}$", NAVY, 13)
        text(bx, P(sgn * 1.25, 1.95), rf"$\Omega_{{{name}}}$", GREY, 13)
    arrow(bx, P(-gap, 0.52), P(-gap + 0.75, 0.52), NAVY)
    arrow(bx, P(gap, 0.36), P(gap - 0.75, 0.36), ORANGE)
    text(bx, P(0.85, 0.2), r"$\mathbf{n}_{e_1}$", NAVY, 13)
    text(bx, P(-0.9, 0.12), r"$\mathbf{n}_{e_2}$", ORANGE, 13)
    text(bx, P(-gap - 0.15, -0.18), r"$a$", NAVY, 14)
    text(bx, P(gap + 0.15, -0.18), r"$a$", NAVY, 14)
    text(bx, P(0, -0.6), r"$\mathbf{F}_{e_1}\cdot\mathbf{n}_{e_1}+\mathbf{F}_{e_2}\cdot\mathbf{n}_{e_2}=0$（界面法向通量连续）", INK, 12.5)
    bx.set_xlim(-2.9, 2.9)
    bx.set_ylim(-0.95, 3.4)
    bx.set_title("(b) 同一节点、相邻单元：半边通量抵消（两单元拉开绘制）", fontsize=12.5, color=NAVY)
    fig.tight_layout(w_pad=2.0)
    save(fig, "fvm-03-flux-cancellation")


# ---------------------------------------------------------------- 图4 等参映射
def fig_mapping():
    fig, (ax, bx) = new_fig(11, 4.6, 2)
    ref = [P(-1, -1), P(1, -1), P(1, 1), P(-1, 1)]
    phys = [P(0, 0), P(4.6, 0.2), P(3.7, 3.4), P(0.6, 2.4)]

    def shape(xi):
        x, e = xi
        return 0.25 * np.array([(1 - x) * (1 - e), (1 + x) * (1 - e), (1 + x) * (1 + e), (1 - x) * (1 + e)])

    def forward(xi):
        return shape(xi) @ np.array(phys)

    def inverse(p):
        xi = np.zeros(2)
        for _ in range(30):
            J = np.column_stack([(forward(xi + d) - forward(xi - d)) / 2e-6 for d in np.eye(2) * 1e-6])
            xi = xi + np.linalg.solve(J, p - forward(xi))
        return xi

    a = phys[0]
    xc, mp, mm = centroid(phys), mid(a, phys[1]), mid(a, phys[3])
    segs = [(mp, xc), (xc, mm)]
    for axis, to in ((ax, inverse), (bx, lambda p: p)):
        outline = ref if axis is ax else phys
        for s in np.linspace(-1, 1, 5):
            for pts in ([P(s, t) for t in np.linspace(-1, 1, 30)], [P(t, s) for t in np.linspace(-1, 1, 30)]):
                xy = np.array(pts if axis is ax else [forward(p) for p in pts])
                axis.plot(*xy.T, color=GRID, lw=0.7, ls=":", zorder=1)
        poly(axis, outline, ec=INK, lw=1.6, z=3)
        sub = []
        for p0, p1 in ((a, mp), (mp, xc), (xc, mm), (mm, a)):
            sub += [to(p0 + t * (p1 - p0)) for t in np.linspace(0, 1, 20)]
        poly(axis, sub, fc=FILLS[0], ec="none", z=2)
        for k, (p0, p1) in enumerate(segs, start=1):
            xy = np.array([to(p0 + t * (p1 - p0)) for t in np.linspace(0, 1, 30)])
            axis.plot(*xy.T, color=TEAL, lw=3, zorder=4)
            s = to(mid(p0, p1))
            dot(axis, s, ORANGE, 8, marker="D")
            text(axis, s + (P(0.17, -0.02) if axis is ax else P(0.36, -0.05)) if k == 1
                 else s + (P(0.02, 0.17) if axis is ax else P(0.05, 0.3)),
                 (rf"$\xi_{{s_{k}}}$" if axis is ax else rf"$\mathbf{{x}}_{{s_{k}}}$"), ORANGE, 13, box=True)
        for i, v in enumerate(outline):
            dot(axis, v)
            d = v - centroid(outline)
            text(axis, v + (0.17 if axis is ax else 0.28) * d / np.linalg.norm(d), f"{i + 1}", NAVY, 13)
        dot(axis, to(xc), TEAL, 7, marker="s")
    arrow(ax, P(-1.05, -1.42), P(-0.45, -1.42), INK, 1.2)
    arrow(ax, P(-1.42, -1.05), P(-1.42, -0.45), INK, 1.2)
    text(ax, P(-0.3, -1.42), r"$\xi$", INK, 13)
    text(ax, P(-1.42, -0.3), r"$\eta$", INK, 13)
    ax.set_xlim(-1.7, 1.7)
    ax.set_ylim(-1.65, 1.35)
    bx.set_xlim(-0.6, 5.2)
    bx.set_ylim(-0.6, 3.9)
    ax.set_title("(a) 参考单元：形函数在此定义", fontsize=12.5, color=NAVY)
    bx.set_title("(b) 物理单元：对偶面积分点在此给定", fontsize=12.5, color=NAVY)
    fig.tight_layout(w_pad=4.0)
    p0, p1 = ax.get_position(), bx.get_position()
    y = 0.5 * (p0.y0 + p0.y1)
    for s0, s1, dy, label, ty in (
            (p0.x1 - 0.005, p1.x0 + 0.005, 0.07, r"$\mathbf{x}=\sum N_b(\xi)\,\mathbf{x}_b$", 0.125),
            (p1.x0 + 0.005, p0.x1 - 0.005, -0.07, "Newton 反解 " + r"$\xi_s$", -0.125)):
        fig.add_artist(FancyArrowPatch((s0, y + dy), (s1, y + dy), transform=fig.transFigure,
                                       arrowstyle="-|>", mutation_scale=16, color=ORANGE, lw=1.6))
        fig.text(0.5 * (s0 + s1), y + ty, label, ha="center", va="center", fontsize=11, color=ORANGE)
    save(fig, "fvm-04-isoparametric-mapping")


# ---------------------------------------------------------------- 图6 模板对比
def fig_stencil():
    fig, (ax, bx) = new_fig(10, 4.9, 2)
    cases = [
        (ax, "(a) 中位对偶 FVM", {0: r"$3$", 1: r"$-\frac{1}{2}$", 2: r"$-\frac{1}{4}$"}, True),
        (bx, r"(b) $Q_1$ 有限元（对照）", {0: r"$\frac{8}{3}$", 1: r"$-\frac{1}{3}$", 2: r"$-\frac{1}{3}$"}, False),
    ]
    for axis, title, w, dual in cases:
        for s in (-1, 0, 1):
            line(axis, P(s, -1), P(s, 1), GRID, 1.6, z=1)
            line(axis, P(-1, s), P(1, s), GRID, 1.6, z=1)
        if dual:
            poly(axis, [P(-.5, -.5), P(.5, -.5), P(.5, .5), P(-.5, .5)], fc=FILLS[0], ec=TEAL, lw=2.8, z=2)
        else:
            poly(axis, [P(-1, -1), P(1, -1), P(1, 1), P(-1, 1)], fc=FILLS[1], ec=ORANGE, lw=2.2, z=2, alpha=0.55)
            line(axis, P(-1, 0), P(1, 0), GRID, 1.6, z=2)
            line(axis, P(0, -1), P(0, 1), GRID, 1.6, z=2)
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                k = abs(i) + abs(j)
                col = NAVY if k == 0 else (TEAL if k == 1 else PURPLE)
                axis.plot(i, j, "o", ms=31 if k == 0 else 28, mfc="white", mec=col, mew=2, zorder=7)
                text(axis, P(i, j), w[k], col, 13 if k == 0 else 14)
        axis.set_xlim(-1.35, 1.35)
        axis.set_ylim(-1.35, 1.35)
        axis.set_title(title, fontsize=12.5, color=NAVY)
    text(ax, P(0.25, 0.3), r"$\Omega_a$", NAVY, 13)
    fig.text(0.5, 0.0, r"正方形均匀网格、$\mathbf{M}=0$、$\rho_0=1$：内部节点的刚度行 $K_{ab}$（两种格式的行和均为 0）",
             ha="center", fontsize=11.5, color=INK)
    fig.tight_layout(w_pad=2.5)
    save(fig, "fvm-06-stencil")


# ---------------------------------------------------------------- 图5 物理边界
def fig_boundary():
    fig, ax = new_fig(9.6, 5.0)
    l, a, r = P(-3.0, 0), P(0, 0), P(2.6, 0)
    tl, t, tr = P(-2.7, 2.3), P(-0.1, 2.5), P(2.8, 2.2)
    cells = [[l, a, t, tl], [a, r, tr, t]]
    for c, fc in zip(cells, FILLS):
        n = len(c)
        i = next(k for k, p in enumerate(c) if np.allclose(p, a))
        xc, mp, mm = centroid(c), mid(a, c[(i + 1) % n]), mid(a, c[i - 1])
        poly(ax, c, ec=GRID, lw=1.6)
        poly(ax, [a, mp, xc, mm], fc=fc, ec="none", z=2)
        line(ax, mp, xc, TEAL, 3)
        line(ax, xc, mm, TEAL, 3)
        dot(ax, xc, TEAL, 6, marker="s")
        dot(ax, mp, TEAL, 6, hollow=True)
        dot(ax, mm, TEAL, 6, hollow=True)
    for k in np.linspace(-3.15, 2.75, 30):
        line(ax, P(k, -0.02), P(k - 0.17, -0.22), GREY, 0.9, z=1)
    line(ax, l, r, INK, 2.0)
    for end, name in ((l, "f_1"), (r, "f_2")):
        m = mid(a, end)
        line(ax, a, m, ORANGE, 6, z=4)
        x = mid(a, m)
        arrow(ax, x + P(0, -0.08), x + P(0, -0.85), ORANGE)
        text(ax, x + P(0, -1.07), rf"$q_{{n,{name}}},\ \mathbf{{n}}_{{{name}}}$", ORANGE, 13)
        text(ax, x + P(0, 0.22), rf"$A_{{{name}}}/2$", ORANGE, 13, box=True)
    for p in (l, r, tl, t, tr):
        dot(ax, p, GRID, 8)
    dot(ax, a, NAVY, 10)
    text(ax, a + P(0, -0.35), r"$a$", NAVY, 15, weight="bold", box=True)
    text(ax, P(-0.1, 0.75), r"$\Omega_a$", NAVY, 15, box=True)
    text(ax, P(-2.15, 1.55), r"$\Omega_{e_1}$", GREY, 13)
    text(ax, P(2.05, 1.5), r"$\Omega_{e_2}$", GREY, 13)
    text(ax, P(-3.05, -0.55), "物理边界", GREY, 11.5)
    text(ax, P(1.55, 2.75), r"内部对偶面 $\Gamma_{a,e}$", TEAL, 12)
    arrow(ax, P(1.1, 2.55), P(0.75, 1.25), TEAL, 0.9, style="->", ms=10)
    ax.set_xlim(-3.7, 3.2)
    ax.set_ylim(-1.35, 3.0)
    save(fig, "fvm-05-boundary-half-edge")


if __name__ == "__main__":
    fig_dual_cell()
    fig_sub_volume()
    fig_cancellation()
    fig_mapping()
    fig_stencil()
    fig_boundary()
    print("done")
