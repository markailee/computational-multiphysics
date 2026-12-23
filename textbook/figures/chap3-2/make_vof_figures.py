# -*- coding: utf-8 -*-
"""生成第3.8节 VOF 界面捕捉示意图（SVG）：CICSAM 与 SLIC/PLIC。

用法：python make_vof_figures.py [PNG预览目录]

图3.8-1  UDA 三单元模板与有界面值区间
图3.8-2  归一化变量图（NVD）：迎风、下风、HYPER-C、UQ 与 CICSAM 混合区
图3.8-3  混合因子 gamma_f 与界面取向
图3.8-4  一维阶跃输运：迎风、UQ 与 CICSAM（按本节公式数值计算）
图3.8-5  同一圆形界面的 SLIC 与 PLIC 重构
图3.8-6  PLIC：求平面位置 d 与计算穿过单元面的相体积
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Arc, FancyArrowPatch, Polygon, Rectangle

OUT = Path(__file__).resolve().parent
PREVIEW = Path(sys.argv[1]) if len(sys.argv) > 1 else None

plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "path",
    "svg.hashsalt": "chap3-2-vof",
    "axes.unicode_minus": False,
})

INK, NAVY, TEAL = "#243642", "#0d3f60", "#137c8b"
GRID, ORANGE, PURPLE, GREY = "#9bb2c0", "#d66b38", "#7b5ea7", "#6b7f8c"
FILL_P, FILL_N = "#d6eef2", "#f3f6f8"
WATER = "#a9d3e6"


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


# ------------------------------------------------------------ CICSAM 公式（与 MultiphaseModel.cpp 一致）
def hyper_c(xd, co):
    xd = np.asarray(xd, float)
    return np.where((xd > 0) & (xd < 1), np.minimum(xd / co, 1.0), xd)


def uq(xd, co):
    xd = np.asarray(xd, float)
    q = (8 * co * xd + (1 - co) * (6 * xd + 3)) / 8
    return np.where((xd > 0) & (xd < 1), np.minimum(q, hyper_c(xd, co)), xd)


# ---------------------------------------------------------------- 图3.8-1
def fig_uda():
    fig, ax = plt.subplots(figsize=(9.6, 5.4))
    ax.set_xlim(-0.6, 10.6)
    ax.set_ylim(-1.9, 4.6)
    ax.axis("off")
    cu, cd, ca = 0.15, 0.50, 0.90
    H = 3.2  # C=1 对应的高度
    for i, (name, c) in enumerate([("U", cu), ("D", cd), ("A", ca)]):
        x0 = 1.0 + 2.4 * i
        ax.add_patch(Rectangle((x0, 0), 2.4, H, fc="white", ec=GRID, lw=1.2, zorder=1))
        ax.add_patch(Rectangle((x0, 0), 2.4, c * H, fc=WATER, ec=NAVY, lw=1.6, zorder=2))
        text(ax, P(x0 + 1.2, -0.45), {"U": "远上游单元 U", "D": "供体单元 D", "A": "受体单元 A"}[name], size=12)
        text(ax, P(x0 + 1.2, c * H + 0.22), r"$C_%s=%.2f$" % (name, c), color=NAVY, size=12)
    xf = 1.0 + 2.4 * 2
    ax.plot([xf, xf], [-0.1, H + 0.1], color=ORANGE, lw=2.2, zorder=4)
    text(ax, P(xf, H + 0.55), r"面 $f$", color=ORANGE, size=13)
    # 流动方向
    arrow(ax, P(0.2, H + 1.15), P(3.1, H + 1.15), color=PURPLE, lw=3.0, ms=18)
    text(ax, P(1.65, H + 1.5), r"体积通量 $Q_f>0$", color=PURPLE, size=11.5)
    # 候选面值
    cands = [(cd, "迎风", r"$C_f=C_D$：有界但抹平界面", TEAL, 7.7),
             ((cd + ca) / 2, "中心", r"$C_f=\frac{C_D+C_A}{2}$：可能越界", GREY, 8.35),
             (ca, "下风", r"$C_f=C_A$：压缩最强，须限制", ORANGE, 9.0)]
    for c, nm, lab, col, _ in cands:
        ax.plot([xf - 0.35, xf + 0.35], [c * H, c * H], color=col, lw=2.6, zorder=6)
        ax.plot(xf, c * H, "o", color=col, ms=6, zorder=7)
    ax.add_patch(Rectangle((xf - 0.5, cd * H), 1.0, (ca - cd) * H, fc=ORANGE, ec="none", alpha=0.16, zorder=3))
    # 右侧标注
    text(ax, P(8.75, 3.75), "候选面值", color=INK, size=12.5, ha="left")
    for (c, nm, lab, col, _), ypos in zip(cands, [1.0, 2.0, 3.0]):
        ax.annotate("", xy=(xf + 0.42, c * H), xytext=(8.7, ypos),
                    arrowprops=dict(arrowstyle="-", color=col, lw=1.0))
        text(ax, P(8.75, ypos), nm, color=col, size=12, ha="left")
    text(ax, P(4.6, 2.55), r"有界区间 $C_f\in[C_D,C_A]$" "\n" "（浅橙色带）", color=ORANGE, size=10.5)
    ax.annotate("", xy=(xf - 0.5, 2.05), xytext=(5.0, 2.2), arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.1))
    # 说明
    text(ax, P(4.8, -1.3),
         r"归一化：$\widetilde C_D=\dfrac{C_D-C_U}{C_A-C_U}=%.2f$。CICSAM 在有界区间内选择尽量靠近 $C_A$ 的面值，" % ((cd - cu) / (ca - cu)) +
         "\n" + "使界面被“压缩”变陡；界面近似平行于流动方向时则退回较光滑的 UQ 格式。",
         size=11, color=INK)
    save(fig, "vof-01-uda-stencil")


# ---------------------------------------------------------------- 图3.8-2
def fig_nvd():
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    co = 0.3
    x = np.linspace(0, 1, 601)
    ax.fill_between(x, x, 1.0, color=FILL_P, zorder=0, label="有界区域 $\\widetilde C_D\\leq\\widetilde C_f\\leq 1$")
    hc, q = hyper_c(x, co), uq(x, co)
    ax.fill_between(x, q, hc, color=ORANGE, alpha=0.22, zorder=1, label="CICSAM 混合区（UQ 与 HYPER-C 之间）")
    ax.plot(x, x, color=TEAL, lw=2.2, label="迎风 $\\widetilde C_f=\\widetilde C_D$")
    ax.plot(x, np.ones_like(x), color=PURPLE, lw=2.0, ls="--", label="下风 $\\widetilde C_f=1$")
    ax.plot(x, 0.5 * (1 + x), color=GREY, lw=1.8, ls=":", label="中心 $\\widetilde C_f=(1+\\widetilde C_D)/2$")
    ax.plot(x, q, color=NAVY, lw=2.4, label="UQ（$Co_D=%.1f$）" % co)
    ax.plot(x, hc, color=ORANGE, lw=2.6, label="HYPER-C（$Co_D=%.1f$）" % co)
    ax.plot([0, 1], [0, 1], "o", color=INK, ms=6, zorder=8)
    text(ax, P(0.04, -0.075), "(0,0)", size=10, ha="left")
    text(ax, P(1.0, 1.045), "(1,1)", size=10, ha="right")
    text(ax, P(0.0, 1.075), r"$\widetilde C_D\geq Co_D$ 时 HYPER-C 饱和为 1（下风）", size=10.5, color=ORANGE, ha="left")
    text(ax, P(0.62, 0.22), r"$\widetilde C_f<\widetilde C_D$：越出有界区域", size=10.5, color=GREY)
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.1, 1.11)
    ax.set_xlabel(r"$\widetilde C_D=(C_D-C_U)/(C_A-C_U)$", fontsize=12)
    ax.set_ylabel(r"$\widetilde C_f$", fontsize=12)
    ax.set_aspect("equal")
    ax.grid(color="#e4ecf1", lw=0.8)
    ax.legend(loc="upper left", fontsize=9.5, frameon=False, bbox_to_anchor=(1.02, 1.0))
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    save(fig, "vof-02-nvd")


# ---------------------------------------------------------------- 图3.8-3
def fig_gamma():
    fig = plt.figure(figsize=(12.6, 4.1))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.15], wspace=0.2)
    cases = [(0.0, r"(a) 界面垂直于流动" "\n" r"$\theta=0^\circ,\ \cos^2\theta=1$" "\n" "取 HYPER-C"),
             (45.0, r"(b) 界面倾斜" "\n" r"$\theta=45^\circ,\ \cos^2\theta=0.5$" "\n" "两者各占一半"),
             (90.0, r"(c) 界面平行于流动" "\n" r"$\theta=90^\circ,\ \cos^2\theta=0$" "\n" "取 UQ")]
    for k, (th, title) in enumerate(cases):
        ax = fig.add_subplot(gs[0, k])
        bare(ax)
        ax.set_xlim(-0.2, 4.2)
        ax.set_ylim(-0.3, 3.5)
        for i in range(4):
            for j in range(3):
                role = None
                if (i, j) == (1, 1):
                    role = "D"
                elif (i, j) == (2, 1):
                    role = "A"
                fc = FILL_P if role == "D" else ("#fbe6d9" if role == "A" else "white")
                ax.add_patch(Rectangle((i, j), 1, 1, fc=fc, ec=GRID, lw=1.1, zorder=1))
        cD, cA = P(1.5, 1.5), P(2.5, 1.5)
        # 界面：过面 f 附近，法向 n 与 d 夹角为 theta（n 指向受体侧外侧）
        t = np.deg2rad(th)
        n = P(np.cos(t), np.sin(t))
        tang = P(-n[1], n[0])
        pc = P(2.0, 1.5) if th < 80 else P(2.0, 1.8)
        a, b = pc - 2.6 * tang, pc + 2.6 * tang
        clip = Rectangle((0, 0), 4, 3, transform=ax.transData)
        # 流体侧（n 反向）半平面的浅色填充
        big = [a, b, b - 6.0 * n, a - 6.0 * n]
        wp = Polygon(big, closed=True, fc=WATER, ec="none", alpha=0.45, zorder=0)
        ax.add_patch(wp)
        wp.set_clip_path(clip)
        (ln,) = ax.plot([a[0], b[0]], [a[1], b[1]], color=NAVY, lw=3.0, zorder=5)
        ln.set_clip_path(clip)
        arrow(ax, cD, cA, color=PURPLE, lw=2.6, ms=15)
        text(ax, P(2.0, 1.2), r"$\mathbf{d}$", color=PURPLE, size=12.5)
        n0 = pc + (P(0, 0.55) if th < 1 else P(0, 0))
        arrow(ax, n0, n0 + 0.8 * n, color=TEAL, lw=2.4, ms=14)
        text(ax, n0 + 1.02 * n + P(0.02, 0.0), r"$\mathbf{n}$", color=TEAL, size=12.5)
        ax.plot(*cD, "o", color=NAVY, ms=5, zorder=7)
        ax.plot(*cA, "o", color=ORANGE, ms=5, zorder=7)
        text(ax, P(1.15, 1.2), "D", color=NAVY, size=12)
        text(ax, P(2.85, 1.2), "A", color=ORANGE, size=12)
        text(ax, P(2.0, 3.28), title.split("\n")[0], size=11.5)
        text(ax, P(2.0, -0.12), "\n".join(title.split("\n")[1:]), size=10.5, va="top")
        ax.set_clip_on(True)
    ax = fig.add_subplot(gs[0, 3])
    th = np.linspace(0, 90, 181)
    c2 = np.cos(np.deg2rad(th)) ** 2
    ax.plot(th, np.minimum(1.0 * c2, 1), color=ORANGE, lw=2.6, label=r"$k_\gamma=1$")
    ax.plot(th, np.minimum(1.5 * c2, 1), color=TEAL, lw=2.0, ls="--", label=r"$k_\gamma=1.5$")
    ax.axhline(0, color=GREY, lw=0.8)
    ax.fill_between(th, 0, np.minimum(1.0 * c2, 1), color=ORANGE, alpha=0.12)
    ax.text(5, 0.2, "阴影：HYPER-C\n权重 $\\gamma_f$", color=ORANGE, fontsize=10.5)
    ax.text(64, 0.4, "空白：UQ\n权重 $1-\\gamma_f$", color=NAVY, fontsize=10.5)
    ax.set_xlim(0, 90)
    ax.set_ylim(-0.03, 1.08)
    ax.set_xticks([0, 30, 60, 90])
    ax.set_xlabel(r"$\theta$：$\mathbf{n}$ 与 $\mathbf{d}$ 的夹角 / (°)", fontsize=11)
    ax.set_ylabel(r"$\gamma_f$", fontsize=12)
    ax.set_title(r"(d) $\gamma_f=\min(k_\gamma\cos^2\theta,1)$", fontsize=11.5)
    ax.legend(fontsize=10, loc="upper right", bbox_to_anchor=(1.0, 0.88))
    ax.grid(color="#e4ecf1", lw=0.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    save(fig, "vof-03-gamma-orientation")


# ---------------------------------------------------------------- 图3.8-4
def advect_1d(scheme, n=100, co=0.25, shift=0.35, x_front=0.25):
    """一维常速输运 C_t + u C_x = 0；左边界入流 C=1，右边界零梯度。返回 x, C。"""
    dx = 1.0 / n
    x = (np.arange(n) + 0.5) * dx
    c = np.where(x < x_front, 1.0, 0.0)
    steps = int(round(shift / (co * dx)))  # u=1, dt=co*dx
    for _ in range(steps):
        cg = np.concatenate([[1.0, 1.0], c, [c[-1]]])  # 两个入流虚单元 + 一个出流虚单元
        # 面 f 位于 cg[i+1] 与 cg[i+2] 之间，i=-1..n-1；供体=cg[i+1]，受体=cg[i+2]，远上游=cg[i]
        cf = np.empty(n + 1)
        for k in range(n + 1):
            cU, cD, cA = cg[k], cg[k + 1], cg[k + 2]
            if scheme == "upwind":
                cf[k] = cD
                continue
            span = cA - cU
            if abs(span) < 1e-12:
                cf[k] = cD
                continue
            xd = (cD - cU) / span
            if not (0 < xd < 1):
                cf[k] = cD
                continue
            xf = float(uq(xd, co)) if scheme == "uq" else float(hyper_c(xd, co))  # 一维 n∥d：CICSAM 中 gamma_f=1
            beta = np.clip((xf - xd) / (1 - xd), 0, 1)
            cf[k] = (1 - beta) * cD + beta * cA
        c = np.clip(c - co * (cf[1:] - cf[:-1]), 0.0, 1.0)
    return x, c, x_front + shift


def fig_1d():
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw=dict(width_ratios=[1.35, 1.0]))
    ax = axes[0]
    stats = {}
    for sch, col, mk, lab in [("upwind", TEAL, "s", "一阶迎风"), ("uq", NAVY, "^", "UQ（$k_\\gamma=0$）"),
                              ("hc", ORANGE, "o", "CICSAM（一维 $\\gamma_f=1$）")]:
        x, c, xe = advect_1d(sch)
        ax.plot(x, c, "-", color=col, lw=1.0, alpha=0.8)
        ax.plot(x, c, mk, color=col, ms=4.2, label=lab)
        stats[sch] = int(np.sum((c > 0.05) & (c < 0.95)))
    ax.plot([0, xe, xe, 1], [1, 1, 0, 0], color=INK, lw=1.6, ls="--", label="精确解")
    ax.set_xlim(0.30, 0.90)
    ax.set_ylim(-0.08, 1.12)
    ax.set_xlabel(r"$x$（每个标记为一个单元，$\Delta x=0.01$）", fontsize=11)
    ax.set_ylabel(r"$C$", fontsize=12)
    ax.set_title(r"(a) $Co=0.25$，输运 $140$ 步后的阶跃", fontsize=11.5)
    ax.legend(fontsize=9.5, loc="upper right")
    ax.grid(color="#e4ecf1", lw=0.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    # (b) 界面厚度条形图
    ax = axes[1]
    names = ["一阶迎风", "UQ", "CICSAM"]
    vals = [stats["upwind"], stats["uq"], stats["hc"]]
    bars = ax.bar(names, vals, color=[TEAL, NAVY, ORANGE], width=0.55)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.02, str(v), ha="center", fontsize=12, color=INK)
    ax.set_ylabel(r"$0.05<C<0.95$ 的单元数", fontsize=11)
    ax.set_title("(b) 界面厚度（涂抹单元数）", fontsize=11.5)
    ax.set_ylim(0, max(vals) * 1.18)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    save(fig, "vof-04-1d-step")
    print("1D 涂抹单元数:", stats)


# ---------------------------------------------------------------- 几何工具
def clip_half(poly, n, d):
    """保留 n·x <= d 的多边形部分（Sutherland–Hodgman）。"""
    out = []
    m = len(poly)
    for i in range(m):
        a, b = poly[i], poly[(i + 1) % m]
        fa, fb = n @ a - d, n @ b - d
        if fa <= 0:
            out.append(a)
        if (fa < 0 < fb) or (fb < 0 < fa):
            t = fa / (fa - fb)
            out.append(a + t * (b - a))
    return out


def area(poly):
    if len(poly) < 3:
        return 0.0
    p = np.array(poly)
    x, y = p[:, 0], p[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def find_d(cell, n, frac):
    cell_area = area(cell)
    lo = min(n @ v for v in cell)
    hi = max(n @ v for v in cell)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if area(clip_half(cell, n, mid)) / cell_area < frac:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def square(i, j):
    return [P(i, j), P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)]


# ---------------------------------------------------------------- 图3.8-5
def fig_slic_plic():
    R, cx, cy, N = 4.35, 0.0, 0.0, 5
    ns = 40

    def frac_exact(i, j):
        u = (np.arange(ns) + 0.5) / ns
        X, Y = np.meshgrid(i + u, j + u)
        return np.mean((X - cx) ** 2 + (Y - cy) ** 2 <= R * R)

    lo, hi = -2, N + 2
    C = {(i, j): frac_exact(i, j) for i in range(lo, hi) for j in range(lo, hi)}

    def normal(i, j):  # Youngs 型 3x3 加权梯度，n = -grad C
        gx = sum(w * (C[(i + 1, j + dj)] - C[(i - 1, j + dj)]) for dj, w in [(-1, 1), (0, 2), (1, 1)])
        gy = sum(w * (C[(i + di, j + 1)] - C[(i + di, j - 1)]) for di, w in [(-1, 1), (0, 2), (1, 1)])
        n = -P(gx, gy)
        return n / np.linalg.norm(n)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.7))
    titles = [r"(a) 精确界面与单元体积分数", r"(b) SLIC：与坐标轴平行的界面", r"(c) PLIC：任意方向的直线界面"]
    th = np.linspace(0, np.pi / 2, 200)
    for k, ax in enumerate(axes):
        bare(ax)
        ax.set_xlim(-0.25, N + 0.25)
        ax.set_ylim(-0.25, N + 0.25)
        text(ax, P(N / 2, N + 0.62), titles[k], size=12)
        for i in range(N):
            for j in range(N):
                c = C[(i, j)]
                cell = square(i, j)
                ax.add_patch(Rectangle((i, j), 1, 1, fc="white", ec=GRID, lw=1.0, zorder=1))
                if c >= 1 - 1e-9:
                    ax.add_patch(Rectangle((i, j), 1, 1, fc=WATER, ec=GRID, lw=1.0, zorder=2))
                elif c <= 1e-9:
                    continue
                elif k == 0:
                    ax.add_patch(Rectangle((i, j), 1, 1, fc=WATER, ec="none", alpha=c * 0.9, zorder=2))
                    text(ax, P(i + 0.5, j + 0.22), "%.2f" % c, size=8.6, color=INK, z=8, box=True)
                else:
                    n = normal(i, j)
                    if k == 1:  # SLIC：只保留主导方向
                        if abs(n[0]) >= abs(n[1]):
                            n = P(np.sign(n[0]), 0.0)
                        else:
                            n = P(0.0, np.sign(n[1]))
                    d = find_d(cell, n, c)
                    poly = clip_half(cell, n, d)
                    ax.add_patch(Polygon(poly, closed=True, fc=WATER, ec="none", zorder=2))
                    # 界面线段：n·x = d 与单元边界的交点
                    pts = []
                    for a, b in zip(cell, cell[1:] + cell[:1]):
                        fa, fb = n @ a - d, n @ b - d
                        if (fa < 0 <= fb) or (fb < 0 <= fa):
                            pts.append(a + fa / (fa - fb) * (b - a))
                    if len(pts) == 2:
                        ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=ORANGE, lw=2.6, zorder=6,
                                solid_capstyle="round")
        ax.plot(R * np.cos(th), R * np.sin(th), color=NAVY, lw=1.6, ls="--", zorder=7)
        ax.add_patch(Rectangle((0, 0), N, N, fc="none", ec=INK, lw=1.2, zorder=8))
    text(axes[0], P(N / 2, -0.55), "虚线：真实圆弧；数字：$C$", size=10, color=GREY)
    text(axes[1], P(N / 2, -0.55), "界面呈阶梯状，法向被量化为 4 个方向", size=10, color=ORANGE)
    text(axes[2], P(N / 2, -0.55), "每个混合单元一段直线，$\\mathbf{n}\\approx-\\nabla C$", size=10, color=ORANGE)
    save(fig, "vof-05-slic-plic")


# ---------------------------------------------------------------- 图3.8-6
def fig_plic_flux():
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2), gridspec_kw=dict(width_ratios=[1.0, 1.15]))
    cell = square(0, 0)
    nvec = P(0.62, 0.78)
    nvec = nvec / np.linalg.norm(nvec)
    tvec = P(nvec[1], -nvec[0])
    frac = 0.42
    d = find_d(cell, nvec, frac)
    proj = sorted(nvec @ v for v in cell)

    def seg(dv):
        pts = []
        for a, b in zip(cell, cell[1:] + cell[:1]):
            fa, fb = nvec @ a - dv, nvec @ b - dv
            if (fa < 0 <= fb) or (fb < 0 <= fa):
                pts.append(a + fa / (fa - fb) * (b - a))
        return pts

    # (a) 求 d
    ax = axes[0]
    bare(ax)
    ax.set_xlim(-0.45, 2.1)
    ax.set_ylim(-0.95, 1.5)
    ax.add_patch(Rectangle((0, 0), 1, 1, fc="white", ec=NAVY, lw=2.0, zorder=1))
    ax.add_patch(Polygon(clip_half(cell, nvec, d), closed=True, fc=WATER, ec="none", zorder=2))
    s = seg(d)
    ax.plot([s[0][0], s[1][0]], [s[0][1], s[1][1]], color=ORANGE, lw=3.2, zorder=6)
    mid = 0.5 * (s[0] + s[1])
    arrow(ax, mid, mid + 0.5 * nvec, color=TEAL, lw=2.4, ms=15)
    text(ax, P(0.3, 0.72), r"$\mathbf{n}\approx-\nabla C$", color=TEAL, size=12, box=True)
    text(ax, P(0.2, 0.2), "$k$ 相\n" r"$C_kV_P$", color=NAVY, size=11)
    text(ax, P(0.78, 0.9), "另一相", color=GREY, size=10.5)
    # 沿 n 的坐标轴 n·x：原点 o 取在过单元左下角、垂直于 n 的直线上，使各平面与轴的交点读数 = d
    o = 0.95 * tvec
    ax.annotate("", xy=o + 1.62 * nvec, xytext=o - 0.04 * nvec, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4))
    text(ax, o + 1.78 * nvec, r"$\mathbf{n}\cdot\mathbf{x}$", size=11.5)
    corner_lo = min(cell, key=lambda v: nvec @ v)
    corner_hi = max(cell, key=lambda v: nvec @ v)
    for dv, anchor, lab, col in [(proj[0], corner_lo, r"$d_{\min}$", INK), (proj[-1], corner_hi, r"$d_{\max}$", INK),
                                 (d, mid, r"$d$", ORANGE)]:
        p = o + dv * nvec
        ax.plot([anchor[0], p[0]], [anchor[1], p[1]], color=col, lw=1.1, ls=":", zorder=3)
        ax.plot(*p, "o", color=col, ms=5.5, zorder=8)
        text(ax, p + 0.17 * tvec + 0.0 * nvec, lab, size=11.5, color=col)
    text(ax, P(0.5, -0.85), r"$V_k(d)$ 随 $d$ 单调增加，在 $[d_{\min},d_{\max}]$ 内" "\n" r"求根使 $V_k(d)=C_kV_P$（二维有解析式）", size=10.5)
    ax.set_title(r"(a) 由 $C_k$ 与 $\mathbf{n}$ 确定平面位置 $d$", fontsize=11.5)

    # (b) 面通量
    ax = axes[1]
    bare(ax)
    ax.set_xlim(-0.2, 3.65)
    ax.set_ylim(-0.55, 1.55)
    for i in range(2):
        ax.add_patch(Rectangle((i, 0), 1, 1, fc="white", ec=NAVY if i == 0 else GRID, lw=2.0 if i == 0 else 1.2, zorder=1))
    ax.add_patch(Polygon(clip_half(cell, nvec, d), closed=True, fc=WATER, ec="none", zorder=2))
    s = seg(d)
    ax.plot([s[0][0], s[1][0]], [s[0][1], s[1][1]], color=ORANGE, lw=3.0, zorder=6)
    co = 0.38
    sweep = [P(1 - co, 0), P(1, 0), P(1, 1), P(1 - co, 1)]
    ax.add_patch(Polygon(sweep, closed=True, fc="none", ec=PURPLE, lw=1.8, ls="--", zorder=7))
    inter = clip_half(sweep, nvec, d)
    ax.add_patch(Polygon(inter, closed=True, fc=PURPLE, ec="none", alpha=0.55, zorder=5))
    dv_area = area(inter)
    arrow(ax, P(0.45, 1.2), P(1.55, 1.2), color=PURPLE, lw=3.0, ms=17)
    text(ax, P(1.0, 1.38), r"面法向速度 $u_f$（流出 $P$）", color=PURPLE, size=11.5)
    ax.annotate("", xy=(1.0, -0.12), xytext=(1 - co, -0.12),
                arrowprops=dict(arrowstyle="<->", color=PURPLE, lw=1.4))
    text(ax, P(1 - co / 2, -0.3), r"$u_f\Delta t/\Delta x=Co_f<1$", color=PURPLE, size=10.5)
    text(ax, P(0.27, 0.9), "供体单元 $P$", color=NAVY, size=10.5)
    text(ax, P(1.5, 0.5), "受体单元", color=GREY, size=11)
    cen = np.mean(np.array(inter), axis=0)
    text(ax, P(2.2, 0.68), "输运多面体 $S$（虚线）：\n$\\Delta t$ 内流出 $P$ 的流体", color=PURPLE, size=10.5, ha="left")
    text(ax, P(2.2, 0.28), r"$\Delta V_k=|S\cap\Omega_k|$（深紫）" "\n" r"$C_{k,f}Q_f\Delta t=\Delta V_k$", color=PURPLE, size=10.5, ha="left")
    ax.annotate("", xy=cen, xytext=(2.15, 0.28), arrowprops=dict(arrowstyle="->", color=PURPLE, lw=1.1), zorder=9)
    ax.set_title("(b) 单元面上的相体积通量", fontsize=11.5)
    save(fig, "vof-06-plic-flux")
    print("PLIC 通量示意: 交叠面积 = %.4f，扫掠面积 = %.4f，局部相占比 = %.3f" % (dv_area, area(sweep), dv_area / area(sweep)))


if __name__ == "__main__":
    fig_uda()
    fig_nvd()
    fig_gamma()
    fig_1d()
    fig_slic_plic()
    fig_plic_flux()
    print("done ->", OUT)
