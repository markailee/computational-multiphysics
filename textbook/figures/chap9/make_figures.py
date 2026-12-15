# -*- coding: utf-8 -*-
"""生成第9章中子—热—流耦合的示意图（SVG）。

用法：python make_figures.py [PNG预览目录]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

HERE = pathlib.Path(__file__).resolve().parent
PNG_DIR = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None

plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "path",
    "svg.hashsalt": "chap9",
    "font.size": 11,
})

BLUE, RED, GREEN, GRAY, ORANGE, PURPLE = "#2166ac", "#b2182b", "#1b7837", "#666666", "#d95f02", "#6a51a3"
FILL_N, FILL_F, FILL_S, FILL_G = "#ece7f4", "#dbeaf7", "#f6ddd6", "#f2f2f2"


def save(fig, name):
    fig.savefig(HERE / f"{name}.svg", metadata={"Date": None}, bbox_inches="tight")
    if PNG_DIR:
        PNG_DIR.mkdir(parents=True, exist_ok=True)
        fig.savefig(PNG_DIR / f"{name}.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def canvas(w, h, xmax, ymax):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.axis("off")
    return fig, ax


def box(ax, x, y, w, h, text, fc="white", ec="#333333", size=11):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                fc=fc, ec=ec, lw=1.3))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, linespacing=1.55)


def arrow(ax, p0, p1, color="#333333", lw=1.6, style="-|>", ls="-", ms=14):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, color=color, lw=lw, ls=ls,
                                 mutation_scale=ms, shrinkA=0, shrinkB=0))


def path(ax, pts, color="#333333", lw=1.6, ls="-"):
    xs, ys = zip(*pts[:-1])
    ax.plot(xs, ys, color=color, lw=lw, ls=ls, solid_capstyle="round")
    arrow(ax, pts[-2], pts[-1], color=color, lw=lw, ls=ls)


# ------------------------------------------------------------ 算例几何
def fig_geometry():
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.4), gridspec_kw={"width_ratios": [1.05, 1]})
    for ax in axes:
        ax.axis("off")
    ax = axes[0]
    ax.set_xlim(-0.9, 2.9)
    ax.set_ylim(-0.6, 2.75)
    ax.set_aspect("equal")
    ax.add_patch(Rectangle((0, 0), 2, 2, fc=FILL_F, ec="#222222", lw=2.2))
    arrow(ax, (0.3, 2.16), (1.7, 2.16), ORANGE, 3, ms=20)
    ax.text(1.0, 2.34, r"顶盖 $U_{\rm lid}=0.5$ m/s（Step 1.3 取 0）", ha="center", color=ORANGE, fontsize=10.5)
    ax.plot([0, 2], [1, 1], color=GRAY, ls="--", lw=1.2)
    ax.plot([1, 1], [0, 2], color=GRAY, ls="--", lw=1.2)
    for s, p in [("A", (-0.1, 1.0)), ("A′", (2.12, 1.0)), ("B", (1.0, -0.12)), ("B′", (1.0, 2.04))]:
        ax.text(*p, s, ha="center", va="center", fontsize=12, color=GRAY)
    ax.text(0.5, 1.5, "熔盐 = 燃料\n+ 冷却剂", ha="center", va="center", fontsize=11.5)
    ax.text(1.5, 0.5, "均匀体冷源\n" r"$-\gamma(T-T_{\rm ref})$", ha="center", va="center", fontsize=11.5)
    ax.text(1.0, -0.33, "四壁：无滑移、绝热、中子真空", ha="center", fontsize=10.5)
    ax.text(-0.3, 1.45, "2 m", rotation=90, va="center", fontsize=10.5)
    ax.set_title("(a) 熔盐堆方腔（单一区域，体耦合）", fontsize=12)

    ax = axes[1]
    ax.set_xlim(-2.2, 15.5)
    ax.set_ylim(-1.7, 11.4)
    for x0, x1, fc, label in [(0, 4.5, FILL_S, "燃料\n$k=4$"), (4.5, 5.3, "#cfcfcf", ""), (5.3, 12.3, FILL_F, "冷却剂\n$k_{\\rm eff}=60$")]:
        ax.add_patch(Rectangle((x0, 0), x1 - x0, 10, fc=fc, ec="#333333", lw=1.4))
        ax.text(0.5 * (x0 + x1), 6.3, label, ha="center", va="center", fontsize=11)
    ax.text(4.9, 8.3, "包壳 $k=16$", ha="center", va="center", fontsize=9, rotation=90)
    ax.plot([5.3, 5.3], [0, 10], color=RED, lw=3)
    ax.text(5.6, 3.6, "CHT 界面\n$x=5.3$ mm", color=RED, fontsize=10.5)
    for x in (6.6, 8.8, 11.0):
        arrow(ax, (x, 0.5), (x, 2.4), BLUE, 2.4, ms=16)
    ax.text(8.8, -0.55, r"入口 $T_{\rm in}=560$ K，$U_{\rm in}=0.8$ m/s", ha="center", color=BLUE, fontsize=10)
    ax.text(8.8, 10.35, "出口", ha="center", color=BLUE, fontsize=10)
    ax.text(2.25, 10.35, "上下端：固体绝热；中子真空", ha="center", fontsize=9.5)
    ax.plot([0, 0], [0, 10], color="#333333", lw=1.4, ls="-.")
    ax.text(-0.55, 5, "对称面（中子反射、绝热）", rotation=90, va="center", ha="center", fontsize=10)
    ax.plot([12.3, 12.3], [0, 10], color="#333333", lw=1.4, ls="-.")
    ax.text(12.85, 5, "对称面", rotation=90, va="center", ha="center", fontsize=10)
    for x, s in [(0, "0"), (4.5, "4.5"), (12.3, "12.3 mm")]:
        ax.text(x, -1.35, s, ha="center", fontsize=9.5, color=GRAY)
    ax.text(14.2, 5, "高 $H=2$ m（横向放大绘制）", rotation=90, va="center", ha="center", fontsize=10, color=GRAY)
    ax.set_title("(b) 压水堆半通道（三个区域，体耦合 + 界面耦合）", fontsize=12)
    save(fig, "fig9-05-benchmark-geometry")


# ------------------------------------------------------------ 守恒体映射
def clip(subject, cl):
    out = subject
    n = len(cl)
    for i in range(n):
        a, b = np.array(cl[i]), np.array(cl[(i + 1) % n])
        e = b - a
        inside = lambda p: e[0] * (p[1] - a[1]) - e[1] * (p[0] - a[0]) >= 0
        inp, out = out, []
        for j in range(len(inp)):
            p, q = np.array(inp[j - 1]), np.array(inp[j])
            ip, iq = inside(p), inside(q)
            if ip != iq:
                d = q - p
                t = (e[0] * (a[1] - p[1]) - e[1] * (a[0] - p[0])) / (e[0] * d[1] - e[1] * d[0])
                out.append(tuple(p + t * d))
            if iq:
                out.append(tuple(q))
    return out


def fig_mapping():
    fig, ax = canvas(9.6, 4.6, 12, 5.6)
    xs, ys = [0.4, 2.3, 4.2, 6.1], [0.4, 2.3, 4.2]
    cells = [[(xs[i], ys[j]), (xs[i + 1], ys[j]), (xs[i + 1], ys[j + 1]), (xs[i], ys[j + 1])]
             for j in range(2) for i in range(3)]
    target = [(1.4, 1.2), (4.9, 0.9), (5.3, 3.3), (1.8, 3.7)]
    cmap = ["#fdd49e", "#c7e9c0", "#c6dbef", "#dadaeb", "#fcbba1", "#d9d9d9"]
    for k, c in enumerate(cells):
        ax.add_patch(Polygon(c, fc="none", ec=BLUE, lw=1.3))
        inter = clip(c, target)
        if len(inter) >= 3:
            ax.add_patch(Polygon(inter, fc=cmap[k], ec=GRAY, lw=0.8))
            p = np.mean(inter, axis=0)
            ax.text(p[0], p[1], r"$A_{t%d}$" % (k + 1), ha="center", va="center", fontsize=12)
        ax.text(c[0][0] + 0.12, c[0][1] + 0.14, r"$s_%d$" % (k + 1), color=BLUE, fontsize=11)
    ax.add_patch(Polygon(target, fc="none", ec=RED, lw=2.6))
    ax.text(3.2, 4.45, r"目标单元 $t$（红）叠在源网格 $s_1\ldots s_6$（蓝）上", ha="center", fontsize=11)
    box(ax, 6.6, 3.0, 5.2, 1.5, "功率密度（广延量守恒）\n" r"$q_t=\dfrac{1}{V_t}\sum_s A_{ts}\,q_s$", FILL_N)
    box(ax, 6.6, 0.8, 5.2, 1.5, "温度、密度比（强度量平均）\n" r"$T_t=\sum_s A_{ts}T_s\,/\,\sum_s A_{ts}$", FILL_F)
    save(fig, "fig9-01-volume-mapping")


# ------------------------------------------------------------ MSR 稳态
def fig_msr_steady():
    fig, ax = canvas(8.6, 8.2, 10, 10.4)
    box(ax, 2.2, 9.3, 5.6, 0.8, "流场预启动（400 次 SIMPLE，无核热源）", FILL_G)
    box(ax, 2.2, 7.7, 5.6, 1.1, "① 流场 → 中子\n面体积通量 $F_f$、$T$、$\\rho/\\rho_0$\n更新截面与先驱核输运算子", FILL_F)
    box(ax, 2.2, 5.9, 5.6, 1.1, "② 带先驱核的 $k_{\\rm eff}$ 本征值迭代\n得 $k$、$\\phi_g$、$C_i$，按目标功率归一化\n功率密度 $q^*$", FILL_N)
    box(ax, 2.2, 4.3, 5.6, 0.9, "③ Aitken 松弛功率密度\n$q^{k+1}=q^{k}+\\omega_k(q^*-q^{k})$", FILL_G)
    box(ax, 2.2, 2.7, 5.6, 0.9, "④ 以 $q^{k+1}$ 为热源推进流动与能量方程\n（80 次 SIMPLE）", FILL_F)
    box(ax, 2.2, 0.9, 5.6, 1.1, "⑤ 收敛？（至少 2 次外迭代）\n$|\\Delta k|$、功率残差、温度残差 < $10^{-7}$\n且能量不平衡 < $10^{-4}$", "white")
    for a, b in [(9.3, 8.8), (7.7, 7.0), (5.9, 5.2), (4.3, 3.6), (2.7, 2.0)]:
        arrow(ax, (5, a), (5, b))
    path(ax, [(2.2, 1.45), (1.0, 1.45), (1.0, 8.25), (2.2, 8.25)], color=RED)
    ax.text(0.72, 4.9, "否：下一次外迭代", rotation=90, ha="center", va="center", color=RED)
    arrow(ax, (5, 0.9), (5, 0.25))
    ax.text(5.2, 0.45, "是：输出", va="center")
    save(fig, "fig9-02-msr-steady")


# ------------------------------------------------------------ MSR 瞬态
def fig_msr_transient():
    fig, ax = canvas(10.8, 6.4, 13, 7.6)
    box(ax, 0.2, 6.3, 3.5, 1.0, "进入时间步 $t^n\\to t^{n+1}$\n设置冷却系数 $\\gamma(t^{n+1})$", FILL_G)
    box(ax, 4.5, 6.3, 4.2, 1.0, "保存 $t^n$ 状态\n流场 $(U,P,T)^n$；中子 $(\\phi,C_i)^n$", FILL_G)
    arrow(ax, (3.7, 6.8), (4.5, 6.8))
    ax.add_patch(Rectangle((0.2, 1.35), 12.6, 4.35, fc="none", ec=PURPLE, lw=1.4, ls="--"))
    ax.text(0.4, 5.38, "子迭代 $m=1,2,\\ldots$（未知时刻始终是 $t^{n+1}$）", color=PURPLE, fontsize=11.5)
    box(ax, 0.5, 3.55, 3.7, 1.4, "A. 读取流场当前预测值\n更新截面与先驱核通量\n（$m=1$ 时即 $t^n$ 值）", FILL_F)
    box(ax, 4.65, 3.55, 3.7, 1.4, "B. 回滚到 $t^n$\n流场与中子同时恢复\n（$m>1$ 时）", FILL_G)
    box(ax, 8.8, 3.55, 3.7, 1.4, "C. 中子—先驱核\n后向 Euler 步\n得 $\\phi^{n+1,m}$、$q^{n+1,m}$", FILL_N)
    box(ax, 8.8, 1.6, 3.7, 1.3, "D. 以 $q^{n+1,m}$ 从 $t^n$\n推进流动与能量一步", FILL_F)
    box(ax, 4.65, 1.6, 3.7, 1.3, "E. 功率相对变化\n< $10^{-6}$ 且 $m\\geq2$？", "white")
    arrow(ax, (4.2, 4.25), (4.65, 4.25))
    arrow(ax, (8.35, 4.25), (8.8, 4.25))
    arrow(ax, (10.65, 3.55), (10.65, 2.9))
    arrow(ax, (8.8, 2.25), (8.35, 2.25))
    path(ax, [(4.65, 2.25), (2.35, 2.25), (2.35, 3.55)], color=RED)
    ax.text(3.45, 2.45, "否：$m+1$", color=RED, ha="center")
    path(ax, [(6.6, 6.3), (6.6, 5.95), (2.35, 5.95), (2.35, 4.95)])
    box(ax, 4.65, 0.1, 3.7, 0.85, "提交 $t^{n+1}$，记录功率与温度", FILL_G)
    arrow(ax, (6.5, 1.6), (6.5, 0.95))
    ax.text(6.7, 1.15, "是", va="center")
    save(fig, "fig9-03-msr-transient")


# ------------------------------------------------------------ PWR
def fig_pwr():
    fig, ax = canvas(11.0, 8.0, 13, 8.2)
    box(ax, 0.3, 6.3, 4.2, 1.4, "① 热工场 → 中子网格\n燃料温度 $T_f$（固体网格）\n$T_m$、$\\rho_m/\\rho_0$（流体网格）\n按重叠面积平均", FILL_G)
    box(ax, 6.1, 6.3, 4.2, 1.4, "② 中子 $k_{\\rm eff}$ 本征值\n更新两群截面\n功率归一化到 $P_{\\rm target}$\nAitken 松弛功率密度", FILL_N)
    box(ax, 6.1, 4.0, 4.2, 1.4, "③ 功率分配\n97.5% → 固体网格（守恒映射）\n2.5% → 冷却剂（按轴向功率分布）", FILL_G)
    arrow(ax, (4.5, 7.0), (6.1, 7.0))
    arrow(ax, (8.2, 6.3), (8.2, 5.4))
    ax.add_patch(Rectangle((0.3, 0.9), 10.0, 2.55, fc="none", ec=ORANGE, lw=1.4, ls="--"))
    ax.text(0.45, 3.15, "④ 内层 CHT 迭代", color=ORANGE, fontsize=11.5)
    box(ax, 0.55, 1.35, 2.9, 1.3, "两侧边界单元\n温度与导热系数\n$\\tilde T_P$，$h=k/\\delta$", FILL_F)
    box(ax, 3.85, 1.35, 3.0, 1.3, "守恒界面温度\n重叠段串联热阻\n+ Aitken 松弛", FILL_S)
    box(ax, 7.25, 1.35, 2.8, 1.3, "分别求解\n固体导热与\n冷却剂流动传热", FILL_F)
    arrow(ax, (3.45, 2.0), (3.85, 2.0))
    arrow(ax, (6.85, 2.0), (7.25, 2.0))
    path(ax, [(8.65, 1.35), (8.65, 1.05), (2.0, 1.05), (2.0, 1.35)], color=ORANGE)
    path(ax, [(8.2, 4.0), (8.2, 3.45)])
    box(ax, 10.9, 1.35, 1.9, 2.0, "⑤ 外层收敛？\n$|\\Delta k|$ 与\n功率残差\n< $10^{-7}$", "white", size=10.5)
    arrow(ax, (10.3, 2.35), (10.9, 2.35))
    path(ax, [(11.85, 3.35), (11.85, 8.0), (2.4, 8.0), (2.4, 7.7)], color=RED)
    ax.text(12.1, 5.6, "否：下一次外迭代", rotation=90, va="center", ha="center", color=RED)
    arrow(ax, (11.85, 1.35), (11.85, 0.55))
    ax.text(12.0, 0.8, "是", va="center")
    save(fig, "fig9-04-pwr-loop")


if __name__ == "__main__":
    fig_geometry()
    fig_mapping()
    fig_msr_steady()
    fig_msr_transient()
    fig_pwr()
