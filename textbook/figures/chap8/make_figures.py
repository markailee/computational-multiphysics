"""生成第8章的示意图（SVG），并用已有算例结果重绘两幅标题被截断的结果图。

用法：python make_figures.py [PNG预览目录]
"""
import csv
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PNG_DIR = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None

plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "path",
    "svg.hashsalt": "chap8",
    "font.size": 11,
})

BLUE, RED, GREEN, GRAY, ORANGE = "#2166ac", "#b2182b", "#1b7837", "#666666", "#d95f02"
FILL_F, FILL_S, FILL_A = "#dbeaf7", "#f6ddd6", "#dcefdc"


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


def box(ax, x, y, w, h, text, fc="white", ec="#333333", size=11, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                fc=fc, ec=ec, lw=1.3))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size,
            fontweight=weight, linespacing=1.55)


def arrow(ax, p0, p1, color="#333333", lw=1.6, style="-|>", ls="-", rad=0.0, ms=14):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, color=color, lw=lw, ls=ls,
                                 mutation_scale=ms, shrinkA=0, shrinkB=0,
                                 connectionstyle=f"arc3,rad={rad}"))


# ---------------------------------------------------------------- 图8.1
def fig_overview():
    fig, ax = canvas(10.6, 6.2, 12, 7)
    box(ax, 0.3, 4.6, 3.4, 1.7, "流场  Ω$_f$\n$\\mathbf{U}$, $P$, $T$\n单元中心 FVM（SIMPLE）", FILL_F)
    box(ax, 8.3, 4.6, 3.4, 1.7, "声场  Ω$_a$\n$p'$, $\\mathbf{u}'$\n节点中心对偶 FVM", FILL_A)
    box(ax, 4.3, 0.5, 3.4, 1.7, "结构  Ω$_s$\n$\\mathbf{d}$, $\\dot{\\mathbf{d}}$, $\\ddot{\\mathbf{d}}$\n节点中心对偶 FVM", FILL_S)

    # 流 -> 声
    arrow(ax, (3.7, 5.45), (8.3, 5.45), BLUE, 2.2)
    ax.text(6.0, 5.62, "背景场 $\\rho_0$, $c_0$, $\\mathbf{U}_0$  与声源", ha="center", va="bottom", color=BLUE)
    ax.text(6.0, 5.25, "① 8.3节：单向 · 体积映射", ha="center", va="top", color=BLUE, fontsize=10.5)

    # 结构 <-> 声
    arrow(ax, (9.3, 4.6), (7.7, 1.85), GREEN, 2.0)
    arrow(ax, (7.7, 1.05), (10.5, 4.6), RED, 2.0)
    ax.text(8.2, 3.45, "面力\n$-p'\\mathbf{n}_s$", ha="right", va="center", color=GREEN)
    ax.text(9.65, 2.55, "法向加速度\n$\\ddot{\\mathbf{d}}\\cdot\\mathbf{n}_s$", ha="left", va="center", color=RED)
    ax.text(9.65, 1.45, "② 8.4节：双向\n界面映射 · 固定网格", ha="left", va="center", fontsize=10.5)

    # 流 <-> 结构
    arrow(ax, (2.7, 4.6), (4.3, 1.85), BLUE, 2.0)
    arrow(ax, (4.3, 1.05), (1.5, 4.6), RED, 2.0)
    ax.text(3.8, 3.45, "面力\n$\\boldsymbol{\\sigma}_f\\mathbf{n}_s$", ha="left", va="center", color=BLUE)
    ax.text(2.35, 2.55, "位移、速度\n（驱动动网格）", ha="right", va="center", color=RED)
    ax.text(2.35, 1.45, "③ 8.5节：双向\n界面映射 · 动网格", ha="right", va="center", fontsize=10.5)

    ax.text(6.0, 6.75, "箭头表示数据从发送方传给接收方", ha="center", fontsize=10, color=GRAY)
    save(fig, "fig8-01-coupling-overview")


# ---------------------------------------------------------------- 图8.2
def fig_time_step():
    fig, ax = canvas(10.4, 8.4, 11.6, 11.2)
    ax.set_ylim(1.25, 11.15)
    cx, w = 3.0, 4.6
    x0 = cx - w / 2 + 0.5

    def step(y, text, fc="white", h=0.8):
        box(ax, x0, y, w, h, text, fc, size=10.8)

    mid = x0 + w / 2
    step(10.2, "步骤1  保存两个子域在 $t_n$ 的状态", "#eeeeee")
    step(9.0, "步骤2  预测界面量 $x^{0}$（取上一步收敛值）", "#eeeeee")
    step(7.55, "步骤3  两个子域回滚到 $t_n$\n子域1以 $x^{k}$ 为边界条件推进到 $t_{n+1}$", FILL_F, 1.0)
    step(6.1, "步骤4  把子域1的结果守恒地传给子域2\n子域2推进到 $t_{n+1}$", FILL_S, 1.0)
    step(4.65, "步骤5  取回子域2给出的界面量 $\\tilde{x}$\n残差 $r^{k}=\\tilde{x}-x^{k}$", FILL_A, 1.0)
    dy = 3.45
    ax.add_patch(Polygon([(mid, dy + 0.7), (mid + 1.7, dy), (mid, dy - 0.7), (mid - 1.7, dy)],
                         fc="#fff5cc", ec="#333333", lw=1.3))
    ax.text(mid, dy, "$\\|r^{k}\\|/\\|\\tilde{x}\\|<\\varepsilon$\n且 $k\\geq 2$ ?", ha="center", va="center", fontsize=10.8)
    step(1.45, "步骤6  接受 $t_{n+1}$，写历史量\n进入下一时间步", "#eeeeee", 1.0)

    for a, b in [(10.2, 9.8), (9.0, 8.55), (7.55, 7.1), (6.1, 5.65), (4.65, 4.15), (2.75, 2.45)]:
        arrow(ax, (mid, a), (mid, b))
    ax.text(mid + 0.15, 2.6, "是", fontsize=11)

    # 松弛回路
    xr = x0 + w + 0.35
    box(ax, xr, 3.05, 2.1, 0.8, "松弛（Aitken）\n$x^{k+1}=x^{k}+\\omega_k r^{k}$", "white", size=10.5)
    ax.plot([mid + 1.7, xr], [dy, dy], color="#333333", lw=1.6)
    ax.text(mid + 1.85, dy + 0.12, "否", fontsize=11)
    arrow(ax, (xr, dy), (xr + 0.001, dy))
    ax.plot([xr + 1.05, xr + 1.05], [3.85, 8.05], color="#333333", lw=1.6)
    arrow(ax, (xr + 1.05, 8.05), (x0 + w, 8.05))
    ax.text(xr + 1.2, 5.9, "$k\\leftarrow k+1$", rotation=90, va="center", fontsize=11)

    # 两个实例
    tx = 9.15
    box(ax, tx, 7.9, 2.35, 2.1,
        "流—固（8.5节）\n\n$x$ = 界面位移 $\\mathbf{d}_\\Gamma$\n子域1 = 流体\n子域2 = 结构", "white", size=10.5)
    box(ax, tx, 5.3, 2.35, 2.1,
        "固—声（8.4节）\n\n$x$ = 界面声压 $p'_\\Gamma$\n子域1 = 结构\n子域2 = 声场", "white", size=10.5)
    save(fig, "fig8-02-partitioned-time-step")


# ---------------------------------------------------------------- 图8.3
def fig_added_mass():
    mu = 2.0
    exact = 1.0 / (1.0 + mu)

    def fixed(omega, n=9):
        x, err = 0.0, []
        for _ in range(n):
            err.append(abs(x - exact))
            x += omega * ((1.0 - mu * x) - x)
        return err

    def aitken(omega0, n=9):
        x, om, rp, err = 0.0, omega0, None, []
        for _ in range(n):
            err.append(abs(x - exact))
            r = (1.0 - mu * x) - x
            if rp is not None and abs(r - rp) > 1e-15:
                om = -om * rp / (r - rp)
                om = min(max(om, 0.05), 1.0)
            x += om * r
            rp = r
        return err

    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    k = np.arange(9)
    for data, label, color, marker in [
        (fixed(1.0), "不松弛 $\\omega=1$（发散）", RED, "s"),
        (fixed(0.6), "固定 $\\omega=0.6$（收敛慢）", ORANGE, "^"),
        (fixed(0.2), "固定 $\\omega=0.2$", BLUE, "o"),
        (aitken(0.5), "Aitken，$\\omega_0=0.5$", GREEN, "D"),
    ]:
        ax.semilogy(k, np.maximum(data, 1e-16), marker + "-", color=color, label=label, lw=1.8, ms=5)
    ax.set_xlabel("耦合迭代次数 $k$")
    ax.set_ylabel("误差 $|x^{k}-x^{*}|$")
    ax.set_title("附加质量比 $\\mu=m_a/m_s=2$ 时的界面迭代")
    ax.set_ylim(3e-17, 3e3)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=10, ncol=2, loc="upper left")
    save(fig, "fig8-03-added-mass-relaxation")


# ---------------------------------------------------------------- 图8.4
def fig_interface_mapping():
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.6))
    for ax in axes:
        ax.set_xlim(-0.4, 6.4)
        ax.set_ylim(-1.35, 3.6)
        ax.axis("off")
    s_nodes = [0.0, 3.0, 6.0]
    f_nodes = [0.0, 2.0, 4.0, 6.0]
    yf, ys = 2.0, 0.5

    def draw_meshes(ax):
        ax.plot(f_nodes, [yf] * 4, "-", color=BLUE, lw=2.2)
        ax.plot(f_nodes, [yf] * 4, "o", color=BLUE, ms=6, mfc="white")
        ax.plot(s_nodes, [ys] * 3, "-", color=RED, lw=2.2)
        ax.plot(s_nodes, [ys] * 3, "s", color=RED, ms=7)
        for x in f_nodes:
            ax.plot([x, x], [ys, yf], ":", color="#bbbbbb", lw=1)
        ax.text(6.35, yf, "流体面", color=BLUE, va="center", fontsize=10, rotation=90)
        ax.text(6.35, ys, "结构边", color=RED, va="center", fontsize=10, rotation=90)
        for i, x in enumerate(f_nodes[:-1]):
            ax.text(x + 1.0, yf + 0.17, f"$f_{i + 1}$", ha="center", color=BLUE, fontsize=11)
        ax.text(0.0, ys - 0.32, "$a_1$", ha="center", color=RED, fontsize=12)
        ax.text(3.0, ys - 0.32, "$a_2$", ha="center", color=RED, fontsize=12)
        ax.text(6.0, ys - 0.32, "$a_3$", ha="center", color=RED, fontsize=12)

    ax = axes[0]
    draw_meshes(ax)
    segs = [(0, 2), (2, 3), (3, 4), (4, 6)]
    colors = ["#9ecae1", "#fdd0a2", "#a1d99b", "#bcbddc"]
    for (a, b), col in zip(segs, colors):
        ax.add_patch(Polygon([(a, ys + 0.04), (b, ys + 0.04), (b, ys + 0.34), (a, ys + 0.34)],
                             fc=col, ec="white"))
    ax.annotate("", xy=(2.5, ys + 0.36), xytext=(2.5, yf - 0.02),
                arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.8))
    ax.text(2.62, 1.45, "$\\mathbf{t}_2 L_{ij}h$\n作用在重叠段中点", fontsize=10, va="center")
    arrow(ax, (2.45, ys + 0.1), (0.12, ys - 0.62), GREEN, 1.5, rad=-0.12)
    arrow(ax, (2.55, ys + 0.1), (2.93, ys - 0.62), GREEN, 2.2)
    ax.text(0.9, -0.62, "$N_1$ 份给 $a_1$", color=GREEN, fontsize=10, ha="center")
    ax.text(3.85, -0.62, "$N_2$ 份给 $a_2$", color=GREEN, fontsize=10, ha="center")
    ax.set_title("(a) 载荷：按重叠段积分，用结构形函数分给节点", fontsize=11.5)
    ax.text(3.0, -1.2, "彩色条 = 流体面与结构边的重叠段 $L_{ij}$", ha="center", fontsize=10, color=GRAY)

    ax = axes[1]
    draw_meshes(ax)
    for x, a, b in [(1.0, 0.0, 3.0), (3.0, 3.0, 3.0), (5.0, 3.0, 6.0)]:
        ax.plot([x], [yf], "x", color="#222222", ms=8, mew=2)
        if a != b:
            arrow(ax, (a, ys + 0.08), (x - 0.04, yf - 0.1), GREEN, 1.4)
            arrow(ax, (b, ys + 0.08), (x + 0.04, yf - 0.1), GREEN, 1.4)
        else:
            arrow(ax, (a, ys + 0.08), (x, yf - 0.1), GREEN, 1.4)
    ax.text(1.0, 2.75, "面心值 $=(1-\\xi)\\,\\mathbf{d}_{a_1}+\\xi\\,\\mathbf{d}_{a_2}$",
            fontsize=10.5, ha="left")
    ax.set_title("(b) 运动：把结构节点值插值到流体面心 ×（或节点）", fontsize=11.5)
    ax.text(3.0, -1.2, "投影点落在哪条结构边，就用该边的两个节点插值", ha="center", fontsize=10, color=GRAY)
    save(fig, "fig8-04-interface-mapping")


# ---------------------------------------------------------------- 图8.5
def fig_flow_acoustic():
    fig, ax = canvas(11.0, 5.0, 12.4, 5.6)
    box(ax, 0.1, 1.5, 3.2, 3.1,
        "流场求解器\nSimpleSolver\n\n单元中心\n$\\mathbf{U}$, $P$, $\\rho$, $T$", FILL_F)
    box(ax, 9.1, 1.5, 3.2, 3.1,
        "声学求解器\nAcousticSolver\n\n节点 $p'$\n单元背景 $\\rho_0$, $c_0$, $\\mathbf{M}$", FILL_A)
    rows = [
        (4.25, "单元中心反距离插值 → 声学单元", "背景  $\\rho_0$, $c_0=\\sqrt{\\gamma RT}$, $\\mathbf{U}_0$", BLUE),
        (3.05, "插值到声学节点，乘节点控制体面积", "体声源  $-\\partial_{tt}P/(\\rho_0c_0^2)$", ORANGE),
        (1.85, "壁面力积分 → 扣除均值 → 紧致偶极子", "Curle 载荷  $\\mathbf{F}_b'(t)$", RED),
    ]
    for y, how, what, color in rows:
        arrow(ax, (3.3, y), (9.1, y), color, 2.0)
        ax.text(6.2, y + 0.12, what, ha="center", va="bottom", color=color, fontsize=11.5)
        ax.text(6.2, y - 0.12, how, ha="center", va="top", color=GRAY, fontsize=10)
    ax.text(6.2, 5.25, "只有流 → 声，没有反向箭头：单向耦合", ha="center", fontsize=12, fontweight="bold")
    box(ax, 0.1, 0.05, 12.2, 0.9,
        "定常背景：流场解一次 → 传递背景 → 声学独立推进\n"
        "瞬态同步：每个 $\\Delta t$ 依次做  流场推进 → 传递背景/声源 → 声学推进（同一步长，无需子迭代）",
        "#eeeeee", size=10.5)
    save(fig, "fig8-05-flow-acoustic-pipeline")


# ---------------------------------------------------------------- 图8.6
def fig_vibroacoustic():
    fig, ax = canvas(10.4, 4.4, 12, 5.0)
    ax.add_patch(Polygon([(0.6, 1.0), (5.0, 1.0), (5.0, 3.8), (0.6, 3.8)], fc=FILL_S, ec="#333333", lw=1.3))
    ax.add_patch(Polygon([(5.0, 1.0), (11.4, 1.0), (11.4, 3.8), (5.0, 3.8)], fc=FILL_A, ec="#333333", lw=1.3))
    for y in np.arange(1.05, 3.8, 0.28):
        ax.plot([0.35, 0.6], [y, y + 0.22], color="#333333", lw=1)
    ax.plot([5.0, 5.0], [1.0, 3.8], color="black", lw=3)
    ax.text(2.5, 3.35, "结构 Ω$_s$（长 $L_s$）", ha="center", fontsize=12)
    ax.text(8.6, 3.35, "声腔 Ω$_a$（长 $L_a$）", ha="center", fontsize=12)
    ax.text(5.0, 4.0, "耦合界面 Γ", ha="center", fontsize=11.5)
    ax.text(11.55, 2.4, "刚壁", rotation=90, va="center", fontsize=10.5)

    arrow(ax, (5.0, 2.75), (6.2, 2.75), "black", 1.8)
    ax.text(6.3, 2.75, "$\\mathbf{n}_s$（结构外法线）", va="center", fontsize=11)
    arrow(ax, (5.0, 2.15), (3.8, 2.15), "black", 1.8)
    ax.text(3.7, 2.15, "$\\mathbf{n}_a=-\\mathbf{n}_s$", va="center", ha="right", fontsize=11)

    arrow(ax, (6.5, 1.55), (5.08, 1.55), GREEN, 2.6)
    ax.text(6.6, 1.55, "声压推结构：$\\boldsymbol{\\sigma}_s\\mathbf{n}_s=-p'\\mathbf{n}_s$",
            va="center", color=GREEN, fontsize=11.5)
    arrow(ax, (3.6, 1.55), (4.92, 1.55), RED, 2.6)
    ax.text(3.5, 1.55, "界面加速度 $\\ddot{\\mathbf{d}}$", va="center", ha="right", color=RED, fontsize=11.5)
    ax.text(6.0, 0.55, "声学侧看到的边界条件：$\\partial p'/\\partial n_a=+\\rho_0\\,\\ddot{\\mathbf{d}}\\cdot\\mathbf{n}_s$",
            ha="center", color=RED, fontsize=12)
    save(fig, "fig8-06-vibroacoustic-interface")


# ---------------------------------------------------------------- 图8.7
def fig_fsi_gcl():
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0]})
    ax = axes[0]
    ax.set_xlim(0, 8)
    ax.set_ylim(0, 5)
    ax.axis("off")
    x = np.linspace(0.4, 7.6, 100)
    wall = 2.0 - 0.45 * np.sin(np.pi * (x - 0.4) / 7.2)
    ax.fill_between(x, wall, 4.6, color=FILL_F)
    ax.fill_between(x, 0.6, wall, color=FILL_S)
    ax.plot(x, wall, color="black", lw=2.4)
    ax.plot(x, np.full_like(x, 2.0), "--", color=GRAY, lw=1.2)
    ax.text(7.65, 2.05, "参考\n位置", fontsize=9.5, color=GRAY, va="bottom", ha="left")
    ax.text(1.3, 4.1, "流体（ALE 动网格）", fontsize=11.5)
    ax.text(1.0, 0.85, "结构", fontsize=11.5)
    xi = 4.0
    yi = 2.0 - 0.45 * np.sin(np.pi * (xi - 0.4) / 7.2)
    arrow(ax, (xi, yi), (xi, yi - 0.8), "black", 1.8)
    ax.text(xi + 0.12, yi - 0.65, "$\\mathbf{n}_f$", fontsize=12)
    arrow(ax, (xi - 0.5, yi), (xi - 0.5, yi + 0.8), "black", 1.8)
    ax.text(xi - 0.95, yi + 0.5, "$\\mathbf{n}_s$", fontsize=12)
    arrow(ax, (2.0, 3.4), (2.0, 1.85), BLUE, 2.4)
    ax.text(2.15, 2.9, "① 流体面力\n$\\boldsymbol{\\sigma}_f\\mathbf{n}_s$", color=BLUE, fontsize=10.5)
    arrow(ax, (5.9, 1.0), (5.9, 1.62), RED, 2.4)
    ax.text(6.05, 1.0, "② 结构解出 $\\mathbf{d}$, $\\dot{\\mathbf{d}}$", color=RED, fontsize=10.5)
    ax.text(5.0, 3.3, "③ 界面网格跟随 $\\mathbf{d}$\n内部网格光顺\n壁面流速 $\\mathbf{U}_f=\\dot{\\mathbf{d}}$",
            color=RED, fontsize=10.5)
    ax.set_title("(a) 流—固界面交换的量", fontsize=11.5)

    ax = axes[1]
    ax.set_xlim(-0.6, 4.6)
    ax.set_ylim(-0.4, 4.2)
    ax.set_aspect("equal")
    ax.axis("off")
    p0o, p1o = np.array([0.6, 0.4]), np.array([1.0, 3.2])
    p0n, p1n = np.array([2.3, 0.7]), np.array([3.3, 3.5])
    ax.add_patch(Polygon([p0o, p0n, p1n, p1o], fc="#fdd0a2", ec="none"))
    ax.plot(*zip(p0o, p1o), color=GRAY, lw=2.2)
    ax.plot(*zip(p0n, p1n), color="black", lw=2.4)
    arrow(ax, tuple(p0o), tuple(p1n), GREEN, 1.6, ls="--")
    arrow(ax, tuple(p0n), tuple(p1o), ORANGE, 1.6, ls="--")
    for p, t, dx, dy in [(p0o, "$\\mathbf{x}_0^{n}$", -0.45, -0.25), (p1o, "$\\mathbf{x}_1^{n}$", -0.45, 0.1),
                         (p0n, "$\\mathbf{x}_0^{n+1}$", 0.08, -0.3), (p1n, "$\\mathbf{x}_1^{n+1}$", 0.08, 0.12)]:
        ax.plot(*p, "o", color="black", ms=5)
        ax.text(p[0] + dx, p[1] + dy, t, fontsize=12)
    ax.text(1.1, 1.95, "扫过面积\n$\\delta V_f$", ha="center", fontsize=11)
    arrow(ax, (2.8, 2.1), (3.7, 1.8), "black", 1.6)
    ax.text(3.75, 1.75, "$\\mathbf{n}_f$", fontsize=12)
    ax.set_title("(b) 一个网格面在一步内扫过的面积", fontsize=11.5)
    save(fig, "fig8-07-fsi-interface-and-gcl")


# ---------------------------------------------------------------- 结果图重绘
def redraw_results():
    sys.path.insert(0, str(ROOT / "cases"))
    from validate_coupling_complex import draw_poly_field, read_tecplot

    # 热折射 + 斜向流吸收边界
    th = read_tecplot(ROOT / "cases/complex_aeroacoustic_thermal/results/acoustic.plt")
    ob = read_tecplot(ROOT / "cases/complex_acoustic_oblique_abs/results/oblique_abs_350.plt")
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 8.2), gridspec_kw={"height_ratios": [1.0, 2.7]})
    lim = float(np.max(np.abs(th["p"])))
    pc = draw_poly_field(axes[0], th, th["p"], cmap="RdBu_r", vmin=-lim, vmax=lim)
    axes[0].set(xlim=(0, 4), ylim=(0, 1), aspect="equal", xlabel="x (m)", ylabel="y (m)")
    axes[0].set_title("(a) 热折射：下壁 600 K（快），上壁 300 K（慢），t = 1.8 s", fontsize=11)
    fig.colorbar(pc, ax=axes[0], label="p' (Pa)", shrink=0.95)
    lim = float(np.percentile(np.abs(ob["p"]), 98))
    pc = draw_poly_field(axes[1], ob, ob["p"], cmap="RdBu_r", vmin=-lim, vmax=lim)
    arrow(axes[1], (2.0, 2.0), (2.72, 2.54), "black", 2.0)
    axes[1].set(xlim=(0, 4), ylim=(0, 4), aspect="equal", xlabel="x (m)", ylabel="y (m)")
    axes[1].set_title("(b) 斜向平均流 M = (0.2, 0.15)，四周吸收边界，t = 3.5 s", fontsize=11)
    fig.colorbar(pc, ax=axes[1], label="p' (Pa)", shrink=0.95)
    fig.tight_layout()
    save(fig, "res8-thermal-refraction-absorbing")

    # 悬臂折板 FSI
    case = ROOT / "cases/complex_fsi_baffle/results"
    fl = read_tecplot(case / "flow.plt")
    st = read_tecplot(case / "structure.plt")
    with open(case / "coupling_history.csv", encoding="utf-8") as f:
        last = list(csv.DictReader(f))[-1]
    fx = float(last["fluid_force_x"])
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 3.9), gridspec_kw={"width_ratios": [2.0, 1.0]})
    pc = draw_poly_field(axes[0], fl, fl["U_x"], cmap="coolwarm", vmin=-0.35, vmax=1.55)
    draw_poly_field(axes[0], st, st["von_mises"], cmap="plasma", deform_ux=st["u_x"],
                    deform_uy=st["u_y"], scale=1.0, edgecolor="black", lw=0.35)
    axes[0].set(xlim=(0, 4), ylim=(0, 1), aspect="equal", xlabel="x (m)", ylabel="y (m)")
    axes[0].set_title("(a) 流向速度与变形后的折板", fontsize=11)
    fig.colorbar(pc, ax=axes[0], label="$U_x$ (m/s)", shrink=0.8)

    young, nu, t, H = 2000.0, 0.3, 0.1, 0.5
    EI = young / (1 - nu**2) * t**3 / 12
    G = young / (2 * (1 + nu))
    ys = np.unique(np.round(st["Y"], 8))
    num = [1000 * float(np.mean(st["u_x"][np.abs(st["Y"] - y) < 1e-6])) for y in ys]
    beam = [1000 * (fx / (24 * EI * H) * y**2 * (6 * H**2 - 4 * H * y + y**2)
                    + fx / (2 * (5 / 6) * G * t * H) * (2 * H * y - y**2)) for y in ys]
    axes[1].plot(num, ys, "o-", color=BLUE, lw=2, ms=3.5, label="二维 FSI")
    axes[1].plot(beam, ys, "--", color=RED, lw=1.7, label="Timoshenko 梁估算")
    axes[1].set(xlabel="水平挠度 $u_x$ (mm)", ylabel="高度 y (m)")
    axes[1].set_title("(b) 挠度沿高度分布", fontsize=11)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=9.5)
    fig.tight_layout()
    save(fig, "res8-fsi-baffle")
    print(f"baffle: Fx={fx:.3f}, tip num={num[-1]:.2f} mm, beam={beam[-1]:.2f} mm")

    # 固—声能量交换
    with open(ROOT / "cases/coupled_structure_acoustic/results/vibro/coupling_history.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    col = lambda k: np.array([float(r[k]) for r in rows])
    tt = col("time")
    fig, ax = plt.subplots(figsize=(8.8, 4.6))
    ax.plot(tt, col("struct_energy") * 1e5, color=BLUE, lw=2, label="结构机械能 $E_s$")
    ax.plot(tt, col("acoustic_energy") * 1e5, color=ORANGE, lw=2.4, label="声能 $E_a$")
    ax.plot(tt, col("work_transferred") * 1e5, ":", color="#762a83", lw=2, label="累计界面功 $W_{a\\leftarrow s}$")
    ax.plot(tt, col("total_energy") * 1e5, "--", color=GREEN, lw=1.8, label="$E_s+E_a$")
    ax.set(xlabel="t (s)", ylabel="能量 ($10^{-5}$ J)", xlim=(0, 4))
    ax.set_ylim(bottom=-0.1)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=4, frameon=False, fontsize=10)
    save(fig, "res8-vibro-energy")

    # 固—声频散曲线
    om = np.linspace(3.8, 5.2, 400)
    D = 30.0 / np.tan(om / 3.0) + 2.0 / np.tan(om / 2.0)
    fig, ax = plt.subplots(figsize=(8.8, 4.4))
    ax.plot(om, D, color=BLUE, lw=2, label="$D(\\omega)=30\\cot(\\omega/3)+2\\cot(\\omega/2)$")
    ax.axhline(0, color=GRAY, ls="--", lw=1)
    ax.axvline(4.7124, color="#762a83", ls=":", lw=1.6, label="结构真空基频 4.7124")
    ax.plot([4.5437], [0], "o", color=GREEN, ms=8, label="耦合精确根 4.5437")
    ax.plot([4.5713], [30.0 / np.tan(4.5713 / 3) + 2.0 / np.tan(4.5713 / 2)], "D", color=RED, ms=7,
            label="数值结果 4.5713（误差 0.61%）")
    ax.set(xlabel="角频率 $\\omega$ (rad/s)", ylabel="$D(\\omega)$", xlim=(3.8, 5.2))
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=10)
    save(fig, "res8-vibro-dispersion")


if __name__ == "__main__":
    fig_overview()
    fig_time_step()
    fig_added_mass()
    fig_interface_mapping()
    fig_flow_acoustic()
    fig_vibroacoustic()
    fig_fsi_gcl()
    redraw_results()
    print("done")
