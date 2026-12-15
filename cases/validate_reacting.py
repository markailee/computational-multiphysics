#!/usr/bin/env python3
import argparse
import csv
import math
import subprocess
from pathlib import Path
from xml.sax.saxutils import escape

from validate import read_tecplot

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
OUTPUT = PROJECT / "validation"
DATA = OUTPUT / "data"
FIGURES = OUTPUT / "figures"
R_U = 8.31446261815324

# Stoichiometric / thermochemical constants matching setup_reacting_cases.py
M_CH4, M_O2, M_CO, M_CO2, M_H2O, M_N2 = 0.01604, 0.03200, 0.02801, 0.04401, 0.018015, 0.0280134
CP_CH4, CP_O2, CP_CO, CP_CO2, CP_H2O, CP_N2 = 2400.0, 1100.0, 1180.0, 1300.0, 2450.0, 1200.0
HF_CH4 = -4.664588528678304e6
HF_CO = -3.946090681899322e6
HF_CO2 = -8.941149738695751e6
HF_H2O = -1.342325839578129e7
T_REF = 298.15


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_rows(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def colormap(t):
    t = max(0.0, min(1.0, t))
    stops = [
        (0.00, (30, 58, 138)),
        (0.25, (14, 165, 233)),
        (0.50, (34, 197, 94)),
        (0.75, (250, 204, 21)),
        (1.00, (220, 38, 38)),
    ]
    for (t0, c0), (t1, c1) in zip(stops, stops[1:]):
        if t <= t1:
            f = (t - t0) / max(t1 - t0, 1e-12)
            r = int(round(c0[0] + f * (c1[0] - c0[0])))
            g = int(round(c0[1] + f * (c1[1] - c0[1])))
            b = int(round(c0[2] + f * (c1[2] - c0[2])))
            return f"rgb({r},{g},{b})"
    return "rgb(220,38,38)"


def render_line_panel(parts, x0, y0, pw, ph, title, xlabel, ylabel, series,
                      xlim=None, ylim=None, xlog=False, ylog=False):
    xs, ys = [], []
    for s in series:
        for px, py in s["points"]:
            if math.isfinite(px) and math.isfinite(py):
                if (not xlog or px > 0) and (not ylog or py > 0):
                    xs.append(math.log10(px) if xlog else px)
                    ys.append(math.log10(py) if ylog else py)
    xmin = (math.log10(xlim[0]) if xlog else xlim[0]) if xlim else min(xs)
    xmax = (math.log10(xlim[1]) if xlog else xlim[1]) if xlim else max(xs)
    ymin = (math.log10(ylim[0]) if ylog else ylim[0]) if ylim else min(ys)
    ymax = (math.log10(ylim[1]) if ylog else ylim[1]) if ylim else max(ys)
    if abs(xmax - xmin) < 1e-12:
        xmax += 1.0
    if abs(ymax - ymin) < 1e-12:
        ymin -= 0.5
        ymax += 0.5
    else:
        pad = 0.06 * (ymax - ymin)
        if not ylim:
            ymin -= pad
            ymax += pad

    def sx(v):
        val = math.log10(v) if xlog else v
        return x0 + (val - xmin) / (xmax - xmin) * pw

    def sy(v):
        val = math.log10(v) if ylog else v
        return y0 + ph - (val - ymin) / (ymax - ymin) * ph

    parts.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#fcfcfd" stroke="#334155" stroke-width="1.2"/>')
    parts.append(f'<text x="{x0 + pw / 2:.1f}" y="{y0 - 10:.1f}" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#0f172a">{escape(title)}</text>')
    for i in range(5):
        frac = i / 4.0
        gx = x0 + frac * pw
        gy = y0 + (1.0 - frac) * ph
        parts.append(f'<line x1="{gx:.1f}" y1="{y0}" x2="{gx:.1f}" y2="{y0 + ph}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<line x1="{x0}" y1="{gy:.1f}" x2="{x0 + pw}" y2="{gy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        xv = 10 ** (xmin + frac * (xmax - xmin)) if xlog else xmin + frac * (xmax - xmin)
        yv = 10 ** (ymin + frac * (ymax - ymin)) if ylog else ymin + frac * (ymax - ymin)
        xfmt = f"{xv:.1e}" if (xlog or (abs(xv) > 0 and (abs(xv) < 1e-2 or abs(xv) >= 1e4))) else f"{xv:.3g}"
        yfmt = f"{yv:.1e}" if (ylog or (abs(yv) > 0 and (abs(yv) < 1e-2 or abs(yv) >= 1e4))) else f"{yv:.4g}"
        parts.append(f'<text x="{gx:.1f}" y="{y0 + ph + 16:.1f}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#334155">{xfmt}</text>')
        parts.append(f'<text x="{x0 - 6:.1f}" y="{gy + 4:.1f}" text-anchor="end" font-family="sans-serif" font-size="11" fill="#334155">{yfmt}</text>')
    parts.append(f'<text x="{x0 + pw / 2:.1f}" y="{y0 + ph + 34:.1f}" text-anchor="middle" font-family="sans-serif" font-size="12" fill="#0f172a">{escape(xlabel)}</text>')
    parts.append(f'<text x="{x0 - 52:.1f}" y="{y0 + ph / 2:.1f}" text-anchor="middle" font-family="sans-serif" font-size="12" fill="#0f172a" transform="rotate(-90 {x0 - 52:.1f} {y0 + ph / 2:.1f})">{escape(ylabel)}</text>')

    for s in series:
        pts = [(px, py) for px, py in s["points"]
               if math.isfinite(px) and math.isfinite(py) and (not xlog or px > 0) and (not ylog or py > 0)]
        col = s.get("color", "#2563eb")
        dash = s.get("dash", "")
        width = s.get("width", 2.0)
        mode = s.get("mode", "line")
        if mode in ("line", "line_markers") and len(pts) >= 2:
            d = " ".join(f"{sx(px):.2f},{sy(py):.2f}" for px, py in pts)
            da = f' stroke-dasharray="{dash}"' if dash else ""
            parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="{width}"{da} points="{d}"/>')
        if mode in ("markers", "line_markers"):
            step = max(1, s.get("marker_step", 1))
            r = s.get("radius", 3.0)
            op = s.get("opacity", 1.0)
            for px, py in pts[::step]:
                parts.append(f'<circle cx="{sx(px):.2f}" cy="{sy(py):.2f}" r="{r}" fill="{col}" fill-opacity="{op}" stroke="none"/>')

    # Legend inside top-right or configurable
    lx = x0 + pw - 10
    ly = y0 + 16
    for idx, s in enumerate(series):
        label = s.get("label", "")
        if not label:
            continue
        col = s.get("color", "#2563eb")
        dash = s.get("dash", "")
        y_row = ly + idx * 16
        da = f' stroke-dasharray="{dash}"' if dash else ""
        if s.get("mode", "line") == "markers":
            parts.append(f'<circle cx="{lx - 135}" cy="{y_row - 4}" r="3.2" fill="{col}"/>')
        else:
            parts.append(f'<line x1="{lx - 146}" y1="{y_row - 4}" x2="{lx - 124}" y2="{y_row - 4}" stroke="{col}" stroke-width="2.2"{da}/>')
        parts.append(f'<text x="{lx - 118}" y="{y_row}" font-family="sans-serif" font-size="10.5" fill="#0f172a">{escape(label)}</text>')


def write_multi_line_svg(path, width, height, suptitle, panels, cols=2):
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2:.1f}" y="28" text-anchor="middle" font-family="sans-serif" font-size="18" font-weight="bold" fill="#0f172a">{escape(suptitle)}</text>',
    ]
    rows = math.ceil(len(panels) / cols)
    margin_l, margin_r, margin_t, margin_b = 80, 28, 62, 52
    gap_x, gap_y = 85, 72
    pw = (width - margin_l - margin_r - (cols - 1) * gap_x) / cols
    ph = (height - margin_t - margin_b - (rows - 1) * gap_y) / rows
    for idx, panel in enumerate(panels):
        r, c = divmod(idx, cols)
        x0 = margin_l + c * (pw + gap_x)
        y0 = margin_t + r * (ph + gap_y)
        render_line_panel(parts, x0, y0, pw, ph, **panel)
    parts.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts), encoding="utf-8")


def write_contour_grid_svg(path, width, height, suptitle, panels, cols=1):
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2:.1f}" y="28" text-anchor="middle" font-family="sans-serif" font-size="18" font-weight="bold" fill="#0f172a">{escape(suptitle)}</text>',
    ]
    rows = math.ceil(len(panels) / cols)
    margin_l, margin_r, margin_t, margin_b = 68, 95, 58, 42
    gap_x, gap_y = 110, 62
    pw = (width - margin_l - margin_r - (cols - 1) * gap_x) / cols
    ph = (height - margin_t - margin_b - (rows - 1) * gap_y) / rows

    for idx, panel in enumerate(panels):
        r, c = divmod(idx, cols)
        x0 = margin_l + c * (pw + gap_x)
        y0 = margin_t + r * (ph + gap_y)
        cells = panel["cells"]
        field = panel["field"]
        Lx, Ly = panel["Lx"], panel["Ly"]
        vals = [cell[field] for cell in cells]
        vmin = panel.get("vmin", min(vals))
        vmax = panel.get("vmax", max(vals))
        span = max(vmax - vmin, 1e-12)

        # Estimate cell rectangle sizes from unique x and y columns
        xs_u = sorted({round(cell["x"], 10) for cell in cells})
        ys_u = sorted({round(cell["y"], 10) for cell in cells})
        dx_map = {}
        for i, xv in enumerate(xs_u):
            lo = 0.0 if i == 0 else 0.5 * (xs_u[i - 1] + xv)
            hi = Lx if i + 1 == len(xs_u) else 0.5 * (xv + xs_u[i + 1])
            dx_map[xv] = (lo, hi)
        dy_map = {}
        for j, yv in enumerate(ys_u):
            lo = 0.0 if j == 0 else 0.5 * (ys_u[j - 1] + yv)
            hi = Ly if j + 1 == len(ys_u) else 0.5 * (yv + ys_u[j + 1])
            dy_map[yv] = (lo, hi)

        parts.append(f'<text x="{x0 + pw / 2:.1f}" y="{y0 - 10:.1f}" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#0f172a">{escape(panel["title"])}</text>')
        for cell in cells:
            xlo, xhi = dx_map[round(cell["x"], 10)]
            ylo, yhi = dy_map[round(cell["y"], 10)]
            rx = x0 + xlo / Lx * pw
            rw = max(0.8, (xhi - xlo) / Lx * pw + 0.35)
            ry = y0 + (1.0 - yhi / Ly) * ph
            rh = max(0.8, (yhi - ylo) / Ly * ph + 0.35)
            col = colormap((cell[field] - vmin) / span)
            parts.append(f'<rect x="{rx:.2f}" y="{ry:.2f}" width="{rw:.2f}" height="{rh:.2f}" fill="{col}" stroke="none"/>')

        if "overlay" in panel and panel["overlay"]:
            pts = " ".join(f"{x0 + ox / Lx * pw:.2f},{y0 + (1.0 - oy / Ly) * ph:.2f}" for ox, oy in panel["overlay"])
            parts.append(f'<polyline fill="none" stroke="white" stroke-width="3.2" points="{pts}"/>')
            parts.append(f'<polyline fill="none" stroke="#111827" stroke-width="1.8" stroke-dasharray="6,4" points="{pts}"/>')

        parts.append(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{pw:.1f}" height="{ph:.1f}" fill="none" stroke="#1e293b" stroke-width="1.2"/>')
        for i in range(5):
            f = i / 4.0
            parts.append(f'<text x="{x0 + f * pw:.1f}" y="{y0 + ph + 15:.1f}" text-anchor="middle" font-family="sans-serif" font-size="10.5" fill="#334155">{f * Lx:.3g}</text>')
        for j in range(3):
            f = j / 2.0
            parts.append(f'<text x="{x0 - 6:.1f}" y="{y0 + (1.0 - f) * ph + 4:.1f}" text-anchor="end" font-family="sans-serif" font-size="10.5" fill="#334155">{f * Ly:.3g}</text>')
        parts.append(f'<text x="{x0 + pw / 2:.1f}" y="{y0 + ph + 31:.1f}" text-anchor="middle" font-family="sans-serif" font-size="11.5" fill="#0f172a">x (m)</text>')
        parts.append(f'<text x="{x0 - 44:.1f}" y="{y0 + ph / 2:.1f}" text-anchor="middle" font-family="sans-serif" font-size="11.5" fill="#0f172a" transform="rotate(-90 {x0 - 44:.1f} {y0 + ph / 2:.1f})">y (m)</text>')

        # Colorbar on the right
        cb_x = x0 + pw + 14
        cb_w = 14
        n_bins = 40
        for b in range(n_bins):
            t0 = b / n_bins
            by = y0 + (1.0 - (b + 1) / n_bins) * ph
            bh = ph / n_bins + 0.5
            parts.append(f'<rect x="{cb_x:.1f}" y="{by:.2f}" width="{cb_w}" height="{bh:.2f}" fill="{colormap(t0)}"/>')
        parts.append(f'<rect x="{cb_x:.1f}" y="{y0:.1f}" width="{cb_w}" height="{ph:.1f}" fill="none" stroke="#334155" stroke-width="1"/>')
        for j in range(3):
            f = j / 2.0
            val = vmin + f * (vmax - vmin)
            fmt = f"{val:.2e}" if (abs(val) >= 1e5 or (0 < abs(val) < 1e-2)) else f"{val:.4g}"
            parts.append(f'<text x="{cb_x + cb_w + 5:.1f}" y="{y0 + (1.0 - f) * ph + 4:.1f}" font-family="sans-serif" font-size="10" fill="#334155">{fmt}</text>')
        if panel.get("unit"):
            parts.append(f'<text x="{cb_x + cb_w / 2:.1f}" y="{y0 - 6:.1f}" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#334155">{escape(panel["unit"])}</text>')

    parts.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts), encoding="utf-8")


# --- Independent analytical / numerical reference solvers ---

def solve_isentropic_nozzle(x, u_in, t_in, p_in, gas_r, cp):
    area_ratio = 0.2 / (0.2 - 0.025 * x)
    gamma = cp / (cp - gas_r)
    t_total = t_in + 0.5 * u_in * u_in / cp
    t_sonic = 2.0 * t_total / (gamma + 1.0)
    u_sonic = math.sqrt(gamma * gas_r * t_sonic)
    lo, hi = u_in * 0.5, u_sonic * 0.9999
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        t = t_in + 0.5 * (u_in * u_in - mid * mid) / cp
        if mid * (t / t_in) ** ((cp - gas_r) / gas_r) < area_ratio * u_in:
            lo = mid
        else:
            hi = mid
    u = 0.5 * (lo + hi)
    t = t_in + 0.5 * (u_in * u_in - u * u) / cp
    p = p_in * (t / t_in) ** (cp / gas_r)
    rho = p / (gas_r * t)
    mach = u / math.sqrt(gamma * gas_r * t)
    return u, t, p, rho, mach


def solve_enthalpy_diffusion_bvp(n=800):
    # Coupled 1D BVP: d/dx(rho*D*dY_A/dx) = 0, d/dx(lam*dT/dx - (cpA-cpB)*T*(-rho*D*dY_A/dx)) = 0
    L = 0.1
    p = 101325.0
    R = R_U / 0.028
    D = 5.0e-5
    lam = 0.04
    dcp = 1000.0
    T0, TL = 300.0, 600.0
    Y0, YL = 0.9, 0.1
    xs = [L * i / n for i in range(n + 1)]
    T = [T0 + (TL - T0) * x / L for x in xs]
    Y = [Y0 + (YL - Y0) * x / L for x in xs]
    for _ in range(80):
        # Integrate 1/rho(x) for constant flux J_A = -rho*D*dY/dx
        inv_rho = [R * t / p for t in T]
        cum = [0.0]
        for i in range(n):
            cum.append(cum[-1] + 0.5 * (inv_rho[i] + inv_rho[i + 1]) * (L / n))
        J_A = D * (Y0 - YL) / cum[-1]
        Y = [Y0 - (J_A / D) * c for c in cum]
        # Solve lam*T'' - dcp*J_A*T' = 0 -> exact exponential T(x) for constant J_A!
        beta = dcp * J_A / lam
        T_new = [T0 + (TL - T0) * (math.exp(beta * x) - 1.0) / (math.exp(beta * L) - 1.0) for x in xs]
        if max(abs(a - b) for a, b in zip(T, T_new)) < 1e-12:
            T = T_new
            break
        T = T_new
    return xs, T, Y


def integrate_wd_ode(two_step=False, t_end=0.012, T0=1150.0, p0=101325.0):
    m_tot = M_CH4 + 2.0 * M_O2 + 7.52 * M_N2
    y_ch4 = M_CH4 / m_tot
    y_o2 = 2.0 * M_O2 / m_tot
    y_n2 = 1.0 - y_ch4 - y_o2
    if not two_step:
        molar = [M_CH4, M_O2, M_CO2, M_H2O, M_N2]
        cps = [CP_CH4, CP_O2, CP_CO2, CP_H2O, CP_N2]
        hfs = [HF_CH4, 0.0, HF_CO2, HF_H2O, 0.0]
        y = [y_ch4, y_o2, 0.0, 0.0, y_n2]
    else:
        molar = [M_CH4, M_O2, M_CO, M_CO2, M_H2O, M_N2]
        cps = [CP_CH4, CP_O2, CP_CO, CP_CO2, CP_H2O, CP_N2]
        hfs = [HF_CH4, 0.0, HF_CO, HF_CO2, HF_H2O, 0.0]
        y = [y_ch4, y_o2, 0.0, 0.0, 0.0, y_n2]

    def rmix(yv):
        return R_U * sum(yv[k] / molar[k] for k in range(len(yv)))

    def internal_energy(T, yv):
        h = sum(yv[k] * (hfs[k] + cps[k] * (T - T_REF)) for k in range(len(yv)))
        return h - rmix(yv) * T

    rho0 = p0 / (rmix(y) * T0)
    e0 = internal_energy(T0, y)
    T = T0
    t = 0.0
    history = [(0.0, T0, p0, list(y))]

    def rhs(yv, Tv):
        conc = [max(0.0, rho0 * yv[k] / molar[k]) for k in range(len(yv))]
        w = [0.0] * len(yv)
        if not two_step:
            if conc[0] > 0 and conc[1] > 0:
                q = 6.70087e9 * math.exp(-202700.0 / (R_U * Tv)) * (conc[0] ** 0.2) * (conc[1] ** 1.3)
            else:
                q = 0.0
            w[0] = -M_CH4 * q
            w[1] = -2.0 * M_O2 * q
            w[2] = M_CO2 * q
            w[3] = 2.0 * M_H2O * q
        else:
            q1 = (5.0e9 * math.exp(-202700.0 / (R_U * Tv)) * (conc[0] ** 0.2) * (conc[1] ** 1.3)
                  if conc[0] > 0 and conc[1] > 0 else 0.0)
            qf2 = (3.0e8 * math.exp(-167360.0 / (R_U * Tv)) * conc[2] * (conc[1] ** 0.5)
                   if conc[2] > 0 and conc[1] > 0 else 0.0)
            qr2 = (2.5e12 * math.exp(-450000.0 / (R_U * Tv)) * conc[3] if conc[3] > 0 else 0.0)
            q2 = qf2 - qr2
            w[0] = -M_CH4 * q1
            w[1] = -1.5 * M_O2 * q1 - 0.5 * M_O2 * q2
            w[2] = M_CO * (q1 - q2)
            w[3] = M_CO2 * q2
            w[4] = 2.0 * M_H2O * q1
        return [val / rho0 for val in w]

    def temp_from_e(yv):
        rm = rmix(yv)
        cp = sum(yv[k] * cps[k] for k in range(len(yv)))
        hf = sum(yv[k] * (hfs[k] - cps[k] * T_REF) for k in range(len(yv)))
        return (e0 - hf) / (cp - rm)

    sample_dt = 0.0001
    next_sample = sample_dt
    while t < t_end - 1e-12:
        dy = rhs(y, T)
        cp_mix = sum(y[k] * cps[k] for k in range(len(y)))
        cv_mix = cp_mix - rmix(y)
        dTdt = abs(sum(-hfs[k] * dy[k] for k in range(len(y)))) / cv_mix
        max_r = max(abs(dy[k]) / max(y[k], 1e-3) for k in range(len(y)))
        dt = min(next_sample - t, 5e-5)
        if max_r > 0:
            dt = min(dt, 0.005 / max_r)
        if dTdt > 0:
            dt = min(dt, 0.5 / dTdt)
        dt = max(dt, 1e-10)
        # RK2 midpoint
        y_mid = [max(0.0, y[k] + 0.5 * dt * dy[k]) for k in range(len(y))]
        s_mid = sum(y_mid)
        y_mid = [v / s_mid for v in y_mid]
        T_mid = temp_from_e(y_mid)
        dy_mid = rhs(y_mid, T_mid)
        y_new = [max(0.0, y[k] + dt * dy_mid[k]) for k in range(len(y))]
        s_new = sum(y_new)
        y = [v / s_new for v in y_new]
        T = temp_from_e(y)
        t += dt
        if t >= next_sample - 1e-12:
            history.append((t, T, rho0 * rmix(y) * T, list(y)))
            next_sample += sample_dt
    return history


def burke_schumann_exact(x, y):
    a, H, U, D = 0.0025, 0.01, 0.5, 5.0e-5
    z = a / H
    for n in range(1, 100):
        kn = n * math.pi / H
        lam = (math.sqrt(U * U + 4.0 * D * D * kn * kn) - U) / (2.0 * D)
        z += (2.0 / (n * math.pi)) * math.sin(n * math.pi * a / H) * math.cos(kn * y) * math.exp(-lam * x)
    z = max(0.0, min(1.0, z))
    if z >= 0.5:
        yf = 0.2 * (z - 0.5) / 0.5
        yo = 0.0
        yp = 0.2 * (1.0 - z) / 0.5
    else:
        yf = 0.0
        yo = 0.2 * (0.5 - z) / 0.5
        yp = 0.2 * z / 0.5
    dt = 2.0e4 * yp / 1000.0
    return z, yf, yo, yp, 300.0 + dt


def bilger_z(cell, yf1=0.25, yo2=0.233):
    s = 2.0 * M_O2 / M_CH4
    return (s * cell["Y_CH4"] - cell["Y_O2"] + yo2) / (s * yf1 + yo2)


def equilibrium_ch4_state(z, T_fuel=500.0, T_air=500.0, yf1=0.25, yo2=0.233):
    s = 2.0 * M_O2 / M_CH4
    z_st = yo2 / (s * yf1 + yo2)
    yn1 = 1.0 - yf1
    yn2 = 1.0 - yo2
    yn = z * yn1 + (1.0 - z) * yn2
    if z >= z_st:
        yf = yf1 * (z - z_st) / (1.0 - z_st)
        yo = 0.0
        consumed_ch4 = z * yf1 - yf
    else:
        yf = 0.0
        yo = yo2 * (z_st - z) / z_st
        consumed_ch4 = z * yf1
    yco2 = consumed_ch4 * (M_CO2 / M_CH4)
    yh2o = consumed_ch4 * (2.0 * M_H2O / M_CH4)
    # Adiabatic enthalpy mixing
    h_fuel = yf1 * (HF_CH4 + CP_CH4 * (T_fuel - T_REF)) + yn1 * CP_N2 * (T_fuel - T_REF)
    h_air = yo2 * CP_O2 * (T_air - T_REF) + yn2 * CP_N2 * (T_air - T_REF)
    h_mix = z * h_fuel + (1.0 - z) * h_air
    hf_eq = yf * HF_CH4 + yco2 * HF_CO2 + yh2o * HF_H2O
    cp_eq = yf * CP_CH4 + yo * CP_O2 + yco2 * CP_CO2 + yh2o * CP_H2O + yn * CP_N2
    T_eq = T_REF + (h_mix - hf_eq) / cp_eq
    return T_eq, yf, yo, yco2, yh2o


def solve_premixed_1d_bvp(n=300):
    # Independent 1D steady finite-difference BVP for the burner-stabilized lean CH4-air flame
    L = 0.015
    dx = L / n
    m_lean = 0.7 * M_CH4 + 2.0 * M_O2 + 7.52 * M_N2
    yf_in = 0.7 * M_CH4 / m_lean
    yo_in = 2.0 * M_O2 / m_lean
    yn_in = 1.0 - yf_in - yo_in
    T_in = 400.0
    p0 = 101325.0
    u_in = 0.35
    D = 4.0e-5
    r_in = R_U * (yf_in / M_CH4 + yo_in / M_O2 + yn_in / M_N2)
    rho_in = p0 / (r_in * T_in)
    mdot = rho_in * u_in

    # Pure component conductivities matching setup_reacting_cases.py (conductivity_scale=1.2)
    lams = [0.065 * 1.2, 0.048 * 1.2, 0.045 * 1.2, 0.055 * 1.2, 0.046 * 1.2]
    molar = [M_CH4, M_O2, M_CO2, M_H2O, M_N2]
    cps = [CP_CH4, CP_O2, CP_CO2, CP_H2O, CP_N2]
    hfs = [HF_CH4, 0.0, HF_CO2, HF_H2O, 0.0]

    def mix_props(T, yv):
        moles = [yv[k] / molar[k] for k in range(5)]
        ms = sum(moles)
        xv = [m / ms for m in moles]
        rm = R_U * ms
        rho = p0 / (rm * T)
        cp = sum(yv[k] * cps[k] for k in range(5))
        lam = 0.5 * (sum(xv[k] * lams[k] for k in range(5)) + 1.0 / sum(xv[k] / lams[k] for k in range(5)))
        return rho, cp, lam

    xs = [(i + 0.5) * dx for i in range(n)]
    # Initialize with smooth burned profile
    yco2_b = 0.7 * M_CO2 / m_lean
    yh2o_b = 1.4 * M_H2O / m_lean
    yo_b = 0.6 * M_O2 / m_lean
    T = [T_in + 1300.0 * 0.5 * (1.0 + math.tanh((x - 0.002) / 0.0008)) for x in xs]
    Y = []
    for x in xs:
        w = 0.5 * (1.0 + math.tanh((x - 0.002) / 0.0008))
        Y.append([
            (1 - w) * yf_in,
            (1 - w) * yo_in + w * yo_b,
            w * yco2_b,
            w * yh2o_b,
            yn_in,
        ])
    y_in = [yf_in, yo_in, 0.0, 0.0, yn_in]

    def solve_tridiag(a, b, c, d):
        m = len(b)
        cp_v = [0.0] * m
        dp_v = [0.0] * m
        cp_v[0] = c[0] / b[0]
        dp_v[0] = d[0] / b[0]
        for i in range(1, m):
            denom = b[i] - a[i] * cp_v[i - 1]
            cp_v[i] = c[i] / denom if i < m - 1 else 0.0
            dp_v[i] = (d[i] - a[i] * dp_v[i - 1]) / denom
        x_sol = [0.0] * m
        x_sol[-1] = dp_v[-1]
        for i in range(m - 2, -1, -1):
            x_sol[i] = dp_v[i] - cp_v[i] * x_sol[i + 1]
        return x_sol

    # Pseudo-time relaxation to steady state
    for it in range(5000):
        rhos, cps_m, lams_m = [], [], []
        for i in range(n):
            r, cp, l = mix_props(T[i], Y[i])
            rhos.append(r)
            cps_m.append(cp)
            lams_m.append(l)

        # Reaction rates
        q = []
        for i in range(n):
            c_ch4 = max(0.0, rhos[i] * Y[i][0] / M_CH4)
            c_o2 = max(0.0, rhos[i] * Y[i][1] / M_O2)
            q.append(4.5e7 * math.exp(-95000.0 / (R_U * T[i])) * c_ch4 * c_o2)

        # Update species (k=0..3) with implicit upwind + diffusion + Patankar reaction
        stoich = [-M_CH4, -2.0 * M_O2, M_CO2, 2.0 * M_H2O]
        max_dY = 0.0
        for k in range(4):
            a = [0.0] * n
            b = [0.0] * n
            c = [0.0] * n
            d = [0.0] * n
            for i in range(n):
                dw = (0.5 * (rhos[i - 1] + rhos[i]) * D / dx) if i > 0 else (rhos[0] * D / (0.5 * dx))
                de = (0.5 * (rhos[i] + rhos[i + 1]) * D / dx) if i < n - 1 else 0.0
                wk = stoich[k] * q[i]
                dest = (-wk / max(Y[i][k], 1e-15)) if wk < 0 else (wk / 0.1)
                src = wk + dest * Y[i][k]
                a[i] = -(mdot + dw) if i > 0 else 0.0
                c[i] = -de if i < n - 1 else 0.0
                b[i] = mdot + dw + de + dest * dx
                d[i] = src * dx + ((mdot + dw) * y_in[k] if i == 0 else 0.0)
                # Under-relaxation 0.5
                rel = 0.5
                b[i] /= rel
                d[i] += (1.0 - rel) * b[i] * Y[i][k]
            sol = solve_tridiag(a, b, c, d)
            for i in range(n):
                max_dY = max(max_dY, abs(sol[i] - Y[i][k]))
                Y[i][k] = max(0.0, sol[i])
        for i in range(n):
            Y[i][4] = max(0.0, 1.0 - sum(Y[i][:4]))

        # Solve temperature equation: mdot * cp * T' - (lam * T')' + sum(cp_k j_k) T' = -sum(hf_k * w_k)
        # Equivalently total enthalpy conservation: mdot * (h - h_in) = lam * T' - sum h_k j_k
        a = [0.0] * n
        b = [0.0] * n
        c = [0.0] * n
        d = [0.0] * n
        for i in range(n):
            kw = (0.5 * (lams_m[i - 1] + lams_m[i]) / dx) if i > 0 else (lams_m[0] / (0.5 * dx))
            ke = (0.5 * (lams_m[i] + lams_m[i + 1]) / dx) if i < n - 1 else 0.0
            # Net chemical heat release -sum h_k(T) * w_k (exact energy equation in T form!)
            q_chem = -sum((hfs[k] + cps[k] * (T[i] - T_REF)) * stoich[k] * q[i] for k in range(4))
            # Species enthalpy diffusion term -d/dx(sum cp_k j_k T) approximated via face fluxes
            # Wait: exact total enthalpy flux balance on cell i!
            div_hj = 0.0
            for k in range(5):
                # Face e (between i and i+1)
                if i < n - 1:
                    je = -0.5 * (rhos[i] + rhos[i + 1]) * D * (Y[i + 1][k] - Y[i][k]) / dx
                    te = 0.5 * (T[i] + T[i + 1])
                    div_hj += (cps[k] * (te - T[i])) * je
                # Face w (between i-1 and i)
                if i > 0:
                    jw = -0.5 * (rhos[i - 1] + rhos[i]) * D * (Y[i][k] - Y[i - 1][k]) / dx
                    tw = 0.5 * (T[i - 1] + T[i])
                    div_hj -= (cps[k] * (tw - T[i])) * jw
                else:
                    jw = -rhos[0] * D * (Y[0][k] - y_in[k]) / (0.5 * dx)
                    div_hj -= (cps[k] * (T_in - T[i])) * jw
            a[i] = -(mdot * cps_m[i] + kw) if i > 0 else 0.0
            c[i] = -ke if i < n - 1 else 0.0
            b[i] = mdot * cps_m[i] + kw + ke
            d[i] = (q_chem * dx - div_hj) + ((mdot * cps_m[i] + kw) * T_in if i == 0 else 0.0)
            rel = 0.5
            b[i] /= rel
            d[i] += (1.0 - rel) * b[i] * T[i]
        T_sol = solve_tridiag(a, b, c, d)
        max_dT = max(abs(T_sol[i] - T[i]) for i in range(n))
        T = T_sol
        if it > 50 and max_dT < 1e-6 and max_dY < 1e-8:
            break

    U = [mdot / mix_props(T[i], Y[i])[0] for i in range(n)]
    RHO = [mix_props(T[i], Y[i])[0] for i in range(n)]
    return xs, T, U, RHO, Y


def run_all_cases():
    subprocess.run(["python3", str(ROOT / "generate_reacting_meshes.py")], check=True, cwd=PROJECT)
    subprocess.run(["python3", str(ROOT / "setup_reacting_cases.py")], check=True, cwd=PROJECT)
    case_dirs = [
        "reacting_ms_nozzle",
        "reacting_enthalpy_diffusion",
        "reacting_reversible_eq/coarse",
        "reacting_reversible_eq/medium",
        "reacting_reversible_eq/fine",
        "reacting_ignition_wd1/total",
        "reacting_ignition_wd1/sensible",
        "reacting_ignition_wd2",
        "reacting_burke_schumann",
        "reacting_ch4_laminar_flame",
        "reacting_premixed_1d",
        "reacting_moreau_combustor/cold",
        "reacting_moreau_combustor/keps_edm",
        "reacting_moreau_combustor/sst_edm",
        "reacting_moreau_combustor/keps_fred",
        "reacting_turbulent_jet/keps_edm",
        "reacting_turbulent_jet/keps_edc",
    ]
    for c in case_dirs:
        print(f"=== Running {c} ===")
        subprocess.run([str(PROJECT / "multiphysics"), str(ROOT / c)], check=True, cwd=PROJECT)


def column_average(cells, field):
    groups = {}
    for c in cells:
        groups.setdefault(round(c["x"], 10), []).append(c[field])
    return sorted((x, sum(v) / len(v)) for x, v in groups.items())


def slice_at_x(cells, target_x):
    xs = sorted({round(c["x"], 10) for c in cells})
    best_x = min(xs, key=lambda xv: abs(xv - target_x))
    return best_x, sorted([c for c in cells if abs(round(c["x"], 10) - best_x) < 1e-9], key=lambda c: c["y"])


def interp_1d(xs, ys, xq):
    if xq <= xs[0]:
        return ys[0]
    if xq >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= xq:
            lo = mid
        else:
            hi = mid
    f = (xq - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + f * (ys[hi] - ys[lo])


def main():
    parser = argparse.ArgumentParser(description="Validate multi-species compressible flow and combustion models.")
    parser.add_argument("--run", action="store_true", help="Regenerate meshes, configs, and execute all cases.")
    args = parser.parse_args()
    if args.run:
        run_all_cases()

    DATA.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    metrics = []
    failures = []

    def add_metric(case, family, summary_path, converged, iters, primary_metric, primary_value,
                   secondary_metric="", secondary_value="", max_imbalance=0.0, ysum=0.0,
                   tmin=0.0, tmax=0.0, passed=1):
        metrics.append({
            "case": case, "family": family, "converged": int(converged), "iterations": int(iters),
            "primary_metric": primary_metric, "primary_value": primary_value,
            "secondary_metric": secondary_metric, "secondary_value": secondary_value,
            "max_cell_imbalance": max_imbalance, "composition_error": ysum,
            "T_min": tmin, "T_max": tmax, "passed": int(passed),
        })
        if not passed:
            failures.append(f"{case}: failed gates ({primary_metric}={primary_value})")

    # --- 1a. Multi-species compressible nozzle ---
    s_noz = read_rows(ROOT / "reacting_ms_nozzle/results/ms_nozzle_summary.csv")[-1]
    c_noz = read_tecplot(ROOT / "reacting_ms_nozzle/results/ms_nozzle.plt")
    y_he, y_o2, y_n2 = 0.05, 0.22, 0.73
    r_noz = R_U * (y_he / 0.0040026 + y_o2 / 0.0319988 + y_n2 / 0.0280134)
    cp_noz = y_he * 5193.0 + y_o2 * 918.0 + y_n2 * 1040.0
    ep, et, erho, eu = [0.0] * 4
    np_d, nt_d, nrho_d, nu_d = [0.0] * 4
    for c in c_noz:
        u_a, t_a, p_a, rho_a, _ = solve_isentropic_nozzle(c["x"], 120.0, 300.0, 100000.0, r_noz, cp_noz)
        w = 0.2 - 0.025 * c["x"]
        ep += w * (c["p"] - p_a) ** 2; np_d += w * p_a ** 2
        et += w * (c["T"] - t_a) ** 2; nt_d += w * t_a ** 2
        erho += w * (c["rho"] - rho_a) ** 2; nrho_d += w * rho_a ** 2
        eu += w * (c["U_x"] - u_a) ** 2; nu_d += w * u_a ** 2
    p_l2, t_l2, rho_l2, u_l2 = math.sqrt(ep / np_d), math.sqrt(et / nt_d), math.sqrt(erho / nrho_d), math.sqrt(eu / nu_d)
    ok_noz = int(s_noz["converged"]) == 1 and p_l2 < 0.03 and t_l2 < 0.01 and u_l2 < 0.03
    add_metric("ms_nozzle", "compressible_multispecies", "", s_noz["converged"], s_noz["iterations"],
               "pressure_L2", f"{p_l2:.6e}", "temperature_L2", f"{t_l2:.6e}",
               float(s_noz["max_cell_imbalance"]), float(s_noz["species_composition_error"]),
               min(c["T"] for c in c_noz), max(c["T"] for c in c_noz), ok_noz)

    xs_n = [x for x, _ in column_average(c_noz, "p")]
    exact_n = [solve_isentropic_nozzle(x, 120.0, 300.0, 100000.0, r_noz, cp_noz) for x in xs_n]
    write_multi_line_svg(
        FIGURES / "reacting_ms_nozzle_profiles.svg", 1040, 680,
        "Multi-Species Compressible Subsonic Nozzle (He–O₂–N₂, γ = 1.448)",
        [
            {"title": "Static Pressure Ratio p / p_in", "xlabel": "x (m)", "ylabel": "p / p_in",
             "series": [
                 {"label": "Quasi-1D analytical", "points": [(x, ex[2] / 100000.0) for x, ex in zip(xs_n, exact_n)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible SIMPLE", "points": [(x, v / 100000.0) for x, v in column_average(c_noz, "p")], "color": "#2563eb", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Static Temperature T (K)", "xlabel": "x (m)", "ylabel": "T (K)",
             "series": [
                 {"label": "Quasi-1D analytical", "points": [(x, ex[1]) for x, ex in zip(xs_n, exact_n)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible SIMPLE", "points": column_average(c_noz, "T"), "color": "#dc2626", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Mixture Density ρ (kg/m³)", "xlabel": "x (m)", "ylabel": "ρ (kg/m³)",
             "series": [
                 {"label": "Quasi-1D analytical", "points": [(x, ex[3]) for x, ex in zip(xs_n, exact_n)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible SIMPLE", "points": column_average(c_noz, "rho"), "color": "#059669", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Mach Number M", "xlabel": "x (m)", "ylabel": "Mach",
             "series": [
                 {"label": "Quasi-1D analytical", "points": [(x, ex[4]) for x, ex in zip(xs_n, exact_n)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible SIMPLE", "points": column_average(c_noz, "Mach"), "color": "#7c3aed", "mode": "line_markers", "marker_step": 4},
             ]},
        ],
    )

    # --- 1b. Species enthalpy diffusion ---
    s_ed = read_rows(ROOT / "reacting_enthalpy_diffusion/results/enthalpy_diff_summary.csv")[-1]
    c_ed = read_tecplot(ROOT / "reacting_enthalpy_diffusion/results/enthalpy_diff.plt")
    bx, bT, bY = solve_enthalpy_diffusion_bvp()
    ed_T_prof = column_average(c_ed, "T")
    ed_Y_prof = column_average(c_ed, "Y_A")
    ed_t_err = math.sqrt(sum((v - interp_1d(bx, bT, x)) ** 2 for x, v in ed_T_prof) /
                         sum(interp_1d(bx, bT, x) ** 2 for x, _ in ed_T_prof))
    ed_y_err = math.sqrt(sum((v - interp_1d(bx, bY, x)) ** 2 for x, v in ed_Y_prof) /
                         sum(interp_1d(bx, bY, x) ** 2 for x, _ in ed_Y_prof))
    ok_ed = int(s_ed["converged"]) == 1 and ed_t_err < 0.005 and ed_y_err < 0.005
    add_metric("enthalpy_diffusion", "compressible_multispecies", "", s_ed["converged"], s_ed["iterations"],
               "temperature_L2", f"{ed_t_err:.6e}", "species_L2", f"{ed_y_err:.6e}",
               float(s_ed["max_cell_imbalance"]), float(s_ed["species_composition_error"]),
               min(c["T"] for c in c_ed), max(c["T"] for c in c_ed), ok_ed)

    write_multi_line_svg(
        FIGURES / "reacting_enthalpy_diff_profiles.svg", 1040, 400,
        "Species Enthalpy Diffusion Verification (cp,A = 2000, cp,B = 1000 J/(kg·K))",
        [
            {"title": "Temperature Profile Showing −∇·Σ(h_k j_k) Curvature", "xlabel": "x (m)", "ylabel": "T (K)",
             "series": [
                 {"label": "Pure conduction (linear)", "points": [(0.0, 300.0), (0.1, 600.0)], "color": "#94a3b8", "dash": "3,3"},
                 {"label": "Coupled BVP reference", "points": list(zip(bx[::10], bT[::10])), "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM solver", "points": ed_T_prof, "color": "#dc2626", "mode": "line_markers", "marker_step": 3},
             ]},
            {"title": "Mass Fraction Y_A(x) with Variable ρ(T)", "xlabel": "x (m)", "ylabel": "Y_A",
             "series": [
                 {"label": "Coupled BVP reference", "points": list(zip(bx[::10], bY[::10])), "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM solver", "points": ed_Y_prof, "color": "#2563eb", "mode": "line_markers", "marker_step": 3},
             ]},
        ],
    )

    # --- 2a. Elementary reversible reaction A <-> B (BDF2 convergence) ---
    kf_rev = 500.0 * math.exp(-20000.0 / (R_U * 1000.0))
    kr_rev = 125.0 * math.exp(-20000.0 / (R_U * 1000.0))
    ya_eq = kr_rev / (kf_rev + kr_rev)

    def ya_exact(t):
        return ya_eq + (0.9 - ya_eq) * math.exp(-(kf_rev + kr_rev) * t)

    rev_dts, rev_errs = [], []
    rev_fine_pts = []
    for level, dt, steps, interval in (("coarse", 0.004, 10, 1), ("medium", 0.002, 20, 2), ("fine", 0.001, 40, 4)):
        s_r = read_rows(ROOT / f"reacting_reversible_eq/{level}/results/rev_{level}_summary.csv")
        c_end = read_tecplot(ROOT / f"reacting_reversible_eq/{level}/results/rev_{level}_{steps}.plt")[0]
        err = abs(c_end["Y_A"] - ya_exact(0.04))
        rev_dts.append(dt)
        rev_errs.append(err)
        conv_all = all(int(r["converged"]) == 1 for r in s_r)
        order = math.log(rev_errs[-2] / err) / math.log(2.0) if len(rev_errs) >= 2 else 0.0
        ok_r = conv_all and err < 1e-3
        add_metric(f"reversible_{level}", "elementary_kinetics", "", conv_all,
                   sum(int(r["iterations"]) for r in s_r),
                   "Y_A_error", f"{err:.6e}", "BDF2_order", f"{order:.3f}" if order else "",
                   max(float(r["max_cell_imbalance"]) for r in s_r),
                   max(float(r["species_composition_error"]) for r in s_r),
                   c_end["T"], c_end["T"], ok_r)
        if level == "fine":
            rev_fine_pts.append((0.0, 0.9))
            for st in range(interval, steps + 1, interval):
                cf = read_tecplot(ROOT / f"reacting_reversible_eq/fine/results/rev_fine_{st}.plt")[0]
                rev_fine_pts.append((st * dt, cf["Y_A"]))

    rev_order = math.log(rev_errs[1] / rev_errs[2]) / math.log(2.0)
    write_multi_line_svg(
        FIGURES / "reacting_reversible_convergence.svg", 1040, 400,
        f"Elementary Reversible Reaction A ⇌ B (K_eq = 4.0, BDF2 Order = {rev_order:.2f})",
        [
            {"title": "Species Relaxation to Chemical Equilibrium", "xlabel": "Time (s)", "ylabel": "Mass Fraction",
             "series": [
                 {"label": "Analytical Y_A(t)", "points": [(0.04 * i / 80, ya_exact(0.04 * i / 80)) for i in range(81)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM Y_A (fine)", "points": rev_fine_pts, "color": "#2563eb", "mode": "markers", "radius": 3.5},
                 {"label": "FVM Y_B (fine)", "points": [(t, 1.0 - y) for t, y in rev_fine_pts], "color": "#dc2626", "mode": "markers", "radius": 3.5},
                 {"label": "Equilibrium Y_A = 0.2", "points": [(0.0, 0.2), (0.04, 0.2)], "color": "#94a3b8", "dash": "3,3"},
             ]},
            {"title": "BDF2 Temporal Refinement Order", "xlabel": "Δt (s)", "ylabel": "|Y_A(0.04) − Y_A,exact|",
             "xlog": True, "ylog": True,
             "series": [
                 {"label": "FVM BDF2 error", "points": list(zip(rev_dts, rev_errs)), "color": "#2563eb", "mode": "line_markers", "radius": 4.0},
                 {"label": "O(Δt²) slope ref.", "points": [(dt, rev_errs[0] * (dt / rev_dts[0]) ** 2) for dt in rev_dts], "color": "#0f172a", "dash": "6,4"},
             ]},
        ],
    )

    # --- 2b & 2c. Westbrook-Dryer 1-step (total vs sensible) & 2-step auto-ignition ---
    ode_wd1 = integrate_wd_ode(two_step=False, t_end=0.012, T0=1150.0)
    ode_wd2 = integrate_wd_ode(two_step=True, t_end=0.015, T0=1150.0)

    wd1_tot_hist, wd1_sen_hist, wd2_hist = [], [], []
    for st in range(1, 121):
        ct = read_tecplot(ROOT / f"reacting_ignition_wd1/total/results/ignition_wd1_total_{st}.plt")[0]
        cs = read_tecplot(ROOT / f"reacting_ignition_wd1/sensible/results/ignition_wd1_sensible_{st}.plt")[0]
        wd1_tot_hist.append((st * 0.0001, ct))
        wd1_sen_hist.append((st * 0.0001, cs))
    for st in range(1, 151):
        c2 = read_tecplot(ROOT / f"reacting_ignition_wd2/results/ignition_wd2_{st}.plt")[0]
        wd2_hist.append((st * 0.0001, c2))

    # Compute errors vs independent ODE reference
    wd1_t_err = max(abs(ct["T"] - ref[1]) / ref[1] for (_, ct), ref in zip(wd1_tot_hist, ode_wd1[1:]))
    wd1_tot_vs_sen = max(abs(ct["T"] - cs["T"]) / ct["T"] for (_, ct), (_, cs) in zip(wd1_tot_hist, wd1_sen_hist))
    wd2_t_err = max(abs(c2["T"] - ref[1]) / ref[1] for (_, c2), ref in zip(wd2_hist, ode_wd2[1:]))
    wd2_co_final = wd2_hist[-1][1]["Y_CO"]
    wd2_mol_c = wd2_hist[-1][1]["Y_CH4"] / M_CH4 + wd2_co_final / M_CO + wd2_hist[-1][1]["Y_CO2"] / M_CO2
    wd2_c_err = abs(wd2_mol_c - 3.439963) / 3.439963

    for tag, hist, s_path, err_val, sec_name, sec_val in [
        ("ignition_wd1_total", wd1_tot_hist, "reacting_ignition_wd1/total/results/ignition_wd1_total_summary.csv", wd1_t_err, "total_vs_sensible", wd1_tot_vs_sen),
        ("ignition_wd1_sensible", wd1_sen_hist, "reacting_ignition_wd1/sensible/results/ignition_wd1_sensible_summary.csv", wd1_tot_vs_sen, "T_final_K", wd1_sen_hist[-1][1]["T"]),
        ("ignition_wd2", wd2_hist, "reacting_ignition_wd2/results/ignition_wd2_summary.csv", wd2_t_err, "carbon_rel_err", wd2_c_err),
    ]:
        sr = read_rows(ROOT / s_path)
        conv_all = all(int(r["converged"]) == 1 for r in sr)
        ok_ig = conv_all and err_val < 0.03
        add_metric(tag, "auto_ignition", "", conv_all, sum(int(r["iterations"]) for r in sr),
                   "max_rel_T_error", f"{err_val:.6e}", sec_name, f"{sec_val:.6e}",
                   max(float(r["max_cell_imbalance"]) for r in sr),
                   max(float(r["species_composition_error"]) for r in sr),
                   min(c["T"] for _, c in hist), max(c["T"] for _, c in hist), ok_ig)

    write_multi_line_svg(
        FIGURES / "reacting_ignition_wd_profiles.svg", 1060, 680,
        "Constant-Volume CH₄–Air Auto-Ignition (Westbrook–Dryer 1-Step & 2-Step Reversible)",
        [
            {"title": "Temperature T(t): 1-Step Total vs Sensible & 2-Step", "xlabel": "Time (ms)", "ylabel": "T (K)",
             "series": [
                 {"label": "ODE ref (WD 1-step)", "points": [(r[0] * 1e3, r[1]) for r in ode_wd1], "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM WD1 (total H)", "points": [(t * 1e3, c["T"]) for t, c in wd1_tot_hist], "color": "#dc2626", "mode": "line_markers", "marker_step": 6},
                 {"label": "FVM WD1 (sensible)", "points": [(t * 1e3, c["T"]) for t, c in wd1_sen_hist], "color": "#f97316", "mode": "markers", "marker_step": 8, "radius": 3.2},
                 {"label": "ODE ref (WD 2-step)", "points": [(r[0] * 1e3, r[1]) for r in ode_wd2], "color": "#475569", "dash": "3,3"},
                 {"label": "FVM WD2 (2-step)", "points": [(t * 1e3, c["T"]) for t, c in wd2_hist], "color": "#2563eb", "mode": "line_markers", "marker_step": 8},
             ]},
            {"title": "Pressure Rise p(t) / p₀ (Constant Density)", "xlabel": "Time (ms)", "ylabel": "p / p₀",
             "series": [
                 {"label": "ODE ref (WD 1-step)", "points": [(r[0] * 1e3, r[2] / 101325.0) for r in ode_wd1], "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM WD1 (total H)", "points": [(t * 1e3, c["p"] / 101325.0) for t, c in wd1_tot_hist], "color": "#dc2626"},
                 {"label": "ODE ref (WD 2-step)", "points": [(r[0] * 1e3, r[2] / 101325.0) for r in ode_wd2], "color": "#475569", "dash": "3,3"},
                 {"label": "FVM WD2 (2-step)", "points": [(t * 1e3, c["p"] / 101325.0) for t, c in wd2_hist], "color": "#2563eb"},
             ]},
            {"title": "WD 1-Step Species Evolution", "xlabel": "Time (ms)", "ylabel": "Mass Fraction",
             "series": [
                 {"label": "CH₄ (FVM)", "points": [(t * 1e3, c["Y_CH4"]) for t, c in wd1_tot_hist], "color": "#dc2626"},
                 {"label": "O₂ (FVM)", "points": [(t * 1e3, c["Y_O2"]) for t, c in wd1_tot_hist], "color": "#2563eb"},
                 {"label": "CO₂ (FVM)", "points": [(t * 1e3, c["Y_CO2"]) for t, c in wd1_tot_hist], "color": "#059669"},
                 {"label": "H₂O (FVM)", "points": [(t * 1e3, c["Y_H2O"]) for t, c in wd1_tot_hist], "color": "#7c3aed"},
                 {"label": "ODE ref CO₂", "points": [(r[0] * 1e3, r[3][2]) for r in ode_wd1], "color": "#0f172a", "dash": "5,4"},
             ]},
            {"title": "WD 2-Step Intermediate CO & Reversible CO₂", "xlabel": "Time (ms)", "ylabel": "Mass Fraction",
             "series": [
                 {"label": "CH₄ (FVM)", "points": [(t * 1e3, c["Y_CH4"]) for t, c in wd2_hist], "color": "#dc2626"},
                 {"label": "CO (FVM)", "points": [(t * 1e3, c["Y_CO"]) for t, c in wd2_hist], "color": "#d97706"},
                 {"label": "CO₂ (FVM)", "points": [(t * 1e3, c["Y_CO2"]) for t, c in wd2_hist], "color": "#059669"},
                 {"label": "ODE ref CO", "points": [(r[0] * 1e3, r[3][2]) for r in ode_wd2], "color": "#0f172a", "dash": "5,4"},
                 {"label": "ODE ref CO₂", "points": [(r[0] * 1e3, r[3][3]) for r in ode_wd2], "color": "#475569", "dash": "3,3"},
             ]},
        ],
    )

    # --- 3a. 2D Burke-Schumann analytical laminar diffusion flame ---
    s_bs = read_rows(ROOT / "reacting_burke_schumann/results/burke_schumann_summary.csv")[-1]
    c_bs = read_tecplot(ROOT / "reacting_burke_schumann/results/burke_schumann.plt")
    ez2, nz2, edt2, ndt2 = 0.0, 0.0, 0.0, 0.0
    for c in c_bs:
        z_num = (c["Y_F"] - c["Y_O"] + 0.2) / 0.4
        z_ex, _, _, _, t_ex = burke_schumann_exact(c["x"], c["y"])
        ez2 += (z_num - z_ex) ** 2; nz2 += z_ex ** 2
        edt2 += (c["T"] - t_ex) ** 2; ndt2 += (t_ex - 300.0) ** 2
    bs_z_l2 = math.sqrt(ez2 / nz2)
    bs_dt_l2 = math.sqrt(edt2 / ndt2)
    ok_bs = int(s_bs["converged"]) == 1 and bs_z_l2 < 0.02 and bs_dt_l2 < 0.03
    add_metric("burke_schumann", "laminar_diffusion_flame", "", s_bs["converged"], s_bs["iterations"],
               "mixture_fraction_L2", f"{bs_z_l2:.6e}", "dT_rel_L2", f"{bs_dt_l2:.6e}",
               float(s_bs["max_cell_imbalance"]), float(s_bs["species_composition_error"]),
               min(c["T"] for c in c_bs), max(c["T"] for c in c_bs), ok_bs)

    # Exact flame sheet locus Z(x, y) = 0.5
    flame_sheet = []
    for i in range(120):
        x = 0.12 * i / 119.0
        if burke_schumann_exact(x, 0.0)[0] < 0.5:
            # Find exact tip on centerline
            lo, hi = 0.12 * (i - 1) / 119.0, x
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if burke_schumann_exact(mid, 0.0)[0] > 0.5:
                    lo = mid
                else:
                    hi = mid
            flame_sheet.append((0.5 * (lo + hi), 0.0))
            break
        lo, hi = 0.0, 0.01
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if burke_schumann_exact(x, mid)[0] > 0.5:
                lo = mid
            else:
                hi = mid
        flame_sheet.append((x, 0.5 * (lo + hi)))

    write_contour_grid_svg(
        FIGURES / "reacting_burke_schumann_contour.svg", 1040, 620,
        "2D Planar Burke–Schumann Laminar Diffusion Flame (Dashed: Exact Analytical Z = Z_st)",
        [
            {"cells": c_bs, "field": "T", "Lx": 0.12, "Ly": 0.01, "title": "Temperature Field T (K) with Analytical Flame Sheet", "unit": "K", "overlay": flame_sheet},
            {"cells": c_bs, "field": "Y_P", "Lx": 0.12, "Ly": 0.01, "title": "Product Mass Fraction Y_P with Analytical Flame Sheet", "unit": "Y_P", "overlay": flame_sheet},
        ],
        cols=1,
    )

    bs_panels = []
    for x_tgt in (0.02, 0.04, 0.06, 0.09):
        xb, sl = slice_at_x(c_bs, x_tgt)
        ys_ex = [0.01 * j / 80.0 for j in range(81)]
        bs_panels.append({
            "title": f"Transverse Profiles at x = {xb:.3f} m", "xlabel": "y (m)", "ylabel": "Mass Fraction / ΔT/20",
            "series": [
                {"label": "Exact Y_F", "points": [(y, burke_schumann_exact(xb, y)[1]) for y in ys_ex], "color": "#dc2626", "dash": "5,4"},
                {"label": "FVM Y_F", "points": [(c["y"], c["Y_F"]) for c in sl], "color": "#dc2626", "mode": "markers", "radius": 2.8},
                {"label": "Exact Y_O", "points": [(y, burke_schumann_exact(xb, y)[2]) for y in ys_ex], "color": "#2563eb", "dash": "5,4"},
                {"label": "FVM Y_O", "points": [(c["y"], c["Y_O"]) for c in sl], "color": "#2563eb", "mode": "markers", "radius": 2.8},
                {"label": "Exact Y_P", "points": [(y, burke_schumann_exact(xb, y)[3]) for y in ys_ex], "color": "#059669", "dash": "5,4"},
                {"label": "FVM Y_P", "points": [(c["y"], c["Y_P"]) for c in sl], "color": "#059669", "mode": "markers", "radius": 2.8},
            ],
        })
    write_multi_line_svg(FIGURES / "reacting_burke_schumann_lines.svg", 1040, 680,
                         "2D Burke–Schumann Transverse Species Profiles vs Exact Fourier Solution", bs_panels, cols=2)

    # --- 3b. 2D Compressible Exothermic CH4-Air Laminar Diffusion Flame ---
    s_ch4 = read_rows(ROOT / "reacting_ch4_laminar_flame/results/ch4_laminar_summary.csv")[-1]
    c_ch4 = read_tecplot(ROOT / "reacting_ch4_laminar_flame/results/ch4_laminar.plt")
    tmax_ch4 = max(c["T"] for c in c_ch4)
    umax_ch4 = max(c["U_x"] for c in c_ch4)
    ok_ch4 = int(s_ch4["converged"]) == 1 and tmax_ch4 > 1400.0 and umax_ch4 > 0.5
    add_metric("ch4_laminar_flame", "laminar_diffusion_flame", "", s_ch4["converged"], s_ch4["iterations"],
               "T_max_K", f"{tmax_ch4:.3f}", "U_max_m_s", f"{umax_ch4:.4f}",
               float(s_ch4["max_cell_imbalance"]), float(s_ch4["species_composition_error"]),
               min(c["T"] for c in c_ch4), tmax_ch4, ok_ch4)

    write_contour_grid_svg(
        FIGURES / "reacting_ch4_laminar_contour.svg", 1040, 820,
        "2D Compressible Exothermic CH₄–Air Laminar Co-Flow Diffusion Flame",
        [
            {"cells": c_ch4, "field": "T", "Lx": 0.08, "Ly": 0.015, "title": "Temperature T (K)", "unit": "K"},
            {"cells": c_ch4, "field": "U_x", "Lx": 0.08, "Ly": 0.015, "title": "Axial Velocity U_x (m/s) — Thermal Expansion Acceleration", "unit": "m/s"},
            {"cells": c_ch4, "field": "heat_release_rate", "Lx": 0.08, "Ly": 0.015, "title": "Chemical Heat Release Rate Q_chem (W/m³)", "unit": "W/m³"},
        ],
        cols=1,
    )

    zs_grid = [i / 100.0 for i in range(101)]
    eq_lam = [equilibrium_ch4_state(z, 500.0, 500.0, 0.25, 0.233) for z in zs_grid]
    ch4_z_pts = [(bilger_z(c, 0.25, 0.233), c) for c in c_ch4]
    write_multi_line_svg(
        FIGURES / "reacting_ch4_laminar_state.svg", 1040, 420,
        "CH₄–Air Laminar Diffusion Flame: Mixture-Fraction State Space vs Burke–Schumann Equilibrium",
        [
            {"title": "Temperature T(Z)", "xlabel": "Bilger Mixture Fraction Z", "ylabel": "T (K)",
             "series": [
                 {"label": "Equilibrium sheet T_eq(Z)", "points": [(z, e[0]) for z, e in zip(zs_grid, eq_lam)], "color": "#0f172a", "dash": "6,4"},
                 {"label": "FVM laminar cells", "points": [(z, c["T"]) for z, c in ch4_z_pts], "color": "#dc2626", "mode": "markers", "marker_step": 4, "radius": 2.2, "opacity": 0.65},
             ]},
            {"title": "Major Species Y_k(Z)", "xlabel": "Bilger Mixture Fraction Z", "ylabel": "Mass Fraction",
             "series": [
                 {"label": "Eq. Y_CH4", "points": [(z, e[1]) for z, e in zip(zs_grid, eq_lam)], "color": "#dc2626", "dash": "5,4"},
                 {"label": "FVM Y_CH4", "points": [(z, c["Y_CH4"]) for z, c in ch4_z_pts], "color": "#dc2626", "mode": "markers", "marker_step": 6, "radius": 2.0, "opacity": 0.6},
                 {"label": "Eq. Y_O2", "points": [(z, e[2]) for z, e in zip(zs_grid, eq_lam)], "color": "#2563eb", "dash": "5,4"},
                 {"label": "FVM Y_O2", "points": [(z, c["Y_O2"]) for z, c in ch4_z_pts], "color": "#2563eb", "mode": "markers", "marker_step": 6, "radius": 2.0, "opacity": 0.6},
                 {"label": "Eq. Y_CO2", "points": [(z, e[3]) for z, e in zip(zs_grid, eq_lam)], "color": "#059669", "dash": "5,4"},
                 {"label": "FVM Y_CO2", "points": [(z, c["Y_CO2"]) for z, c in ch4_z_pts], "color": "#059669", "mode": "markers", "marker_step": 6, "radius": 2.0, "opacity": 0.6},
             ]},
        ],
    )

    # --- 4. 1D Burner-Stabilized Compressible Laminar Premixed Flame ---
    s_p1 = read_rows(ROOT / "reacting_premixed_1d/results/premixed_1d_summary.csv")[-1]
    c_p1 = read_tecplot(ROOT / "reacting_premixed_1d/results/premixed_1d.plt")
    bvp_x, bvp_T, bvp_U, bvp_rho, bvp_Y = solve_premixed_1d_bvp()
    p1_T = column_average(c_p1, "T")
    p1_U = column_average(c_p1, "U_x")
    p1_rho = column_average(c_p1, "rho")
    p1_ch4 = column_average(c_p1, "Y_CH4")
    p1_co2 = column_average(c_p1, "Y_CO2")
    p1_h2o = column_average(c_p1, "Y_H2O")
    t_b_num = p1_T[-1][1]
    t_b_ref = bvp_T[-1]
    tb_err = abs(t_b_num - t_b_ref) / t_b_ref
    exp_ratio_num = p1_U[-1][1] / 0.35
    exp_ratio_ref = bvp_U[-1] / 0.35
    ok_p1 = int(s_p1["converged"]) == 1 and tb_err < 0.03 and abs(exp_ratio_num - exp_ratio_ref) / exp_ratio_ref < 0.03
    add_metric("premixed_1d", "laminar_premixed_flame", "", s_p1["converged"], s_p1["iterations"],
               "burned_T_rel_err", f"{tb_err:.6e}", "expansion_ratio", f"{exp_ratio_num:.4f}",
               float(s_p1["max_cell_imbalance"]), float(s_p1["species_composition_error"]),
               min(c["T"] for c in c_p1), max(c["T"] for c in c_p1), ok_p1)

    write_multi_line_svg(
        FIGURES / "reacting_premixed_1d_profiles.svg", 1040, 680,
        "1D Burner-Stabilized Compressible Laminar Premixed CH₄–Air Flame (φ = 0.7)",
        [
            {"title": "Temperature T(x)", "xlabel": "x (mm)", "ylabel": "T (K)",
             "series": [
                 {"label": "1D BVP reference", "points": [(x * 1e3, v) for x, v in zip(bvp_x[::4], bvp_T[::4])], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible FVM", "points": [(x * 1e3, v) for x, v in p1_T], "color": "#dc2626", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Axial Velocity U_x(x) (Thermal Expansion)", "xlabel": "x (mm)", "ylabel": "U_x (m/s)",
             "series": [
                 {"label": "1D BVP reference", "points": [(x * 1e3, v) for x, v in zip(bvp_x[::4], bvp_U[::4])], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible FVM", "points": [(x * 1e3, v) for x, v in p1_U], "color": "#2563eb", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Mixture Density ρ(x)", "xlabel": "x (mm)", "ylabel": "ρ (kg/m³)",
             "series": [
                 {"label": "1D BVP reference", "points": [(x * 1e3, v) for x, v in zip(bvp_x[::4], bvp_rho[::4])], "color": "#0f172a", "dash": "6,4"},
                 {"label": "Compressible FVM", "points": [(x * 1e3, v) for x, v in p1_rho], "color": "#059669", "mode": "line_markers", "marker_step": 4},
             ]},
            {"title": "Reactant & Product Mass Fractions", "xlabel": "x (mm)", "ylabel": "Mass Fraction",
             "series": [
                 {"label": "BVP Y_CH4", "points": [(x * 1e3, y[0]) for x, y in zip(bvp_x[::4], bvp_Y[::4])], "color": "#dc2626", "dash": "5,4"},
                 {"label": "FVM Y_CH4", "points": [(x * 1e3, v) for x, v in p1_ch4], "color": "#dc2626", "mode": "markers", "marker_step": 4, "radius": 2.8},
                 {"label": "BVP Y_CO2", "points": [(x * 1e3, y[2]) for x, y in zip(bvp_x[::4], bvp_Y[::4])], "color": "#059669", "dash": "5,4"},
                 {"label": "FVM Y_CO2", "points": [(x * 1e3, v) for x, v in p1_co2], "color": "#059669", "mode": "markers", "marker_step": 4, "radius": 2.8},
                 {"label": "BVP Y_H2O", "points": [(x * 1e3, y[3]) for x, y in zip(bvp_x[::4], bvp_Y[::4])], "color": "#7c3aed", "dash": "5,4"},
                 {"label": "FVM Y_H2O", "points": [(x * 1e3, v) for x, v in p1_h2o], "color": "#7c3aed", "mode": "markers", "marker_step": 4, "radius": 2.8},
             ]},
        ],
    )

    # --- 5a. Moreau (1977) ONERA 2D planar turbulent premixed combustor ---
    moreau_data = {}
    for vname in ("cold", "keps_edm", "sst_edm", "keps_fred"):
        sm = read_rows(ROOT / f"reacting_moreau_combustor/{vname}/results/moreau_{vname}_summary.csv")[-1]
        cm = read_tecplot(ROOT / f"reacting_moreau_combustor/{vname}/results/moreau_{vname}.plt")
        moreau_data[vname] = (sm, cm)
        tmax_m = max(c["T"] for c in cm)
        umax_m = max(c["U_x"] for c in cm)
        ok_m = int(sm["converged"]) == 1 and (vname == "cold" or (tmax_m > 2040.0 and umax_m > 140.0))
        add_metric(f"moreau_{vname}", "turbulent_premixed_combustor", "", sm["converged"], sm["iterations"],
                   "T_max_K", f"{tmax_m:.2f}", "U_max_m_s", f"{umax_m:.2f}",
                   float(sm["max_cell_imbalance"]), float(sm["species_composition_error"]),
                   min(c["T"] for c in cm), tmax_m, ok_m)

    c_medm = moreau_data["keps_edm"][1]
    write_contour_grid_svg(
        FIGURES / "reacting_moreau_contour.svg", 1040, 860,
        "Moreau (1977) Planar Turbulent Premixed Combustor (Compressible k–ε + EDM)",
        [
            {"cells": c_medm, "field": "T", "Lx": 0.30, "Ly": 0.10, "title": "Mean Temperature T (K)", "unit": "K"},
            {"cells": c_medm, "field": "U_x", "Lx": 0.30, "Ly": 0.10, "title": "Mean Axial Velocity U_x (m/s) — Flame-Induced Acceleration", "unit": "m/s"},
            {"cells": c_medm, "field": "Y_CH4", "Lx": 0.30, "Ly": 0.10, "title": "Fuel Mass Fraction Y_CH4", "unit": "Y_CH4"},
            {"cells": c_medm, "field": "heat_release_rate", "Lx": 0.30, "Ly": 0.10, "title": "Turbulent Heat Release Rate Q_chem (W/m³)", "unit": "W/m³"},
        ],
        cols=1,
    )

    # Transverse T(y) and U_x(y) at x = 0.122 m and x = 0.282 m
    m_panels = []
    colors_m = {"cold": "#64748b", "keps_edm": "#dc2626", "sst_edm": "#2563eb", "keps_fred": "#059669"}
    labels_m = {"cold": "Inert cold (k–ε)", "keps_edm": "k–ε + EDM", "sst_edm": "SST k–ω + EDM", "keps_fred": "k–ε + FR/ED"}
    for x_st in (0.122, 0.282):
        t_series, u_series = [], []
        for vname in ("cold", "keps_edm", "sst_edm", "keps_fred"):
            xb, sl = slice_at_x(moreau_data[vname][1], x_st)
            dash = "5,4" if vname == "cold" else ""
            t_series.append({"label": labels_m[vname], "points": [(c["y"] * 1000.0, c["T"]) for c in sl], "color": colors_m[vname], "dash": dash})
            u_series.append({"label": labels_m[vname], "points": [(c["y"] * 1000.0, c["U_x"]) for c in sl], "color": colors_m[vname], "dash": dash})
        m_panels.append({"title": f"Temperature T(y) at x = {xb:.3f} m", "xlabel": "y (mm)", "ylabel": "T (K)", "series": t_series})
        m_panels.append({"title": f"Axial Velocity U_x(y) at x = {xb:.3f} m", "xlabel": "y (mm)", "ylabel": "U_x (m/s)", "series": u_series})
    write_multi_line_svg(FIGURES / "reacting_moreau_profiles.svg", 1040, 680,
                         "Moreau (1977) Combustor: Transverse Temperature & Velocity Model Comparison", m_panels, cols=2)

    # --- 5b. 2D Planar Turbulent Non-Premixed Jet Diffusion Flame (EDM vs EDC) ---
    jet_data = {}
    for vname in ("keps_edm", "keps_edc"):
        sp = ROOT / f"reacting_turbulent_jet/{vname}/results/jet_{vname}_summary.csv"
        pp = ROOT / f"reacting_turbulent_jet/{vname}/results/jet_{vname}.plt"
        if not sp.exists() or not pp.exists():
            continue
        sj = read_rows(sp)[-1]
        cj = read_tecplot(pp)
        jet_data[vname] = (sj, cj)
        tmax_j = max(c["T"] for c in cj)
        umax_j = max(c["U_x"] for c in cj)
        ok_j = int(sj["converged"]) == 1 and tmax_j > 1200.0
        add_metric(f"turbulent_jet_{vname}", "turbulent_diffusion_flame", "", sj["converged"], sj["iterations"],
                   "T_max_K", f"{tmax_j:.2f}", "U_max_m_s", f"{umax_j:.2f}",
                   float(sj["max_cell_imbalance"]), float(sj["species_composition_error"]),
                   min(c["T"] for c in cj), tmax_j, ok_j)

    if jet_data:
        contour_panels = []
        for vname, title_tag in (("keps_edm", "k–ε + EDM"), ("keps_edc", "k–ε + EDC")):
            if vname in jet_data:
                contour_panels.append({"cells": jet_data[vname][1], "field": "T", "Lx": 0.40, "Ly": 0.06,
                                       "title": f"Mean Temperature T (K) — {title_tag}", "unit": "K"})
                contour_panels.append({"cells": jet_data[vname][1], "field": "heat_release_rate", "Lx": 0.40, "Ly": 0.06,
                                       "title": f"Heat Release Rate Q_chem (W/m³) — {title_tag}", "unit": "W/m³"})
        write_contour_grid_svg(FIGURES / "reacting_turbulent_jet_contour.svg", 1040, 220 * len(contour_panels) + 70,
                               "2D Planar Turbulent Non-Premixed CH₄–Air Jet Diffusion Flame (EDM vs EDC)",
                               contour_panels, cols=1)

        eq_jet = [equilibrium_ch4_state(z, 300.0, 300.0, 0.25, 0.233) for z in zs_grid]
        t_state_series = [{"label": "Equilibrium sheet T_eq(Z)", "points": [(z, e[0]) for z, e in zip(zs_grid, eq_jet)], "color": "#0f172a", "dash": "6,4"}]
        ax_series = []
        for vname, col, lbl in (("keps_edm", "#dc2626", "k–ε + EDM"), ("keps_edc", "#2563eb", "k–ε + EDC")):
            if vname in jet_data:
                cj = jet_data[vname][1]
                t_state_series.append({"label": lbl, "points": [(bilger_z(c, 0.25, 0.233), c["T"]) for c in cj],
                                       "color": col, "mode": "markers", "marker_step": 5, "radius": 2.2, "opacity": 0.6})
                # Centerline y = min(y)
                ymin_j = min(c["y"] for c in cj)
                cl = sorted([c for c in cj if abs(c["y"] - ymin_j) < 1e-6], key=lambda c: c["x"])
                ax_series.append({"label": lbl, "points": [(c["x"], c["T"]) for c in cl], "color": col})
        write_multi_line_svg(
            FIGURES / "reacting_turbulent_jet_state.svg", 1040, 420,
            "Turbulent Non-Premixed CH₄–Air Jet Flame: State Space & Centerline Temperature",
            [
                {"title": "Temperature vs Bilger Mixture Fraction T(Z)", "xlabel": "Mixture Fraction Z", "ylabel": "T (K)", "series": t_state_series},
                {"title": "Centerline Temperature Profile T(x, y≈0)", "xlabel": "x (m)", "ylabel": "T (K)", "series": ax_series},
            ],
        )

    # Save metrics CSV
    fieldnames = ("case", "family", "converged", "iterations", "primary_metric", "primary_value",
                  "secondary_metric", "secondary_value", "max_cell_imbalance", "composition_error",
                  "T_min", "T_max", "passed")
    write_rows(OUTPUT / "reacting_metrics.csv", fieldnames, metrics)

    for m in metrics:
        print(f"{m['case']:22s} conv={m['converged']} it={m['iterations']:5d} {m['primary_metric']}={m['primary_value']} {m['secondary_metric']}={m['secondary_value']} passed={m['passed']}")
    if failures:
        raise SystemExit("Reacting-flow validation failed:\n  " + "\n  ".join(failures))
    print(f"\nReacting-flow validation PASSED: {len(metrics)} runs; metrics and SVG figures written to {OUTPUT}")


if __name__ == "__main__":
    main()
