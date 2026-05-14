#!/usr/bin/env python3
"""
T3A sweep results — comparison plots
- Cf vs Re_x (per Re, kOmegaSSTLM + SA-BCM, mesh independence overlay)
- delta_99, delta_star, theta, H vs x (BL development)
- U/U_inf profiles at selected stations
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SRC = Path(__file__).resolve().parent
RES = SRC / "results"
PLOTS = SRC / "plots"
PLOTS.mkdir(exist_ok=True)

NU = 1.5e-5
PLATE_X0 = 0.04  # T3A plate LE


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------

def load_exp():
    """T3A.dat -> (x_mm, Cf, Tu_pct)"""
    f = SRC / "validation" / "exptData" / "T3A.dat"
    xs, cfs, tus = [], [], []
    for line in f.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 3:
            xs.append(float(parts[0]))
            cfs.append(float(parts[1]))
            tus.append(float(parts[2]))
    return np.array(xs), np.array(cfs), np.array(tus)


def load_xtr(case_path):
    """Read postProcessing/eNTransition/xtr.txt for eN-predicted Xtr."""
    f = case_path / "postProcessing" / "eNTransition" / "xtr.txt"
    if not f.exists():
        return None
    try:
        txt = f.read_text().strip()
        # File may contain just a number, or "xtr = 0.45" or similar
        for token in txt.replace("=", " ").replace(",", " ").split():
            try:
                v = float(token)
                if 0 < v < 10:  # plausible Xtr in meters
                    return v
            except ValueError:
                continue
    except Exception:
        pass
    return None


def load_sigma(case_path):
    """Read postProcessing/eNTransition/sigma_of_x_upper.csv or similar."""
    en_dir = case_path / "postProcessing" / "eNTransition"
    if not en_dir.exists():
        return None, None
    # Try common filenames
    for name in ["sigma_of_x.csv", "sigma_of_x_upper.csv", "sigma.csv"]:
        f = en_dir / name
        if f.exists():
            xs, sigs = [], []
            for line in f.read_text().splitlines():
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.replace(",", " ").split()
                if len(parts) >= 2:
                    try:
                        xs.append(float(parts[0]))
                        sigs.append(float(parts[1]))
                    except ValueError:
                        pass
            if xs:
                return np.array(xs), np.array(sigs)
    return None, None


def load_exp_summary():
    """T3A_summary.dat (Roach & Brierley):
       x_mm, Re_x, U, Cf, H, Re_theta, delta99_mm, Tu_pct"""
    f = SRC / "validation" / "exptData" / "T3A_summary.dat"
    if not f.exists():
        return None
    cols = []
    for line in f.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        if len(p) < 8:
            continue
        try:
            cols.append([float(v) for v in p[:8]])
        except ValueError:
            pass
    if not cols:
        return None
    arr = np.array(cols)
    return {
        "x":        arr[:, 0] / 1000.0,    # m
        "Re_x":     arr[:, 1],
        "U":        arr[:, 2],
        "Cf":       arr[:, 3],
        "H":        arr[:, 4],
        "Re_theta": arr[:, 5],
        "d99":      arr[:, 6] / 1000.0,    # m
        "Tu":       arr[:, 7] / 100.0,     # fraction
    }


def parse_case_info(p):
    info = {}
    for line in (p / "CASE_INFO.txt").read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            info[k.strip()] = v.strip()
    return info


def latest_time(folder):
    times = [d for d in folder.iterdir() if d.is_dir()]
    times = [(float(d.name), d) for d in times if d.name.replace(".", "").isdigit()]
    if not times:
        return None
    return sorted(times)[-1][1]


def load_cf(case_path, U):
    """postProcessing/wallShearStressGraph/<t>/line_wallShearStress.xy"""
    wss = case_path / "postProcessing" / "wallShearStressGraph"
    if not wss.exists():
        return None
    t = latest_time(wss)
    if t is None:
        return None
    f = t / "line_wallShearStress.xy"
    if not f.exists():
        return None
    rows = []
    for line in f.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            try:
                rows.append((float(parts[0]) - PLATE_X0,
                             -float(parts[1]) / (0.5 * U * U)))
            except ValueError:
                pass
    if not rows:
        return None
    rows.sort()
    x, cf = zip(*rows)
    return np.array(x), np.array(cf)


def load_xtr(case_path):
    """eN Xtr from postProcessing/eNTransition/xtr.txt.
       Returns (xtr_local, N_at_xtr) or (None, None)."""
    f = case_path / "postProcessing" / "eNTransition" / "xtr.txt"
    if not f.exists():
        return None, None
    try:
        text = f.read_text().strip()
        # Format varies; try a few options
        # Often: "xtr = 0.435" or just "0.435" or CSV
        nums = []
        for tok in text.replace(",", " ").replace("=", " ").split():
            try:
                nums.append(float(tok))
            except ValueError:
                pass
        if not nums:
            return None, None
        # First number = xtr (case coordinate), subtract PLATE_X0
        return nums[0] - PLATE_X0, (nums[1] if len(nums) > 1 else None)
    except Exception:
        return None, None


# ----------------------------------------------------------------------------
# Boundary layer thicknesses
# ----------------------------------------------------------------------------

def load_profile(case_path, station_name):
    """
    Returns (y, u) sorted by y for the U profile at given station.
    Looks for postProcessing/sampleProfiles/<t>/<station>_U.xy.
    """
    sp = case_path / "postProcessing" / "sampleProfiles"
    if not sp.exists():
        return None, None
    t = latest_time(sp)
    if t is None:
        return None, None

    # Possible file names
    candidates = [
        t / f"{station_name}_U.xy",
        t / f"U_{station_name}.xy",
        t / f"{station_name}_U.raw",
    ]
    f = None
    for c in candidates:
        if c.exists():
            f = c
            break
    if f is None:
        return None, None

    ys, us = [], []
    for line in f.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        s = s.replace("(", " ").replace(")", " ")
        parts = s.split()
        if len(parts) >= 4:  # y Ux Uy Uz
            try:
                ys.append(float(parts[0]))
                us.append(float(parts[1]))  # streamwise component
            except ValueError:
                pass
    if not ys:
        return None, None
    arr = np.array(sorted(zip(ys, us)))
    return arr[:, 0], arr[:, 1]


def bl_thicknesses(y, u, U_inf):
    """Returns (delta_99, delta_star, theta, H)."""
    if y is None or len(y) < 5:
        return None, None, None, None

    # Order by y
    idx = np.argsort(y)
    y = y[idx]
    u = u[idx]

    # delta_99: interpolate where u = 0.99*Uinf
    target = 0.99 * U_inf
    delta_99 = None
    for i in range(len(y) - 1):
        if u[i] <= target <= u[i+1] or u[i] >= target >= u[i+1]:
            frac = (target - u[i]) / (u[i+1] - u[i]) if u[i+1] != u[i] else 0
            delta_99 = y[i] + frac * (y[i+1] - y[i])
            break

    if delta_99 is None or delta_99 < y[0]:
        return None, None, None, None

    # Integrate up to a safe height (e.g., 3 × delta_99 or top of profile)
    y_top = min(3.0 * delta_99, y[-1])
    mask = y <= y_top
    yi = y[mask]
    ui = u[mask]
    if len(yi) < 3:
        return delta_99, None, None, None

    # delta* = integral (1 - u/U) dy
    integrand_ds = 1.0 - ui / U_inf
    delta_star = float(np.trapz(integrand_ds, yi))

    # theta = integral (u/U)(1 - u/U) dy
    integrand_th = (ui / U_inf) * (1.0 - ui / U_inf)
    theta = float(np.trapz(integrand_th, yi))

    H = delta_star / theta if theta > 1e-12 else None
    return float(delta_99), float(delta_star), float(theta), H


STATIONS = [
    ("p005", 0.05),
    ("p010", 0.10),
    ("p020", 0.20),
    ("p030", 0.30),
    ("p050", 0.50),
    ("p075", 0.75),
    ("p100", 1.00),
    ("p150", 1.50),
    ("p200", 2.00),
    ("p250", 2.50),
]


def compute_bl_curves(case_path, U_inf):
    """Returns dict with arrays: x, delta_99, delta_star, theta, H."""
    out = {"x": [], "d99": [], "ds": [], "th": [], "H": []}
    for name, xrel in STATIONS:
        y, u = load_profile(case_path, name)
        if y is None:
            continue
        d99, ds, th, H = bl_thicknesses(y, u, U_inf)
        if d99 is None:
            continue
        out["x"].append(xrel)
        out["d99"].append(d99)
        out["ds"].append(ds if ds else np.nan)
        out["th"].append(th if th else np.nan)
        out["H"].append(H if H else np.nan)
    for k in out:
        out[k] = np.array(out[k])
    return out


# ----------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------

COLOR_MODEL = {"kOmegaSSTLM": "tab:blue", "SpalartAllmarasBCM": "tab:red"}
LS_MESH = {"coarse": ":", "medium": "-", "fine": "--"}


def plot_cf(Re, cases):
    """cases: list of dict {model, mesh, x, cf}"""
    U = Re * NU / 1.0
    fig, ax = plt.subplots(figsize=(9, 6))

    xs_exp, cf_exp, _ = load_exp()
    rex_exp = xs_exp / 1000.0 * U / NU
    ax.plot(rex_exp, cf_exp, "ko", ms=6, label="T3A experiment")

    for c in cases:
        if c["x"] is None:
            continue
        rex = c["x"] * U / NU
        ax.plot(rex, c["cf"],
                ls=LS_MESH.get(c["mesh"], "-"),
                color=COLOR_MODEL.get(c["model"], "tab:gray"),
                lw=1.6,
                label=f"{c['model']} ({c['mesh']})")

        # eN Xtr - dusey cizgi
        if c.get("xtr_eN") is not None and c["mesh"] == "medium":
            rex_tr = c["xtr_eN"] * U / NU
            ax.axvline(rex_tr, ls=":",
                       color=COLOR_MODEL.get(c["model"], "k"), alpha=0.6,
                       label=f"eN Xtr ({c['model']} medium): Re_x={rex_tr:.0f}")

    # eN-predicted Xtr (medium mesh only, to avoid clutter)
    for c in cases:
        if c["mesh"] != "medium" or c["xtr_eN"] is None:
            continue
        rex_tr = c["xtr_eN"] * U / NU
        col = COLOR_MODEL.get(c["model"], "tab:gray")
        ax.axvline(rex_tr, color=col, ls="-.", lw=1.4, alpha=0.7,
                   label=f"Xtr_eN ({c['model']}) = {c['xtr_eN']:.3f} m")

    ax.set_xlim(0, 6e5)
    ax.set_ylim(0, 0.01)
    ax.set_xlabel(r"$Re_x$")
    ax.set_ylabel(r"$c_f$")
    ax.set_title(f"T3A — Cf  (Re_inlet={Re}, U={U:.2f} m/s)")
    ax.legend(fontsize=8, ncol=2)
    ax.grid(True, alpha=0.4)
    fig.tight_layout()
    out = PLOTS / f"Cf_Re{Re}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"[plot] {out.name}")


def plot_sigma(Re, cases):
    """Plot sigma(x) — eN amplification rate along plate."""
    U = Re * NU / 1.0
    fig, ax = plt.subplots(figsize=(9, 5))

    has_data = False
    for c in cases:
        if c["mesh"] != "medium":
            continue
        xs, sigs = load_sigma(c["path"])
        if xs is None:
            continue
        has_data = True
        col = COLOR_MODEL.get(c["model"], "tab:gray")
        ax.plot(xs, sigs, "o-", color=col, lw=1.6, ms=4,
                label=f"{c['model']}")
        if c["xtr_eN"] is not None:
            ax.axvline(c["xtr_eN"], color=col, ls=":", lw=1.2, alpha=0.7,
                       label=f"Xtr_eN={c['xtr_eN']:.3f} m")

    if not has_data:
        plt.close(fig)
        return

    ax.set_xlabel("x [m] (from plate LE)")
    ax.set_ylabel(r"$\sigma$ (amplification rate)")
    ax.set_yscale("log")
    ax.set_title(f"T3A — eN sigma growth (Re_inlet={Re}, U={U:.2f}, medium mesh)")
    ax.legend(fontsize=9)
    ax.grid(True, which="both", alpha=0.4)
    fig.tight_layout()
    out = PLOTS / f"sigma_Re{Re}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"[plot] {out.name}")


def plot_bl(Re, cases):
    """Plot delta_99, delta*, theta, H vs x."""
    U = Re * NU / 1.0
    if not any(c.get("bl") for c in cases):
        return

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    ax_d99, ax_ds, ax_th, ax_H = axes.ravel()

    # Blasius reference (laminar) — valid only laminar region
    x_ref = np.linspace(0.01, 2.5, 50)
    rex = x_ref * U / NU
    blasius_d99 = 5.0 * x_ref / np.sqrt(rex)
    blasius_ds  = 1.7208 * x_ref / np.sqrt(rex)
    blasius_th  = 0.664  * x_ref / np.sqrt(rex)
    blasius_H   = np.full_like(x_ref, 2.59)

    # Turbulent reference (1/7th power law)
    turb_d99 = 0.37 * x_ref / rex**0.2
    turb_ds  = turb_d99 / 8.0
    turb_th  = turb_d99 * 7.0 / 72.0
    turb_H   = np.full_like(x_ref, 1.4)

    for ax, blas, turb, lbl in [
        (ax_d99, blasius_d99, turb_d99, r"$\delta_{99}$ [m]"),
        (ax_ds,  blasius_ds,  turb_ds,  r"$\delta^{*}$ [m]"),
        (ax_th,  blasius_th,  turb_th,  r"$\theta$ [m]"),
        (ax_H,   blasius_H,   turb_H,   "H"),
    ]:
        ax.plot(x_ref, blas, "k--", lw=1, alpha=0.6, label="Blasius (laminar)")
        ax.plot(x_ref, turb, "k:",  lw=1, alpha=0.6, label="Turbulent 1/7")
        ax.set_xlabel("x [m]")
        ax.set_ylabel(lbl)
        ax.grid(True, alpha=0.4)

    # Experimental BL data (Roach & Brierley T3A summary)
    # Note: experiment is at fixed U ~5.4 m/s (Re_inlet ~ 360k for L=1m)
    # Only show on Re=360000 plot
    exp_sum = load_exp_summary()
    if exp_sum is not None and Re == 360000:
        ax_d99.plot(exp_sum["x"], exp_sum["d99"], "ko", ms=6, label="Exp (Roach & Brierley)")
        # theta from Re_theta: theta = Re_theta * nu / U
        theta_exp = exp_sum["Re_theta"] * NU / exp_sum["U"]
        ax_th.plot(exp_sum["x"], theta_exp, "ko", ms=6, label="Exp (Roach & Brierley)")
        # delta_star = H * theta
        ds_exp = exp_sum["H"] * theta_exp
        ax_ds.plot(exp_sum["x"], ds_exp, "ko", ms=6, label="Exp (Roach & Brierley)")
        ax_H.plot(exp_sum["x"], exp_sum["H"], "ko", ms=6, label="Exp (Roach & Brierley)")

    for c in cases:
        bl = c.get("bl")
        if not bl or len(bl["x"]) == 0:
            continue
        col = COLOR_MODEL.get(c["model"], "tab:gray")
        ls = LS_MESH.get(c["mesh"], "-")
        lbl = f"{c['model']} ({c['mesh']})"
        ax_d99.plot(bl["x"], bl["d99"], ls=ls, color=col, marker=".", lw=1.5, label=lbl)
        ax_ds .plot(bl["x"], bl["ds"],  ls=ls, color=col, marker=".", lw=1.5, label=lbl)
        ax_th .plot(bl["x"], bl["th"],  ls=ls, color=col, marker=".", lw=1.5, label=lbl)
        ax_H  .plot(bl["x"], bl["H"],   ls=ls, color=col, marker=".", lw=1.5, label=lbl)

    ax_H.set_ylim(1.0, 3.5)
    ax_d99.legend(fontsize=7, ncol=2)
    fig.suptitle(f"T3A — Boundary layer development (Re_inlet={Re}, U={U:.2f} m/s)",
                 fontsize=13)
    fig.tight_layout()
    out = PLOTS / f"BL_Re{Re}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"[plot] {out.name}")


def plot_profiles(Re, cases):
    """U/U_inf vs y at a few stations, medium mesh only."""
    U = Re * NU / 1.0
    medium = [c for c in cases if c["mesh"] == "medium"]
    if not medium:
        return

    stations_to_plot = [("p010", 0.10), ("p050", 0.50), ("p150", 1.50)]
    fig, axes = plt.subplots(1, 3, figsize=(13, 5), sharey=True)

    for ax, (name, xrel) in zip(axes, stations_to_plot):
        for c in medium:
            case_path = c["path"]
            y, u = load_profile(case_path, name)
            if y is None:
                continue
            ax.plot(u / U, y * 1000,
                    color=COLOR_MODEL.get(c["model"], "k"),
                    lw=1.6, label=c["model"])
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlim(0, 1.1)
        ax.set_ylim(0, 30)
        ax.set_xlabel(r"$u/U_\infty$")
        ax.set_title(f"x = {xrel} m")
        ax.grid(True, alpha=0.4)
    axes[0].set_ylabel("y [mm]")
    axes[0].legend(fontsize=9)
    fig.suptitle(f"T3A — U profiles (Re_inlet={Re}, medium mesh)", fontsize=12)
    fig.tight_layout()
    out = PLOTS / f"profiles_Re{Re}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"[plot] {out.name}")


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main():
    if not RES.exists():
        print(f"[ERROR] No results at {RES}")
        sys.exit(1)

    by_Re = {}
    for case in sorted(RES.iterdir()):
        if not case.is_dir():
            continue
        if not (case / "CASE_INFO.txt").exists():
            continue
        info = parse_case_info(case)
        Re = int(info.get("Re", 0))
        model = info.get("model", "?")
        mesh = info.get("mesh", "?")
        U = Re * NU / 1.0

        entry = {"model": model, "mesh": mesh, "path": case,
                 "x": None, "cf": None, "bl": None, "xtr_eN": None}

        cf_data = load_cf(case, U)
        if cf_data is not None:
            entry["x"], entry["cf"] = cf_data

        bl = compute_bl_curves(case, U)
        if len(bl["x"]) > 0:
            entry["bl"] = bl

        xtr_val, _ = load_xtr(case)
        entry["xtr_eN"] = xtr_val

        by_Re.setdefault(Re, []).append(entry)
        print(f"[load] {case.name}  Cf={'OK' if entry['x'] is not None else '--'}"
              f"  BL_stations={len(bl['x'])}"
              f"  Xtr_eN={entry['xtr_eN'] if entry['xtr_eN'] is not None else '--'}")

    for Re, cases in sorted(by_Re.items()):
        plot_cf(Re, cases)
        plot_bl(Re, cases)
        plot_profiles(Re, cases)
        plot_sigma(Re, cases)

    print(f"\n[done] plots: {PLOTS}")


if __name__ == "__main__":
    main()
