#!/usr/bin/env python3
"""Headless Python verification and figure generator for orbital mechanics solvers:
1. 3D Two-Body Keplerian propagation + energy & angular-momentum conservation
2. Earth-Moon Circular Restricted Three-Body Problem (CR3BP) + L1-L5 & Jacobi constant
3. J2 oblateness perturbation vs analytic secular RAAN and apsidal drift rates
4. Exponential atmospheric drag orbital decay in LEO

Author: Dominic J. D'Aquin
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize

MU_E = 398600.4418    # Earth gravitational parameter [km^3/s^2]
R_E = 6378.137        # Earth equatorial radius [km]
J2 = 1.08262668e-3    # Earth J2 zonal harmonic [-]


def sv_to_coe(r: np.ndarray, v: np.ndarray, mu: float = MU_E) -> dict:
    """Convert ECI state vector (km, km/s) to classical orbital elements."""
    rmag = float(np.linalg.norm(r))
    vmag = float(np.linalg.norm(v))
    h_vec = np.cross(r, v)
    h = float(np.linalg.norm(h_vec))
    inc = float(np.arccos(np.clip(h_vec[2] / h, -1.0, 1.0)))
    n_vec = np.cross([0.0, 0.0, 1.0], h_vec)
    n = float(np.linalg.norm(n_vec))
    e_vec = ((vmag**2 - mu / rmag) * r - np.dot(r, v) * v) / mu
    ecc = float(np.linalg.norm(e_vec))
    energy = 0.5 * vmag**2 - mu / rmag
    a = -mu / (2.0 * energy)
    raan = float(np.arccos(np.clip(n_vec[0] / n, -1.0, 1.0))) if n > 1e-12 else 0.0
    if n > 1e-12 and n_vec[1] < 0.0:
        raan = 2.0 * np.pi - raan
    argp = float(np.arccos(np.clip(np.dot(n_vec, e_vec) / (n * ecc), -1.0, 1.0))) if (n > 1e-12 and ecc > 1e-12) else 0.0
    if n > 1e-12 and ecc > 1e-12 and e_vec[2] < 0.0:
        argp = 2.0 * np.pi - argp
    nu = float(np.arccos(np.clip(np.dot(e_vec, r) / (ecc * rmag), -1.0, 1.0))) if ecc > 1e-12 else 0.0
    if ecc > 1e-12 and np.dot(r, v) < 0.0:
        nu = 2.0 * np.pi - nu
    return {"a": a, "e": ecc, "i": inc, "raan": raan, "argp": argp, "nu": nu, "h": h, "energy": energy}


def coe_to_sv(a: float, ecc: float, inc: float, raan: float, argp: float, nu: float, mu: float = MU_E):
    """Convert classical orbital elements (km, rad) to ECI state vector (km, km/s)."""
    p = a * (1.0 - ecc**2)
    r_pf = (p / (1.0 + ecc * np.cos(nu))) * np.array([np.cos(nu), np.sin(nu), 0.0])
    v_pf = np.sqrt(mu / p) * np.array([-np.sin(nu), ecc + np.cos(nu), 0.0])
    cO, sO = np.cos(raan), np.sin(raan)
    ci, si = np.cos(inc), np.sin(inc)
    cw, sw = np.cos(argp), np.sin(argp)
    Q = np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
        [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
        [sw * si, cw * si, ci],
    ])
    return Q @ r_pf, Q @ v_pf


def verify_two_body(fig_dir: Path) -> dict:
    """3D inclined elliptical Keplerian orbit and conservation check."""
    a0, e0 = 10000.0, 0.25
    i0, O0, w0, nu0 = np.deg2rad([42.0, 30.0, 60.0, 0.0])
    r0, v0 = coe_to_sv(a0, e0, i0, O0, w0, nu0)
    # Round-trip COE conversion check
    coe_chk = sv_to_coe(r0, v0)
    assert abs(coe_chk["a"] - a0) < 1e-8 and abs(coe_chk["e"] - e0) < 1e-11

    T_orb = 2.0 * np.pi * np.sqrt(a0**3 / MU_E)
    t_eval = np.linspace(0.0, 3.0 * T_orb, 1500)

    def rhs(t, y):
        r = y[:3]
        rmag = np.linalg.norm(r)
        return np.concatenate((y[3:], -MU_E * r / rmag**3))

    sol = integrate.solve_ivp(rhs, (0.0, 3.0 * T_orb), np.concatenate((r0, v0)),
                              t_eval=t_eval, method="DOP853", rtol=1e-12, atol=1e-14)
    rs = sol.y[:3].T
    vs = sol.y[3:].T
    energies = 0.5 * np.sum(vs**2, axis=1) - MU_E / np.linalg.norm(rs, axis=1)
    hs = np.linalg.norm(np.cross(rs, vs), axis=1)
    rel_dE = np.abs((energies - energies[0]) / energies[0])
    rel_dh = np.abs((hs - hs[0]) / hs[0])

    fig = plt.figure(figsize=(12.0, 4.6), dpi=220)
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    u, v_ang = np.mgrid[0:2*np.pi:24j, 0:np.pi:16j]
    ax1.plot_wireframe(R_E * np.cos(u) * np.sin(v_ang), R_E * np.sin(u) * np.sin(v_ang),
                       R_E * np.cos(v_ang), color="#93c5fd", alpha=0.35, lw=0.6)
    ax1.plot(rs[:, 0], rs[:, 1], rs[:, 2], color="#1d4ed8", lw=1.8, label="3-orbit trajectory")
    ax1.scatter([r0[0]], [r0[1]], [r0[2]], color="#dc2626", s=36, label="Perigee start")
    ax1.set_title("3D Inclined Two-Body Orbit (a=10000 km, e=0.25, i=42 deg)", fontweight="bold", fontsize=10)
    ax1.set_xlabel("X [km]"); ax1.set_ylabel("Y [km]"); ax1.set_zlabel("Z [km]")
    ax1.legend(fontsize=8)

    ax2 = fig.add_subplot(1, 2, 2)
    orbits = t_eval / T_orb
    ax2.semilogy(orbits, np.maximum(rel_dE, 1e-16), color="#2563eb", label="Relative |dE / E0|")
    ax2.semilogy(orbits, np.maximum(rel_dh, 1e-16), color="#16a34a", linestyle="--", label="Relative |dh / h0|")
    ax2.set_title("Conservation Residuals (DOP853, rtol=1e-12)", fontweight="bold", fontsize=10)
    ax2.set_xlabel("Elapsed Orbits [-]")
    ax2.set_ylabel("Relative Conservation Error [-]")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8.5)

    fig.tight_layout()
    fig.savefig(fig_dir / "two_body_3d.png", dpi=220)
    plt.close(fig)
    return {
        "max_rel_energy_err": float(np.max(rel_dE)),
        "max_rel_angmom_err": float(np.max(rel_dh)),
        "coe_roundtrip_a_err_km": float(abs(coe_chk["a"] - a0)),
    }


def verify_cr3bp(fig_dir: Path) -> dict:
    """Earth-Moon CR3BP Lagrange points L1-L5 and perturbed trajectory stability."""
    m_e, m_m = 5.972e24, 7.348e22
    mu = m_m / (m_e + m_m)

    def f_collinear(x):
        return x - (1.0 - mu) * (x + mu) / abs(x + mu)**3 - mu * (x - 1.0 + mu) / abs(x - 1.0 + mu)**3

    L1 = float(optimize.brentq(f_collinear, 0.5, 1.0 - mu - 1e-4))
    L2 = float(optimize.brentq(f_collinear, 1.0 - mu + 1e-4, 1.5))
    L3 = float(optimize.brentq(f_collinear, -1.5, -mu - 1e-4))
    L4 = (0.5 - mu, np.sqrt(3.0) / 2.0)
    L5 = (0.5 - mu, -np.sqrt(3.0) / 2.0)

    def jacobi_C(x, y, vx, vy):
        r1 = np.sqrt((x + mu)**2 + y**2)
        r2 = np.sqrt((x - 1.0 + mu)**2 + y**2)
        return x**2 + y**2 + 2.0 * (1.0 - mu) / r1 + 2.0 * mu / r2 - (vx**2 + vy**2)

    def rhs(t, s):
        x, y, vx, vy = s
        r1 = np.sqrt((x + mu)**2 + y**2)
        r2 = np.sqrt((x - 1.0 + mu)**2 + y**2)
        ax = 2.0 * vy + x - (1.0 - mu) * (x + mu) / r1**3 - mu * (x - 1.0 + mu) / r2**3
        ay = -2.0 * vx + y - (1.0 - mu) * y / r1**3 - mu * y / r2**3
        return [vx, vy, ax, ay]

    # Perturbed L4 (bounded libration) vs perturbed L1 (unstable departure)
    t_l4 = np.linspace(0.0, 25.0, 2500)
    sol_l4 = integrate.solve_ivp(rhs, (0.0, 25.0), [L4[0] + 0.015, L4[1] - 0.01, 0.0, 0.0],
                                 t_eval=t_l4, method="DOP853", rtol=1e-12, atol=1e-14)
    C_l4 = jacobi_C(sol_l4.y[0], sol_l4.y[1], sol_l4.y[2], sol_l4.y[3])
    max_dC = float(np.max(np.abs(C_l4 - C_l4[0])))

    t_l1 = np.linspace(0.0, 3.2, 800)
    sol_l1 = integrate.solve_ivp(rhs, (0.0, 3.2), [L1 + 1e-3, 0.0, 0.0, 0.0],
                                 t_eval=t_l1, method="DOP853", rtol=1e-12, atol=1e-14)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=220)
    gx, gy = np.meshgrid(np.linspace(-1.35, 1.35, 240), np.linspace(-1.2, 1.2, 240))
    U = 0.5 * (gx**2 + gy**2) + (1.0 - mu) / np.hypot(gx + mu, gy) + mu / np.hypot(gx - 1.0 + mu, gy)
    ax1.contour(gx, gy, np.clip(U, 1.4, 2.2), levels=16, cmap="viridis", alpha=0.45, linewidths=0.8)
    ax1.plot(sol_l4.y[0], sol_l4.y[1], color="#16a34a", lw=1.6, label="Perturbed L4 (bounded)")
    ax1.plot(sol_l1.y[0], sol_l1.y[1], color="#dc2626", lw=1.6, label="Perturbed L1 (unstable)")
    ax1.scatter([-mu, 1.0 - mu], [0.0, 0.0], s=[70, 35], color=["#1d4ed8", "#64748b"], zorder=5)
    for lbl, (lx, ly) in [("L1", (L1, 0)), ("L2", (L2, 0)), ("L3", (L3, 0)), ("L4", L4), ("L5", L5)]:
        ax1.scatter([lx], [ly], marker="x", s=50, color="#0f172a", zorder=6)
        ax1.text(lx + 0.04, ly + 0.04, lbl, fontsize=8.5, fontweight="bold")
    ax1.set_aspect("equal")
    ax1.set_title(f"Earth-Moon CR3BP (mu = {mu:.5f}) Rotating Frame", fontweight="bold", fontsize=10)
    ax1.set_xlabel("x [DU]"); ax1.set_ylabel("y [DU]")
    ax1.legend(fontsize=8, loc="lower left")

    ax2.semilogy(t_l4, np.maximum(np.abs(C_l4 - C_l4[0]), 1e-16), color="#2563eb", lw=1.6)
    ax2.set_title("Jacobi Constant Conservation Along L4 Trajectory", fontweight="bold", fontsize=10)
    ax2.set_xlabel("Dimensionless Time [TU]")
    ax2.set_ylabel("|C(t) - C(0)| [-]")
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(fig_dir / "cr3bp_lagrange.png", dpi=220)
    plt.close(fig)
    return {"mu": round(mu, 6), "L1": round(L1, 5), "L2": round(L2, 5), "L3": round(L3, 5), "max_jacobi_err": max_dC}


def verify_j2_secular(fig_dir: Path) -> dict:
    """Numerical J2 propagation vs analytic secular RAAN and argp drift rates."""
    a0, e0 = R_E + 600.0, 0.01
    i0 = np.deg2rad(51.6)
    r0, v0 = coe_to_sv(a0, e0, i0, np.deg2rad(40.0), np.deg2rad(20.0), 0.0)
    days = 10.0
    t_end = days * 86400.0
    t_eval = np.linspace(0.0, t_end, 1200)

    def rhs(t, y):
        rx, ry, rz = y[0], y[1], y[2]
        r2 = rx*rx + ry*ry + rz*rz
        r = np.sqrt(r2)
        a_2b = -MU_E * y[:3] / (r2 * r)
        fac = -1.5 * J2 * MU_E * R_E**2 / (r2 * r2 * r)
        z2_r2 = (rz * rz) / r2
        a_j2 = fac * np.array([
            rx * (1.0 - 5.0 * z2_r2),
            ry * (1.0 - 5.0 * z2_r2),
            rz * (3.0 - 5.0 * z2_r2),
        ])
        return np.concatenate((y[3:], a_2b + a_j2))

    sol = integrate.solve_ivp(rhs, (0.0, t_end), np.concatenate((r0, v0)),
                              t_eval=t_eval, method="DOP853", rtol=1e-11, atol=1e-13)
    raans = np.unwrap([sv_to_coe(sol.y[:3, k], sol.y[3:, k])["raan"] for k in range(len(t_eval))])
    argps = np.unwrap([sv_to_coe(sol.y[:3, k], sol.y[3:, k])["argp"] for k in range(len(t_eval))])
    t_days = t_eval / 86400.0

    # Analytic secular rates [rad/s]
    n0 = np.sqrt(MU_E / a0**3)
    p0 = a0 * (1.0 - e0**2)
    raan_dot = -1.5 * n0 * J2 * (R_E / p0)**2 * np.cos(i0)
    argp_dot = 0.75 * n0 * J2 * (R_E / p0)**2 * (5.0 * np.cos(i0)**2 - 1.0)

    num_raan_rate_deg_day = float(np.polyfit(t_days, np.rad2deg(raans), 1)[0])
    ana_raan_rate_deg_day = float(np.rad2deg(raan_dot) * 86400.0)
    num_argp_rate_deg_day = float(np.polyfit(t_days, np.rad2deg(argps), 1)[0])
    ana_argp_rate_deg_day = float(np.rad2deg(argp_dot) * 86400.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.3), dpi=220)
    ax1.plot(t_days, np.rad2deg(raans - raans[0]), color="#2563eb", label=f"Numerical ({num_raan_rate_deg_day:.3f} deg/day)")
    ax1.plot(t_days, ana_raan_rate_deg_day * t_days, color="#dc2626", linestyle="--", label=f"Analytic J2 ({ana_raan_rate_deg_day:.3f} deg/day)")
    ax1.set_title("J2 Nodal Regression (dOmega)", fontweight="bold")
    ax1.set_xlabel("Elapsed Time [days]"); ax1.set_ylabel("RAAN Change [deg]")
    ax1.grid(True, alpha=0.3); ax1.legend(fontsize=8.5)

    ax2.plot(t_days, np.rad2deg(argps - argps[0]), color="#16a34a", label=f"Numerical ({num_argp_rate_deg_day:.3f} deg/day)")
    ax2.plot(t_days, ana_argp_rate_deg_day * t_days, color="#dc2626", linestyle="--", label=f"Analytic J2 ({ana_argp_rate_deg_day:.3f} deg/day)")
    ax2.set_title("J2 Apsidal Precession (domega)", fontweight="bold")
    ax2.set_xlabel("Elapsed Time [days]"); ax2.set_ylabel("Argument of Perigee Change [deg]")
    ax2.grid(True, alpha=0.3); ax2.legend(fontsize=8.5)

    fig.suptitle("J2 Perturbation Verification (600 km Circular-ish LEO, i = 51.6 deg)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_dir / "j2_secular_drift.png", dpi=220)
    plt.close(fig)
    return {
        "raan_rate_num_deg_day": round(num_raan_rate_deg_day, 4),
        "raan_rate_ana_deg_day": round(ana_raan_rate_deg_day, 4),
        "raan_rel_err_pct": round(abs(num_raan_rate_deg_day - ana_raan_rate_deg_day) / abs(ana_raan_rate_deg_day) * 100.0, 3),
        "argp_rate_num_deg_day": round(num_argp_rate_deg_day, 4),
        "argp_rate_ana_deg_day": round(ana_argp_rate_deg_day, 4),
    }


def verify_drag_decay(fig_dir: Path) -> dict:
    """LEO atmospheric drag decay for two ballistic coefficients (B = Cd*A/m)."""
    # Piecewise exponential reference atmosphere [km -> kg/m^3]
    h_ref = np.array([150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0])
    rho_ref = np.array([2.07e-9, 2.789e-10, 7.248e-11, 2.418e-11, 9.518e-12, 3.725e-12, 1.585e-12])
    H_ref = np.array([25.5, 37.1, 45.5, 53.6, 53.2, 58.5, 60.8])

    def density_kg_km3(h_km: float) -> float:
        idx = int(np.clip(np.searchsorted(h_ref, h_km, side="right") - 1, 0, len(h_ref) - 1))
        rho_m3 = rho_ref[idx] * np.exp(-(h_km - h_ref[idx]) / H_ref[idx])
        return rho_m3 * 1e9  # kg/km^3

    omega_e = np.array([0.0, 0.0, 7.2921159e-5])  # rad/s
    r0, v0 = coe_to_sv(R_E + 280.0, 0.002, np.deg2rad(28.5), 0.0, 0.0, 0.0)

    def deorbit_event(t, y):
        return np.linalg.norm(y[:3]) - (R_E + 120.0)
    deorbit_event.terminal = True
    deorbit_event.direction = -1

    results = {}
    fig, ax = plt.subplots(figsize=(9.5, 4.4), dpi=220)
    for label, B_m2_kg, color in [
        ("Compact spacecraft (B = 0.015 m^2/kg)", 0.015, "#2563eb"),
        ("High-drag CubeSat (B = 0.035 m^2/kg)", 0.035, "#dc2626"),
    ]:
        B_km2_kg = B_m2_kg * 1e-6

        def rhs(t, y):
            r = y[:3]; v = y[3:]
            rmag = np.linalg.norm(r)
            h_km = rmag - R_E
            v_rel = v - np.cross(omega_e, r)
            v_rel_mag = np.linalg.norm(v_rel)
            a_drag = -0.5 * density_kg_km3(h_km) * B_km2_kg * v_rel_mag * v_rel
            a_2b = -MU_E * r / rmag**3
            return np.concatenate((v, a_2b + a_drag))

        sol = integrate.solve_ivp(rhs, (0.0, 35.0 * 86400.0), np.concatenate((r0, v0)),
                                  method="RK45", rtol=1e-8, atol=1e-10, events=deorbit_event, max_step=600.0)
        t_days = sol.t / 86400.0
        alt_km = np.linalg.norm(sol.y[:3], axis=0) - R_E
        ax.plot(t_days, alt_km, color=color, lw=1.8, label=f"{label} -> re-entry {t_days[-1]:.2f} days")
        results[label] = round(float(t_days[-1]), 2)

    ax.axhline(120.0, color="#64748b", linestyle="--", lw=1.0, label="Re-entry interface (120 km)")
    ax.set_title("LEO Atmospheric Drag Orbital Decay from 280 km Initial Altitude", fontweight="bold")
    ax.set_xlabel("Elapsed Time [days]"); ax.set_ylabel("Instantaneous Altitude [km]")
    ax.grid(True, alpha=0.3); ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(fig_dir / "atmospheric_drag_decay.png", dpi=220)
    plt.close(fig)
    return results


def main() -> None:
    fig_dir = Path(__file__).resolve().parent.parent / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "two_body": verify_two_body(fig_dir),
        "cr3bp": verify_cr3bp(fig_dir),
        "j2": verify_j2_secular(fig_dir),
        "drag_reentry_days": verify_drag_decay(fig_dir),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
