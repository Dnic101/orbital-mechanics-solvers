"""Spacecraft Thermal Radiation verification script (Dominic J. D'Aquin).
Problem 1: Planck peak wavelength vs Wien's law.
Problem 2: MLI layer count with mass limit.
Run: python3 thermal_radiation_solver.py  (writes results.json and figures)."""
import json, math
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import matplotlib; matplotlib.use("Agg"); import matplotlib.ticker
import matplotlib.pyplot as plt

C1 = 3.743e8     # W*um^4/m^2
C2 = 1.4387e4    # um*K
WIEN = 2898.0    # um*K

def E(lam, T):            # W/(m^2*um), lam in um, T in K
    return C1 / (lam**5 * np.expm1(C2/(lam*T)))

def dEdl(lam, T):         # analytic derivative, W/(m^2*um^2)
    x = C2/(lam*T)
    ex = np.exp(x)
    return C1*(-5*lam**-6/(ex-1) + lam**-7*(C2/T)*ex/(ex-1)**2)

def g(lam, T):            # dE/dlam scaled by positive factor lam^6 (e^x-1)/C1
    x = C2/(lam*T)
    return -5 + x*math.exp(x)/math.expm1(x)

out = {"P1": [], "P2": {}}
temps = [5800.0, 300.0, 2.74]
for T in temps:
    lw = WIEN/T
    # bracket around Wien estimate and solve dE/dlam = 0 (Brent)
    lam_b = brentq(lambda l: g(l, T), 0.5*lw, 2*lw, xtol=1e-15, rtol=1e-15)
    # Newton iterations on g, starting from 0.5*lw to show convergence
    hist = []; l = 0.8*lw
    for k in range(8):
        h = 1e-7*l
        gp = (g(l+h, T)-g(l-h, T))/(2*h)
        l_new = l - g(l, T)/gp
        hist.append([k, l, g(l, T), l_new]); l = l_new
    # independent check 1: maximize E directly (no derivative)
    r = minimize_scalar(lambda l: -E(l, T)/E(lw, T), bounds=(0.5*lw, 2*lw), method="bounded", options={"xatol":1e-12*lw})
    # independent check 2: fine grid
    grid = np.linspace(0.9*lw, 1.1*lw, 2_000_001)
    lam_grid = grid[np.argmax(E(grid, T))]
    out["P1"].append(dict(T=T, lam_actual=lam_b, lam_wien=lw, lam_newton=l,
        lam_maxE=r.x, lam_grid=float(lam_grid),
        diff=lw-lam_b, pct=100*(lw-lam_b)/lam_b,
        Epeak=float(E(lam_b, T)), Ewien=float(E(lw, T)),
        dE_at_actual=float(dEdl(lam_b, T)), dE_at_wien=float(dEdl(lw, T)),
        newton=hist))
# universal root x* of 5(1-e^-x)=x
xs = brentq(lambda x: 5*(1-math.exp(-x))-x, 1, 10, xtol=1e-15)
out["x_star"] = xs; out["b_exact"] = C2/xs
out["b_codata"] = 14387.768775/xs  # CODATA 2018 c2 in um*K, for context only

# Problem 2
def mli(a, b):
    e1 = a/(a+b); target = e1/10
    m_layer = a*b; M_allot = 10*(a*b+2)
    eeq = lambda n: 1/((n-1)*(2/e1-1))
    n_min_real = 1 + 1/(target*(2/e1-1))
    n_req = math.ceil(n_min_real - 1e-12)
    n_max_mass = M_allot//m_layer
    table = [[n, eeq(n), n*m_layer, n*m_layer <= M_allot, eeq(n) <= target+1e-15] for n in range(2, 13)]
    return dict(a=a, b=b, e1=e1, target=target, m_layer=m_layer, M_allot=M_allot,
        n_min_real=n_min_real, n=n_req, n_max_mass=n_max_mass, eeq=eeq(n_req),
        mass=n_req*m_layer, margin=M_allot-n_req*m_layer, ratio=eeq(n_req)/e1,
        eeq_nmax=eeq(n_max_mass), table=table)
out["P2"]["base"] = mli(7, 6)       # Dominic / D'Aquin (apostrophe not a letter)
out["P2"]["alt_b7"] = mli(7, 7)     # sensitivity: apostrophe counted
# two-plate limiting check: n=2 must equal e/(2-e)
e = 0.5384615; out["P2"]["n2_check"] = [1/((2/e-1)), e/(2-e)]

json.dump(out, open("results.json", "w"), indent=1)

# Figures
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
for ax, p in zip(axs, out["P1"]):
    T = p["T"]; lw = p["lam_wien"]
    l = np.logspace(np.log10(0.2*lw), np.log10(6*lw), 800)
    ax.plot(l, E(l, T), "k-", label=r"$E_{b\lambda}$")
    ax.axvline(p["lam_actual"], color="b", ls="-", lw=1, label=r"actual $\lambda_{max}$")
    ax.axvline(lw, color="0.45", ls="--", lw=1, label="Wien 2898/T")
    ax.set_xscale("log"); ax.set_xlabel(r"$\lambda$ ($\mu$m)"); ax.set_ylabel(r"$E_{b\lambda}$ (W/(m$^2\cdot\mu$m))")
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_title(f"T = {T:g} K"); ax.grid(alpha=.3)
axs[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig("fig_p1_planck.pdf")

fig, ax = plt.subplots(figsize=(6.2, 3.6))
b = out["P2"]["base"]; n = np.arange(2, 13)
ax.plot(n, [1/((k-1)*(2/b["e1"]-1)) for k in n], "ko-", label=r"$\varepsilon_{eq}(n)$")
ax.axhline(b["target"], color="b", ls="--", label=r"target $\varepsilon_1/10$")
ax.axvline(b["n_max_mass"]+0.5, color="0.45", ls=":", lw=1.5, label="mass limit (440 g)")
ax.plot(b["n"], b["eeq"], "g*", ms=14, label=f"design n = {b['n']}")
ax.set_xlabel("number of layers n"); ax.set_ylabel(r"$\varepsilon_{eq}$"); ax.set_yscale("log"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("fig_p2_mli.pdf")

bar = "=" * 52
lines1 = [bar, "PROBLEM 1 - PEAK WAVELENGTH: ROOT SOLVE VS WIEN", bar, ""]
lines1.append(f"Universal root of 5(1-exp(-x)) = x:  x* = {xs:.9f}")
lines1.append(f"lambda_max*T = C2/x* = {C2/xs:.4f} um*K   (Wien uses 2898)")
lines1.append("")
for p in out["P1"]:
    lines1 += [f"T = {p['T']:g} K",
               f"    actual lambda_max (Newton) = {p['lam_newton']:.6f} um",
               f"    actual lambda_max (Brent)  = {p['lam_actual']:.6f} um",
               f"    max of E (no derivative)   = {p['lam_maxE']:.6f} um",
               f"    Wien 2898/T                = {p['lam_wien']:.6f} um",
               f"    difference = {p['diff']:.3e} um;  error = {p['pct']:+.4f} %",
               f"    E_b,lambda at peak = {p['Epeak']:.4e} W/(m^2*um)",
               f"    dE/dlambda at actual = {p['dE_at_actual']:.2e};  at Wien = {p['dE_at_wien']:.3e} W/(m^2*um^2)", ""]
b = out["P2"]["base"]; c = out["P2"]["alt_b7"]
lines2 = [bar, "PROBLEM 2 - MLI LAYER SELECTION", bar, "",
    f"a = {b['a']}, b = {b['b']}:  e1 = {b['e1']:.5f},  target e1/10 = {b['target']:.6f}",
    f"mass per layer = {b['m_layer']} g;  allotted mass = {b['M_allot']} g",
    f"layers needed (real) n >= {b['n_min_real']:.3f};  max layers by mass = {b['n_max_mass']}", "",
    " n    e_eq      e_eq/e1   mass (g)  target?  mass ok?"]
for n_, e_, m_, ok_m, ok_t in b["table"]:
    if 6 <= n_ <= 11:
        lines2.append(f"{n_:2d}   {e_:.5f}   {e_/b['e1']:.4f}    {m_:4d}      {'yes' if ok_t else 'no ':3s}      {'yes' if ok_m else 'no'}")
lines2 += ["", f"DESIGN: n = {b['n']} layers, total mass = {b['mass']} g (margin {b['margin']} g), e_eq = {b['eeq']:.5f}",
    f"Sensitivity (b = 7): n = {c['n']}, mass = {c['mass']} g of {c['M_allot']} g, e_eq = {c['eeq']:.5f}"]
open("console_p1.txt", "w").write("\n".join(lines1) + "\n")
open("console_p2.txt", "w").write("\n".join(lines2) + "\n")
print("\n".join(lines1)); print("\n".join(lines2))
