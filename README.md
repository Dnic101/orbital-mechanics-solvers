# Orbital Mechanics Solvers

[![Verify](https://github.com/Dnic101/orbital-mechanics-solvers/actions/workflows/verify.yml/badge.svg)](https://github.com/Dnic101/orbital-mechanics-solvers/actions/workflows/verify.yml)

Numerical solvers for three-dimensional two-body propagation, the Earth-Moon circular restricted three-body problem (CR3BP), J2 zonal-harmonic perturbations, atmospheric drag orbital decay, and classical orbital element conversions in MATLAB and Python.

## Solvers Included

### MATLAB (`matlab/`)
- `two_body_3d_propagator.m`: Inertial 3D two-body integration (`ode45` / `ode113`) with relative orbit geometry and conservation checks.
- `earth_moon_cr3bp.m`: Earth-Moon CR3BP collinear and triangular Lagrange point root solving (`L1` to `L5`), rotating and inertial frame propagation, and Jacobi constant verification.
- `j2_and_drag_propagator.m`: ECI Cartesian propagation with J2 oblateness, exponential atmospheric drag, osculating element recovery, and de-orbit lifetime calculation.
- `coe_from_sv.m` and `sv_from_coe.m`: Original bidirectional ECI state-vector and classical orbital element converters (following Curtis, *Orbital Mechanics for Engineering Students*, Algorithms 4.1 and 4.5).

### Python Verification & Plotting (`python/`)
- `verify_orbital_solvers.py`: Headless NumPy/SciPy verification suite (`DOP853` and `RK45`) that checks energy, angular momentum, Jacobi constant, analytic J2 drift rates, and LEO drag decay, and writes all figures to `figures/`.

## Headless Run Commands

```bash
python3 python/verify_orbital_solvers.py
```

## Verification Metrics

| Solver & Check | Verified Result |
|---|---|
| 3D Two-Body (3 orbits, `DOP853`) max relative energy error `|dE / E0|` | `8.61e-12` |
| 3D Two-Body max relative angular-momentum error `|dh / h0|` | `5.27e-12` |
| `coe_to_sv` / `sv_to_coe` semi-major axis round-trip error | `9.09e-12 km` |
| Earth-Moon CR3BP (`mu = 0.012155`) collinear points `L1 / L2 / L3` | `0.83690 / 1.15570 / -1.00506 DU` |
| CR3BP L4 perturbed trajectory max Jacobi constant drift `|dC|` | `8.88e-16` |
| J2 RAAN regression (600 km, `i = 51.6 deg`, 10 days) numerical vs analytic | `-4.5344` vs `-4.5191 deg/day` (`0.34%`) |
| J2 apsidal precession numerical vs analytic | `+3.3951` vs `+3.3799 deg/day` |
| LEO drag decay (280 km -> 120 km) for `B = 0.015` vs `0.035 m^2/kg` | `17.36 days` vs `7.44 days` |

## Figures

### 3D Two-Body Orbit & Conservation Residuals
![3D Two-Body Orbit](figures/two_body_3d.png)

### Earth-Moon CR3BP Lagrange Points & Jacobi Constant
![Earth-Moon CR3BP](figures/cr3bp_lagrange.png)

### J2 Nodal Regression & Apsidal Precession
![J2 Secular Drift](figures/j2_secular_drift.png)

### LEO Atmospheric Drag Decay
![Atmospheric Drag Decay](figures/atmospheric_drag_decay.png)

## License

MIT License. See [LICENSE](LICENSE).
