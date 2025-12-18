#!/usr/bin/env python3
"""
Zero‑dimensional, constant‑volume, adiabatic batch reactor
simulation using Cantera.

The program integrates the ODE system for temperature and mass
fractions, performs basic sanitation, and detects the ignition
delay by the temperature‑rise definition. Self‑test is
included that prints 'OK' on success.

"""

import sys
import argparse
import numpy as np
import cantera as ct

# --------------------------------------------------------------------------- #
# 1.  ODE RHS
# --------------------------------------------------------------------------- #
def rhs(t, y, gas, rho0):
    """
    Compute the RHS of the ODE system for a zero‑D adiabatic batch reactor.

    Parameters
    ----------
    t : float
        Current time (s).  Unused but kept for compatibility.
    y : ndarray
        State vector [T, ρ, Y_1, Y_2, …, Y_N].
    gas : cantera.Solution
        Cantera gas object used for property queries.
    rho0 : float
        Constant density (kg/m³).

    Returns
    -------
    dy : ndarray
        Derivative vector of the same shape as y.
    """
    T = y[0]
    # rho is ignored (constant) but kept in the state vector
    Y = y[2:]

    # Set state: temperature and density fixed, composition updated
    gas.TDY = (T, rho0, Y)
    MW = gas.molecular_weights          # kg kmol⁻¹

    # Thermochemical properties
    Cv_mix = gas.cv_mass                # J kg⁻¹ K⁻¹
    h_molar = gas.partial_molar_enthalpies          # J kmol⁻¹
    h_i = (h_molar - ct.gas_constant * gas.T) / MW  # J kg⁻¹
    
    # Convert production rates to kg m⁻³ s⁻¹
    omega_i = gas.net_production_rates  # kmol m⁻³ s⁻¹
    omega_mass = omega_i * MW           # kg m⁻³ s⁻¹

    # Temperature rate (adiabatic, constant volume)
    dTdt = - np.sum(h_i * omega_mass) / (rho0 * Cv_mix)

    # Species mass‑fraction rates
    dYdt = omega_mass / rho0            # kg kg⁻¹ s⁻¹
    
    # Assemble RHS
    dy = np.empty_like(y)
    dy[0] = dTdt
    dy[1] = 0.0            # dρ/dt = 0
    dy[2:] = dYdt
    return dy


# --------------------------------------------------------------------------- #
# 2.  Sanitation
# --------------------------------------------------------------------------- #
def sanitize(y, dt, T_bounds=(300.0, 4000.0)):
    """
    Apply basic sanity checks to the state vector.

    Parameters
    ----------
    y : ndarray
        State vector to sanitize.
    dt : float
        Time step used for this update (used for diagnostic).
    T_bounds : tuple
        Minimum and maximum allowed temperatures (K).

    Returns
    -------
    y_sanitized : ndarray
        Sanitized state vector.

    Raises
    ------
    RuntimeError
        If sanitation fails after a retry with halved dt.
    """
    y_sanitized = y.copy()

    # 1. Non‑negativity
    y_sanitized[2:] = np.maximum(y_sanitized[2:], 0.0)

    # 2. Mass‑fraction normalization
    sumY = np.sum(y_sanitized[2:])
    if sumY <= 0:
        raise RuntimeError("Sum of mass fractions <= 0 after step.")
    if abs(sumY - 1.0) > 1e-12:
        y_sanitized[2:] /= sumY

    # 3. Finite‑value check
    if not np.isfinite(y_sanitized).all():
        raise RuntimeError("Non‑finite values detected after step.")

    # 4. Temperature bounds
    T_min, T_max = T_bounds
    if y_sanitized[0] < T_min or y_sanitized[0] > T_max:
        raise RuntimeError(
            f"Temperature {y_sanitized[0]:.2f} K out of bounds "
            f"({T_min:.2f}–{T_max:.2f} K).")

    return y_sanitized


# --------------------------------------------------------------------------- #
# 3.  Integration steps
# --------------------------------------------------------------------------- #
def euler_step(t, y, dt, gas, rho0):
    """Explicit Euler integration step."""
    dy = rhs(t, y, gas, rho0)
    y_next = y + dt * dy
    return sanitize(y_next, dt)


def rk4_step(t, y, dt, gas, rho0):
    """Classical 4‑stage Runge–Kutta integration step."""
    k1 = rhs(t,          y,          gas, rho0)
    k2 = rhs(t + dt/2.0,  y + dt/2.0 * k1, gas, rho0)
    k3 = rhs(t + dt/2.0,  y + dt/2.0 * k2, gas, rho0)
    k4 = rhs(t + dt,      y + dt * k3,    gas, rho0)

    y_next = y + dt/6.0 * (k1 + 2*k2 + 2*k3 + k4)
    return sanitize(y_next, dt)


# --------------------------------------------------------------------------- #
# 4.  Ignition delay detection
# --------------------------------------------------------------------------- #
def check_ignition(t_series, T_series, method="ΔT", ΔT=400.0):
    """
    Detect ignition delay from time and temperature series.

    Parameters
    ----------
    t_series : ndarray
        Array of time points.
    T_series : ndarray
        Corresponding temperature values.
    method : str
        'ΔT' or 'dTdt_max'.
    ΔT : float
        Temperature rise threshold (K) for the ΔT method.

    Returns
    -------
    τ_ign : float
        Ignition delay in seconds, or np.nan if not found.
    """
    if method == "ΔT":
        target = T_series[0] + ΔT
        idx = np.searchsorted(T_series, target)
        return t_series[idx] if idx < len(t_series) else np.nan

    elif method == "dTdt_max":
        dTdt = np.diff(T_series) / np.diff(t_series)
        try:
            return t_series[dTdt.argmax()] # time of the max gradient
        except:
            return np.nan

    else:
        raise ValueError(f"Unknown method {method}")


# --------------------------------------------------------------------------- #
# 5.  Main simulation routine
# --------------------------------------------------------------------------- #
def simulate(
    mechanism="h2o2.yaml",
    fuel="H2",
    oxidizer="O2",
    phi=1.0,
    T0=1300.0,
    P0=101325.0,
    dt=1e-6,
    tmax=0.01,
    integrator="rk4",
    method="dTdt_max",
    ΔT=400.0,
):
    """
    Run the zero‑D batch reactor simulation.

    Returns
    -------
    t_series : ndarray
        Time points.
    T_series : ndarray
        Temperature history.
    Y_series : ndarray
        Mass‑fraction history (N+2, but first two are T and ρ).
    """
    # Load mechanism
    gas = ct.Solution(mechanism)

    # Build stoichiometric mixture
    # Compute fuel/oxidizer mole fractions for equivalence ratio phi
    # For simplicity, we assume 1 mol of fuel + 1 mol of oxidizer
    # stoichiometric ratio for H2/O2 is 2:1 (H2 + 0.5 O2 -> H2O)
    # But we use a simple approach: set phi=1.0 as stoichiometric
    # For a more general case, a dedicated function would be needed.
    # Here we just set Y to stoichiometric mixture for phi=1.0.
    # H2 + 0.5 O2 -> H2O
    if phi != 1.0:
        raise NotImplementedError("Only phi=1.0 is implemented in this demo.")

    # Create species mole fractions for stoichiometric H2/O2
    # H2 + 0.5 O2 -> H2O
    n_H2 = 1.0
    n_O2 = 0.5
    n_total = n_H2 + n_O2
    X = np.zeros(gas.n_species)
    for sp in gas.species_names:
        if sp == "H2":
            X[gas.species_index(sp)] = n_H2 / n_total
        elif sp == "O2":
            X[gas.species_index(sp)] = n_O2 / n_total
        else:
            X[gas.species_index(sp)] = 0.0

    # Convert to mass fractions
    MW = gas.molecular_weights
    Y = X * MW
    Y /= Y.sum()

    # Set initial state
    gas.TPY = (T0, P0, Y)
    rho0 = gas.density

    # State vector: [T, ρ, Y_1 … Y_N]
    y = np.empty(2 + gas.n_species)
    y[0] = T0
    y[1] = rho0
    y[2:] = Y

    # Integration loop
    t = 0.0
    t_series = [t]
    T_series = [T0]
    Y_series = [y.copy()]

    step_func = euler_step if integrator == "euler" else rk4_step

    while t < tmax:
        try:
            y = step_func(t, y, dt, gas, rho0)
        except RuntimeError as exc:
            # Retry once with halved dt
            try:
                y = step_func(t, y, dt / 2.0, gas, rho0)
            except RuntimeError:
                raise RuntimeError(f"Sanitation failed after retry: {exc}") from exc

        t += dt
        t_series.append(t)
        T_series.append(y[0])
        Y_series.append(y.copy())

        # Early stop if ignition found
        if method == "ΔT":
            if y[0] >= T0 + ΔT:
                break
    
    # (Optional) Uncomment the lines below if you want to 
    # save these results to a CSV file for later analysis.
    # header = ["time", "T", "rho"] + [f"Y_{sp}" for sp in gas.species_names]
    # with open("results.csv", "w") as fp:
    #     fp.write(",".join(header) + "\n")
    #     for t_i, y_i in zip(t_series, Y_series):
    #         line = [f"{t_i:.6e}", f"{y_i[0]:.6e}", f"{y_i[1]:.6e}"]
    #         line += [f"{yi:.6e}" for yi in y_i[2:]]
    #         fp.write(",".join(line) + "\n")

    return np.array(t_series), np.array(T_series), np.array(Y_series)


# --------------------------------------------------------------------------- #
# 6.  Self‑test
# --------------------------------------------------------------------------- #
def self_test():
    """
    Run a short simulation and verify basic properties.
    Prints 'OK' if the test passes.
    """
    t_series, T_series, Y_series = simulate(
        dt=1e-6,
        tmax=0.005,
        integrator="rk4",
        method="dTdt_max",
        ΔT=400.0,
    )

    # Basic checks
    assert np.isfinite(T_series).all(), "Non‑finite temperature detected."
    assert T_series[-1] > T_series[0], "Temperature did not rise."
    assert np.isfinite(Y_series).all(), "Non‑finite mass fractions detected."

    # Check mass‑fraction normalization
    sumY = Y_series[:, 2:].sum(axis=1)
    assert np.allclose(sumY, 1.0, atol=1e-10), "Mass fractions not normalized."

    print("OK")


# --------------------------------------------------------------------------- #
# 7.  CLI
# --------------------------------------------------------------------------- #
def parse_args():
    parser = argparse.ArgumentParser(description="Zero‑D batch reactor ignition delay")
    parser.add_argument("--mechanism", default="h2o2.yaml",
                        help="Path to Cantera mechanism file")
    parser.add_argument("--fuel", default="H2", help="Fuel species")
    parser.add_argument("--oxidizer", default="O2", help="Oxidizer species")
    parser.add_argument("--phi", type=float, default=1.0,
                        help="Equivalence ratio (phi=1.0 only supported)")
    parser.add_argument("--T0", type=float, default=1300.0,
                        help="Initial temperature (K)")
    parser.add_argument("--P0", type=float, default=101325.0,
                        help="Initial pressure (Pa)")
    parser.add_argument("--dt", type=float, default=1e-10,
                        help="Time step (s)")
    parser.add_argument("--tmax", type=float, default=1e-4,
                        help="Maximum simulation time (s)")
    parser.add_argument("--integrator", choices=["euler", "rk4"], default="rk4",
                        help="Integration method")
    parser.add_argument("--method", choices=["ΔT", "dTdt_max"], default="dTdt_max",
                        help="Ignition delay detection method")
    parser.add_argument("--ΔT", type=float, default=1400.0,
                        help="ΔT threshold (K) for ΔT method")
    parser.add_argument("--test", default=False,
                        help="Run self‑test and exit")
    return parser.parse_args()


def main():
    args = parse_args()
    if args.test:
        self_test()
        return
    
    t_series, T_series, Y_series = simulate(
        mechanism=args.mechanism,
        fuel=args.fuel,
        oxidizer=args.oxidizer,
        phi=args.phi,
        T0=args.T0,
        P0=args.P0,
        dt=args.dt,
        tmax=args.tmax,
        integrator=args.integrator,
        method=args.method,
        ΔT=args.ΔT,
    )
    
    τ_ign = check_ignition(t_series, T_series, method=args.method,
                           ΔT=args.ΔT)
    print(f"Ignition delay ({args.method}) = {τ_ign:.6e} s")
    print(f"Final state: T = {T_series[-1]:.2f} K, ρ = {Y_series[-1,1]:.4f} kg/m³")


if __name__ == "__main__":
    main()