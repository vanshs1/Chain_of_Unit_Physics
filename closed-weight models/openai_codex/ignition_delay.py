#!/usr/bin/env python3
"""Ignition delay calculator using explicit time integration with Cantera."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Optional

import numpy as np
import cantera as ct

Integrator = Literal["rk4", "euler"]


@dataclass
class IgnitionResult:
    times: np.ndarray
    temperatures: np.ndarray
    mass_fractions: np.ndarray
    ignition_delay: Optional[float]
    peak_dtemp_dt: float


def create_gas(
    mechanism: str = "gri30.yaml",
    fuel: str = "H2",
    oxidizer: str = "O2:1.0, N2:3.76",
    equivalence_ratio: float = 1.0,
    temperature: float = 1300.0,
    pressure: float = 101325.0,
) -> ct.Solution:
    """Configure a Cantera Solution for the requested mixture."""
    gas = ct.Solution(mechanism)
    gas.TP = temperature, pressure
    gas.set_equivalence_ratio(equivalence_ratio, fuel=fuel, oxidizer=oxidizer)
    gas.TP = temperature, pressure
    return gas


def run_ignition_simulation(
    gas: ct.Solution,
    t_end: float = 5.0e-3,
    dt: float = 1.0e-7,
    method: Integrator = "rk4",
    termination_temperature: Optional[float] = None,
) -> IgnitionResult:
    """Time-integrate temperature and species to estimate ignition delay."""
    if method not in ("rk4", "euler"):
        raise ValueError(f"Unsupported integrator '{method}'")

    pressure = gas.P
    state = np.concatenate(([gas.T], gas.Y.copy()))
    rhs = _rhs_factory(gas, pressure)

    times = [0.0]
    temperatures = [state[0]]
    mass_fracs = [state[1:].copy()]

    t = 0.0
    ignition_delay: Optional[float] = None
    peak_dtemp_dt = -np.inf
    max_steps = int(np.ceil(t_end / dt))

    for _ in range(max_steps):
        deriv = rhs(t, state)
        dtemp_dt = deriv[0]

        if dtemp_dt > peak_dtemp_dt:
            peak_dtemp_dt = dtemp_dt
            ignition_delay = t

        if method == "euler":
            new_state = state + dt * deriv
        else:
            new_state = _rk4_step(rhs, t, state, dt, k1=deriv)

        state = new_state
        state[1:] = _normalize_mass_fractions(state[1:])
        t += dt

        gas.TPY = state[0], pressure, state[1:]

        times.append(t)
        temperatures.append(state[0])
        mass_fracs.append(state[1:].copy())

        if termination_temperature is not None and state[0] >= termination_temperature:
            break

    return IgnitionResult(
        times=np.asarray(times),
        temperatures=np.asarray(temperatures),
        mass_fractions=np.vstack(mass_fracs),
        ignition_delay=ignition_delay,
        peak_dtemp_dt=peak_dtemp_dt,
    )


def _rhs_factory(gas: ct.Solution, pressure: float):
    molecular_weights = gas.molecular_weights.copy()

    def rhs(t: float, state: np.ndarray) -> np.ndarray:
        temperature = state[0]
        mass_fractions = _normalize_mass_fractions(state[1:])

        gas.TPY = temperature, pressure, mass_fractions

        density = gas.density_mass
        wdot = gas.net_production_rates
        dYdt = wdot * molecular_weights / density

        cp = gas.cp_mass
        h_mass = gas.enthalpies_mass
        heat_release = np.dot(h_mass, wdot * molecular_weights)
        dTdt = -heat_release / (density * cp)

        derivative = np.empty_like(state)
        derivative[0] = dTdt
        derivative[1:] = dYdt
        return derivative

    return rhs


def _normalize_mass_fractions(mass_fractions: np.ndarray) -> np.ndarray:
    clipped = np.clip(mass_fractions, 0.0, None)
    total = clipped.sum()
    if total <= 0.0:
        raise ValueError("Mass fractions became non-positive")
    return clipped / total


def _rk4_step(rhs, t: float, state: np.ndarray, dt: float, k1: Optional[np.ndarray] = None) -> np.ndarray:
    if k1 is None:
        k1 = rhs(t, state)
    k2 = rhs(t + 0.5 * dt, state + 0.5 * dt * k1)
    k3 = rhs(t + 0.5 * dt, state + 0.5 * dt * k2)
    k4 = rhs(t + dt, state + dt * k3)
    return state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


__all__ = [
    "IgnitionResult",
    "create_gas",
    "run_ignition_simulation",
]
