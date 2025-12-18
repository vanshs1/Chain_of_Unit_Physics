#!/usr/bin/env python3
"""Run a hydrogen/air ignition delay calculation using the custom integrator."""

import numpy as np
import cantera as ct

from ignition_delay import create_gas, run_ignition_simulation


def main() -> None:
    gas = create_gas(temperature=1300.0, pressure=101325.0, equivalence_ratio=1.0)
    result = run_ignition_simulation(
        gas,
        t_end=2.0e-3,
        dt=5.0e-8,
        method="rk4",
        termination_temperature=2500.0,
    )

    if result.ignition_delay is not None:
        print(f"Ignition delay (max dT/dt): {result.ignition_delay * 1e6:.2f} microseconds")
    else:
        print("Ignition delay not detected within integration window.")

    print(f"Peak dT/dt: {result.peak_dtemp_dt:.3e} K/s")
    print(f"Terminal temperature: {result.temperatures[-1]:.1f} K")

    try:
        oh_index = gas.species_index("OH")
    except ValueError:
        oh_index = None

    if oh_index is not None:
        max_oh = np.max(result.mass_fractions[:, oh_index])
        print(f"Peak OH mass fraction: {max_oh:.3e}")


if __name__ == "__main__":
    main()
