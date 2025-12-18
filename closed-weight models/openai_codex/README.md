# Ignition Delay Calculator

This folder hosts a minimal ignition delay calculator that advances a homogeneous, constant-pressure mixture using explicit time integration. The code only queries thermochemical properties from Cantera and does not rely on any reactor-integrator utilities, matching the imposed constraint.

## Components

- `ignition_delay.py` – core routines that assemble the right-hand side and integrate temperature and species with explicit Euler or RK4.
- `run_hydrogen.py` – example entry point for stoichiometric hydrogen/air at 1300 K and 1 atm.

## Usage

1. Ensure Cantera is available in your Python environment (`pip install cantera`).
2. Run the sample case:
   ```bash
   python run_hydrogen.py
   ```
3. Adjust `create_gas` inputs or call the module functions directly to explore other fuels, pressures, or equivalence ratios.

The ignition delay is reported as the time corresponding to the maximum temperature rise (peak `dT/dt`). Modify `run_ignition_simulation` if you prefer an alternative diagnostic (e.g., OH peak) or need adaptive time stepping.
