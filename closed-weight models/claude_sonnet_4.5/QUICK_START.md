# Quick Start Guide - Ignition Delay Calculator

## Installation

```bash
# Install Cantera
pip install cantera numpy matplotlib

# Or with conda
conda install -c cantera cantera numpy matplotlib
```

## Basic Usage

### 1. Run Default Example (H2 at 1300K)

```bash
python ignition_delay_calculator.py
```

This will:
- Setup H2-air mixture at 1300K, 1 atm, stoichiometric
- Calculate ignition delay using RK4 method
- Generate plots of temperature and species evolution
- Output: `ignition_delay_results.png`

### 2. Compare Integration Methods

```bash
python compare_methods.py
```

This will:
- Run both Euler and RK4 methods
- Compare accuracy and results
- Generate comparison plots
- Output: `method_comparison.png`

## Custom Usage Examples

### Example 1: Different Temperature

```python
from ignition_delay_calculator import IgnitionDelayCalculator

calc = IgnitionDelayCalculator(mechanism='h2o2.yaml')

# H2 at 1500K (higher temperature = faster ignition)
calc.setup_gas(
    fuel='H2:1.0',
    temperature=1500.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)

results = calc.calculate_ignition_delay(
    max_time=0.002,
    dt=1e-7,
    method='rk4'
)

calc.plot_results(results)
```

### Example 2: Different Pressure

```python
# H2 at 10 atm
calc.setup_gas(
    fuel='H2:1.0',
    temperature=1300.0,
    pressure=1013250.0,  # 10 atm in Pa
    equivalence_ratio=1.0
)

results = calc.calculate_ignition_delay(
    max_time=0.001,  # Shorter time at high pressure
    dt=5e-8,         # Smaller time step for accuracy
    method='rk4'
)
```

### Example 3: Different Equivalence Ratio

```python
# Lean mixture (phi = 0.5)
calc.setup_gas(
    fuel='H2:1.0',
    temperature=1300.0,
    pressure=101325.0,
    equivalence_ratio=0.5
)

results = calc.calculate_ignition_delay(
    max_time=0.005,  # Lean mixtures ignite slower
    dt=1e-7,
    method='rk4'
)
```

### Example 4: Using Euler Method

```python
# Euler method (simpler but less accurate)
results = calc.calculate_ignition_delay(
    max_time=0.002,
    dt=5e-8,  # Need smaller dt for Euler
    method='euler'
)
```

### Example 5: Plot Specific Species

```python
# Plot only specific species
results = calc.calculate_ignition_delay(...)

calc.plot_results(results, species_to_plot=['H2', 'O2', 'H2O', 'OH'])
```

## Different Fuels

### Methane (requires GRI-Mech or similar)

```python
calc = IgnitionDelayCalculator(mechanism='gri30.yaml')

calc.setup_gas(
    fuel='CH4:1.0',
    temperature=1500.0,  # Higher T needed for CH4
    pressure=101325.0,
    equivalence_ratio=1.0
)

results = calc.calculate_ignition_delay(
    max_time=0.01,   # Longer ignition delay
    dt=1e-7,
    method='rk4'
)
```

### Ethane

```python
calc.setup_gas(
    fuel='C2H6:1.0',
    temperature=1400.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)
```

### Syngas

```python
calc.setup_gas(
    fuel='H2:1.0, CO:1.0',  # 50-50 H2/CO
    temperature=1200.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)
```

### Blended Fuels

```python
calc.setup_gas(
    fuel='CH4:0.9, C2H6:0.1',  # 90% CH4, 10% C2H6
    temperature=1500.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)
```

## Understanding the Output

### Console Output

```
============================================================
IGNITION DELAY CALCULATOR
Using Explicit Integration (No Cantera Reactors)
============================================================
Initial Conditions:
  Temperature: 1300.0 K
  Pressure: 101325.0 Pa
  Equivalence Ratio: 1.0
  Number of species: 9
  Number of reactions: 28

Starting integration using RK4 method...
Time step: 1e-07 s
  t = 1000.00 μs, T = 1302.45 K, ΔT = 2.45 K
Ignition detected at t = 150.23 μs
Temperature rise: 400.00 K

Simulation complete!
Total steps: 20000
Final time: 2000.00 μs
Final temperature: 2456.78 K
Ignition delay: 150.23 μs
```

### Result Dictionary

```python
results = {
    'time': np.array,              # Time history (s)
    'temperature': np.array,       # Temperature history (K)
    'mass_fractions': np.array,    # Species mass fractions [time, species]
    'species_names': list,         # List of species names
    'ignition_delay': float,       # Ignition delay time (s)
    'initial_temperature': float,  # Initial T (K)
    'method': str                  # Integration method used
}
```

### Accessing Results

```python
# Get ignition delay in microseconds
tau_ign = results['ignition_delay'] * 1e6
print(f"Ignition delay: {tau_ign:.2f} μs")

# Get final temperature
T_final = results['temperature'][-1]
print(f"Final temperature: {T_final:.2f} K")

# Get H2 mass fraction history
h2_idx = results['species_names'].index('H2')
Y_h2 = results['mass_fractions'][:, h2_idx]

# Plot custom data
import matplotlib.pyplot as plt
plt.plot(results['time']*1e6, Y_h2)
plt.xlabel('Time (μs)')
plt.ylabel('H2 Mass Fraction')
plt.show()
```

## Troubleshooting

### Issue: Simulation is too slow

**Solution:** Increase time step (but check stability)
```python
dt=2e-7  # Instead of 1e-7
```

### Issue: Results look unstable/oscillatory

**Solution:** Decrease time step
```python
dt=5e-8  # Instead of 1e-7
```

### Issue: Ignition not detected

**Solutions:**
1. Increase max_time
2. Lower T_threshold
3. Check initial temperature (might be too low)

```python
results = calc.calculate_ignition_delay(
    max_time=0.01,      # Longer time
    T_threshold=200.0   # Lower threshold
)
```

### Issue: Import error for mechanism

**Solution:** Check mechanism file location
```python
# Use full path if needed
calc = IgnitionDelayCalculator(mechanism='/path/to/mechanism.yaml')

# Or use Cantera's built-in mechanisms
calc = IgnitionDelayCalculator(mechanism='gri30.yaml')
```

### Issue: Species not found

**Solution:** Check mechanism has those species
```python
print(calc.gas.species_names)  # List available species
```

## Tips for Best Results

1. **Time Step Selection:**
   - H2: dt = 1e-7 to 1e-8 s
   - Hydrocarbons: dt = 1e-8 to 1e-9 s
   - Start conservative, then increase if stable

2. **Max Time:**
   - Low T: longer ignition delays, use max_time = 0.01-0.1 s
   - High T: shorter ignition delays, use max_time = 0.001-0.01 s

3. **Method Choice:**
   - **RK4:** Default choice - accurate and efficient
   - **Euler:** Useful for understanding, but needs smaller dt

4. **Mechanism Selection:**
   - H2: h2o2.yaml (minimal, fast)
   - CH4: gri30.yaml (standard)
   - General: Use detailed mechanism for your fuel

## Next Steps

1. **Parametric Studies:** Vary T, P, phi systematically
2. **Validation:** Compare with literature data
3. **Optimization:** Add adaptive time stepping
4. **Analysis:** Calculate sensitivity coefficients
5. **Advanced:** Implement implicit methods for very stiff systems

## Support

For issues or questions:
1. Check mechanism file is compatible with Cantera
2. Verify initial conditions are physical
3. Review error messages for clues
4. Consult Cantera documentation: https://cantera.org/

## Citation

If you use this code in research, please cite:
- Cantera: https://cantera.org/community.html#citing-cantera
- Your reaction mechanism source
