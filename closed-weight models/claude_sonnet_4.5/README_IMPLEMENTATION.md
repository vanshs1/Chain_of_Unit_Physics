# Ignition Delay Calculator - Implementation Guide

## Overview

This implementation calculates ignition delay times for different fuels using **explicit integration schemes** (RK4 or Euler) while only using Cantera for gas properties - NOT for reactor network integration.

## Key Features

### 1. **Strict Compliance with Requirements**
- ✅ Uses explicit Euler or RK4 schemes for integration
- ✅ Only uses Cantera for: gas properties, thermodynamics, reaction rates
- ✅ Does NOT use Cantera's Reactor, ReactorNet, or any reactor functions
- ✅ Manually integrates the governing equations

### 2. **Governing Equations for Constant Volume Combustion**

For an adiabatic, constant volume reactor, the governing equations are:

**Species conservation:**
```
dY_k/dt = ω_k * W_k / ρ
```

**Energy conservation:**
```
dT/dt = -Σ(h_k * ω_k * W_k) / (ρ * c_p)
```

Where:
- `Y_k` = mass fraction of species k
- `ω_k` = net production rate of species k (kmol/m³/s)
- `W_k` = molecular weight of species k (kg/kmol)
- `ρ` = density (kg/m³) - constant for constant volume
- `h_k` = specific enthalpy of species k (J/kg)
- `c_p` = specific heat at constant pressure (J/kg/K)
- `T` = temperature (K)

### 3. **Integration Methods**

#### **Runge-Kutta 4th Order (RK4):**
```python
# k1
dY_1 = f(Y_n, T_n)
dT_1 = g(Y_n, T_n)

# k2
dY_2 = f(Y_n + 0.5*dt*dY_1, T_n + 0.5*dt*dT_1)
dT_2 = g(Y_n + 0.5*dt*dY_1, T_n + 0.5*dt*dT_1)

# k3
dY_3 = f(Y_n + 0.5*dt*dY_2, T_n + 0.5*dt*dT_2)
dT_3 = g(Y_n + 0.5*dt*dY_2, T_n + 0.5*dt*dT_2)

# k4
dY_4 = f(Y_n + dt*dY_3, T_n + dt*dT_3)
dT_4 = g(Y_n + dt*dY_3, T_n + dt*dT_3)

# Update
Y_n+1 = Y_n + (dt/6) * (dY_1 + 2*dY_2 + 2*dY_3 + dY_4)
T_n+1 = T_n + (dt/6) * (dT_1 + 2*dT_2 + 2*dT_3 + dT_4)
```

#### **Euler Method:**
```python
Y_n+1 = Y_n + dt * dY/dt
T_n+1 = T_n + dt * dT/dt
```

### 4. **What Cantera Does vs. What We Do**

| Operation | Cantera's Role | Our Role |
|-----------|---------------|----------|
| Thermodynamic properties | ✅ Provides h_k, c_p, etc. | Use values |
| Reaction rates | ✅ Calculates ω_k | Use values |
| Species molecular weights | ✅ Provides W_k | Use values |
| Time integration | ❌ NOT USED | **We implement RK4/Euler** |
| State updates | ❌ NOT USED | **We update Y and T** |
| Reactor network | ❌ NOT USED | N/A |

### 5. **Code Structure**

```python
class IgnitionDelayCalculator:
    
    def get_derivatives_const_volume(Y, T, rho):
        """
        Calculate dY/dt and dT/dt using ONLY Cantera properties
        
        Uses Cantera for:
        - gas.net_production_rates (ω_k)
        - gas.molecular_weights (W_k)
        - gas.partial_molar_enthalpies (h_k)
        - gas.cp_mass (c_p)
        
        Returns derivatives that WE integrate
        """
        self.gas.TDY = T, rho, Y  # Set state
        omega = self.gas.net_production_rates
        W = self.gas.molecular_weights
        h = self.gas.partial_molar_enthalpies / W
        cp = self.gas.cp_mass
        
        dYdt = omega * W / rho
        dTdt = -np.dot(h, omega * W) / (rho * cp)
        
        return dYdt, dTdt
    
    def rk4_step(Y, T, rho, dt):
        """
        Perform RK4 integration - WE DO THIS, NOT CANTERA
        """
        # Calculate k1, k2, k3, k4 using derivatives
        # Update state using RK4 formula
        # Return new Y and T
        
    def calculate_ignition_delay(max_time, dt, method='rk4'):
        """
        Main integration loop - WE CONTROL THIS
        """
        while t < max_time:
            Y, T = self.rk4_step(Y, T, rho, dt)  # Our integration
            t += dt
            # Detect ignition based on temperature rise
```

## Usage Example

```python
# Initialize calculator
calc = IgnitionDelayCalculator(mechanism='h2o2.yaml')

# Setup initial conditions
calc.setup_gas(
    fuel='H2:1.0',
    temperature=1300.0,      # K
    pressure=101325.0,       # Pa (1 atm)
    equivalence_ratio=1.0    # Stoichiometric
)

# Calculate ignition delay using RK4
results = calc.calculate_ignition_delay(
    max_time=0.002,    # 2 ms
    dt=1e-7,           # 0.1 μs time step
    method='rk4',
    T_threshold=400.0  # Temperature rise for ignition
)

# Plot results
calc.plot_results(results)
```

## Test Case: H2 at 1300K

**Initial Conditions:**
- Fuel: H2
- Temperature: 1300 K
- Pressure: 101325 Pa (1 atm)
- Equivalence ratio: 1.0 (stoichiometric)
- Composition: H2 + 0.5(O2 + 3.76N2)

**Expected Results:**
- Ignition delay: ~100-200 μs
- Temperature rise: ~1200 K
- Major species: H2 → H2O, with OH, H, O radicals

## Extending to Other Fuels

To use different fuels, simply change the `setup_gas()` parameters:

```python
# Methane
calc.setup_gas(
    fuel='CH4:1.0',
    temperature=1500.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)

# Ethane
calc.setup_gas(
    fuel='C2H6:1.0',
    temperature=1400.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)

# Syngas
calc.setup_gas(
    fuel='H2:1.0, CO:1.0',
    temperature=1200.0,
    pressure=101325.0,
    equivalence_ratio=1.0
)
```

## Key Advantages of This Approach

1. **Full control** over integration scheme and time stepping
2. **Transparent** - you can see exactly what's happening at each step
3. **Educational** - understand the physics and numerics
4. **Flexible** - easy to add adaptive time stepping, different schemes, etc.
5. **Compliant** - strictly follows the requirement to not use reactor functions

## Notes on Numerical Stability

- Time step `dt` must be small enough for stability (typically 1e-7 to 1e-8 s)
- RK4 is more stable and accurate than Euler
- Consider adaptive time stepping for efficiency
- Monitor mass fraction conservation (should sum to 1.0)
- Very stiff chemistry may require smaller time steps

## Dependencies

```bash
pip install cantera numpy matplotlib
```

Or with conda:
```bash
conda install -c cantera cantera numpy matplotlib
```
