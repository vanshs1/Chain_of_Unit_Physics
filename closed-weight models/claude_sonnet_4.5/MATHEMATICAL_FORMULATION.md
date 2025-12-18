# Mathematical Formulation of Ignition Delay Calculator

## Physical Problem

We simulate an **adiabatic, constant volume** homogeneous reactor undergoing chemical reactions.

## Governing Equations

### 1. Species Conservation Equation

For each species k, the mass fraction Y_k evolves according to:

```
dY_k/dt = (ω_k × W_k) / ρ
```

**Where:**
- `Y_k` = mass fraction of species k (dimensionless, Σ Y_k = 1)
- `ω_k` = net production rate of species k (kmol/m³/s)
- `W_k` = molecular weight of species k (kg/kmol)
- `ρ` = density (kg/m³)
- `t` = time (s)

**Physical meaning:** The rate of change of mass fraction is proportional to the molar production rate converted to mass basis.

### 2. Energy Conservation Equation

For constant volume, adiabatic combustion:

```
dT/dt = -[Σ(h_k × ω_k × W_k)] / (ρ × c_p)
```

**Where:**
- `T` = temperature (K)
- `h_k` = specific enthalpy of species k (J/kg)
- `c_p` = mixture specific heat at constant pressure (J/kg/K)
- Other symbols as defined above

**Physical meaning:** Temperature changes due to heat release/absorption from chemical reactions. The numerator represents the total heat release rate per unit volume.

### 3. Equation of State

For constant volume:
```
ρ = constant
P × V = n × R × T  →  P = ρ × R_specific × T
```

Pressure changes to maintain constant volume as temperature and composition change.

## Role of Cantera

Cantera provides **ONLY** the following:

### Production Rates
```python
ω = gas.net_production_rates  # kmol/m³/s
```

Calculated from detailed chemical kinetics:
```
ω_k = Σ(ν_k,i × q_i)
```
where ν_k,i is the stoichiometric coefficient and q_i is the reaction rate.

### Thermodynamic Properties
```python
W = gas.molecular_weights          # kg/kmol
h = gas.partial_molar_enthalpies  # J/kmol (converted to J/kg)
cp = gas.cp_mass                   # J/kg/K
```

### State Update (for property evaluation only)
```python
gas.TDY = T, rho, Y  # Set state to evaluate properties
```

**Important:** This does NOT integrate anything - it just sets the state so we can query properties at that state.

## Integration Methods

### Method 1: Explicit Euler (First-Order)

The simplest explicit scheme:

```
Y^(n+1) = Y^n + Δt × f(Y^n, T^n)
T^(n+1) = T^n + Δt × g(Y^n, T^n)
```

**Advantages:**
- Simple to implement
- Low computational cost per step

**Disadvantages:**
- First-order accuracy: O(Δt)
- Requires very small time steps for stability
- Accumulates truncation error quickly

**Stability criterion (rough estimate):**
```
Δt < 2 / |λ_max|
```
where λ_max is the largest eigenvalue of the Jacobian.

### Method 2: Runge-Kutta 4th Order (RK4)

A four-stage explicit scheme with higher accuracy:

**Stage 1:**
```
k1_Y = f(Y^n, T^n)
k1_T = g(Y^n, T^n)
```

**Stage 2:**
```
k2_Y = f(Y^n + 0.5×Δt×k1_Y, T^n + 0.5×Δt×k1_T)
k2_T = g(Y^n + 0.5×Δt×k1_Y, T^n + 0.5×Δt×k1_T)
```

**Stage 3:**
```
k3_Y = f(Y^n + 0.5×Δt×k2_Y, T^n + 0.5×Δt×k2_T)
k3_T = g(Y^n + 0.5×Δt×k2_Y, T^n + 0.5×Δt×k2_T)
```

**Stage 4:**
```
k4_Y = f(Y^n + Δt×k3_Y, T^n + Δt×k3_T)
k4_T = g(Y^n + Δt×k3_Y, T^n + Δt×k3_T)
```

**Update:**
```
Y^(n+1) = Y^n + (Δt/6) × (k1_Y + 2×k2_Y + 2×k3_Y + k4_Y)
T^(n+1) = T^n + (Δt/6) × (k1_T + 2×k2_T + 2×k3_T + k4_T)
```

**Advantages:**
- Fourth-order accuracy: O(Δt⁴)
- Much more accurate than Euler for same Δt
- Better stability properties
- Can use larger time steps

**Disadvantages:**
- 4× more function evaluations per step
- More complex implementation

**Computational cost comparison:**
- For same accuracy, RK4 typically allows 5-10× larger Δt
- Net result: RK4 is usually more efficient overall

## Ignition Delay Definition

Ignition delay time (τ_ign) is commonly defined as the time when:

1. **Temperature rise criterion:**
   ```
   T(τ_ign) - T(0) = ΔT_threshold  (typically 400-500 K)
   ```

2. **Maximum temperature gradient:**
   ```
   dT/dt|_(t=τ_ign) = max(dT/dt)
   ```

3. **Maximum OH concentration:**
   ```
   [OH]|_(t=τ_ign) = max([OH])
   ```

Our implementation uses criterion #1 (temperature rise).

## Numerical Considerations

### Time Step Selection

For chemical kinetics, the system is typically **stiff** (vastly different time scales).

**Guideline for explicit methods:**
```
Δt ≈ 10⁻⁷ to 10⁻⁸ s  (for hydrogen combustion)
Δt ≈ 10⁻⁸ to 10⁻⁹ s  (for hydrocarbon combustion)
```

### Mass Conservation

Due to numerical error, mass fractions may not sum exactly to 1. We enforce:
```python
Y = Y / Y.sum()  # Normalize after each step
```

### Non-negativity

Mass fractions must remain non-negative:
```python
Y = np.maximum(Y, 0.0)  # Clip negative values
```

## Example Calculation: H2-Air at 1300 K

### Initial Conditions
- **Fuel:** H2
- **T₀:** 1300 K
- **P₀:** 101,325 Pa (1 atm)
- **Composition:** Stoichiometric (φ = 1.0)
  - H2 + 0.5(O2 + 3.76N2)
  - Mole fractions: H2:0.0950, O2:0.0475, N2:0.8575

### Key Species Involved

**Major species:**
- Reactants: H2, O2
- Products: H2O
- Inerts: N2

**Important radicals:**
- H, O, OH (chain carriers)
- HO2 (chain termination)

### Critical Reaction Pathways

**Chain initiation:**
```
H2 + O2 → 2OH              (slow at low T)
```

**Chain branching:**
```
H + O2 → OH + O            (explosive branching)
O + H2 → OH + H
OH + H2 → H2O + H
```

**Chain termination:**
```
H + O2 + M → HO2 + M       (important at high pressure)
```

### Expected Results

**For T = 1300 K, P = 1 atm:**
- Ignition delay: ~100-200 μs
- Induction period: temperature remains ~constant
- Ignition: rapid temperature rise to ~2500 K
- Consumption of H2 and O2
- Formation of H2O

### Physical Interpretation

1. **Induction period (0 < t < τ_ign):**
   - Slow radical buildup
   - T ≈ T₀ (small heat release)
   - Chain initiation dominates

2. **Ignition (t ≈ τ_ign):**
   - Rapid radical explosion
   - dT/dt >> 0 (large heat release)
   - Chain branching dominates

3. **Post-ignition (t > τ_ign):**
   - Temperature approaches equilibrium
   - Fuel consumption completes
   - Approach chemical equilibrium

## Validation

Results can be validated against:
1. **Cantera's Reactor models** (as a reference)
2. **Shock tube experiments**
3. **Literature correlations** (e.g., Petersen et al. for H2)

## Extensions

### Different Fuels
Simply change mechanism file:
- **Hydrogen:** h2o2.yaml
- **Methane:** gri30.yaml or mechanism with C1 chemistry
- **General hydrocarbons:** mechanisms like USC-Mech-II, AramcoMech

### Different Conditions
- **Temperature:** 1000-2000 K (typical for ignition studies)
- **Pressure:** 1-100 atm
- **Equivalence ratio:** 0.5-2.0 (lean to rich)

### Advanced Features to Add
1. **Adaptive time stepping** (adjust Δt based on local error)
2. **Implicit methods** (for very stiff systems)
3. **Sensitivity analysis** (∂τ_ign/∂k_i for each reaction i)
4. **Uncertainty quantification** (effect of rate constant uncertainties)

## References

1. Turns, S. R. (2011). *An Introduction to Combustion: Concepts and Applications*
2. Law, C. K. (2006). *Combustion Physics*
3. Goodwin, D. G., et al. (2021). *Cantera: An Object-oriented Software Toolkit for Chemical Kinetics*
4. Petersen, E. L., et al. (2007). "Methane/propane oxidation at high pressures," *Proc. Combust. Inst.*, 31(1), 447-454.
