"""
Comparison of Integration Methods for Ignition Delay Calculation
Demonstrates Euler vs RK4 schemes
"""

import numpy as np
import matplotlib.pyplot as plt
from ignition_delay_calculator import IgnitionDelayCalculator


def compare_integration_methods():
    """
    Compare Euler and RK4 integration methods for the same conditions.
    """
    
    print("="*70)
    print("COMPARISON: EULER vs RK4 INTEGRATION METHODS")
    print("="*70)
    
    # Test conditions
    fuel = 'H2:1.0'
    T_init = 1300.0  # K
    P_init = 101325.0  # Pa
    phi = 1.0
    max_time = 0.002  # 2 ms
    
    results = {}
    
    # ========== RK4 Method ==========
    print("\n" + "="*70)
    print("1. RUNGE-KUTTA 4TH ORDER (RK4)")
    print("="*70)
    
    calc_rk4 = IgnitionDelayCalculator(mechanism='h2o2.yaml')
    calc_rk4.setup_gas(fuel, T_init, P_init, phi)
    
    results['rk4'] = calc_rk4.calculate_ignition_delay(
        max_time=max_time,
        dt=1e-7,
        method='rk4',
        T_threshold=400.0
    )
    
    # ========== Euler Method ==========
    print("\n" + "="*70)
    print("2. EXPLICIT EULER METHOD")
    print("="*70)
    
    calc_euler = IgnitionDelayCalculator(mechanism='h2o2.yaml')
    calc_euler.setup_gas(fuel, T_init, P_init, phi)
    
    results['euler'] = calc_euler.calculate_ignition_delay(
        max_time=max_time,
        dt=1e-7,
        method='euler',
        T_threshold=400.0
    )
    
    # ========== Comparison Plot ==========
    print("\n" + "="*70)
    print("GENERATING COMPARISON PLOTS")
    print("="*70)
    
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # Temperature comparison
    ax = axes[0, 0]
    ax.plot(results['rk4']['time']*1e6, results['rk4']['temperature'], 
            'r-', linewidth=2, label='RK4')
    ax.plot(results['euler']['time']*1e6, results['euler']['temperature'], 
            'b--', linewidth=2, label='Euler')
    ax.set_xlabel('Time (μs)')
    ax.set_ylabel('Temperature (K)')
    ax.set_title('Temperature Evolution')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Temperature difference
    ax = axes[0, 1]
    # Interpolate to common time grid for comparison
    time_common = results['rk4']['time']
    T_rk4 = results['rk4']['temperature']
    T_euler = np.interp(time_common, results['euler']['time'], 
                        results['euler']['temperature'])
    ax.plot(time_common*1e6, np.abs(T_rk4 - T_euler), 
            'g-', linewidth=2)
    ax.set_xlabel('Time (μs)')
    ax.set_ylabel('|T_RK4 - T_Euler| (K)')
    ax.set_title('Absolute Temperature Difference')
    ax.grid(True, alpha=0.3)
    ax.set_yscale('log')
    
    # H2 mass fraction
    ax = axes[1, 0]
    h2_idx_rk4 = results['rk4']['species_names'].index('H2')
    h2_idx_euler = results['euler']['species_names'].index('H2')
    ax.plot(results['rk4']['time']*1e6, 
            results['rk4']['mass_fractions'][:, h2_idx_rk4],
            'r-', linewidth=2, label='RK4')
    ax.plot(results['euler']['time']*1e6, 
            results['euler']['mass_fractions'][:, h2_idx_euler],
            'b--', linewidth=2, label='Euler')
    ax.set_xlabel('Time (μs)')
    ax.set_ylabel('H2 Mass Fraction')
    ax.set_title('H2 Consumption')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # H2O mass fraction
    ax = axes[1, 1]
    h2o_idx_rk4 = results['rk4']['species_names'].index('H2O')
    h2o_idx_euler = results['euler']['species_names'].index('H2O')
    ax.plot(results['rk4']['time']*1e6, 
            results['rk4']['mass_fractions'][:, h2o_idx_rk4],
            'r-', linewidth=2, label='RK4')
    ax.plot(results['euler']['time']*1e6, 
            results['euler']['mass_fractions'][:, h2o_idx_euler],
            'b--', linewidth=2, label='Euler')
    ax.set_xlabel('Time (μs)')
    ax.set_ylabel('H2O Mass Fraction')
    ax.set_title('H2O Production')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('/mnt/user-data/outputs/method_comparison.png', 
                dpi=300, bbox_inches='tight')
    print("Comparison plot saved!")
    
    # ========== Summary ==========
    print("\n" + "="*70)
    print("SUMMARY")
    print("="*70)
    print(f"\nInitial Conditions:")
    print(f"  Fuel: {fuel}")
    print(f"  Temperature: {T_init} K")
    print(f"  Pressure: {P_init} Pa")
    print(f"  Equivalence Ratio: {phi}")
    print(f"  Time Step: 1e-7 s (0.1 μs)")
    
    print(f"\nResults:")
    print(f"  {'Method':<15} {'Ignition Delay (μs)':<25} {'Final Temp (K)':<20}")
    print(f"  {'-'*60}")
    
    for method in ['rk4', 'euler']:
        ign_delay = results[method]['ignition_delay']
        final_temp = results[method]['temperature'][-1]
        ign_str = f"{ign_delay*1e6:.2f}" if ign_delay else "Not detected"
        print(f"  {method.upper():<15} {ign_str:<25} {final_temp:<20.2f}")
    
    if results['rk4']['ignition_delay'] and results['euler']['ignition_delay']:
        diff = abs(results['rk4']['ignition_delay'] - results['euler']['ignition_delay'])
        print(f"\n  Ignition delay difference: {diff*1e6:.2f} μs")
        print(f"  Relative difference: {diff/results['rk4']['ignition_delay']*100:.2f}%")
    
    print("\n" + "="*70)


def demonstrate_adaptive_timestep():
    """
    Demonstrate adaptive time stepping capability.
    """
    print("\n" + "="*70)
    print("DEMONSTRATION: ADAPTIVE TIME STEPPING CONCEPT")
    print("="*70)
    
    print("""
    While the current implementation uses fixed time steps, you can easily
    add adaptive time stepping by monitoring the rate of change:
    
    Pseudocode:
    -----------
    while t < max_time:
        # Calculate derivatives
        dYdt, dTdt = get_derivatives(Y, T, rho)
        
        # Estimate local error (simplified)
        max_change = max(abs(dYdt * dt))
        temp_change = abs(dTdt * dt)
        
        # Adjust time step
        if max_change > tolerance:
            dt = dt * 0.5  # Reduce time step
        elif max_change < tolerance/10:
            dt = dt * 1.5  # Increase time step (but cap at max_dt)
        
        # Perform integration step
        Y, T = rk4_step(Y, T, rho, dt)
        t += dt
    
    This would improve efficiency while maintaining accuracy!
    """)
    

if __name__ == "__main__":
    # Note: This script requires Cantera to be installed
    try:
        import cantera as ct
        compare_integration_methods()
        demonstrate_adaptive_timestep()
    except ImportError:
        print("="*70)
        print("ERROR: Cantera not installed")
        print("="*70)
        print("\nPlease install Cantera to run this comparison:")
        print("  pip install cantera")
        print("\nor with conda:")
        print("  conda install -c cantera cantera")
        print("\nThe code structure demonstrates:")
        print("  1. Explicit Euler integration")
        print("  2. RK4 integration")
        print("  3. Comparison between methods")
        print("  4. Only using Cantera for gas properties (not reactors)")
