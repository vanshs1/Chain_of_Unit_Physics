"""
Ignition Delay Calculator using Explicit Integration
Uses Cantera only for gas properties, thermodynamics, and reaction rates.
Manually integrates the governing equations using RK4 method.
"""

import numpy as np
import cantera as ct
import matplotlib.pyplot as plt
from typing import Tuple, Dict


class IgnitionDelayCalculator:
    """
    Calculator for ignition delay using explicit integration schemes.
    Does NOT use Cantera's reactor network - only gas properties.
    """
    
    def __init__(self, mechanism: str = 'h2o2.yaml'):
        """
        Initialize the calculator with a reaction mechanism.
        
        Parameters:
        -----------
        mechanism : str
            Cantera mechanism file (default: hydrogen-oxygen mechanism)
        """
        self.mechanism = mechanism
        self.gas = None
        
    def setup_gas(self, fuel: str, temperature: float, pressure: float, 
                  equivalence_ratio: float = 1.0, oxidizer: str = 'O2:1.0, N2:3.76'):
        """
        Setup the gas mixture for simulation.
        
        Parameters:
        -----------
        fuel : str
            Fuel composition string (e.g., 'H2:1.0')
        temperature : float
            Initial temperature in Kelvin
        pressure : float
            Initial pressure in Pascal
        equivalence_ratio : float
            Equivalence ratio (phi), default is 1.0 (stoichiometric)
        oxidizer : str
            Oxidizer composition string
        """
        self.gas = ct.Solution(self.mechanism)
        
        # Set equivalence ratio
        self.gas.set_equivalence_ratio(equivalence_ratio, fuel, oxidizer)
        
        # Set initial state
        self.gas.TP = temperature, pressure
        
        print(f"Initial Conditions:")
        print(f"  Temperature: {temperature} K")
        print(f"  Pressure: {pressure} Pa")
        print(f"  Equivalence Ratio: {equivalence_ratio}")
        print(f"  Mixture: {self.gas.mole_fraction_dict()}")
        print(f"  Number of species: {self.gas.n_species}")
        print(f"  Number of reactions: {self.gas.n_reactions}")
        
    def get_derivatives_const_volume(self, Y: np.ndarray, T: float, 
                                     rho: float) -> Tuple[np.ndarray, float]:
        """
        Calculate time derivatives for constant volume process.
        
        dY_k/dt = omega_k * W_k / rho
        dT/dt = -sum(h_k * omega_k * W_k) / (rho * cp)
        
        Parameters:
        -----------
        Y : np.ndarray
            Mass fractions array
        T : float
            Temperature in Kelvin
        rho : float
            Density in kg/m^3
            
        Returns:
        --------
        dYdt : np.ndarray
            Time derivatives of mass fractions
        dTdt : float
            Time derivative of temperature
        """
        # Set the gas state
        self.gas.TDY = T, rho, Y
        
        # Get production rates (kmol/m^3/s)
        omega = self.gas.net_production_rates
        
        # Get molecular weights (kg/kmol)
        W = self.gas.molecular_weights
        
        # Calculate mass fraction derivatives
        dYdt = omega * W / rho
        
        # Get specific enthalpies (J/kg)
        h = self.gas.partial_molar_enthalpies / W
        
        # Get specific heat at constant pressure (J/kg/K)
        cp = self.gas.cp_mass
        
        # Calculate temperature derivative
        dTdt = -np.dot(h, omega * W) / (rho * cp)
        
        return dYdt, dTdt
    
    def rk4_step(self, Y: np.ndarray, T: float, rho: float, 
                 dt: float) -> Tuple[np.ndarray, float]:
        """
        Perform one RK4 integration step for constant volume process.
        
        Parameters:
        -----------
        Y : np.ndarray
            Current mass fractions
        T : float
            Current temperature
        rho : float
            Density (constant for constant volume)
        dt : float
            Time step size
            
        Returns:
        --------
        Y_new : np.ndarray
            Updated mass fractions
        T_new : float
            Updated temperature
        """
        # RK4 coefficients
        # k1
        dYdt1, dTdt1 = self.get_derivatives_const_volume(Y, T, rho)
        
        # k2
        Y2 = Y + 0.5 * dt * dYdt1
        T2 = T + 0.5 * dt * dTdt1
        dYdt2, dTdt2 = self.get_derivatives_const_volume(Y2, T2, rho)
        
        # k3
        Y3 = Y + 0.5 * dt * dYdt2
        T3 = T + 0.5 * dt * dTdt2
        dYdt3, dTdt3 = self.get_derivatives_const_volume(Y3, T3, rho)
        
        # k4
        Y4 = Y + dt * dYdt3
        T4 = T + dt * dTdt3
        dYdt4, dTdt4 = self.get_derivatives_const_volume(Y4, T4, rho)
        
        # Combine
        Y_new = Y + (dt / 6.0) * (dYdt1 + 2*dYdt2 + 2*dYdt3 + dYdt4)
        T_new = T + (dt / 6.0) * (dTdt1 + 2*dTdt2 + 2*dTdt3 + dTdt4)
        
        # Ensure mass fractions remain physical
        Y_new = np.maximum(Y_new, 0.0)
        Y_new = Y_new / Y_new.sum()  # Normalize
        
        return Y_new, T_new
    
    def euler_step(self, Y: np.ndarray, T: float, rho: float, 
                   dt: float) -> Tuple[np.ndarray, float]:
        """
        Perform one Euler integration step for constant volume process.
        
        Parameters:
        -----------
        Y : np.ndarray
            Current mass fractions
        T : float
            Current temperature
        rho : float
            Density (constant for constant volume)
        dt : float
            Time step size
            
        Returns:
        --------
        Y_new : np.ndarray
            Updated mass fractions
        T_new : float
            Updated temperature
        """
        dYdt, dTdt = self.get_derivatives_const_volume(Y, T, rho)
        
        Y_new = Y + dt * dYdt
        T_new = T + dt * dTdt
        
        # Ensure mass fractions remain physical
        Y_new = np.maximum(Y_new, 0.0)
        Y_new = Y_new / Y_new.sum()  # Normalize
        
        return Y_new, T_new
    
    def calculate_ignition_delay(self, max_time: float = 0.01, dt: float = 1e-7,
                                method: str = 'rk4', T_threshold: float = 400.0) -> Dict:
        """
        Calculate ignition delay time using explicit integration.
        
        Parameters:
        -----------
        max_time : float
            Maximum simulation time in seconds
        dt : float
            Initial time step size in seconds
        method : str
            Integration method: 'rk4' or 'euler'
        T_threshold : float
            Temperature rise threshold for ignition detection (K)
            
        Returns:
        --------
        results : dict
            Dictionary containing time history, temperature, species, and ignition delay
        """
        if self.gas is None:
            raise ValueError("Gas not setup. Call setup_gas() first.")
        
        # Initial conditions
        T0 = self.gas.T
        rho = self.gas.density  # Constant for constant volume
        Y = self.gas.Y.copy()
        T = T0
        
        # Storage arrays
        times = [0.0]
        temperatures = [T]
        mass_fractions = [Y.copy()]
        
        # Integration
        t = 0.0
        ignition_delay = None
        
        print(f"\nStarting integration using {method.upper()} method...")
        print(f"Time step: {dt} s")
        
        step_count = 0
        while t < max_time:
            # Perform integration step
            if method.lower() == 'rk4':
                Y, T = self.rk4_step(Y, T, rho, dt)
            elif method.lower() == 'euler':
                Y, T = self.euler_step(Y, T, rho, dt)
            else:
                raise ValueError(f"Unknown method: {method}")
            
            t += dt
            step_count += 1
            
            # Store data
            times.append(t)
            temperatures.append(T)
            mass_fractions.append(Y.copy())
            
            # Check for ignition (temperature rise criterion)
            if ignition_delay is None and (T - T0) > T_threshold:
                ignition_delay = t
                print(f"Ignition detected at t = {ignition_delay*1e6:.2f} μs")
                print(f"Temperature rise: {T - T0:.2f} K")
            
            # Progress update
            if step_count % 10000 == 0:
                print(f"  t = {t*1e6:.2f} μs, T = {T:.2f} K, ΔT = {T-T0:.2f} K")
            
            # Adaptive time stepping (optional safety check)
            if T > 5000:  # Very high temperature - might need smaller dt
                print("Warning: Very high temperature reached. Consider smaller time step.")
                break
        
        # Convert to numpy arrays
        times = np.array(times)
        temperatures = np.array(temperatures)
        mass_fractions = np.array(mass_fractions)
        
        results = {
            'time': times,
            'temperature': temperatures,
            'mass_fractions': mass_fractions,
            'species_names': self.gas.species_names,
            'ignition_delay': ignition_delay,
            'initial_temperature': T0,
            'method': method
        }
        
        print(f"\nSimulation complete!")
        print(f"Total steps: {step_count}")
        print(f"Final time: {t*1e6:.2f} μs")
        print(f"Final temperature: {temperatures[-1]:.2f} K")
        if ignition_delay:
            print(f"Ignition delay: {ignition_delay*1e6:.2f} μs")
        else:
            print("Ignition not detected within simulation time.")
        
        return results
    
    def plot_results(self, results: Dict, species_to_plot: list = None):
        """
        Plot temperature and species profiles.
        
        Parameters:
        -----------
        results : dict
            Results dictionary from calculate_ignition_delay
        species_to_plot : list
            List of species names to plot (default: major species)
        """
        times_us = results['time'] * 1e6  # Convert to microseconds
        
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))
        
        # Temperature plot
        ax1.plot(times_us, results['temperature'], 'r-', linewidth=2)
        ax1.set_xlabel('Time (μs)')
        ax1.set_ylabel('Temperature (K)')
        ax1.set_title(f'Ignition Delay Calculation ({results["method"].upper()} method)')
        ax1.grid(True, alpha=0.3)
        
        # Mark ignition delay
        if results['ignition_delay']:
            ax1.axvline(results['ignition_delay']*1e6, color='k', 
                       linestyle='--', label=f'Ignition: {results["ignition_delay"]*1e6:.2f} μs')
            ax1.legend()
        
        # Species plot
        if species_to_plot is None:
            # Default to major species
            species_to_plot = ['H2', 'O2', 'H2O', 'OH', 'H', 'O']
            # Filter to only existing species
            species_to_plot = [s for s in species_to_plot if s in results['species_names']]
        
        for species in species_to_plot:
            if species in results['species_names']:
                idx = results['species_names'].index(species)
                ax2.plot(times_us, results['mass_fractions'][:, idx], 
                        label=species, linewidth=2)
        
        ax2.set_xlabel('Time (μs)')
        ax2.set_ylabel('Mass Fraction')
        ax2.set_title('Species Evolution')
        ax2.legend()
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig('./ignition_delay_results.png', dpi=300, bbox_inches='tight')
        print(f"\nPlot saved to outputs directory")
        
        return fig


def main():
    """
    Example usage: H2-air ignition delay calculation
    """
    print("="*60)
    print("IGNITION DELAY CALCULATOR")
    print("Using Explicit Integration (No Cantera Reactors)")
    print("="*60)
    
    # Create calculator
    calc = IgnitionDelayCalculator(mechanism='h2o2.yaml')
    
    # Setup initial conditions - H2 at 1300K, 1 atm, stoichiometric
    calc.setup_gas(
        fuel='H2:1.0',
        temperature=1300.0,  # K
        pressure=101325.0,   # Pa (1 atm)
        equivalence_ratio=1.0,
        oxidizer='O2:1.0, N2:3.76'
    )
    
    # Calculate ignition delay using RK4
    results = calc.calculate_ignition_delay(
        max_time=0.002,      # 2 ms
        dt=1e-9,             # 0.1 μs time step
        method='rk4',
        T_threshold=400.0    # 400K temperature rise for ignition detection
    )
    
    # Plot results
    calc.plot_results(results)
    
    print("\n" + "="*60)
    print("Analysis Complete!")
    print("="*60)


if __name__ == "__main__":
    main()
