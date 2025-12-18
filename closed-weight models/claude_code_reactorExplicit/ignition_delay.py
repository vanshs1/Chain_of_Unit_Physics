import cantera as ct
import numpy as np
import matplotlib.pyplot as plt

class ExplicitReactor:
    """
    Explicit constant volume reactor implementation using only Cantera gas properties.
    Integrates the governing equations using RK4 scheme.
    """

    def __init__(self, gas):
        """
        Initialize the reactor with a gas object.

        Args:
            gas: Cantera gas object with initial state
        """
        self.gas = gas
        self.n_species = gas.n_species
        self.Y0 = gas.Y.copy()  # Initial mass fractions
        self.T0 = gas.T  # Initial temperature
        self.rho = gas.density  # Density (constant for constant volume)
        self.V = 1.0  # Volume (arbitrary, cancels out)

    def get_derivatives(self, t, Y, T):
        """
        Calculate time derivatives of temperature and mass fractions.

        Args:
            t: current time
            Y: mass fractions array
            T: temperature

        Returns:
            dYdt: time derivatives of mass fractions
            dTdt: time derivative of temperature
        """
        # Set gas state
        self.gas.TDY = T, self.rho, Y

        # Get species production rates [kg/m^3/s]
        omega = self.gas.net_production_rates * self.gas.molecular_weights

        # Mass fraction derivatives
        dYdt = omega / self.rho

        # Energy equation: dT/dt = -sum(h_i * omega_i) / (rho * cv)
        h = self.gas.partial_molar_enthalpies  # [J/kmol]
        MW = self.gas.molecular_weights  # [kg/kmol]
        h_mass = h / MW  # [J/kg]

        cv = self.gas.cv_mass  # [J/kg/K]

        dTdt = -np.dot(h_mass, omega) / (self.rho * cv)

        return dYdt, dTdt

    def rk4_step(self, t, Y, T, dt):
        """
        Single RK4 integration step.

        Args:
            t: current time
            Y: current mass fractions
            T: current temperature
            dt: time step

        Returns:
            Y_new: updated mass fractions
            T_new: updated temperature
        """
        # Stage 1
        k1_Y, k1_T = self.get_derivatives(t, Y, T)

        # Stage 2
        Y2 = Y + 0.5 * dt * k1_Y
        T2 = T + 0.5 * dt * k1_T
        k2_Y, k2_T = self.get_derivatives(t + 0.5*dt, Y2, T2)

        # Stage 3
        Y3 = Y + 0.5 * dt * k2_Y
        T3 = T + 0.5 * dt * k2_T
        k3_Y, k3_T = self.get_derivatives(t + 0.5*dt, Y3, T3)

        # Stage 4
        Y4 = Y + dt * k3_Y
        T4 = T + dt * k3_T
        k4_Y, k4_T = self.get_derivatives(t + dt, Y4, T4)

        # Update
        Y_new = Y + (dt/6.0) * (k1_Y + 2*k2_Y + 2*k3_Y + k4_Y)
        T_new = T + (dt/6.0) * (k1_T + 2*k2_T + 2*k3_T + k4_T)

        return Y_new, T_new

    def integrate(self, t_end, dt=1e-7, save_interval=100):
        """
        Integrate the reactor equations from t=0 to t=t_end.

        Args:
            t_end: end time [s]
            dt: time step [s]
            save_interval: save every N steps

        Returns:
            time: array of time points
            temperature: array of temperatures
            mass_fractions: array of mass fractions
        """
        t = 0.0
        Y = self.Y0.copy()
        T = self.T0

        # Storage
        time_hist = [t]
        T_hist = [T]
        Y_hist = [Y.copy()]

        step = 0
        while t < t_end:
            # Adaptive time stepping based on temperature
            if T > 2000:
                dt_current = dt * 0.1
            elif T > 1500:
                dt_current = dt * 0.5
            else:
                dt_current = dt

            # Don't overshoot t_end
            if t + dt_current > t_end:
                dt_current = t_end - t

            # RK4 step
            Y, T = self.rk4_step(t, Y, T, dt_current)
            t += dt_current
            step += 1

            # Save data
            if step % save_interval == 0:
                time_hist.append(t)
                T_hist.append(T)
                Y_hist.append(Y.copy())

        return np.array(time_hist), np.array(T_hist), np.array(Y_hist)


def calculate_ignition_delay(time, temperature, T_threshold=400):
    """
    Calculate ignition delay as time when dT/dt is maximum or T increases by threshold.

    Args:
        time: time array
        temperature: temperature array
        T_threshold: temperature rise threshold for ignition [K]

    Returns:
        ignition_delay: time to ignition [s]
    """
    # Method 1: Maximum dT/dt
    dTdt = np.gradient(temperature, time)
    idx_max = np.argmax(dTdt)

    # Method 2: Temperature threshold
    T_initial = temperature[0]
    idx_threshold = np.where(temperature >= T_initial + T_threshold)[0]

    if len(idx_threshold) > 0:
        return time[idx_threshold[0]], time[idx_max]
    else:
        return time[idx_max], time[idx_max]


def main():
    """
    Calculate ignition delay for hydrogen at stoichiometric conditions.
    """
    # Initial conditions
    T_initial = 1300  # K
    P_initial = 101325  # Pa
    fuel = 'H2'
    oxidizer = 'O2:1.0, N2:3.76'  # Air
    phi = 1.0  # Stoichiometric

    # Create gas object
    gas = ct.Solution('gri30.yaml')

    # Set equivalence ratio
    gas.set_equivalence_ratio(phi, fuel, oxidizer)
    gas.TP = T_initial, P_initial

    print(f"Initial conditions:")
    print(f"  Temperature: {gas.T} K")
    print(f"  Pressure: {gas.P} Pa")
    print(f"  Density: {gas.density} kg/m³")
    print(f"  Composition: {gas.mole_fraction_dict()}")

    # Create reactor
    reactor = ExplicitReactor(gas)

    # Integrate
    print("\nIntegrating...")
    t_end = 0.001  # 1 ms
    time, temperature, mass_fractions = reactor.integrate(t_end, dt=1e-7, save_interval=100)

    # Calculate ignition delay
    tau_threshold, tau_max = calculate_ignition_delay(time, temperature)

    print(f"\nIgnition delay:")
    print(f"  By temperature rise: {tau_threshold*1e6:.2f} µs")
    print(f"  By max dT/dt: {tau_max*1e6:.2f} µs")

    # Plot results
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))

    # Temperature profile
    ax1.plot(time * 1e6, temperature, 'b-', linewidth=2)
    ax1.axvline(tau_max * 1e6, color='r', linestyle='--', label=f'Ignition delay = {tau_max*1e6:.2f} µs')
    ax1.set_xlabel('Time [µs]')
    ax1.set_ylabel('Temperature [K]')
    ax1.set_title('Temperature Evolution')
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    # dT/dt profile
    dTdt = np.gradient(temperature, time)
    ax2.plot(time * 1e6, dTdt, 'g-', linewidth=2)
    ax2.axvline(tau_max * 1e6, color='r', linestyle='--', label=f'Max dT/dt at {tau_max*1e6:.2f} µs')
    ax2.set_xlabel('Time [µs]')
    ax2.set_ylabel('dT/dt [K/s]')
    ax2.set_title('Temperature Rate of Change')
    ax2.grid(True, alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.savefig('ignition_delay.png', dpi=150)
    print("\nPlot saved as 'ignition_delay.png'")

    plt.show()


if __name__ == "__main__":
    main()
