import numpy as np
import matplotlib.pyplot as plt

# ==================== PARAMETER SETTINGS ====================
class JoukowskiParams:
    """Parameters for Joukowski airfoil analysis"""
    def __init__(self):
        # Geometric parameters
        self.c = 1.0         # Joukowski parameter (adjusted for correct chord length)
        self.b = 0.1          # Circle center offset (controls thickness)
        self.R = self.c + self.b  # Circle radius (let circle pass through ζ=c)
        
        # Flow parameters
        self.U_inf = 1.0      # Freestream velocity
        self.alpha_deg = 5.0  # Angle of attack (degree)
        self.alpha = np.deg2rad(self.alpha_deg)
        
        # Calculate circulation satisfying Kutta condition (theoretical formula)
        self.Gamma = 4 * np.pi * self.R * self.U_inf * np.sin(self.alpha + np.arcsin(self.b/self.R))
        
        # Plotting parameters
        self.figure_dpi = 120
        
    def print_parameters(self):
        """Print current parameter values"""
        print(f"=== Joukowski Airfoil Parameters ===")
        print(f"Joukowski parameter c     = {self.c:.3f}")
        print(f"Circle offset b           = {self.b:.3f}")
        print(f"Circle radius R           = {self.R:.3f}")
        print(f"Freestream velocity U∞    = {self.U_inf:.3f}")
        print(f"Angle of attack α         = {self.alpha_deg:.1f}°")
        print(f"Circulation Gamma         = {self.Gamma:.4f}")
        print(f"=====================================")

# ==================== COMPUTATION FUNCTIONS ====================
class JoukowskiCalculations:
    """Core calculation functions for Joukowski airfoil analysis"""
    
    def __init__(self, params):
        self.params = params
    
    def joukowski_transform(self, zeta):
        """Joukowski transform function: z = ζ + c²/ζ"""
        return zeta + self.params.c**2 / zeta
    
    def inverse_joukowski_transform(self, z):
        """Inverse Joukowski transform function"""
        w = z / 2
        discriminant = w**2 - (self.params.c/2)**2
        sqrt_term = np.sqrt(discriminant + 0j)  # Handle complex sqrt
        zeta1 = w + sqrt_term
        zeta2 = w - sqrt_term
        # Choose the branch with larger magnitude (exterior to circle)
        mask = np.abs(zeta1) >= np.abs(zeta2)
        return np.where(mask, zeta1, zeta2)
    
    def complex_potential(self, zeta):
        """Complex potential w(ζ) in ζ plane"""
        return (self.params.U_inf * np.exp(-1j*self.params.alpha) * zeta + 
                self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta) + 
                1j * self.params.Gamma / (2*np.pi) * np.log(zeta))
    
    def complex_velocity_zeta(self, zeta):
        """Complex velocity dw/dζ in ζ plane"""
        return (self.params.U_inf * np.exp(-1j*self.params.alpha) - 
                self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta**2) + 
                1j * self.params.Gamma / (2*np.pi*zeta))
    
    def complex_velocity_z(self, zeta):
        """Complex velocity dw/dz = (dw/dζ) / (dz/dζ) in z plane"""
        dw_dzeta = self.complex_velocity_zeta(zeta)
        dz_dzeta = 1 - self.params.c**2 / zeta**2
        # Avoid division by zero
        mask = np.abs(dz_dzeta) < 1e-12
        dz_dzeta = np.where(mask, 1e-12, dz_dzeta)
        return dw_dzeta / dz_dzeta
    
    def generate_airfoil_contour(self, n_points=400):
        """Generate airfoil contour points"""
        theta = np.linspace(0, 2*np.pi, n_points)
        zeta_circle = -self.params.b + self.params.R * np.exp(1j*theta)
        z_airfoil = self.joukowski_transform(zeta_circle)
        return theta, zeta_circle, z_airfoil
    
    def calculate_surface_properties(self, theta, zeta_circle, z_airfoil):
        """Calculate surface velocity and pressure coefficient"""
        V_mag = np.zeros(len(theta))
        Cp = np.zeros(len(theta))
        
        for i in range(len(theta)):
            zeta = zeta_circle[i]
            
            # Calculate complex velocity at this point using the analytical method
            V_complex = self.complex_velocity_zeta(zeta)
            
            # Transform velocity to z plane
            dz_dzeta = 1 - self.params.c**2 / zeta**2
            
            # Avoid division by very small numbers
            if np.abs(dz_dzeta) < 1e-8:
                dz_dzeta = np.sign(dz_dzeta.real) * 1e-8 if dz_dzeta.real != 0 else 1e-8
            
            V_z_complex = V_complex / dz_dzeta
            V_mag[i] = np.abs(V_z_complex)
            
            # Clamp velocity to avoid extreme Cp values
            V_ratio = V_mag[i] / self.params.U_inf
            V_ratio = np.clip(V_ratio, 0.1, 5.0)  # Prevent extreme values
            
            Cp[i] = 1 - V_ratio**2
        
        return V_mag, Cp
    
    def calculate_lift_coefficients(self, z_airfoil, Cp):
        """Calculate lift coefficients using different methods"""
        # Extract real airfoil coordinates
        x_airfoil = np.real(z_airfoil)
        y_airfoil = np.imag(z_airfoil)
        
        # Theoretical value from thin airfoil theory
        CL_theory = 2 * np.pi * (self.params.alpha + np.arcsin(self.params.b/self.params.R))
        
        # ==================== Correct chord length calculation ====================
        chord = max(x_airfoil) - min(x_airfoil)
        
        # Kutta-Joukowski theorem
        CL_kutta_joukowski = 2 * self.params.Gamma / (self.params.U_inf * chord)
        
        # ==================== Correct pressure integration lift ====================
        # Close the airfoil contour
        x_a = np.append(x_airfoil, x_airfoil[0])
        y_a = np.append(y_airfoil, y_airfoil[0])
        Cp_a = np.append(Cp, Cp[0])
        
        # Calculate surface elements
        dx = np.diff(x_a)
        dy = np.diff(y_a)
        ds = np.sqrt(dx**2 + dy**2)
        
        # Outward normal vectors (pointing into the flow field)
        nx = dy
        ny = -dx
        norm = np.sqrt(nx**2 + ny**2 + 1e-12)
        nx /= norm
        ny /= norm
        
        # Lift direction (perpendicular to freestream)
        nx_lift = -np.sin(self.params.alpha)
        ny_lift = np.cos(self.params.alpha)
        
        # Clip extreme Cp values to avoid numerical issues
        Cp_clipped = np.clip(Cp_a[:-1], -20, 20)
        
        # Check for valid values
        valid_mask = np.isfinite(Cp_clipped) & np.isfinite(nx) & np.isfinite(ny) & np.isfinite(ds)
        
        if np.any(valid_mask):
            # Pressure integration 
            # The force coefficient per unit length is: dCL = -Cp * n_lift * (ds/chord)
            # where n_lift is the component of surface normal in lift direction
            n_lift = nx[valid_mask] * nx_lift + ny[valid_mask] * ny_lift
            dCL = -Cp_clipped[valid_mask] * n_lift * (ds[valid_mask] / chord)
            CL_pressure = np.sum(dCL)
        else:
            CL_pressure = np.nan
        
        return {
            'theory': CL_theory,
            'kutta_joukowski': CL_kutta_joukowski,
            'pressure': CL_pressure,
            'chord': chord
        }

# ==================== PLOTTING FUNCTIONS ====================
class JoukowskiPlotter:
    """Plotting functions for Joukowski airfoil analysis"""
    
    def __init__(self, params, calculations):
        self.params = params
        self.calc = calculations
        plt.rcParams['figure.dpi'] = self.params.figure_dpi
    
    def create_figure_layout(self):
        """Create the main figure with subplots"""
        fig = plt.figure(figsize=(24, 15))
        
        # Create subplots for different visualizations
        axes = {
            'zeta_streamlines': plt.subplot(2, 3, 1),
            'z_streamlines': plt.subplot(2, 3, 2),
            'potential_stream': plt.subplot(2, 3, 3),
            'pressure_coeff': plt.subplot(2, 3, 4),
            'cp_polar': plt.subplot(2, 3, 5),
            'velocity_magnitude': plt.subplot(2, 3, 6)
        }
        
        return fig, axes
    
    def plot_zeta_plane_streamlines(self, ax):
        """Plot streamlines in ζ plane (circle plane)"""
        # Create grid in ζ plane
        x_zeta = np.linspace(-2.5, 1.5, 14)
        y_zeta = np.linspace(-1.8, 1.8, 20)
        X_zeta, Y_zeta = np.meshgrid(x_zeta, y_zeta)
        zeta_grid = X_zeta + 1j*Y_zeta
        
        # Calculate velocity in ζ plane
        vel_zeta = self.calc.complex_velocity_zeta(zeta_grid)
        u_zeta = np.real(vel_zeta)
        v_zeta = np.imag(vel_zeta)
        
        # Plot streamlines
        ax.streamplot(X_zeta, Y_zeta, u_zeta, v_zeta,
                     density=2, linewidth=1, arrowsize=1, color='C0')
        
        # Draw the original circle
        circle_theta = np.linspace(0, 2*np.pi, 100)
        circle_x = -self.params.b + self.params.R * np.cos(circle_theta)
        circle_y = self.params.R * np.sin(circle_theta)
        ax.plot(circle_x, circle_y, 'k-', lw=3, label='Original Circle')
        
        # Set plot properties
        ax.set_xlim(-2.5, 1.5)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect('equal')
        ax.set_title(f'ζ Plane (Circle) Streamlines\nα = {self.params.alpha_deg}°', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
        
        return X_zeta, Y_zeta, zeta_grid
    
    def plot_z_plane_streamlines(self, ax, x_airfoil, y_airfoil):
        """Plot streamlines in z plane (physical plane)"""
        # Create regular grid in physical plane
        x_phys_grid = np.linspace(-2.2, 1.5, 25)
        y_phys_grid = np.linspace(-1.2, 1.2, 18)
        X_phys, Y_phys = np.meshgrid(x_phys_grid, y_phys_grid)
        Z_phys = X_phys + 1j*Y_phys
        
        # Calculate corresponding ζ points
        zeta_phys = self.calc.inverse_joukowski_transform(Z_phys)
        
        # Remove points too close to airfoil
        min_distance = 0.08
        airfoil_complex = x_airfoil + 1j*y_airfoil
        distance_to_airfoil = np.min([np.abs(Z_phys - af_point) for af_point in airfoil_complex[::10]], axis=0)
        valid_mask = distance_to_airfoil > min_distance
        
        # Calculate velocity in physical plane
        vel_z_phys = self.calc.complex_velocity_z(zeta_phys)
        u_phys = np.real(vel_z_phys)
        v_phys = np.imag(vel_z_phys)
        
        # Mask out invalid regions
        u_phys = np.where(valid_mask, u_phys, 0)
        v_phys = np.where(valid_mask, v_phys, 0)
        
        # Plot streamlines
        ax.streamplot(X_phys, Y_phys, u_phys, v_phys,
                     density=2.0, linewidth=1, arrowsize=1, color='C1')
        ax.plot(x_airfoil, y_airfoil, 'k-', lw=3, label='Joukowski Airfoil')
        
        # Set plot properties
        ax.set_xlim(-2.2, 1.5)
        ax.set_ylim(-1.2, 1.2)
        ax.set_aspect('equal')
        ax.set_title(f'z Plane (Physical) Streamlines\nα = {self.params.alpha_deg}°', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
        
        return X_phys, Y_phys, u_phys, v_phys, valid_mask
    
    def plot_potential_stream_contours(self, ax, X_zeta, Y_zeta, zeta_grid):
        """Plot potential and stream function contours"""
        # Calculate complex potential and stream function in ζ plane
        W_zeta = self.calc.complex_potential(zeta_grid)
        phi_zeta = np.real(W_zeta)  # Velocity potential
        psi_zeta = np.imag(W_zeta)  # Stream function
        
        # Contour levels
        phi_levels = np.linspace(np.min(phi_zeta), np.max(phi_zeta), 15)
        psi_levels = np.linspace(np.min(psi_zeta), np.max(psi_zeta), 20)
        
        # Plot contours
        ax.contour(X_zeta, Y_zeta, phi_zeta, levels=phi_levels, colors='red', alpha=0.6, linewidths=1)
        ax.contour(X_zeta, Y_zeta, psi_zeta, levels=psi_levels, colors='blue', alpha=0.6, linewidths=1)
        
        # Draw circle
        circle_theta = np.linspace(0, 2*np.pi, 100)
        circle_x = -self.params.b + self.params.R * np.cos(circle_theta)
        circle_y = self.params.R * np.sin(circle_theta)
        ax.plot(circle_x, circle_y, 'k-', lw=3)
        
        # Set plot properties
        ax.set_xlim(-2.5, 1.5)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect('equal')
        ax.set_title('Potential (red) & Stream (blue) Lines\nin ζ Plane', fontsize=10)
        ax.grid(True, alpha=0.3)
    
    def plot_pressure_distribution(self, ax, x_airfoil, y_airfoil, Cp):
        """Plot pressure coefficient distribution"""
        chord_pos = np.arctan2(y_airfoil, x_airfoil)
        idx = np.argsort(chord_pos)
        
        ax.plot(x_airfoil[idx], -Cp[idx], 'b-', lw=2, label='Calculated')
        ax.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation')
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.5)
        
        ax.set_xlabel('x/c')
        ax.set_ylabel('-Cp')
        ax.set_title('Pressure Coefficient Distribution', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
    
    def plot_cp_polar(self, ax, theta, Cp):
        """Plot Cp polar plot"""
        ax.plot(theta*180/np.pi, -Cp, 'r-', lw=2)
        ax.set_xlabel('Angle on circle θ (deg)')
        ax.set_ylabel('-Cp')
        ax.set_title('Cp vs θ on original circle', fontsize=10)
        ax.grid(True, alpha=0.3)
    
    def plot_velocity_magnitude(self, ax, X_phys, Y_phys, u_phys, v_phys, valid_mask, x_airfoil, y_airfoil):
        """Plot velocity magnitude in physical plane"""
        # Calculate velocity magnitude
        vel_mag_phys = np.sqrt(u_phys**2 + v_phys**2)
        vel_mag_clipped = np.clip(vel_mag_phys, 0, 3*self.params.U_inf)
        vel_mag_clipped = np.where(valid_mask, vel_mag_clipped, np.nan)
        
        # Plot contours
        contour_levels = np.linspace(0, 2.5*self.params.U_inf, 20)
        cs = ax.contourf(X_phys, Y_phys, vel_mag_clipped, levels=contour_levels, 
                        cmap='viridis', alpha=0.8)
        
        # Add colorbar
        cbar = plt.colorbar(cs, ax=ax, label='|V|/U∞', shrink=0.8)
        cbar.ax.tick_params(labelsize=8)
        
        # Plot airfoil
        ax.plot(x_airfoil, y_airfoil, 'k-', lw=2)
        
        # Set plot properties
        ax.set_xlim(-2.2, 1.5)
        ax.set_ylim(-1.2, 1.2)
        ax.set_aspect('equal')
        ax.set_title('Velocity Magnitude in Physical Plane', fontsize=10)
        ax.grid(True, alpha=0.3)
    
    def finalize_plot(self):
        """Apply final layout adjustments and show plot"""
        plt.tight_layout(pad=2.0, h_pad=3.0, w_pad=2.0)
        plt.subplots_adjust(hspace=0.3, wspace=0.25)
        plt.show()

# ==================== MAIN EXECUTION ====================
def main():
    """Main execution function"""
    # Initialize parameters
    params = JoukowskiParams()
    params.print_parameters()
    
    # Initialize calculations
    calc = JoukowskiCalculations(params)
    
    # Generate airfoil contour and calculate surface properties
    theta, zeta_circle, z_airfoil = calc.generate_airfoil_contour()
    x_airfoil = np.real(z_airfoil)
    y_airfoil = np.imag(z_airfoil)
    V_mag, Cp = calc.calculate_surface_properties(theta, zeta_circle, z_airfoil)
    
    # Calculate lift coefficients
    lift_results = calc.calculate_lift_coefficients(z_airfoil, Cp)
    
    # Initialize plotter and create plots
    plotter = JoukowskiPlotter(params, calc)
    fig, axes = plotter.create_figure_layout()
    
    # Create individual plots
    X_zeta, Y_zeta, zeta_grid = plotter.plot_zeta_plane_streamlines(axes['zeta_streamlines'])
    X_phys, Y_phys, u_phys, v_phys, valid_mask = plotter.plot_z_plane_streamlines(axes['z_streamlines'], x_airfoil, y_airfoil)
    plotter.plot_potential_stream_contours(axes['potential_stream'], X_zeta, Y_zeta, zeta_grid)
    plotter.plot_pressure_distribution(axes['pressure_coeff'], x_airfoil, y_airfoil, Cp)
    plotter.plot_cp_polar(axes['cp_polar'], theta, Cp)
    plotter.plot_velocity_magnitude(axes['velocity_magnitude'], X_phys, Y_phys, u_phys, v_phys, valid_mask, x_airfoil, y_airfoil)
    
    # Finalize plot
    plotter.finalize_plot()
    
    # Print results
    print(f"\n=== Lift Coefficient Results ===")
    print(f"Gamma                        = {params.Gamma:.4f}")
    print(f"Chord length                 = {lift_results['chord']:.4f}")
    print(f"Theoretical CL               ≈ {lift_results['theory']:.4f}")
    print(f"CL from Kutta-Joukowski      = {lift_results['kutta_joukowski']:.4f}")
    print(f"CL from pressure integration = {lift_results['pressure']:.4f}")
    print(f"=====================================")

if __name__ == "__main__":
    main()