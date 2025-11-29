import numpy as np
import matplotlib.pyplot as plt

# ==================== PARAMETER SETTINGS ====================
class JoukowskiCamberFlapParams:
    """Parameters for Joukowski airfoil with Camber and Flap analysis"""
    def __init__(self):
        # Geometric parameters
        self.c = 1.0         # Joukowski parameter (adjusted for correct chord length)
        self.b = 0.1         # Circle center offset (controls thickness)
        
        # NEW: Camber and Flap parameters
        self.h = 0.05 * self.c  # Camber height (positive for downward camber, creates positive lift)
        self.flap_angle_deg = 10.0  # Flap deflection angle in degrees
        self.flap_angle = np.deg2rad(self.flap_angle_deg)
        self.flap_chord_ratio = 0.25  # Flap chord as fraction of total chord
        
        self.R = self.c + self.b  # Circle radius (let circle pass through ζ=c)
        
        # Flow parameters
        self.U_inf = 1.0      # Freestream velocity
        self.alpha_deg = 5.0  # Angle of attack (degree)
        self.alpha = np.deg2rad(self.alpha_deg)
        
        # Calculate circulation satisfying Kutta condition with camber effect
        # Modified formula includes camber contribution
        self.Gamma = 4 * np.pi * self.R * self.U_inf * np.sin(
            self.alpha + np.arcsin(self.b/self.R) + np.arcsin(self.h/self.R)
        )
        
        # Flap parameters for geometric construction
        self.R_flap = 0.2 * self.R  # Flap circle radius
        self.flap_center_offset = 0.8  # Position of flap center relative to main airfoil
        
        # Plotting parameters
        self.figure_dpi = 120
        
    def print_parameters(self):
        """Print current parameter values"""
        print(f"=== Joukowski Airfoil with Camber + Flap Parameters ===")
        print(f"Joukowski parameter c     = {self.c:.3f}")
        print(f"Circle offset b           = {self.b:.3f}")
        print(f"Camber height h           = {self.h:.4f} ({self.h/self.c*100:.1f}% chord)")
        print(f"Flap deflection angle     = {self.flap_angle_deg:.1f}°")
        print(f"Flap chord ratio          = {self.flap_chord_ratio:.2f}")
        print(f"Circle radius R           = {self.R:.3f}")
        print(f"Freestream velocity U∞    = {self.U_inf:.3f}")
        print(f"Angle of attack α         = {self.alpha_deg:.1f}°")
        print(f"Circulation Gamma         = {self.Gamma:.4f}")
        print(f"========================================================")

# ==================== COMPUTATION FUNCTIONS ====================
class JoukowskiCamberFlapCalculations:
    """Core calculation functions for Joukowski airfoil with camber and flap analysis"""
    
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
        """Complex potential w(ζ) in ζ plane with camber and flap effects"""
        # Main airfoil circulation
        w_main = (self.params.U_inf * np.exp(-1j*self.params.alpha) * zeta + 
                  self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta) + 
                  1j * self.params.Gamma / (2*np.pi) * np.log(zeta))
        
        # Additional circulation from flap (simplified model)
        # The flap adds additional circulation proportional to its deflection
        flap_circulation = 2 * np.pi * self.params.R_flap * self.params.U_inf * np.sin(self.params.flap_angle)
        
        # Flap center position in zeta plane
        flap_center = -self.params.b + self.params.flap_center_offset * self.params.R
        
        # Add flap contribution
        w_flap = 1j * flap_circulation / (2*np.pi) * np.log(zeta - flap_center + 0j)
        
        return w_main + w_flap
    
    def complex_velocity_zeta(self, zeta):
        """Complex velocity dw/dζ in ζ plane with camber and flap effects"""
        # Main airfoil velocity
        v_main = (self.params.U_inf * np.exp(-1j*self.params.alpha) - 
                  self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta**2) + 
                  1j * self.params.Gamma / (2*np.pi*zeta))
        
        # Additional velocity from flap
        flap_circulation = 2 * np.pi * self.params.R_flap * self.params.U_inf * np.sin(self.params.flap_angle)
        flap_center = -self.params.b + self.params.flap_center_offset * self.params.R
        
        # Avoid division by zero
        denominator = zeta - flap_center
        mask = np.abs(denominator) < 1e-12
        denominator = np.where(mask, 1e-12, denominator)
        
        v_flap = 1j * flap_circulation / (2*np.pi*denominator)
        
        return v_main + v_flap
    
    def complex_velocity_z(self, zeta):
        """Complex velocity dw/dz = (dw/dζ) / (dz/dζ) in z plane"""
        dw_dzeta = self.complex_velocity_zeta(zeta)
        dz_dzeta = 1 - self.params.c**2 / zeta**2
        # Avoid division by zero
        mask = np.abs(dz_dzeta) < 1e-12
        dz_dzeta = np.where(mask, 1e-12, dz_dzeta)
        return dw_dzeta / dz_dzeta
    
    def generate_main_airfoil_contour(self, n_points=300):
        """Generate main airfoil contour points with camber"""
        theta = np.linspace(0, 2*np.pi, n_points)
        # Modified circle center to include camber effect
        # Negative h creates downward offset, which produces positive camber after transformation
        zeta_circle = -self.params.b - 1j*self.params.h + self.params.R * np.exp(1j*theta)
        z_airfoil = self.joukowski_transform(zeta_circle)
        return theta, zeta_circle, z_airfoil
    
    def generate_flap_contour(self, n_points=80):
        """Generate flap contour using a smaller transformed circle"""
        # Flap circle parameters
        theta_flap = np.linspace(0, 2*np.pi, n_points)
        
        # Flap center position (slightly behind main airfoil trailing edge)
        flap_center_zeta = -self.params.b + self.params.flap_center_offset * self.params.R + 1j*0.1*self.params.h
        
        # Create flap circle
        zeta_flap_circle = flap_center_zeta + self.params.R_flap * np.exp(1j*theta_flap)
        
        # Transform flap circle
        z_flap_base = self.joukowski_transform(zeta_flap_circle)
        
        # Apply rotation for flap deflection
        # Get flap hinge point (approximate trailing edge of main airfoil)
        main_te_x = np.max(np.real(self.generate_main_airfoil_contour()[2]))
        hinge_point = main_te_x + 1j*0.0
        
        # Rotate flap around hinge point
        z_flap_rotated = hinge_point + (z_flap_base - hinge_point) * np.exp(1j*self.params.flap_angle)
        
        return theta_flap, zeta_flap_circle, z_flap_rotated
    
    def generate_combined_airfoil_contour(self):
        """Generate combined airfoil + flap contour"""
        # Get main airfoil
        theta_main, zeta_main, z_main = self.generate_main_airfoil_contour()
        
        # Get flap
        theta_flap, zeta_flap, z_flap = self.generate_flap_contour()
        
        # Find connection points (approximate)
        main_te_idx = np.argmax(np.real(z_main))
        
        # Combine contours (simplified - in practice would need better blending)
        # For now, we'll keep them separate for analysis
        return {
            'main': {'theta': theta_main, 'zeta': zeta_main, 'z': z_main},
            'flap': {'theta': theta_flap, 'zeta': zeta_flap, 'z': z_flap}
        }
    
    def calculate_surface_properties_main(self, theta, zeta_circle, z_airfoil):
        """Calculate surface velocity and pressure coefficient for main airfoil"""
        V_mag = np.zeros(len(theta))
        Cp = np.zeros(len(theta))
        
        for i in range(len(theta)):
            zeta = zeta_circle[i]
            
            # Calculate complex velocity at this point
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
    
    def calculate_surface_properties_flap(self, theta_flap, zeta_flap, z_flap):
        """Calculate surface velocity and pressure coefficient for flap"""
        V_mag = np.zeros(len(theta_flap))
        Cp = np.zeros(len(theta_flap))
        
        for i in range(len(theta_flap)):
            zeta = zeta_flap[i]
            
            # Calculate complex velocity at this point
            V_complex = self.complex_velocity_zeta(zeta)
            
            # Transform velocity to z plane (modified for flap geometry)
            dz_dzeta = 1 - self.params.c**2 / zeta**2
            
            # Avoid division by very small numbers
            if np.abs(dz_dzeta) < 1e-8:
                dz_dzeta = np.sign(dz_dzeta.real) * 1e-8 if dz_dzeta.real != 0 else 1e-8
            
            V_z_complex = V_complex / dz_dzeta
            V_mag[i] = np.abs(V_z_complex)
            
            # Account for flap rotation in velocity calculation
            flap_rotation_factor = np.cos(self.params.flap_angle)
            V_mag[i] *= flap_rotation_factor
            
            # Clamp velocity to avoid extreme Cp values
            V_ratio = V_mag[i] / self.params.U_inf
            V_ratio = np.clip(V_ratio, 0.1, 5.0)
            
            Cp[i] = 1 - V_ratio**2
        
        return V_mag, Cp
    
    def calculate_lift_coefficients(self, combined_contour):
        """Calculate lift coefficients using different methods for cambered airfoil with flap"""
        z_main = combined_contour['main']['z']
        z_flap = combined_contour['flap']['z']
        
        # Calculate properties for both main and flap
        V_mag_main, Cp_main = self.calculate_surface_properties_main(
            combined_contour['main']['theta'], 
            combined_contour['main']['zeta'], 
            z_main
        )
        
        V_mag_flap, Cp_flap = self.calculate_surface_properties_flap(
            combined_contour['flap']['theta'], 
            combined_contour['flap']['zeta'], 
            z_flap
        )
        
        # Extract coordinates
        x_main = np.real(z_main)
        y_main = np.imag(z_main)
        x_flap = np.real(z_flap)
        y_flap = np.imag(z_flap)
        
        # Theoretical value from thin airfoil theory (modified for camber and flap)
        # Base camber effect
        CL_camber = 2 * np.pi * (self.params.alpha + np.arcsin(self.params.b/self.params.R) + 
                                 np.arcsin(self.params.h/self.params.R))
        
        # Flap effect (approximate)
        CL_flap_effect = 2 * np.pi * self.params.flap_chord_ratio * np.sin(self.params.flap_angle)
        
        CL_theory = CL_camber + CL_flap_effect
        
        # Calculate chord length from main airfoil
        chord = max(x_main) - min(x_main)
        
        # Enhanced Kutta-Joukowski theorem (includes flap circulation)
        total_circulation = self.params.Gamma + 2 * np.pi * self.params.R_flap * self.params.U_inf * np.sin(self.params.flap_angle)
        CL_kutta_joukowski = 2 * total_circulation / (self.params.U_inf * chord)
        
        # Pressure integration for main airfoil
        CL_pressure_main = self._integrate_pressure_main(x_main, y_main, Cp_main, chord)
        
        # Pressure integration for flap (simplified)
        CL_pressure_flap = self._integrate_pressure_flap(x_flap, y_flap, Cp_flap, chord)
        
        CL_pressure_total = CL_pressure_main + CL_pressure_flap
        
        return {
            'theory': CL_theory,
            'theory_camber': CL_camber,
            'theory_flap_effect': CL_flap_effect,
            'kutta_joukowski': CL_kutta_joukowski,
            'pressure_main': CL_pressure_main,
            'pressure_flap': CL_pressure_flap,
            'pressure_total': CL_pressure_total,
            'chord': chord
        }
    
    def _integrate_pressure_main(self, x_airfoil, y_airfoil, Cp, chord):
        """Integrate pressure over main airfoil surface"""
        # Close the airfoil contour
        x_a = np.append(x_airfoil, x_airfoil[0])
        y_a = np.append(y_airfoil, y_airfoil[0])
        Cp_a = np.append(Cp, Cp[0])
        
        # Calculate surface elements
        dx = np.diff(x_a)
        dy = np.diff(y_a)
        ds = np.sqrt(dx**2 + dy**2)
        
        # Outward normal vectors
        nx = dy
        ny = -dx
        norm = np.sqrt(nx**2 + ny**2 + 1e-12)
        nx /= norm
        ny /= norm
        
        # Lift direction
        nx_lift = -np.sin(self.params.alpha)
        ny_lift = np.cos(self.params.alpha)
        
        # Clip extreme Cp values
        Cp_clipped = np.clip(Cp_a[:-1], -20, 20)
        
        # Check for valid values
        valid_mask = np.isfinite(Cp_clipped) & np.isfinite(nx) & np.isfinite(ny) & np.isfinite(ds)
        
        if np.any(valid_mask):
            n_lift = nx[valid_mask] * nx_lift + ny[valid_mask] * ny_lift
            dCL = -Cp_clipped[valid_mask] * n_lift * (ds[valid_mask] / chord)
            return np.sum(dCL)
        else:
            return np.nan
    
    def _integrate_pressure_flap(self, x_flap, y_flap, Cp_flap, chord):
        """Integrate pressure over flap surface (simplified)"""
        # Simplified flap integration
        flap_area_factor = self.params.flap_chord_ratio
        avg_cp_flap = np.mean(Cp_flap)
        
        # Approximate contribution based on flap deflection and average Cp
        CL_flap_approx = -avg_cp_flap * flap_area_factor * np.sin(self.params.flap_angle)
        
        return CL_flap_approx

# ==================== PLOTTING FUNCTIONS ====================
class JoukowskiCamberFlapPlotter:
    """Plotting functions for Joukowski airfoil with camber and flap analysis"""
    
    def __init__(self, params, calculations):
        self.params = params
        self.calc = calculations
        plt.rcParams['figure.dpi'] = self.params.figure_dpi
    
    def create_figure_layout(self):
        """Create the main figure with subplots"""
        fig = plt.figure(figsize=(26, 18))
        
        # Create subplots for different visualizations
        axes = {
            'zeta_streamlines': plt.subplot(3, 3, 1),
            'z_streamlines': plt.subplot(3, 3, 2),
            'potential_stream': plt.subplot(3, 3, 3),
            'pressure_coeff_main': plt.subplot(3, 3, 4),
            'pressure_coeff_flap': plt.subplot(3, 3, 5),
            'cp_polar': plt.subplot(3, 3, 6),
            'velocity_magnitude': plt.subplot(3, 3, 7),
            'airfoil_geometry': plt.subplot(3, 3, 8),
            'lift_comparison': plt.subplot(3, 3, 9)
        }
        
        return fig, axes
    
    def plot_zeta_plane_streamlines(self, ax):
        """Plot streamlines in ζ plane (circle plane) with camber"""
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
        
        # Draw the main circle with camber
        circle_theta = np.linspace(0, 2*np.pi, 100)
        circle_x = -self.params.b + self.params.R * np.cos(circle_theta)
        circle_y = -self.params.h + self.params.R * np.sin(circle_theta)
        ax.plot(circle_x, circle_y, 'k-', lw=3, label='Main Circle (with camber)')
        
        # Draw flap circle
        flap_center_x = -self.params.b + self.params.flap_center_offset * self.params.R
        flap_center_y = 0.1 * self.params.h
        flap_x = flap_center_x + self.params.R_flap * np.cos(circle_theta)
        flap_y = flap_center_y + self.params.R_flap * np.sin(circle_theta)
        ax.plot(flap_x, flap_y, 'r--', lw=2, label='Flap Circle')
        
        # Set plot properties
        ax.set_xlim(-2.5, 1.5)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect('equal')
        ax.set_title(f'ζ Plane Streamlines (Camber + Flap)\nα = {self.params.alpha_deg}°, δ = {self.params.flap_angle_deg}°', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        
        return X_zeta, Y_zeta, zeta_grid
    
    def plot_z_plane_streamlines(self, ax, combined_contour):
        """Plot streamlines in z plane (physical plane) with camber and flap"""
        x_main = np.real(combined_contour['main']['z'])
        y_main = np.imag(combined_contour['main']['z'])
        x_flap = np.real(combined_contour['flap']['z'])
        y_flap = np.imag(combined_contour['flap']['z'])
        
        # Create regular grid in physical plane
        x_phys_grid = np.linspace(-2.2, 1.8, 25)
        y_phys_grid = np.linspace(-1.2, 1.2, 18)
        X_phys, Y_phys = np.meshgrid(x_phys_grid, y_phys_grid)
        Z_phys = X_phys + 1j*Y_phys
        
        # Calculate corresponding ζ points
        zeta_phys = self.calc.inverse_joukowski_transform(Z_phys)
        
        # Remove points too close to airfoil components
        min_distance = 0.08
        main_complex = x_main + 1j*y_main
        flap_complex = x_flap + 1j*y_flap
        
        distance_to_main = np.min([np.abs(Z_phys - af_point) for af_point in main_complex[::10]], axis=0)
        distance_to_flap = np.min([np.abs(Z_phys - fl_point) for fl_point in flap_complex[::5]], axis=0)
        
        valid_mask = (distance_to_main > min_distance) & (distance_to_flap > min_distance)
        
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
        
        # Plot airfoil components
        ax.plot(x_main, y_main, 'k-', lw=3, label='Main Airfoil (Cambered)')
        ax.plot(x_flap, y_flap, 'r-', lw=2.5, label=f'Flap (δ={self.params.flap_angle_deg}°)')
        
        # Set plot properties
        ax.set_xlim(-2.2, 1.8)
        ax.set_ylim(-1.2, 1.2)
        ax.set_aspect('equal')
        ax.set_title(f'Physical Plane Streamlines\nCambered Airfoil + Flap', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        
        return X_phys, Y_phys, u_phys, v_phys, valid_mask
    
    def plot_airfoil_geometry(self, ax, combined_contour):
        """Plot detailed airfoil geometry showing camber and flap"""
        x_main = np.real(combined_contour['main']['z'])
        y_main = np.imag(combined_contour['main']['z'])
        x_flap = np.real(combined_contour['flap']['z'])
        y_flap = np.imag(combined_contour['flap']['z'])
        
        # Plot main airfoil
        ax.plot(x_main, y_main, 'k-', lw=3, label='Main Airfoil (Cambered)', marker='o', markersize=2, markevery=20)
        
        # Plot flap
        ax.plot(x_flap, y_flap, 'r-', lw=2.5, label=f'Flap (δ={self.params.flap_angle_deg}°)', marker='s', markersize=2, markevery=10)
        
        # Draw camber line (approximate)
        x_sorted_idx = np.argsort(x_main)
        x_sorted = x_main[x_sorted_idx]
        y_sorted = y_main[x_sorted_idx]
        
        # Simple camber line estimation
        n_camber = len(x_sorted) // 2
        upper_y = y_sorted[:n_camber]
        lower_y = y_sorted[n_camber:][::-1]
        x_camber = x_sorted[:n_camber]
        
        if len(upper_y) == len(lower_y):
            camber_line = (upper_y + lower_y) / 2
            ax.plot(x_camber, camber_line, 'g--', lw=2, alpha=0.7, label='Mean Camber Line')
        
        # Add reference lines
        ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5, label='Chord Line')
        ax.axvline(x=0, color='gray', linestyle=':', alpha=0.3)
        
        # Set plot properties
        ax.set_xlim(-1.2, 2.0)
        ax.set_ylim(-0.8, 0.8)
        ax.set_aspect('equal')
        ax.set_xlabel('x/c')
        ax.set_ylabel('y/c')
        ax.set_title(f'Airfoil Geometry Detail\nCamber h = {self.params.h/self.params.c*100:.1f}% chord', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    
    def plot_pressure_distribution_main(self, ax, combined_contour):
        """Plot pressure coefficient distribution for main airfoil"""
        x_main = np.real(combined_contour['main']['z'])
        y_main = np.imag(combined_contour['main']['z'])
        
        V_mag_main, Cp_main = self.calc.calculate_surface_properties_main(
            combined_contour['main']['theta'], 
            combined_contour['main']['zeta'], 
            combined_contour['main']['z']
        )
        
        # Sort by chord position
        chord_pos = np.arctan2(y_main, x_main)
        idx = np.argsort(chord_pos)
        
        ax.plot(x_main[idx], -Cp_main[idx], 'b-', lw=2, label='Main Airfoil Cp')
        ax.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation')
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.5)
        
        ax.set_xlabel('x/c')
        ax.set_ylabel('-Cp')
        ax.set_title('Pressure Coefficient - Main Airfoil', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
        
        return Cp_main
    
    def plot_pressure_distribution_flap(self, ax, combined_contour):
        """Plot pressure coefficient distribution for flap"""
        x_flap = np.real(combined_contour['flap']['z'])
        y_flap = np.imag(combined_contour['flap']['z'])
        
        V_mag_flap, Cp_flap = self.calc.calculate_surface_properties_flap(
            combined_contour['flap']['theta'], 
            combined_contour['flap']['zeta'], 
            combined_contour['flap']['z']
        )
        
        # Sort by chord position
        chord_pos = np.arctan2(y_flap - np.mean(y_flap), x_flap - np.mean(x_flap))
        idx = np.argsort(chord_pos)
        
        ax.plot(x_flap[idx], -Cp_flap[idx], 'r-', lw=2, label=f'Flap Cp (δ={self.params.flap_angle_deg}°)')
        ax.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation')
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.5)
        
        ax.set_xlabel('x position')
        ax.set_ylabel('-Cp')
        ax.set_title('Pressure Coefficient - Flap', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
        
        return Cp_flap
    
    def plot_lift_comparison(self, ax, lift_results):
        """Plot comparison of lift coefficient calculation methods"""
        methods = ['Theory\n(Total)', 'Theory\n(Camber)', 'Theory\n(Flap)', 'Kutta-\nJoukowski', 
                  'Pressure\n(Main)', 'Pressure\n(Flap)', 'Pressure\n(Total)']
        values = [
            lift_results['theory'],
            lift_results['theory_camber'],
            lift_results['theory_flap_effect'],
            lift_results['kutta_joukowski'],
            lift_results['pressure_main'],
            lift_results['pressure_flap'],
            lift_results['pressure_total']
        ]
        colors = ['blue', 'cyan', 'orange', 'green', 'red', 'magenta', 'purple']
        
        bars = ax.bar(methods, values, color=colors, alpha=0.7, edgecolor='black', linewidth=1)
        
        # Add value labels on bars
        for bar, value in zip(bars, values):
            height = bar.get_height()
            if not np.isnan(value):
                ax.text(bar.get_x() + bar.get_width()/2., height + 0.01*height,
                       f'{value:.3f}', ha='center', va='bottom', fontsize=8)
        
        ax.set_ylabel('CL')
        ax.set_title('Lift Coefficient Comparison\nCamber + Flap Effects', fontsize=10)
        ax.grid(True, alpha=0.3, axis='y')
        plt.setp(ax.get_xticklabels(), rotation=45, ha='right', fontsize=8)
    
    def plot_cp_polar(self, ax, combined_contour):
        """Plot Cp polar plot for main airfoil"""
        theta = combined_contour['main']['theta']
        
        V_mag_main, Cp_main = self.calc.calculate_surface_properties_main(
            combined_contour['main']['theta'], 
            combined_contour['main']['zeta'], 
            combined_contour['main']['z']
        )
        
        ax.plot(theta*180/np.pi, -Cp_main, 'b-', lw=2, label='Main Airfoil')
        ax.set_xlabel('Angle on circle θ (deg)')
        ax.set_ylabel('-Cp')
        ax.set_title('Cp vs θ (Main Airfoil Circle)', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
    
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
        
        # Draw circles
        circle_theta = np.linspace(0, 2*np.pi, 100)
        
        # Main circle
        circle_x = -self.params.b + self.params.R * np.cos(circle_theta)
        circle_y = -self.params.h + self.params.R * np.sin(circle_theta)
        ax.plot(circle_x, circle_y, 'k-', lw=3)
        
        # Flap circle
        flap_center_x = -self.params.b + self.params.flap_center_offset * self.params.R
        flap_center_y = 0.1 * self.params.h
        flap_x = flap_center_x + self.params.R_flap * np.cos(circle_theta)
        flap_y = flap_center_y + self.params.R_flap * np.sin(circle_theta)
        ax.plot(flap_x, flap_y, 'r--', lw=2)
        
        # Set plot properties
        ax.set_xlim(-2.5, 1.5)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect('equal')
        ax.set_title('Potential (red) & Stream (blue) Lines\nζ Plane (Camber + Flap)', fontsize=10)
        ax.grid(True, alpha=0.3)
    
    def plot_velocity_magnitude(self, ax, X_phys, Y_phys, u_phys, v_phys, valid_mask, combined_contour):
        """Plot velocity magnitude in physical plane"""
        x_main = np.real(combined_contour['main']['z'])
        y_main = np.imag(combined_contour['main']['z'])
        x_flap = np.real(combined_contour['flap']['z'])
        y_flap = np.imag(combined_contour['flap']['z'])
        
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
        
        # Plot airfoil components
        ax.plot(x_main, y_main, 'k-', lw=2, label='Main')
        ax.plot(x_flap, y_flap, 'r-', lw=2, label='Flap')
        
        # Set plot properties
        ax.set_xlim(-2.2, 1.8)
        ax.set_ylim(-1.2, 1.2)
        ax.set_aspect('equal')
        ax.set_title('Velocity Magnitude\nCamber + Flap Configuration', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    
    def finalize_plot(self):
        """Apply final layout adjustments and show plot"""
        plt.tight_layout(pad=2.0, h_pad=3.0, w_pad=2.0)
        plt.subplots_adjust(hspace=0.35, wspace=0.25)
        plt.show()

# ==================== MAIN EXECUTION ====================
def main():
    """Main execution function for Joukowski airfoil with camber and flap"""
    # Initialize parameters
    params = JoukowskiCamberFlapParams()
    params.print_parameters()
    
    # Initialize calculations
    calc = JoukowskiCamberFlapCalculations(params)
    
    # Generate combined airfoil contour (main + flap)
    combined_contour = calc.generate_combined_airfoil_contour()
    
    # Calculate lift coefficients
    lift_results = calc.calculate_lift_coefficients(combined_contour)
    
    # Initialize plotter and create plots
    plotter = JoukowskiCamberFlapPlotter(params, calc)
    fig, axes = plotter.create_figure_layout()
    
    # Create individual plots
    X_zeta, Y_zeta, zeta_grid = plotter.plot_zeta_plane_streamlines(axes['zeta_streamlines'])
    X_phys, Y_phys, u_phys, v_phys, valid_mask = plotter.plot_z_plane_streamlines(axes['z_streamlines'], combined_contour)
    plotter.plot_potential_stream_contours(axes['potential_stream'], X_zeta, Y_zeta, zeta_grid)
    
    Cp_main = plotter.plot_pressure_distribution_main(axes['pressure_coeff_main'], combined_contour)
    Cp_flap = plotter.plot_pressure_distribution_flap(axes['pressure_coeff_flap'], combined_contour)
    plotter.plot_cp_polar(axes['cp_polar'], combined_contour)
    
    plotter.plot_velocity_magnitude(axes['velocity_magnitude'], X_phys, Y_phys, u_phys, v_phys, valid_mask, combined_contour)
    plotter.plot_airfoil_geometry(axes['airfoil_geometry'], combined_contour)
    plotter.plot_lift_comparison(axes['lift_comparison'], lift_results)
    
    # Finalize plot
    plotter.finalize_plot()
    
    # Print comprehensive results
    print(f"\n=== Joukowski Airfoil with Camber + Flap Results ===")
    print(f"Configuration:")
    print(f"  - Camber height h          = {params.h:.4f} ({params.h/params.c*100:.1f}% chord)")
    print(f"  - Flap deflection δ        = {params.flap_angle_deg:.1f}°")
    print(f"  - Angle of attack α        = {params.alpha_deg:.1f}°")
    print(f"  - Chord length             = {lift_results['chord']:.4f}")
    print(f"\nCirculation Analysis:")
    print(f"  - Main circulation Γ       = {params.Gamma:.4f}")
    print(f"  - Flap circulation contrib.= {2*np.pi*params.R_flap*params.U_inf*np.sin(params.flap_angle):.4f}")
    print(f"\nLift Coefficient Results:")
    print(f"  - CL Theory (Total)        = {lift_results['theory']:.4f}")
    print(f"    ├─ Camber contribution   = {lift_results['theory_camber']:.4f}")
    print(f"    └─ Flap contribution     = {lift_results['theory_flap_effect']:.4f}")
    print(f"  - CL Kutta-Joukowski       = {lift_results['kutta_joukowski']:.4f}")
    print(f"  - CL Pressure Integration:")
    print(f"    ├─ Main airfoil          = {lift_results['pressure_main']:.4f}")
    print(f"    ├─ Flap                  = {lift_results['pressure_flap']:.4f}")
    print(f"    └─ Total                 = {lift_results['pressure_total']:.4f}")
    print(f"\nPhysical Effects:")
    print(f"  - Zero-α lift (camber)     = {2*np.pi*np.arcsin(params.h/params.R):.4f}")
    print(f"  - Flap effectiveness       = {lift_results['theory_flap_effect']/params.flap_angle*180/np.pi:.2f} per degree")
    print(f"======================================================")

if __name__ == "__main__":
    main()
