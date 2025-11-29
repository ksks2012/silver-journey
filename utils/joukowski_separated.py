import numpy as np
import matplotlib.pyplot as plt

# ==================== PARAMETER SETTINGS ====================
class JoukowskiSeparatedParams:
    """Parameters for Joukowski airfoil with separated Camber and Flap analysis"""
    def __init__(self):
        # Basic geometric parameters
        self.c = 1.0         # Joukowski parameter
        self.b = 0.1         # Circle center offset (controls thickness)
        self.R = self.c + self.b  # Circle radius
        
        # Flow parameters
        self.U_inf = 1.0      # Freestream velocity
        self.alpha_deg = 5.0  # Angle of attack (degree)
        self.alpha = np.deg2rad(self.alpha_deg)
        
        # Camber parameters (can be set independently)
        self.camber_enabled = True
        self.h = 0.05 * self.c if self.camber_enabled else 0.0  # Camber height
        
        # Flap parameters (can be set independently)
        self.flap_enabled = True
        self.flap_angle_deg = 10.0 if self.flap_enabled else 0.0
        self.flap_angle = np.deg2rad(self.flap_angle_deg)
        self.flap_chord_ratio = 0.25  # Flap chord as fraction of total chord
        self.R_flap = 0.2 * self.R  # Flap circle radius
        self.flap_center_offset = 0.8  # Position of flap center relative to main airfoil
        
        # Calculate circulation components separately
        self._calculate_circulation_components()
        
        # Plotting parameters
        self.figure_dpi = 120
    
    def _calculate_circulation_components(self):
        """Calculate circulation components separately for analysis"""
        # Base circulation (angle of attack + thickness)
        self.Gamma_base = 4 * np.pi * self.R * self.U_inf * np.sin(
            self.alpha + np.arcsin(self.b/self.R)
        )
        
        # Camber circulation contribution
        if self.camber_enabled and self.h > 0:
            self.Gamma_camber = 4 * np.pi * self.R * self.U_inf * np.sin(np.arcsin(self.h/self.R))
        else:
            self.Gamma_camber = 0.0
        
        # Flap circulation contribution
        if self.flap_enabled and abs(self.flap_angle) > 1e-6:
            self.Gamma_flap = 2 * np.pi * self.R_flap * self.U_inf * np.sin(self.flap_angle)
        else:
            self.Gamma_flap = 0.0
        
        # Total circulation
        self.Gamma_total = self.Gamma_base + self.Gamma_camber
    
    def enable_camber(self, h=None):
        """Enable camber with optional height setting"""
        self.camber_enabled = True
        if h is not None:
            self.h = h
        elif self.h == 0.0:
            self.h = 0.05 * self.c  # Default to 5% chord
        self._calculate_circulation_components()
    
    def disable_camber(self):
        """Disable camber effect"""
        self.camber_enabled = False
        self.h = 0.0
        self._calculate_circulation_components()
    
    def enable_flap(self, angle_deg=None):
        """Enable flap with optional angle setting"""
        self.flap_enabled = True
        if angle_deg is not None:
            self.flap_angle_deg = angle_deg
            self.flap_angle = np.deg2rad(angle_deg)
        elif self.flap_angle_deg == 0.0:
            self.flap_angle_deg = 10.0  # Default to 10 degrees
            self.flap_angle = np.deg2rad(self.flap_angle_deg)
        self._calculate_circulation_components()
    
    def disable_flap(self):
        """Disable flap effect"""
        self.flap_enabled = False
        self.flap_angle_deg = 0.0
        self.flap_angle = 0.0
        self._calculate_circulation_components()
    
    def set_camber_height(self, h):
        """Set camber height and enable camber"""
        self.h = h
        self.camber_enabled = True if h > 0 else False
        self._calculate_circulation_components()
    
    def set_flap_angle(self, angle_deg):
        """Set flap angle and enable flap"""
        self.flap_angle_deg = angle_deg
        self.flap_angle = np.deg2rad(angle_deg)
        self.flap_enabled = True if abs(angle_deg) > 1e-3 else False
        self._calculate_circulation_components()
    
    def print_parameters(self):
        """Print current parameter values with separation details"""
        print(f"=== Joukowski Airfoil - Separated Camber + Flap Analysis ===")
        print(f"Basic Parameters:")
        print(f"  Joukowski parameter c     = {self.c:.3f}")
        print(f"  Circle offset b           = {self.b:.3f}")
        print(f"  Circle radius R           = {self.R:.3f}")
        print(f"  Freestream velocity U∞    = {self.U_inf:.3f}")
        print(f"  Angle of attack α         = {self.alpha_deg:.1f}°")
        print(f"\nCamber Configuration:")
        print(f"  Camber enabled            = {'Yes' if self.camber_enabled else 'No'}")
        if self.camber_enabled:
            print(f"  Camber height h           = {self.h:.4f} ({self.h/self.c*100:.1f}% chord)")
            print(f"  Camber circulation Γ_c    = {self.Gamma_camber:.4f}")
        print(f"\nFlap Configuration:")
        print(f"  Flap enabled              = {'Yes' if self.flap_enabled else 'No'}")
        if self.flap_enabled:
            print(f"  Flap deflection angle     = {self.flap_angle_deg:.1f}°")
            print(f"  Flap chord ratio          = {self.flap_chord_ratio:.2f}")
            print(f"  Flap circulation Γ_f      = {self.Gamma_flap:.4f}")
        print(f"\nCirculation Summary:")
        print(f"  Base circulation Γ_base   = {self.Gamma_base:.4f}")
        print(f"  Camber circulation Γ_c    = {self.Gamma_camber:.4f}")
        print(f"  Total circulation Γ_total = {self.Gamma_total:.4f}")
        print(f"  Flap circulation Γ_f      = {self.Gamma_flap:.4f}")
        print(f"============================================================")

# ==================== COMPUTATION FUNCTIONS ====================
class JoukowskiSeparatedCalculations:
    """Core calculation functions with separated camber and flap analysis"""
    
    def __init__(self, params):
        self.params = params
    
    def joukowski_transform(self, zeta):
        """Joukowski transform function: z = ζ + c²/ζ"""
        return zeta + self.params.c**2 / zeta
    
    def inverse_joukowski_transform(self, z):
        """Inverse Joukowski transform function"""
        w = z / 2
        discriminant = w**2 - (self.params.c/2)**2
        sqrt_term = np.sqrt(discriminant + 0j)
        zeta1 = w + sqrt_term
        zeta2 = w - sqrt_term
        mask = np.abs(zeta1) >= np.abs(zeta2)
        return np.where(mask, zeta1, zeta2)
    
    def complex_potential_base(self, zeta):
        """Base complex potential (no camber, no flap)"""
        return (self.params.U_inf * np.exp(-1j*self.params.alpha) * zeta + 
                self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta) + 
                1j * self.params.Gamma_base / (2*np.pi) * np.log(zeta))
    
    def complex_potential_camber_only(self, zeta):
        """Complex potential with camber effect only"""
        w_base = self.complex_potential_base(zeta)
        
        if self.params.camber_enabled:
            # Add camber circulation
            w_camber = 1j * self.params.Gamma_camber / (2*np.pi) * np.log(zeta)
            return w_base + w_camber
        else:
            return w_base
    
    def complex_potential_flap_only(self, zeta):
        """Complex potential with flap effect only (added to base)"""
        w_base = self.complex_potential_base(zeta)
        
        if self.params.flap_enabled:
            # Flap center position in zeta plane
            flap_center = -self.params.b + self.params.flap_center_offset * self.params.R
            # Add flap circulation
            w_flap = 1j * self.params.Gamma_flap / (2*np.pi) * np.log(zeta - flap_center + 0j)
            return w_base + w_flap
        else:
            return w_base
    
    def complex_potential_combined(self, zeta):
        """Combined complex potential with both camber and flap"""
        w_base = self.complex_potential_base(zeta)
        w_total = w_base
        
        # Add camber contribution
        if self.params.camber_enabled:
            w_total += 1j * self.params.Gamma_camber / (2*np.pi) * np.log(zeta)
        
        # Add flap contribution
        if self.params.flap_enabled:
            flap_center = -self.params.b + self.params.flap_center_offset * self.params.R
            w_total += 1j * self.params.Gamma_flap / (2*np.pi) * np.log(zeta - flap_center + 0j)
        
        return w_total
    
    def complex_velocity_zeta(self, zeta, mode='combined'):
        """Complex velocity dw/dζ in ζ plane
        
        Args:
            zeta: Complex position in zeta plane
            mode: 'base', 'camber_only', 'flap_only', or 'combined'
        """
        # Base velocity
        v_base = (self.params.U_inf * np.exp(-1j*self.params.alpha) - 
                  self.params.U_inf * np.exp(+1j*self.params.alpha) * (self.params.R**2 / zeta**2) + 
                  1j * self.params.Gamma_base / (2*np.pi*zeta))
        
        if mode == 'base':
            return v_base
        
        v_total = v_base
        
        # Add camber velocity contribution
        if mode in ['camber_only', 'combined'] and self.params.camber_enabled:
            v_total += 1j * self.params.Gamma_camber / (2*np.pi*zeta)
        
        # Add flap velocity contribution  
        if mode in ['flap_only', 'combined'] and self.params.flap_enabled:
            flap_center = -self.params.b + self.params.flap_center_offset * self.params.R
            denominator = zeta - flap_center
            mask = np.abs(denominator) < 1e-12
            denominator = np.where(mask, 1e-12, denominator)
            v_total += 1j * self.params.Gamma_flap / (2*np.pi*denominator)
        
        return v_total
    
    def complex_velocity_z(self, zeta, mode='combined'):
        """Complex velocity dw/dz = (dw/dζ) / (dz/dζ) in z plane"""
        dw_dzeta = self.complex_velocity_zeta(zeta, mode)
        dz_dzeta = 1 - self.params.c**2 / zeta**2
        mask = np.abs(dz_dzeta) < 1e-12
        dz_dzeta = np.where(mask, 1e-12, dz_dzeta)
        return dw_dzeta / dz_dzeta
    
    def generate_base_airfoil_contour(self, n_points=300):
        """Generate base airfoil contour (symmetric, no camber)"""
        theta = np.linspace(0, 2*np.pi, n_points)
        zeta_circle = -self.params.b + self.params.R * np.exp(1j*theta)
        z_airfoil = self.joukowski_transform(zeta_circle)
        return theta, zeta_circle, z_airfoil
    
    def generate_cambered_airfoil_contour(self, n_points=300):
        """Generate cambered airfoil contour"""
        theta = np.linspace(0, 2*np.pi, n_points)
        if self.params.camber_enabled:
            # Apply camber offset
            zeta_circle = -self.params.b - 1j*self.params.h + self.params.R * np.exp(1j*theta)
        else:
            # No camber - same as base
            zeta_circle = -self.params.b + self.params.R * np.exp(1j*theta)
        z_airfoil = self.joukowski_transform(zeta_circle)
        return theta, zeta_circle, z_airfoil
    
    def generate_flap_contour(self, n_points=80):
        """Generate flap contour"""
        if not self.params.flap_enabled:
            # Return empty flap if disabled
            return np.array([]), np.array([]), np.array([])
        
        theta_flap = np.linspace(0, 2*np.pi, n_points)
        
        # Flap center position
        flap_center_zeta = (-self.params.b + self.params.flap_center_offset * self.params.R + 
                           1j*0.1*self.params.h if self.params.camber_enabled else 
                           -self.params.b + self.params.flap_center_offset * self.params.R)
        
        # Create flap circle
        zeta_flap_circle = flap_center_zeta + self.params.R_flap * np.exp(1j*theta_flap)
        
        # Transform flap circle
        z_flap_base = self.joukowski_transform(zeta_flap_circle)
        
        # Apply rotation for flap deflection
        main_contour = self.generate_cambered_airfoil_contour()
        main_te_x = np.max(np.real(main_contour[2]))
        hinge_point = main_te_x + 1j*0.0
        
        # Rotate flap around hinge point
        z_flap_rotated = hinge_point + (z_flap_base - hinge_point) * np.exp(1j*self.params.flap_angle)
        
        return theta_flap, zeta_flap_circle, z_flap_rotated
    
    def generate_all_contours(self):
        """Generate all airfoil contours for comparison"""
        # Base airfoil (no camber, no flap)
        theta_base, zeta_base, z_base = self.generate_base_airfoil_contour()
        
        # Cambered airfoil (main airfoil with camber)
        theta_main, zeta_main, z_main = self.generate_cambered_airfoil_contour()
        
        # Flap
        theta_flap, zeta_flap, z_flap = self.generate_flap_contour()
        
        return {
            'base': {'theta': theta_base, 'zeta': zeta_base, 'z': z_base},
            'main': {'theta': theta_main, 'zeta': zeta_main, 'z': z_main},
            'flap': {'theta': theta_flap, 'zeta': zeta_flap, 'z': z_flap}
        }
    
    def calculate_surface_properties(self, theta, zeta_circle, z_airfoil, mode='combined'):
        """Calculate surface velocity and pressure coefficient
        
        Args:
            mode: 'base', 'camber_only', 'flap_only', or 'combined'
        """
        V_mag = np.zeros(len(theta))
        Cp = np.zeros(len(theta))
        
        for i in range(len(theta)):
            zeta = zeta_circle[i]
            
            # Calculate complex velocity based on mode
            V_complex = self.complex_velocity_zeta(zeta, mode)
            
            # Transform velocity to z plane
            dz_dzeta = 1 - self.params.c**2 / zeta**2
            
            if np.abs(dz_dzeta) < 1e-8:
                dz_dzeta = np.sign(dz_dzeta.real) * 1e-8 if dz_dzeta.real != 0 else 1e-8
            
            V_z_complex = V_complex / dz_dzeta
            V_mag[i] = np.abs(V_z_complex)
            
            # Clamp velocity to avoid extreme Cp values
            V_ratio = V_mag[i] / self.params.U_inf
            V_ratio = np.clip(V_ratio, 0.1, 5.0)
            
            Cp[i] = 1 - V_ratio**2
        
        return V_mag, Cp
    
    def calculate_separated_lift_coefficients(self, contours):
        """Calculate lift coefficients with separation of effects"""
        z_base = contours['base']['z']
        z_main = contours['main']['z']
        z_flap = contours['flap']['z'] if len(contours['flap']['z']) > 0 else np.array([])
        
        # Calculate chord length from main airfoil
        x_main = np.real(z_main)
        chord = max(x_main) - min(x_main)
        
        # Calculate surface properties for different modes
        V_mag_base, Cp_base = self.calculate_surface_properties(
            contours['base']['theta'], contours['base']['zeta'], z_base, 'base')
        
        if self.params.camber_enabled:
            V_mag_camber, Cp_camber = self.calculate_surface_properties(
                contours['main']['theta'], contours['main']['zeta'], z_main, 'camber_only')
        else:
            V_mag_camber, Cp_camber = V_mag_base, Cp_base
        
        V_mag_combined, Cp_combined = self.calculate_surface_properties(
            contours['main']['theta'], contours['main']['zeta'], z_main, 'combined')
        
        # Theoretical lift coefficients (separated)
        CL_theory_base = 2 * np.pi * (self.params.alpha + np.arcsin(self.params.b/self.params.R))
        
        CL_theory_camber = (2 * np.pi * np.arcsin(self.params.h/self.params.R) 
                           if self.params.camber_enabled else 0.0)
        
        CL_theory_flap = (2 * np.pi * self.params.flap_chord_ratio * np.sin(self.params.flap_angle)
                         if self.params.flap_enabled else 0.0)
        
        CL_theory_total = CL_theory_base + CL_theory_camber + CL_theory_flap
        
        # Kutta-Joukowski (separated)
        CL_kj_base = 2 * self.params.Gamma_base / (self.params.U_inf * chord)
        CL_kj_camber = 2 * self.params.Gamma_camber / (self.params.U_inf * chord)
        CL_kj_flap = 2 * self.params.Gamma_flap / (self.params.U_inf * chord)
        CL_kj_total = CL_kj_base + CL_kj_camber + CL_kj_flap
        
        # Pressure integration (simplified for main airfoil only)
        CL_pressure_base = self._integrate_pressure(np.real(z_base), np.imag(z_base), Cp_base, chord)
        CL_pressure_camber = self._integrate_pressure(np.real(z_main), np.imag(z_main), Cp_camber, chord)
        CL_pressure_combined = self._integrate_pressure(np.real(z_main), np.imag(z_main), Cp_combined, chord)
        
        return {
            'theory': {
                'base': CL_theory_base,
                'camber': CL_theory_camber,
                'flap': CL_theory_flap,
                'total': CL_theory_total
            },
            'kutta_joukowski': {
                'base': CL_kj_base,
                'camber': CL_kj_camber,
                'flap': CL_kj_flap,
                'total': CL_kj_total
            },
            'pressure': {
                'base': CL_pressure_base,
                'camber_only': CL_pressure_camber,
                'combined': CL_pressure_combined
            },
            'chord': chord,
            'surface_data': {
                'base': {'Cp': Cp_base, 'V_mag': V_mag_base},
                'camber': {'Cp': Cp_camber, 'V_mag': V_mag_camber},
                'combined': {'Cp': Cp_combined, 'V_mag': V_mag_combined}
            }
        }
    
    def _integrate_pressure(self, x_airfoil, y_airfoil, Cp, chord):
        """Integrate pressure over airfoil surface"""
        if len(x_airfoil) == 0:
            return np.nan
            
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

# ==================== PLOTTING FUNCTIONS ====================
class JoukowskiSeparatedPlotter:
    """Plotting functions for separated camber and flap analysis"""
    
    def __init__(self, params, calculations):
        self.params = params
        self.calc = calculations
        plt.rcParams['figure.dpi'] = self.params.figure_dpi
    
    def create_comparison_figure(self):
        """Create figure for comparing different configurations"""
        fig = plt.figure(figsize=(20, 16))
        
        axes = {
            'geometry_comparison': plt.subplot(3, 3, 1),
            'streamlines_base': plt.subplot(3, 3, 2),
            'streamlines_combined': plt.subplot(3, 3, 3),
            'cp_base': plt.subplot(3, 3, 4),
            'cp_camber': plt.subplot(3, 3, 5),
            'cp_combined': plt.subplot(3, 3, 6),
            'lift_breakdown': plt.subplot(3, 3, 7),
            'circulation_analysis': plt.subplot(3, 3, 8),
            'effect_isolation': plt.subplot(3, 3, 9)
        }
        
        return fig, axes
    
    def plot_geometry_comparison(self, ax, contours):
        """Plot geometry comparison showing separation of effects"""
        # Base airfoil
        x_base = np.real(contours['base']['z'])
        y_base = np.imag(contours['base']['z'])
        
        # Cambered main airfoil  
        x_main = np.real(contours['main']['z'])
        y_main = np.imag(contours['main']['z'])
        
        # Flap
        if len(contours['flap']['z']) > 0:
            x_flap = np.real(contours['flap']['z'])
            y_flap = np.imag(contours['flap']['z'])
        
        # Plot all configurations
        ax.plot(x_base, y_base, 'b--', lw=2, alpha=0.6, label='Base (Symmetric)')
        
        if self.params.camber_enabled:
            ax.plot(x_main, y_main, 'g-', lw=2.5, label=f'+ Camber (h={self.params.h/self.params.c*100:.1f}%)')
        
        if self.params.flap_enabled and len(contours['flap']['z']) > 0:
            ax.plot(x_flap, y_flap, 'r-', lw=2, label=f'+ Flap (δ={self.params.flap_angle_deg}°)')
        
        # Reference lines
        ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5)
        ax.axvline(x=0, color='gray', linestyle=':', alpha=0.3)
        
        ax.set_xlim(-1.2, 2.0)
        ax.set_ylim(-0.8, 0.8)
        ax.set_aspect('equal')
        ax.set_xlabel('x/c')
        ax.set_ylabel('y/c')
        ax.set_title('Geometry Comparison\n(Separated Effects)', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    
    def plot_streamlines_comparison(self, ax_base, ax_combined, contours):
        """Plot streamlines for base vs combined configuration"""
        
        # Create grid for streamlines
        x_grid = np.linspace(-2.0, 1.8, 20)
        y_grid = np.linspace(-1.0, 1.0, 15)
        X, Y = np.meshgrid(x_grid, y_grid)
        Z = X + 1j*Y
        
        # Get contour data
        x_main = np.real(contours['main']['z'])
        y_main = np.imag(contours['main']['z'])
        x_base = np.real(contours['base']['z'])
        y_base = np.imag(contours['base']['z'])
        
        # Remove points too close to airfoils
        min_distance = 0.08
        
        # Base configuration streamlines
        zeta_grid = self.calc.inverse_joukowski_transform(Z)
        vel_z_base = self.calc.complex_velocity_z(zeta_grid, 'base')
        
        base_complex = x_base + 1j*y_base
        distance_to_base = np.min([np.abs(Z - af_point) for af_point in base_complex[::10]], axis=0)
        valid_mask_base = distance_to_base > min_distance
        
        u_base = np.where(valid_mask_base, np.real(vel_z_base), 0)
        v_base = np.where(valid_mask_base, np.imag(vel_z_base), 0)
        
        ax_base.streamplot(X, Y, u_base, v_base, density=1.5, linewidth=1, arrowsize=1, color='blue')
        ax_base.plot(x_base, y_base, 'k-', lw=3)
        ax_base.set_xlim(-2.0, 1.8)
        ax_base.set_ylim(-1.0, 1.0)
        ax_base.set_aspect('equal')
        ax_base.set_title('Base Configuration\nStreamlines', fontsize=10)
        ax_base.grid(True, alpha=0.3)
        
        # Combined configuration streamlines
        vel_z_combined = self.calc.complex_velocity_z(zeta_grid, 'combined')
        
        main_complex = x_main + 1j*y_main
        distance_to_main = np.min([np.abs(Z - af_point) for af_point in main_complex[::10]], axis=0)
        
        # Also consider flap if enabled
        if self.params.flap_enabled and len(contours['flap']['z']) > 0:
            x_flap = np.real(contours['flap']['z'])
            y_flap = np.imag(contours['flap']['z'])
            flap_complex = x_flap + 1j*y_flap
            distance_to_flap = np.min([np.abs(Z - fl_point) for fl_point in flap_complex[::5]], axis=0)
            valid_mask_combined = (distance_to_main > min_distance) & (distance_to_flap > min_distance)
        else:
            valid_mask_combined = distance_to_main > min_distance
        
        u_combined = np.where(valid_mask_combined, np.real(vel_z_combined), 0)
        v_combined = np.where(valid_mask_combined, np.imag(vel_z_combined), 0)
        
        ax_combined.streamplot(X, Y, u_combined, v_combined, density=1.5, linewidth=1, arrowsize=1, color='red')
        ax_combined.plot(x_main, y_main, 'k-', lw=3, label='Main')
        
        if self.params.flap_enabled and len(contours['flap']['z']) > 0:
            ax_combined.plot(x_flap, y_flap, 'r-', lw=2, label='Flap')
            ax_combined.legend(fontsize=8)
        
        ax_combined.set_xlim(-2.0, 1.8)
        ax_combined.set_ylim(-1.0, 1.0)
        ax_combined.set_aspect('equal')
        ax_combined.set_title('Combined Configuration\nStreamlines', fontsize=10)
        ax_combined.grid(True, alpha=0.3)
    
    def plot_cp_comparison(self, ax_base, ax_camber, ax_combined, contours, lift_results):
        """Plot pressure coefficient comparison for different modes"""
        
        x_base = np.real(contours['base']['z'])
        x_main = np.real(contours['main']['z'])
        
        Cp_base = lift_results['surface_data']['base']['Cp']
        Cp_camber = lift_results['surface_data']['camber']['Cp']
        Cp_combined = lift_results['surface_data']['combined']['Cp']
        
        # Sort by x-coordinate for better visualization
        idx_base = np.argsort(x_base)
        idx_main = np.argsort(x_main)
        
        # Base Cp
        ax_base.plot(x_base[idx_base], -Cp_base[idx_base], 'b-', lw=2, label='Base Configuration')
        ax_base.axhline(y=1, color='k', linestyle='--', alpha=0.5)
        ax_base.set_xlabel('x/c')
        ax_base.set_ylabel('-Cp')
        ax_base.set_title('Base Cp Distribution', fontsize=10)
        ax_base.grid(True, alpha=0.3)
        ax_base.legend(fontsize=8)
        
        # Camber-only Cp
        ax_camber.plot(x_main[idx_main], -Cp_camber[idx_main], 'g-', lw=2, label='Camber Effect')
        ax_camber.plot(x_base[idx_base], -Cp_base[idx_base], 'b--', lw=1, alpha=0.5, label='Base (ref)')
        ax_camber.axhline(y=1, color='k', linestyle='--', alpha=0.5)
        ax_camber.set_xlabel('x/c')
        ax_camber.set_ylabel('-Cp')
        ax_camber.set_title('Camber Effect on Cp', fontsize=10)
        ax_camber.grid(True, alpha=0.3)
        ax_camber.legend(fontsize=8)
        
        # Combined Cp
        ax_combined.plot(x_main[idx_main], -Cp_combined[idx_main], 'r-', lw=2, label='Combined Effects')
        ax_combined.plot(x_main[idx_main], -Cp_camber[idx_main], 'g--', lw=1, alpha=0.5, label='Camber only')
        ax_combined.plot(x_base[idx_base], -Cp_base[idx_base], 'b--', lw=1, alpha=0.5, label='Base')
        ax_combined.axhline(y=1, color='k', linestyle='--', alpha=0.5)
        ax_combined.set_xlabel('x/c')
        ax_combined.set_ylabel('-Cp')
        ax_combined.set_title('Combined Effects on Cp', fontsize=10)
        ax_combined.grid(True, alpha=0.3)
        ax_combined.legend(fontsize=8)
    
    def plot_lift_breakdown(self, ax, lift_results):
        """Plot lift coefficient breakdown by component"""
        
        # Theoretical breakdown
        theory_values = [
            lift_results['theory']['base'],
            lift_results['theory']['camber'],
            lift_results['theory']['flap'],
            lift_results['theory']['total']
        ]
        
        # Kutta-Joukowski breakdown
        kj_values = [
            lift_results['kutta_joukowski']['base'],
            lift_results['kutta_joukowski']['camber'],
            lift_results['kutta_joukowski']['flap'],
            lift_results['kutta_joukowski']['total']
        ]
        
        labels = ['Base\n(α + thickness)', 'Camber\nContribution', 'Flap\nContribution', 'Total']
        x = np.arange(len(labels))
        width = 0.35
        
        bars1 = ax.bar(x - width/2, theory_values, width, label='Theory', alpha=0.8, color='blue')
        bars2 = ax.bar(x + width/2, kj_values, width, label='Kutta-Joukowski', alpha=0.8, color='orange')
        
        # Add value labels
        for bars in [bars1, bars2]:
            for bar in bars:
                height = bar.get_height()
                if not np.isnan(height):
                    ax.text(bar.get_x() + bar.get_width()/2., height + 0.01,
                           f'{height:.3f}', ha='center', va='bottom', fontsize=8)
        
        ax.set_ylabel('CL')
        ax.set_title('Lift Coefficient Breakdown', fontsize=10)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8)
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3, axis='y')
    
    def plot_circulation_analysis(self, ax):
        """Plot circulation component analysis"""
        
        components = ['Base\n(α + thickness)', 'Camber\nEffect', 'Flap\nEffect']
        values = [
            self.params.Gamma_base,
            self.params.Gamma_camber if self.params.camber_enabled else 0,
            self.params.Gamma_flap if self.params.flap_enabled else 0
        ]
        colors = ['blue', 'green', 'red']
        
        bars = ax.bar(components, values, color=colors, alpha=0.7, edgecolor='black')
        
        # Add value labels
        for bar, value in zip(bars, values):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height + 0.01*abs(height),
                   f'{value:.3f}', ha='center', va='bottom', fontsize=9)
        
        # Add total line
        total_gamma = self.params.Gamma_total + (self.params.Gamma_flap if self.params.flap_enabled else 0)
        ax.axhline(y=total_gamma, color='black', linestyle='--', 
                  label=f'Total Γ = {total_gamma:.3f}', alpha=0.7)
        
        ax.set_ylabel('Circulation Γ')
        ax.set_title('Circulation Component Analysis', fontsize=10)
        ax.grid(True, alpha=0.3, axis='y')
        ax.legend(fontsize=8)
        plt.setp(ax.get_xticklabels(), fontsize=8)
    
    def plot_effect_isolation(self, ax, lift_results):
        """Plot isolated effect contributions"""
        
        # Calculate isolated contributions
        cl_base = lift_results['theory']['base']
        cl_camber_contribution = lift_results['theory']['camber']
        cl_flap_contribution = lift_results['theory']['flap']
        
        # Create stacked bar chart
        effects = ['Angle of\nAttack', 'Camber\nEffect', 'Flap\nEffect']
        values = [cl_base, cl_camber_contribution, cl_flap_contribution]
        colors = ['lightblue', 'lightgreen', 'lightcoral']
        
        # Cumulative values for stacking
        cumulative = np.cumsum([0] + values[:-1])
        
        bars = []
        for i, (effect, value, color) in enumerate(zip(effects, values, colors)):
            if value != 0:  # Only show enabled effects
                bar = ax.bar('Total CL', value, bottom=cumulative[i], 
                           color=color, alpha=0.8, label=effect, edgecolor='black')
                bars.append(bar)
                
                # Add value label
                ax.text(0, cumulative[i] + value/2, f'{value:.3f}', 
                       ha='center', va='center', fontsize=9, fontweight='bold')
        
        # Add total value at top
        total_cl = sum(values)
        ax.text(0, total_cl + 0.05, f'Total: {total_cl:.3f}', 
               ha='center', va='bottom', fontsize=10, fontweight='bold')
        
        ax.set_ylabel('CL Contribution')
        ax.set_title('Effect Isolation Analysis\n(Additive Components)', fontsize=10)
        ax.set_xlim(-0.5, 0.5)
        ax.set_ylim(0, total_cl * 1.15)
        ax.legend(fontsize=8, loc='upper right')
        ax.grid(True, alpha=0.3, axis='y')
    
    def finalize_plot(self):
        """Apply final layout and show"""
        plt.tight_layout(pad=2.0)
        plt.suptitle('Joukowski Airfoil - Separated Camber & Flap Analysis', fontsize=16, y=0.98)
        plt.show()

# ==================== MAIN EXECUTION ====================
def main():
    """Main execution function for separated camber and flap analysis"""
    
    # Initialize parameters with both effects enabled by default
    params = JoukowskiSeparatedParams()
    params.print_parameters()
    
    print(f"\n{'='*60}")
    print("SEPARATED ANALYSIS DEMONSTRATION")
    print(f"{'='*60}")
    
    # Initialize calculations
    calc = JoukowskiSeparatedCalculations(params)
    
    # Generate all contours
    contours = calc.generate_all_contours()
    
    # Calculate separated lift coefficients
    lift_results = calc.calculate_separated_lift_coefficients(contours)
    
    # Initialize plotter and create plots
    plotter = JoukowskiSeparatedPlotter(params, calc)
    fig, axes = plotter.create_comparison_figure()
    
    # Create all plots
    plotter.plot_geometry_comparison(axes['geometry_comparison'], contours)
    plotter.plot_streamlines_comparison(axes['streamlines_base'], axes['streamlines_combined'], contours)
    plotter.plot_cp_comparison(axes['cp_base'], axes['cp_camber'], axes['cp_combined'], contours, lift_results)
    plotter.plot_lift_breakdown(axes['lift_breakdown'], lift_results)
    plotter.plot_circulation_analysis(axes['circulation_analysis'])
    plotter.plot_effect_isolation(axes['effect_isolation'], lift_results)
    
    # Finalize plot
    plotter.finalize_plot()
    
    # Print detailed results
    print(f"\n{'='*60}")
    print("SEPARATED EFFECT ANALYSIS RESULTS")
    print(f"{'='*60}")
    
    print(f"\nLIFT COEFFICIENT BREAKDOWN:")
    print(f"{'Component':<20} {'Theory':<10} {'K-J':<10} {'Contribution':<15}")
    print("-" * 55)
    print(f"{'Base (α + thickness)':<20} {lift_results['theory']['base']:<10.4f} {lift_results['kutta_joukowski']['base']:<10.4f} {'Baseline':<15}")
    
    if params.camber_enabled:
        camber_pct = (lift_results['theory']['camber'] / lift_results['theory']['total']) * 100
        print(f"{'Camber Effect':<20} {lift_results['theory']['camber']:<10.4f} {lift_results['kutta_joukowski']['camber']:<10.4f} {camber_pct:<15.1f}%")
    
    if params.flap_enabled:
        flap_pct = (lift_results['theory']['flap'] / lift_results['theory']['total']) * 100
        print(f"{'Flap Effect':<20} {lift_results['theory']['flap']:<10.4f} {lift_results['kutta_joukowski']['flap']:<10.4f} {flap_pct:<15.1f}%")
    
    print("-" * 55)
    print(f"{'TOTAL':<20} {lift_results['theory']['total']:<10.4f} {lift_results['kutta_joukowski']['total']:<10.4f} {'100.0%':<15}")
    
    print(f"\nCIRCULATION ANALYSIS:")
    print(f"  Base circulation Γ_base   = {params.Gamma_base:.4f}")
    print(f"  Camber circulation Γ_c    = {params.Gamma_camber:.4f}")
    print(f"  Flap circulation Γ_f      = {params.Gamma_flap:.4f}")
    print(f"  Combined (main + camber)  = {params.Gamma_total:.4f}")
    
    if params.camber_enabled or params.flap_enabled:
        baseline_cl = lift_results['theory']['base']
        total_cl = lift_results['theory']['total']
        improvement = ((total_cl - baseline_cl) / baseline_cl) * 100
        print(f"\nPERFORMANCE IMPROVEMENT:")
        print(f"  Improvement over baseline = {improvement:.1f}%")
        
        if params.camber_enabled:
            camber_improvement = (lift_results['theory']['camber'] / baseline_cl) * 100
            print(f"  Camber contribution       = +{camber_improvement:.1f}%")
        
        if params.flap_enabled:
            flap_improvement = (lift_results['theory']['flap'] / baseline_cl) * 100
            print(f"  Flap contribution         = +{flap_improvement:.1f}%")
    
    print(f"\n{'='*60}")

# ==================== CONFIGURATION EXAMPLES ====================
def demo_configurations():
    """Demonstrate different configuration combinations"""
    
    print(f"\n{'='*70}")
    print("CONFIGURATION DEMONSTRATION")
    print(f"{'='*70}")
    
    configurations = [
        {"name": "Base Configuration", "camber": False, "flap": False},
        {"name": "Camber Only", "camber": True, "camber_h": 0.05, "flap": False},
        {"name": "Flap Only", "camber": False, "flap": True, "flap_angle": 10.0},
        {"name": "Combined Camber + Flap", "camber": True, "camber_h": 0.05, "flap": True, "flap_angle": 10.0},
        {"name": "High Camber", "camber": True, "camber_h": 0.08, "flap": False},
        {"name": "High Flap Deflection", "camber": False, "flap": True, "flap_angle": 20.0}
    ]
    
    print(f"{'Configuration':<25} {'CL Theory':<12} {'CL K-J':<12} {'Improvement':<12}")
    print("-" * 61)
    
    baseline_cl = None
    
    for config in configurations:
        # Set up parameters
        params = JoukowskiSeparatedParams()
        params.alpha_deg = 5.0  # Fixed angle of attack
        params.alpha = np.deg2rad(5.0)
        
        # Configure camber
        if config["camber"]:
            params.enable_camber(config.get("camber_h", 0.05))
        else:
            params.disable_camber()
        
        # Configure flap
        if config["flap"]:
            params.enable_flap(config.get("flap_angle", 10.0))
        else:
            params.disable_flap()
        
        # Calculate results
        calc = JoukowskiSeparatedCalculations(params)
        contours = calc.generate_all_contours()
        lift_results = calc.calculate_separated_lift_coefficients(contours)
        
        cl_theory = lift_results['theory']['total']
        cl_kj = lift_results['kutta_joukowski']['total']
        
        if baseline_cl is None:
            baseline_cl = cl_theory
            improvement = "Baseline"
        else:
            improvement = f"+{((cl_theory - baseline_cl) / baseline_cl) * 100:.1f}%"
        
        print(f"{config['name']:<25} {cl_theory:<12.4f} {cl_kj:<12.4f} {improvement:<12}")
    
    print(f"\n{'='*70}")

if __name__ == "__main__":
    main()
    demo_configurations()
