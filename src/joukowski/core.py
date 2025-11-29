"""
Integrated Joukowski Airfoil Analysis System

This module provides a unified interface for all Joukowski airfoil analysis capabilities,
including standard, cambered, flapped configurations with comprehensive visualization
and performance analysis.

Author: Assistant
Date: 2025-11-29
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')  # Set backend before importing pyplot
import matplotlib.pyplot as plt
import os
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Optional, Tuple, Union

# Create var directory if it doesn't exist  
# Navigate from src/joukowski/ back to project root, then to var/
VAR_DIR = Path(__file__).parent.parent.parent / "var"
VAR_DIR.mkdir(exist_ok=True)

class JoukowskiConfig:
    """Unified configuration class for all Joukowski airfoil types"""
    
    def __init__(self, config_type: str = "standard"):
        """
        Initialize configuration
        
        Args:
            config_type: "standard", "camber", "flap", "combined", "separated"
        """
        # Basic geometric parameters
        self.c = 1.0         # Joukowski parameter
        self.b = 0.1         # Circle center offset (controls thickness)
        self.R = self.c + self.b  # Circle radius
        
        # Flow parameters
        self.U_inf = 1.0     # Freestream velocity
        self.alpha_deg = 5.0 # Angle of attack (degrees)
        self.alpha = np.deg2rad(self.alpha_deg)
        
        # Configuration type and features
        self.config_type = config_type
        self._initialize_features()
        
        # Plotting parameters
        self.figure_dpi = 120
        self.save_plots = True
        self.output_dir = VAR_DIR
        
        # Update circulation after initialization
        self._calculate_circulation()
    
    def _initialize_features(self):
        """Initialize features based on configuration type"""
        if self.config_type == "standard":
            self.camber_enabled = False
            self.flap_enabled = False
            self.h = 0.0
            self.flap_angle_deg = 0.0
            
        elif self.config_type == "camber":
            self.camber_enabled = True
            self.flap_enabled = False
            self.h = 0.05 * self.c  # 5% camber
            self.flap_angle_deg = 0.0
            
        elif self.config_type == "flap":
            self.camber_enabled = False
            self.flap_enabled = True
            self.h = 0.0
            self.flap_angle_deg = 10.0
            
        elif self.config_type == "combined":
            self.camber_enabled = True
            self.flap_enabled = True
            self.h = 0.05 * self.c
            self.flap_angle_deg = 10.0
            
        elif self.config_type == "separated":
            self.camber_enabled = True
            self.flap_enabled = True
            self.h = 0.05 * self.c
            self.flap_angle_deg = 10.0
            self._separation_mode = True
        else:
            raise ValueError(f"Unknown config_type: {self.config_type}")
        
        # Common flap parameters
        self.flap_angle = np.deg2rad(self.flap_angle_deg)
        self.flap_chord_ratio = 0.25
        self.R_flap = 0.2 * self.R
        self.flap_center_offset = 0.8
    
    def _calculate_circulation(self):
        """Calculate circulation components"""
        # Base circulation (angle of attack + thickness)
        self.Gamma_base = 4 * np.pi * self.R * self.U_inf * np.sin(
            self.alpha + np.arcsin(self.b/self.R)
        )
        
        # Camber circulation
        if self.camber_enabled and self.h > 0:
            self.Gamma_camber = 4 * np.pi * self.R * self.U_inf * np.sin(np.arcsin(self.h/self.R))
        else:
            self.Gamma_camber = 0.0
        
        # Flap circulation
        if self.flap_enabled and abs(self.flap_angle) > 1e-6:
            self.Gamma_flap = 2 * np.pi * self.R_flap * self.U_inf * np.sin(self.flap_angle)
        else:
            self.Gamma_flap = 0.0
        
        # Total main airfoil circulation
        self.Gamma_total = self.Gamma_base + self.Gamma_camber
    
    def set_angle_of_attack(self, alpha_deg: float):
        """Set angle of attack and recalculate circulation"""
        self.alpha_deg = alpha_deg
        self.alpha = np.deg2rad(alpha_deg)
        self._calculate_circulation()
    
    def set_camber(self, h: float, enable: bool = True):
        """Set camber height and enable/disable"""
        self.h = h
        self.camber_enabled = enable and h > 0
        self._calculate_circulation()
    
    def set_flap(self, angle_deg: float, enable: bool = True):
        """Set flap angle and enable/disable"""
        self.flap_angle_deg = angle_deg
        self.flap_angle = np.deg2rad(angle_deg)
        self.flap_enabled = enable and abs(angle_deg) > 1e-3
        self._calculate_circulation()
    
    def get_config_description(self) -> str:
        """Get human-readable configuration description"""
        desc = f"α={self.alpha_deg}°"
        if self.camber_enabled:
            desc += f", Camber={self.h/self.c*100:.1f}%"
        if self.flap_enabled:
            desc += f", Flap={self.flap_angle_deg:.0f}°"
        return desc
    
    def print_summary(self):
        """Print configuration summary"""
        print(f"=== Joukowski Airfoil Configuration: {self.config_type.upper()} ===")
        print(f"Basic Parameters:")
        print(f"  Joukowski parameter c     = {self.c:.3f}")
        print(f"  Circle offset b           = {self.b:.3f}")
        print(f"  Circle radius R           = {self.R:.3f}")
        print(f"  Freestream velocity U∞    = {self.U_inf:.3f}")
        print(f"  Angle of attack α         = {self.alpha_deg:.1f}°")
        
        if self.camber_enabled:
            print(f"\nCamber Configuration:")
            print(f"  Camber height h           = {self.h:.4f} ({self.h/self.c*100:.1f}% chord)")
            print(f"  Camber circulation Γ_c    = {self.Gamma_camber:.4f}")
        
        if self.flap_enabled:
            print(f"\nFlap Configuration:")
            print(f"  Flap angle δ              = {self.flap_angle_deg:.1f}°")
            print(f"  Flap chord ratio          = {self.flap_chord_ratio:.2f}")
            print(f"  Flap circulation Γ_f      = {self.Gamma_flap:.4f}")
        
        print(f"\nCirculation Summary:")
        print(f"  Base circulation Γ_base   = {self.Gamma_base:.4f}")
        print(f"  Total circulation Γ_total = {self.Gamma_total:.4f}")
        print(f"==================================================")


class JoukowskiCalculator:
    """Unified calculation engine for all Joukowski airfoil configurations"""
    
    def __init__(self, config: JoukowskiConfig):
        self.config = config
    
    def joukowski_transform(self, zeta):
        """Joukowski transform: z = ζ + c²/ζ"""
        return zeta + self.config.c**2 / zeta
    
    def inverse_joukowski_transform(self, z):
        """Inverse Joukowski transform"""
        w = z / 2
        discriminant = w**2 - (self.config.c/2)**2
        sqrt_term = np.sqrt(discriminant + 0j)
        zeta1 = w + sqrt_term
        zeta2 = w - sqrt_term
        mask = np.abs(zeta1) >= np.abs(zeta2)
        return np.where(mask, zeta1, zeta2)
    
    def complex_potential(self, zeta, mode: str = "total"):
        """
        Complex potential in ζ plane
        
        Args:
            zeta: Complex coordinates in zeta plane
            mode: "base", "camber_only", "flap_only", "total"
        """
        # Base potential
        w_base = (self.config.U_inf * np.exp(-1j*self.config.alpha) * zeta + 
                  self.config.U_inf * np.exp(+1j*self.config.alpha) * (self.config.R**2 / zeta) + 
                  1j * self.config.Gamma_base / (2*np.pi) * np.log(zeta))
        
        if mode == "base":
            return w_base
        
        w_total = w_base
        
        # Add camber contribution
        if mode in ["camber_only", "total"] and self.config.camber_enabled:
            w_total += 1j * self.config.Gamma_camber / (2*np.pi) * np.log(zeta)
        
        # Add flap contribution
        if mode in ["flap_only", "total"] and self.config.flap_enabled:
            flap_center = -self.config.b + self.config.flap_center_offset * self.config.R
            w_total += 1j * self.config.Gamma_flap / (2*np.pi) * np.log(zeta - flap_center + 0j)
        
        return w_total
    
    def complex_velocity_zeta(self, zeta, mode: str = "total"):
        """Complex velocity dw/dζ in ζ plane"""
        # Base velocity
        v_base = (self.config.U_inf * np.exp(-1j*self.config.alpha) - 
                  self.config.U_inf * np.exp(+1j*self.config.alpha) * (self.config.R**2 / zeta**2) + 
                  1j * self.config.Gamma_base / (2*np.pi*zeta))
        
        if mode == "base":
            return v_base
        
        v_total = v_base
        
        # Add camber velocity
        if mode in ["camber_only", "total"] and self.config.camber_enabled:
            v_total += 1j * self.config.Gamma_camber / (2*np.pi*zeta)
        
        # Add flap velocity
        if mode in ["flap_only", "total"] and self.config.flap_enabled:
            flap_center = -self.config.b + self.config.flap_center_offset * self.config.R
            denominator = zeta - flap_center
            mask = np.abs(denominator) < 1e-12
            denominator = np.where(mask, 1e-12, denominator)
            v_total += 1j * self.config.Gamma_flap / (2*np.pi*denominator)
        
        return v_total
    
    def complex_velocity_z(self, zeta, mode: str = "total"):
        """Complex velocity dw/dz in z plane"""
        dw_dzeta = self.complex_velocity_zeta(zeta, mode)
        dz_dzeta = 1 - self.config.c**2 / zeta**2
        mask = np.abs(dz_dzeta) < 1e-12
        dz_dzeta = np.where(mask, 1e-12, dz_dzeta)
        return dw_dzeta / dz_dzeta
    
    def generate_airfoil_contour(self, n_points: int = 300):
        """Generate main airfoil contour"""
        theta = np.linspace(0, 2*np.pi, n_points)
        
        if self.config.camber_enabled:
            # Cambered circle
            zeta_circle = -self.config.b - 1j*self.config.h + self.config.R * np.exp(1j*theta)
        else:
            # Symmetric circle
            zeta_circle = -self.config.b + self.config.R * np.exp(1j*theta)
        
        z_airfoil = self.joukowski_transform(zeta_circle)
        return theta, zeta_circle, z_airfoil
    
    def generate_flap_contour(self, n_points: int = 80):
        """Generate flap contour"""
        if not self.config.flap_enabled:
            return np.array([]), np.array([]), np.array([])
        
        theta_flap = np.linspace(0, 2*np.pi, n_points)
        
        # Flap center position
        flap_center_zeta = (-self.config.b + self.config.flap_center_offset * self.config.R + 
                           (1j*0.1*self.config.h if self.config.camber_enabled else 0))
        
        # Create and transform flap circle
        zeta_flap_circle = flap_center_zeta + self.config.R_flap * np.exp(1j*theta_flap)
        z_flap_base = self.joukowski_transform(zeta_flap_circle)
        
        # Apply rotation for flap deflection
        _, _, z_main = self.generate_airfoil_contour()
        main_te_x = np.max(np.real(z_main))
        hinge_point = main_te_x + 1j*0.0
        
        z_flap_rotated = hinge_point + (z_flap_base - hinge_point) * np.exp(1j*self.config.flap_angle)
        
        return theta_flap, zeta_flap_circle, z_flap_rotated
    
    def calculate_surface_properties(self, theta, zeta_circle, z_airfoil, mode: str = "total"):
        """Calculate surface velocity and pressure coefficient"""
        V_mag = np.zeros(len(theta))
        Cp = np.zeros(len(theta))
        
        for i in range(len(theta)):
            zeta = zeta_circle[i]
            
            # Calculate complex velocity
            V_complex = self.complex_velocity_zeta(zeta, mode)
            
            # Transform to z plane
            dz_dzeta = 1 - self.config.c**2 / zeta**2
            if np.abs(dz_dzeta) < 1e-8:
                dz_dzeta = np.sign(dz_dzeta.real) * 1e-8 if dz_dzeta.real != 0 else 1e-8
            
            V_z_complex = V_complex / dz_dzeta
            V_mag[i] = np.abs(V_z_complex)
            
            # Calculate pressure coefficient
            V_ratio = V_mag[i] / self.config.U_inf
            V_ratio = np.clip(V_ratio, 0.1, 5.0)
            Cp[i] = 1 - V_ratio**2
        
        return V_mag, Cp
    
    def calculate_lift_coefficients(self):
        """Calculate lift coefficients using multiple methods"""
        # Generate contours
        theta, zeta_circle, z_airfoil = self.generate_airfoil_contour()
        theta_flap, zeta_flap, z_flap = self.generate_flap_contour()
        
        # Calculate surface properties
        V_mag, Cp = self.calculate_surface_properties(theta, zeta_circle, z_airfoil)
        
        # Extract coordinates
        x_main = np.real(z_airfoil)
        y_main = np.imag(z_airfoil)
        chord = max(x_main) - min(x_main)
        
        # Theoretical lift coefficients
        CL_theory_base = 2 * np.pi * (self.config.alpha + np.arcsin(self.config.b/self.config.R))
        CL_theory_camber = (2 * np.pi * np.arcsin(self.config.h/self.config.R) 
                           if self.config.camber_enabled else 0.0)
        CL_theory_flap = (2 * np.pi * self.config.flap_chord_ratio * np.sin(self.config.flap_angle)
                         if self.config.flap_enabled else 0.0)
        CL_theory_total = CL_theory_base + CL_theory_camber + CL_theory_flap
        
        # Kutta-Joukowski
        total_circulation = self.config.Gamma_total + self.config.Gamma_flap
        CL_kutta_joukowski = 2 * total_circulation / (self.config.U_inf * chord)
        
        # Pressure integration
        CL_pressure = self._integrate_pressure(x_main, y_main, Cp, chord)
        
        return {
            'theory': {
                'base': CL_theory_base,
                'camber': CL_theory_camber,
                'flap': CL_theory_flap,
                'total': CL_theory_total
            },
            'kutta_joukowski': CL_kutta_joukowski,
            'pressure': CL_pressure,
            'chord': chord,
            'surface_data': {'Cp': Cp, 'V_mag': V_mag, 'x': x_main, 'y': y_main}
        }
    
    def _integrate_pressure(self, x_airfoil, y_airfoil, Cp, chord):
        """Integrate pressure over airfoil surface"""
        # Close contour
        x_a = np.append(x_airfoil, x_airfoil[0])
        y_a = np.append(y_airfoil, y_airfoil[0])
        Cp_a = np.append(Cp, Cp[0])
        
        # Calculate surface elements
        dx = np.diff(x_a)
        dy = np.diff(y_a)
        ds = np.sqrt(dx**2 + dy**2)
        
        # Outward normal vectors
        nx = dy / (ds + 1e-12)
        ny = -dx / (ds + 1e-12)
        
        # Lift direction
        nx_lift = -np.sin(self.config.alpha)
        ny_lift = np.cos(self.config.alpha)
        
        # Clip extreme values
        Cp_clipped = np.clip(Cp_a[:-1], -20, 20)
        
        # Check for valid values
        valid_mask = np.isfinite(Cp_clipped) & np.isfinite(nx) & np.isfinite(ny) & np.isfinite(ds)
        
        if np.any(valid_mask):
            n_lift = nx[valid_mask] * nx_lift + ny[valid_mask] * ny_lift
            dCL = -Cp_clipped[valid_mask] * n_lift * (ds[valid_mask] / chord)
            return np.sum(dCL)
        else:
            return np.nan


class JoukowskiVisualizer:
    """Unified visualization system for Joukowski airfoil analysis"""
    
    def __init__(self, config: JoukowskiConfig, calculator: JoukowskiCalculator):
        self.config = config
        self.calc = calculator
        self.timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        
        # Set matplotlib parameters
        plt.rcParams['figure.dpi'] = config.figure_dpi
        plt.rcParams['savefig.dpi'] = 300
        plt.rcParams['savefig.bbox'] = 'tight'
        plt.rcParams['savefig.pad_inches'] = 0.1
    
    def create_comprehensive_analysis(self, save_individual: bool = True):
        """Create comprehensive analysis with all plots"""
        print(f"Generating comprehensive analysis for {self.config.config_type} configuration...")
        
        # Calculate lift results
        lift_results = self.calc.calculate_lift_coefficients()
        
        # Generate contours
        theta, zeta_circle, z_airfoil = self.calc.generate_airfoil_contour()
        theta_flap, zeta_flap, z_flap = self.calc.generate_flap_contour()
        
        # Create main comprehensive figure
        fig = self._create_main_figure(theta, zeta_circle, z_airfoil, 
                                     theta_flap, zeta_flap, z_flap, lift_results)
        
        # Save main figure
        filename = f"joukowski_{self.config.config_type}_comprehensive_{self.timestamp}.png"
        filepath = self.config.output_dir / filename
        fig.savefig(filepath)
        print(f"Saved comprehensive analysis: {filepath}")
        
        if save_individual:
            self._save_individual_plots(theta, zeta_circle, z_airfoil, 
                                      theta_flap, zeta_flap, z_flap, lift_results)
        
        # Always close figure after saving to free memory
        plt.close(fig)
        
        return lift_results
    
    def _create_main_figure(self, theta, zeta_circle, z_airfoil, 
                          theta_flap, zeta_flap, z_flap, lift_results):
        """Create main comprehensive figure"""
        fig = plt.figure(figsize=(20, 15))
        
        # Create subplots
        axes = {
            'geometry': plt.subplot(3, 3, 1),
            'zeta_streamlines': plt.subplot(3, 3, 2),
            'z_streamlines': plt.subplot(3, 3, 3),
            'pressure_dist': plt.subplot(3, 3, 4),
            'cp_polar': plt.subplot(3, 3, 5),
            'velocity_contour': plt.subplot(3, 3, 6),
            'lift_breakdown': plt.subplot(3, 3, 7),
            'circulation_analysis': plt.subplot(3, 3, 8),
            'performance_summary': plt.subplot(3, 3, 9)
        }
        
        # Generate all plots
        self._plot_geometry(axes['geometry'], z_airfoil, z_flap)
        self._plot_zeta_streamlines(axes['zeta_streamlines'])
        self._plot_z_streamlines(axes['z_streamlines'], z_airfoil, z_flap)
        self._plot_pressure_distribution(axes['pressure_dist'], lift_results)
        self._plot_cp_polar(axes['cp_polar'], theta, lift_results)
        self._plot_velocity_contour(axes['velocity_contour'], z_airfoil, z_flap)
        self._plot_lift_breakdown(axes['lift_breakdown'], lift_results)
        self._plot_circulation_analysis(axes['circulation_analysis'])
        self._plot_performance_summary(axes['performance_summary'], lift_results)
        
        # Set main title
        config_desc = self.config.get_config_description()
        fig.suptitle(f'Joukowski Airfoil Analysis - {self.config.config_type.title()} ({config_desc})', 
                    fontsize=16, y=0.98)
        
        plt.tight_layout(pad=2.0)
        plt.subplots_adjust(top=0.94)
        
        return fig
    
    def _plot_geometry(self, ax, z_airfoil, z_flap):
        """Plot airfoil geometry"""
        x_main = np.real(z_airfoil)
        y_main = np.imag(z_airfoil)
        
        ax.plot(x_main, y_main, 'k-', lw=3, label='Main Airfoil')
        
        if len(z_flap) > 0:
            x_flap = np.real(z_flap)
            y_flap = np.imag(z_flap)
            ax.plot(x_flap, y_flap, 'r-', lw=2, label=f'Flap (δ={self.config.flap_angle_deg}°)')
        
        # Add camber line if applicable
        if self.config.camber_enabled:
            self._add_camber_line(ax, x_main, y_main)
        
        ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5)
        ax.axvline(x=0, color='gray', linestyle=':', alpha=0.3)
        ax.set_xlim(-1.2, 2.0)
        ax.set_ylim(-0.8, 0.8)
        ax.set_aspect('equal')
        ax.set_xlabel('x/c')
        ax.set_ylabel('y/c')
        ax.set_title(f'Airfoil Geometry\n{self.config.get_config_description()}')
        ax.grid(True, alpha=0.3)
        ax.legend()
    
    def _add_camber_line(self, ax, x_main, y_main):
        """Add mean camber line to geometry plot"""
        x_sorted_idx = np.argsort(x_main)
        x_sorted = x_main[x_sorted_idx]
        y_sorted = y_main[x_sorted_idx]
        
        # Simple camber line estimation
        n_camber = len(x_sorted) // 2
        if n_camber > 0:
            upper_y = y_sorted[:n_camber]
            lower_y = y_sorted[n_camber:][::-1]
            x_camber = x_sorted[:n_camber]
            
            if len(upper_y) == len(lower_y):
                camber_line = (upper_y + lower_y) / 2
                ax.plot(x_camber, camber_line, 'g--', lw=2, alpha=0.7, label='Mean Camber Line')
    
    def _plot_zeta_streamlines(self, ax):
        """Plot streamlines in ζ plane"""
        # Create grid
        x_zeta = np.linspace(-2.5, 1.5, 15)
        y_zeta = np.linspace(-1.8, 1.8, 20)
        X_zeta, Y_zeta = np.meshgrid(x_zeta, y_zeta)
        zeta_grid = X_zeta + 1j*Y_zeta
        
        # Calculate velocity
        vel_zeta = self.calc.complex_velocity_zeta(zeta_grid)
        u_zeta = np.real(vel_zeta)
        v_zeta = np.imag(vel_zeta)
        
        # Plot streamlines
        ax.streamplot(X_zeta, Y_zeta, u_zeta, v_zeta, density=2, linewidth=1, arrowsize=1, color='C0')
        
        # Draw circles
        circle_theta = np.linspace(0, 2*np.pi, 100)
        
        # Main circle
        if self.config.camber_enabled:
            circle_x = -self.config.b + self.config.R * np.cos(circle_theta)
            circle_y = -self.config.h + self.config.R * np.sin(circle_theta)
            ax.plot(circle_x, circle_y, 'k-', lw=3, label='Main Circle (Cambered)')
        else:
            circle_x = -self.config.b + self.config.R * np.cos(circle_theta)
            circle_y = self.config.R * np.sin(circle_theta)
            ax.plot(circle_x, circle_y, 'k-', lw=3, label='Main Circle')
        
        # Flap circle
        if self.config.flap_enabled:
            flap_center_x = -self.config.b + self.config.flap_center_offset * self.config.R
            flap_center_y = 0.1 * self.config.h if self.config.camber_enabled else 0
            flap_x = flap_center_x + self.config.R_flap * np.cos(circle_theta)
            flap_y = flap_center_y + self.config.R_flap * np.sin(circle_theta)
            ax.plot(flap_x, flap_y, 'r--', lw=2, label='Flap Circle')
        
        ax.set_xlim(-2.5, 1.5)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect('equal')
        ax.set_title('ζ Plane Streamlines')
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    
    def _plot_z_streamlines(self, ax, z_airfoil, z_flap):
        """Plot streamlines in z plane"""
        x_main = np.real(z_airfoil)
        y_main = np.imag(z_airfoil)
        
        # Create grid
        x_grid = np.linspace(-2.0, 1.8, 22)
        y_grid = np.linspace(-1.0, 1.0, 16)
        X, Y = np.meshgrid(x_grid, y_grid)
        Z = X + 1j*Y
        
        # Remove points too close to airfoil
        min_distance = 0.08
        main_complex = x_main + 1j*y_main
        distance_to_main = np.min([np.abs(Z - af_point) for af_point in main_complex[::10]], axis=0)
        valid_mask = distance_to_main > min_distance
        
        # Also consider flap if present
        if len(z_flap) > 0:
            x_flap = np.real(z_flap)
            y_flap = np.imag(z_flap)
            flap_complex = x_flap + 1j*y_flap
            distance_to_flap = np.min([np.abs(Z - fl_point) for fl_point in flap_complex[::5]], axis=0)
            valid_mask = valid_mask & (distance_to_flap > min_distance)
        
        # Calculate velocity
        zeta_grid = self.calc.inverse_joukowski_transform(Z)
        vel_z = self.calc.complex_velocity_z(zeta_grid)
        u = np.where(valid_mask, np.real(vel_z), 0)
        v = np.where(valid_mask, np.imag(vel_z), 0)
        
        # Plot streamlines
        ax.streamplot(X, Y, u, v, density=1.8, linewidth=1, arrowsize=1, color='C1')
        
        # Plot airfoils
        ax.plot(x_main, y_main, 'k-', lw=3, label='Main Airfoil')
        if len(z_flap) > 0:
            ax.plot(x_flap, y_flap, 'r-', lw=2, label='Flap')
        
        ax.set_xlim(-2.0, 1.8)
        ax.set_ylim(-1.0, 1.0)
        ax.set_aspect('equal')
        ax.set_title('Physical Plane Streamlines')
        ax.grid(True, alpha=0.3)
        if len(z_flap) > 0:
            ax.legend(fontsize=8)
    
    def _plot_pressure_distribution(self, ax, lift_results):
        """Plot pressure coefficient distribution"""
        x = lift_results['surface_data']['x']
        Cp = lift_results['surface_data']['Cp']
        
        # Sort by x-coordinate
        idx = np.argsort(x)
        
        ax.plot(x[idx], -Cp[idx], 'b-', lw=2, label='Cp Distribution')
        ax.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation')
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.3)
        
        ax.set_xlabel('x/c')
        ax.set_ylabel('-Cp')
        ax.set_title('Pressure Coefficient Distribution')
        ax.grid(True, alpha=0.3)
        ax.legend()
    
    def _plot_cp_polar(self, ax, theta, lift_results):
        """Plot Cp vs angle on circle"""
        Cp = lift_results['surface_data']['Cp']
        
        ax.plot(theta*180/np.pi, -Cp, 'r-', lw=2)
        ax.set_xlabel('Angle on circle θ (deg)')
        ax.set_ylabel('-Cp')
        ax.set_title('Cp vs θ on Original Circle')
        ax.grid(True, alpha=0.3)
    
    def _plot_velocity_contour(self, ax, z_airfoil, z_flap):
        """Plot velocity magnitude contours"""
        x_main = np.real(z_airfoil)
        y_main = np.imag(z_airfoil)
        
        # Create grid
        x_grid = np.linspace(-2.0, 1.8, 30)
        y_grid = np.linspace(-1.0, 1.0, 20)
        X, Y = np.meshgrid(x_grid, y_grid)
        Z = X + 1j*Y
        
        # Remove points too close to airfoil
        min_distance = 0.08
        main_complex = x_main + 1j*y_main
        distance_to_main = np.min([np.abs(Z - af_point) for af_point in main_complex[::10]], axis=0)
        valid_mask = distance_to_main > min_distance
        
        if len(z_flap) > 0:
            x_flap = np.real(z_flap)
            y_flap = np.imag(z_flap)
            flap_complex = x_flap + 1j*y_flap
            distance_to_flap = np.min([np.abs(Z - fl_point) for fl_point in flap_complex[::5]], axis=0)
            valid_mask = valid_mask & (distance_to_flap > min_distance)
        
        # Calculate velocity magnitude
        zeta_grid = self.calc.inverse_joukowski_transform(Z)
        vel_z = self.calc.complex_velocity_z(zeta_grid)
        vel_mag = np.abs(vel_z)
        vel_mag_clipped = np.clip(vel_mag, 0, 3*self.config.U_inf)
        vel_mag_clipped = np.where(valid_mask, vel_mag_clipped, np.nan)
        
        # Plot contours
        levels = np.linspace(0, 2.5*self.config.U_inf, 20)
        cs = ax.contourf(X, Y, vel_mag_clipped, levels=levels, cmap='viridis', alpha=0.8)
        
        # Add colorbar
        cbar = plt.colorbar(cs, ax=ax, label='|V|/U∞', shrink=0.8)
        cbar.ax.tick_params(labelsize=8)
        
        # Plot airfoils
        ax.plot(x_main, y_main, 'k-', lw=2)
        if len(z_flap) > 0:
            ax.plot(x_flap, y_flap, 'r-', lw=2)
        
        ax.set_xlim(-2.0, 1.8)
        ax.set_ylim(-1.0, 1.0)
        ax.set_aspect('equal')
        ax.set_title('Velocity Magnitude')
        ax.grid(True, alpha=0.3)
    
    def _plot_lift_breakdown(self, ax, lift_results):
        """Plot lift coefficient breakdown"""
        components = ['Base\n(α + thickness)', 'Camber\nContribution', 'Flap\nContribution', 'Total']
        theory_values = [
            lift_results['theory']['base'],
            lift_results['theory']['camber'],
            lift_results['theory']['flap'],
            lift_results['theory']['total']
        ]
        
        colors = ['lightblue', 'lightgreen', 'lightcoral', 'gold']
        bars = ax.bar(components, theory_values, color=colors, alpha=0.8, edgecolor='black')
        
        # Add value labels
        for bar, value in zip(bars, theory_values):
            if value != 0:
                ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 0.01,
                       f'{value:.3f}', ha='center', va='bottom', fontsize=9, fontweight='bold')
        
        ax.set_ylabel('CL')
        ax.set_title('Lift Coefficient Breakdown')
        ax.grid(True, alpha=0.3, axis='y')
        plt.setp(ax.get_xticklabels(), fontsize=8)
    
    def _plot_circulation_analysis(self, ax):
        """Plot circulation component analysis"""
        components = ['Base\n(α + thickness)', 'Camber\nEffect', 'Flap\nEffect']
        values = [self.config.Gamma_base, self.config.Gamma_camber, self.config.Gamma_flap]
        colors = ['blue', 'green', 'red']
        
        # Only show non-zero components
        non_zero_mask = [abs(v) > 1e-6 for v in values]
        components = [c for c, nz in zip(components, non_zero_mask) if nz]
        values = [v for v, nz in zip(values, non_zero_mask) if nz]
        colors = [c for c, nz in zip(colors, non_zero_mask) if nz]
        
        bars = ax.bar(components, values, color=colors, alpha=0.7, edgecolor='black')
        
        # Add value labels
        for bar, value in zip(bars, values):
            ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 0.01*abs(value),
                   f'{value:.3f}', ha='center', va='bottom', fontsize=9)
        
        # Add total line
        total_gamma = self.config.Gamma_total + self.config.Gamma_flap
        ax.axhline(y=total_gamma, color='black', linestyle='--', 
                  label=f'Total Γ = {total_gamma:.3f}', alpha=0.7)
        
        ax.set_ylabel('Circulation Γ')
        ax.set_title('Circulation Analysis')
        ax.grid(True, alpha=0.3, axis='y')
        ax.legend(fontsize=8)
        plt.setp(ax.get_xticklabels(), fontsize=8)
    
    def _plot_performance_summary(self, ax, lift_results):
        """Plot performance summary"""
        methods = ['Theory', 'Kutta-Joukowski', 'Pressure Integration']
        values = [
            lift_results['theory']['total'],
            lift_results['kutta_joukowski'],
            lift_results['pressure'] if not np.isnan(lift_results['pressure']) else 0
        ]
        colors = ['blue', 'orange', 'green']
        
        bars = ax.bar(methods, values, color=colors, alpha=0.8, edgecolor='black')
        
        # Add value labels
        for bar, value in zip(bars, values):
            if not np.isnan(value) and value != 0:
                ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 0.01,
                       f'{value:.4f}', ha='center', va='bottom', fontsize=9)
        
        ax.set_ylabel('CL')
        ax.set_title('Lift Coefficient Methods Comparison')
        ax.grid(True, alpha=0.3, axis='y')
        plt.setp(ax.get_xticklabels(), rotation=15, ha='right', fontsize=8)
    
    def _save_individual_plots(self, theta, zeta_circle, z_airfoil, 
                             theta_flap, zeta_flap, z_flap, lift_results):
        """Save individual plots"""
        print("Saving individual plots...")
        
        # Individual plot functions
        individual_plots = [
            ('geometry', lambda: self._create_individual_geometry(z_airfoil, z_flap)),
            ('streamlines_zeta', lambda: self._create_individual_zeta_streamlines()),
            ('streamlines_z', lambda: self._create_individual_z_streamlines(z_airfoil, z_flap)),
            ('pressure_analysis', lambda: self._create_individual_pressure_analysis(theta, lift_results)),
            ('performance_comparison', lambda: self._create_individual_performance_comparison(lift_results))
        ]
        
        for plot_name, plot_func in individual_plots:
            try:
                fig = plot_func()
                filename = f"joukowski_{self.config.config_type}_{plot_name}_{self.timestamp}.png"
                filepath = self.config.output_dir / filename
                fig.savefig(filepath)
                plt.close(fig)
                print(f"  Saved: {filename}")
            except Exception as e:
                print(f"  Error saving {plot_name}: {e}")
    
    def _create_individual_geometry(self, z_airfoil, z_flap):
        """Create individual geometry plot"""
        fig, ax = plt.subplots(1, 1, figsize=(12, 8))
        self._plot_geometry(ax, z_airfoil, z_flap)
        fig.suptitle(f'Joukowski Airfoil Geometry - {self.config.config_type.title()}', fontsize=14)
        plt.tight_layout()
        return fig
    
    def _create_individual_zeta_streamlines(self):
        """Create individual ζ plane streamlines plot"""
        fig, ax = plt.subplots(1, 1, figsize=(12, 9))
        self._plot_zeta_streamlines(ax)
        fig.suptitle(f'ζ Plane Streamlines - {self.config.config_type.title()}', fontsize=14)
        plt.tight_layout()
        return fig
    
    def _create_individual_z_streamlines(self, z_airfoil, z_flap):
        """Create individual z plane streamlines plot"""
        fig, ax = plt.subplots(1, 1, figsize=(12, 8))
        self._plot_z_streamlines(ax, z_airfoil, z_flap)
        fig.suptitle(f'Physical Plane Streamlines - {self.config.config_type.title()}', fontsize=14)
        plt.tight_layout()
        return fig
    
    def _create_individual_pressure_analysis(self, theta, lift_results):
        """Create individual pressure analysis plot"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
        self._plot_pressure_distribution(ax1, lift_results)
        self._plot_cp_polar(ax2, theta, lift_results)
        fig.suptitle(f'Pressure Analysis - {self.config.config_type.title()}', fontsize=14)
        plt.tight_layout()
        return fig
    
    def _create_individual_performance_comparison(self, lift_results):
        """Create individual performance comparison plot"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
        self._plot_lift_breakdown(ax1, lift_results)
        self._plot_performance_summary(ax2, lift_results)
        fig.suptitle(f'Performance Analysis - {self.config.config_type.title()}', fontsize=14)
        plt.tight_layout()
        return fig


class JoukowskiAnalyzer:
    """Main integrated analyzer for Joukowski airfoil system"""
    
    def __init__(self):
        self.configs = {}
        self.calculators = {}
        self.visualizers = {}
        self.results = {}
    
    def add_configuration(self, name: str, config_type: str, **kwargs):
        """Add a new configuration"""
        config = JoukowskiConfig(config_type)
        
        # Apply any custom parameters
        for key, value in kwargs.items():
            if hasattr(config, key):
                setattr(config, key, value)
        
        config._calculate_circulation()
        
        self.configs[name] = config
        self.calculators[name] = JoukowskiCalculator(config)
        self.visualizers[name] = JoukowskiVisualizer(config, self.calculators[name])
        
        print(f"Added configuration '{name}' ({config_type})")
        return config
    
    def analyze_configuration(self, name: str, save_individual: bool = False):
        """Analyze a specific configuration"""
        if name not in self.configs:
            raise ValueError(f"Configuration '{name}' not found")
        
        print(f"\nAnalyzing configuration: {name}")
        self.configs[name].print_summary()
        
        # Run analysis
        results = self.visualizers[name].create_comprehensive_analysis(save_individual)
        self.results[name] = results
        
        # Print results
        self._print_results(name, results)
        
        return results
    
    def compare_configurations(self, config_names: List[str] = None):
        """Compare multiple configurations"""
        if config_names is None:
            config_names = list(self.configs.keys())
        
        if len(config_names) < 2:
            print("Need at least 2 configurations to compare")
            return
        
        print(f"\n{'='*80}")
        print("CONFIGURATION COMPARISON")
        print(f"{'='*80}")
        
        # Ensure all configurations are analyzed
        for name in config_names:
            if name not in self.results:
                self.analyze_configuration(name, save_individual=False)
        
        # Create comparison table
        print(f"{'Configuration':<20} {'Type':<12} {'CL Theory':<10} {'CL K-J':<10} {'Improvement':<12}")
        print("-" * 74)
        
        baseline_cl = None
        for name in config_names:
            config = self.configs[name]
            results = self.results[name]
            cl_theory = results['theory']['total']
            cl_kj = results['kutta_joukowski']
            
            if baseline_cl is None:
                baseline_cl = cl_theory
                improvement = "Baseline"
            else:
                improvement = f"+{((cl_theory - baseline_cl) / baseline_cl * 100):.1f}%"
            
            print(f"{name:<20} {config.config_type:<12} {cl_theory:<10.4f} {cl_kj:<10.4f} {improvement:<12}")
        
        # Create comparison visualization
        self._create_comparison_visualization(config_names)
        
        print(f"{'='*80}")
    
    def _create_comparison_visualization(self, config_names: List[str]):
        """Create comparison visualization"""
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(16, 12))
        
        # 1. Geometry comparison
        for name in config_names:
            calc = self.calculators[name]
            config = self.configs[name]
            _, _, z_airfoil = calc.generate_airfoil_contour()
            
            x = np.real(z_airfoil)
            y = np.imag(z_airfoil)
            ax1.plot(x, y, lw=2, label=f'{name} ({config.config_type})')
        
        ax1.set_xlim(-1.2, 2.0)
        ax1.set_ylim(-0.8, 0.8)
        ax1.set_aspect('equal')
        ax1.set_title('Geometry Comparison')
        ax1.grid(True, alpha=0.3)
        ax1.legend()
        
        # 2. Lift coefficient comparison
        names = []
        cl_theory = []
        cl_kj = []
        
        for name in config_names:
            names.append(name)
            cl_theory.append(self.results[name]['theory']['total'])
            cl_kj.append(self.results[name]['kutta_joukowski'])
        
        x = np.arange(len(names))
        width = 0.35
        
        ax2.bar(x - width/2, cl_theory, width, label='Theory', alpha=0.8)
        ax2.bar(x + width/2, cl_kj, width, label='Kutta-Joukowski', alpha=0.8)
        
        ax2.set_xlabel('Configuration')
        ax2.set_ylabel('CL')
        ax2.set_title('Lift Coefficient Comparison')
        ax2.set_xticks(x)
        ax2.set_xticklabels(names, rotation=45)
        ax2.legend()
        ax2.grid(True, alpha=0.3, axis='y')
        
        # 3. Effect breakdown
        effect_names = ['Base', 'Camber', 'Flap']
        bottom_values = np.zeros(len(config_names))
        
        for i, effect in enumerate(['base', 'camber', 'flap']):
            values = []
            for name in config_names:
                values.append(self.results[name]['theory'][effect])
            
            ax3.bar(names, values, bottom=bottom_values, label=effect.title(), alpha=0.8)
            bottom_values += values
        
        ax3.set_xlabel('Configuration')
        ax3.set_ylabel('CL Contribution')
        ax3.set_title('Effect Breakdown')
        ax3.legend()
        ax3.grid(True, alpha=0.3, axis='y')
        plt.setp(ax3.get_xticklabels(), rotation=45)
        
        # 4. Circulation analysis
        circulation_components = ['Base', 'Camber', 'Flap']
        
        for i, name in enumerate(config_names):
            config = self.configs[name]
            circulations = [config.Gamma_base, config.Gamma_camber, config.Gamma_flap]
            
            x_pos = np.arange(len(circulation_components)) + i * 0.25
            ax4.bar(x_pos, circulations, width=0.2, label=name, alpha=0.8)
        
        ax4.set_xlabel('Circulation Component')
        ax4.set_ylabel('Γ')
        ax4.set_title('Circulation Comparison')
        ax4.set_xticks(np.arange(len(circulation_components)) + 0.125)
        ax4.set_xticklabels(circulation_components)
        ax4.legend()
        ax4.grid(True, alpha=0.3, axis='y')
        
        fig.suptitle('Joukowski Airfoil Configuration Comparison', fontsize=16)
        plt.tight_layout()
        
        # Save comparison plot
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        filename = f"joukowski_comparison_{timestamp}.png"
        filepath = VAR_DIR / filename
        fig.savefig(filepath)
        print(f"Saved comparison plot: {filepath}")
        
        plt.close(fig)
    
    def _print_results(self, name: str, results: Dict):
        """Print analysis results"""
        print(f"\n=== Analysis Results for '{name}' ===")
        print(f"Chord length: {results['chord']:.4f}")
        print(f"Lift Coefficients:")
        print(f"  Theory (Total): {results['theory']['total']:.4f}")
        print(f"    ├─ Base: {results['theory']['base']:.4f}")
        print(f"    ├─ Camber: {results['theory']['camber']:.4f}")
        print(f"    └─ Flap: {results['theory']['flap']:.4f}")
        print(f"  Kutta-Joukowski: {results['kutta_joukowski']:.4f}")
        print(f"  Pressure Integration: {results['pressure']:.4f}")
        print(f"=====================================")
    
    def run_standard_analysis_suite(self):
        """Run standard analysis suite with common configurations"""
        print("Running Standard Joukowski Airfoil Analysis Suite")
        print("=" * 60)
        
        # Define standard configurations
        configs = [
            ("Standard", "standard", {}),
            ("Camber_3%", "camber", {"h": 0.03}),
            ("Camber_5%", "camber", {"h": 0.05}),
            ("Flap_10deg", "flap", {"flap_angle_deg": 10.0}),
            ("Flap_15deg", "flap", {"flap_angle_deg": 15.0}),
            ("Combined_3%_10deg", "combined", {"h": 0.03, "flap_angle_deg": 10.0}),
            ("Combined_5%_15deg", "combined", {"h": 0.05, "flap_angle_deg": 15.0}),
        ]
        
        # Add all configurations
        for name, config_type, params in configs:
            self.add_configuration(name, config_type, **params)
        
        # Analyze each configuration
        for name, _, _ in configs:
            self.analyze_configuration(name, save_individual=False)
        
        # Create comparison
        config_names = [name for name, _, _ in configs]
        self.compare_configurations(config_names)
        
        return self.results


def main():
    """Main execution function"""
    print("🚀 Integrated Joukowski Airfoil Analysis System")
    print("=" * 60)
    
    # Create analyzer
    analyzer = JoukowskiAnalyzer()
    
    # Run standard analysis suite
    results = analyzer.run_standard_analysis_suite()
    
    print(f"\n✅ Analysis complete! All plots saved to: {VAR_DIR}")
    print(f"📊 Generated {len(results)} configuration analyses")
    
    return analyzer, results


if __name__ == "__main__":
    analyzer, results = main()
