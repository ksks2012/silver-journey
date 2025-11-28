import numpy as np
import matplotlib.pyplot as plt
from utils.joukowski import JoukowskiParams, JoukowskiCalculations
from utils.joukowski_camber_flap import JoukowskiCamberFlapParams, JoukowskiCamberFlapCalculations

class JoukowskiComparison:
    """Class for comparing standard vs camber+flap Joukowski airfoils"""
    
    def __init__(self):
        # Initialize parameters for both configurations
        self.params_standard = JoukowskiParams()
        self.params_camber_flap = JoukowskiCamberFlapParams()
        
        # Make sure both have same basic parameters for fair comparison
        self.params_camber_flap.c = self.params_standard.c
        self.params_camber_flap.b = self.params_standard.b
        self.params_camber_flap.R = self.params_standard.R
        self.params_camber_flap.U_inf = self.params_standard.U_inf
        self.params_camber_flap.alpha_deg = self.params_standard.alpha_deg
        self.params_camber_flap.alpha = self.params_standard.alpha
        
        # Initialize calculation classes
        self.calc_standard = JoukowskiCalculations(self.params_standard)
        self.calc_camber_flap = JoukowskiCamberFlapCalculations(self.params_camber_flap)
    
    def generate_comparison_data(self):
        """Generate data for both airfoil configurations"""
        
        # Standard Joukowski airfoil
        theta_std, zeta_std, z_std = self.calc_standard.generate_airfoil_contour()
        V_mag_std, Cp_std = self.calc_standard.calculate_surface_properties(theta_std, zeta_std, z_std)
        lift_std = self.calc_standard.calculate_lift_coefficients(z_std, Cp_std)
        
        # Cambered + Flap Joukowski airfoil
        combined_contour = self.calc_camber_flap.generate_combined_airfoil_contour()
        lift_camber_flap = self.calc_camber_flap.calculate_lift_coefficients(combined_contour)
        
        # Get main airfoil properties for comparison
        V_mag_main, Cp_main = self.calc_camber_flap.calculate_surface_properties_main(
            combined_contour['main']['theta'], 
            combined_contour['main']['zeta'], 
            combined_contour['main']['z']
        )
        
        return {
            'standard': {
                'theta': theta_std,
                'z': z_std,
                'Cp': Cp_std,
                'lift': lift_std
            },
            'camber_flap': {
                'combined_contour': combined_contour,
                'Cp_main': Cp_main,
                'lift': lift_camber_flap
            }
        }
    
    def plot_comparison(self):
        """Create comprehensive comparison plots"""
        
        # Generate comparison data
        data = self.generate_comparison_data()
        
        # Create figure with subplots
        fig = plt.figure(figsize=(20, 15))
        
        # 1. Airfoil geometry comparison
        ax1 = plt.subplot(2, 3, 1)
        self.plot_geometry_comparison(ax1, data)
        
        # 2. Pressure coefficient comparison
        ax2 = plt.subplot(2, 3, 2)
        self.plot_cp_comparison(ax2, data)
        
        # 3. Lift coefficient comparison
        ax3 = plt.subplot(2, 3, 3)
        self.plot_lift_comparison(ax3, data)
        
        # 4. Streamlines comparison (standard)
        ax4 = plt.subplot(2, 3, 4)
        self.plot_streamlines_standard(ax4, data)
        
        # 5. Streamlines comparison (camber+flap)
        ax5 = plt.subplot(2, 3, 5)
        self.plot_streamlines_camber_flap(ax5, data)
        
        # 6. Performance summary
        ax6 = plt.subplot(2, 3, 6)
        self.plot_performance_summary(ax6, data)
        
        plt.tight_layout(pad=3.0)
        plt.suptitle('Joukowski Airfoil Comparison: Standard vs Camber+Flap', fontsize=16, y=0.98)
        plt.show()
        
        return data
    
    def plot_geometry_comparison(self, ax, data):
        """Compare airfoil geometries"""
        # Standard airfoil
        x_std = np.real(data['standard']['z'])
        y_std = np.imag(data['standard']['z'])
        
        # Camber+flap airfoil
        x_main = np.real(data['camber_flap']['combined_contour']['main']['z'])
        y_main = np.imag(data['camber_flap']['combined_contour']['main']['z'])
        x_flap = np.real(data['camber_flap']['combined_contour']['flap']['z'])
        y_flap = np.imag(data['camber_flap']['combined_contour']['flap']['z'])
        
        # Plot both configurations
        ax.plot(x_std, y_std, 'b-', lw=2.5, label='Standard Joukowski', alpha=0.8)
        ax.plot(x_main, y_main, 'r-', lw=2.5, label='Cambered Main Airfoil')
        ax.plot(x_flap, y_flap, 'orange', lw=2, label=f'Flap (δ={self.params_camber_flap.flap_angle_deg}°)')
        
        # Add reference lines
        ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5, label='Chord Line')
        
        ax.set_xlim(-1.5, 2.0)
        ax.set_ylim(-0.8, 0.8)
        ax.set_aspect('equal')
        ax.set_xlabel('x/c')
        ax.set_ylabel('y/c')
        ax.set_title('Airfoil Geometry Comparison')
        ax.grid(True, alpha=0.3)
        ax.legend()
    
    def plot_cp_comparison(self, ax, data):
        """Compare pressure coefficient distributions"""
        # Standard airfoil
        x_std = np.real(data['standard']['z'])
        y_std = np.imag(data['standard']['z'])
        Cp_std = data['standard']['Cp']
        
        # Sort by x-coordinate for better visualization
        idx_std = np.argsort(x_std)
        
        # Camber+flap main airfoil
        x_main = np.real(data['camber_flap']['combined_contour']['main']['z'])
        Cp_main = data['camber_flap']['Cp_main']
        idx_main = np.argsort(x_main)
        
        # Plot pressure distributions
        ax.plot(x_std[idx_std], -Cp_std[idx_std], 'b-', lw=2, label='Standard Joukowski', alpha=0.8)
        ax.plot(x_main[idx_main], -Cp_main[idx_main], 'r-', lw=2, label='Cambered Airfoil')
        
        # Add reference lines
        ax.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation Point')
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.3)
        
        ax.set_xlabel('x/c')
        ax.set_ylabel('-Cp')
        ax.set_title('Pressure Coefficient Comparison')
        ax.grid(True, alpha=0.3)
        ax.legend()
        ax.set_ylim(-4, 4)
    
    def plot_lift_comparison(self, ax, data):
        """Compare lift coefficients"""
        # Extract lift data
        lift_std = data['standard']['lift']
        lift_cf = data['camber_flap']['lift']
        
        categories = ['Theory', 'Kutta-Joukowski', 'Pressure Integration']
        
        std_values = [lift_std['theory'], lift_std['kutta_joukowski'], lift_std['pressure']]
        cf_values = [lift_cf['theory'], lift_cf['kutta_joukowski'], lift_cf['pressure_total']]
        
        x = np.arange(len(categories))
        width = 0.35
        
        bars1 = ax.bar(x - width/2, std_values, width, label='Standard', alpha=0.8, color='blue')
        bars2 = ax.bar(x + width/2, cf_values, width, label='Camber+Flap', alpha=0.8, color='red')
        
        # Add value labels on bars
        for bars in [bars1, bars2]:
            for bar in bars:
                height = bar.get_height()
                if not np.isnan(height):
                    ax.text(bar.get_x() + bar.get_width()/2., height + 0.01,
                           f'{height:.3f}', ha='center', va='bottom', fontsize=9)
        
        ax.set_ylabel('CL')
        ax.set_title('Lift Coefficient Comparison')
        ax.set_xticks(x)
        ax.set_xticklabels(categories)
        ax.legend()
        ax.grid(True, alpha=0.3, axis='y')
    
    def plot_streamlines_standard(self, ax, data):
        """Plot streamlines for standard airfoil"""
        x_std = np.real(data['standard']['z'])
        y_std = np.imag(data['standard']['z'])
        
        # Create grid
        x_grid = np.linspace(-2.0, 1.5, 20)
        y_grid = np.linspace(-1.0, 1.0, 15)
        X, Y = np.meshgrid(x_grid, y_grid)
        Z = X + 1j*Y
        
        # Calculate velocity field
        zeta_grid = self.calc_standard.inverse_joukowski_transform(Z)
        vel_z = self.calc_standard.complex_velocity_z(zeta_grid)
        
        # Remove points too close to airfoil
        min_distance = 0.08
        airfoil_complex = x_std + 1j*y_std
        distance_to_airfoil = np.min([np.abs(Z - af_point) for af_point in airfoil_complex[::10]], axis=0)
        valid_mask = distance_to_airfoil > min_distance
        
        u = np.real(vel_z)
        v = np.imag(vel_z)
        u = np.where(valid_mask, u, 0)
        v = np.where(valid_mask, v, 0)
        
        # Plot streamlines
        ax.streamplot(X, Y, u, v, density=1.5, linewidth=1, arrowsize=1, color='blue')
        ax.plot(x_std, y_std, 'k-', lw=3, label='Standard Joukowski')
        
        ax.set_xlim(-2.0, 1.5)
        ax.set_ylim(-1.0, 1.0)
        ax.set_aspect('equal')
        ax.set_title(f'Standard Joukowski\nα = {self.params_standard.alpha_deg}°')
        ax.grid(True, alpha=0.3)
    
    def plot_streamlines_camber_flap(self, ax, data):
        """Plot streamlines for camber+flap airfoil"""
        combined_contour = data['camber_flap']['combined_contour']
        x_main = np.real(combined_contour['main']['z'])
        y_main = np.imag(combined_contour['main']['z'])
        x_flap = np.real(combined_contour['flap']['z'])
        y_flap = np.imag(combined_contour['flap']['z'])
        
        # Create grid
        x_grid = np.linspace(-2.0, 1.8, 20)
        y_grid = np.linspace(-1.0, 1.0, 15)
        X, Y = np.meshgrid(x_grid, y_grid)
        Z = X + 1j*Y
        
        # Calculate velocity field
        zeta_grid = self.calc_camber_flap.inverse_joukowski_transform(Z)
        vel_z = self.calc_camber_flap.complex_velocity_z(zeta_grid)
        
        # Remove points too close to airfoil components
        min_distance = 0.08
        main_complex = x_main + 1j*y_main
        flap_complex = x_flap + 1j*y_flap
        
        distance_to_main = np.min([np.abs(Z - af_point) for af_point in main_complex[::10]], axis=0)
        distance_to_flap = np.min([np.abs(Z - fl_point) for fl_point in flap_complex[::5]], axis=0)
        valid_mask = (distance_to_main > min_distance) & (distance_to_flap > min_distance)
        
        u = np.real(vel_z)
        v = np.imag(vel_z)
        u = np.where(valid_mask, u, 0)
        v = np.where(valid_mask, v, 0)
        
        # Plot streamlines
        ax.streamplot(X, Y, u, v, density=1.5, linewidth=1, arrowsize=1, color='red')
        ax.plot(x_main, y_main, 'k-', lw=3, label='Cambered Main')
        ax.plot(x_flap, y_flap, 'orange', lw=2, label='Flap')
        
        ax.set_xlim(-2.0, 1.8)
        ax.set_ylim(-1.0, 1.0)
        ax.set_aspect('equal')
        ax.set_title(f'Camber + Flap\nα = {self.params_camber_flap.alpha_deg}°, δ = {self.params_camber_flap.flap_angle_deg}°')
        ax.grid(True, alpha=0.3)
    
    def plot_performance_summary(self, ax, data):
        """Plot performance summary comparison"""
        lift_std = data['standard']['lift']
        lift_cf = data['camber_flap']['lift']
        
        # Key performance metrics
        metrics = {
            'CL (Theory)': [lift_std['theory'], lift_cf['theory']],
            'CL (K-J)': [lift_std['kutta_joukowski'], lift_cf['kutta_joukowski']],
            'Zero-α CL': [0.0, lift_cf['theory_camber'] - 2*np.pi*self.params_camber_flap.alpha],  # Estimate zero-α lift
            'Flap Δ CL': [0.0, lift_cf['theory_flap_effect']]
        }
        
        x_pos = np.arange(len(metrics))
        std_values = [metrics[key][0] for key in metrics]
        cf_values = [metrics[key][1] for key in metrics]
        
        width = 0.35
        bars1 = ax.bar(x_pos - width/2, std_values, width, label='Standard', alpha=0.8, color='blue')
        bars2 = ax.bar(x_pos + width/2, cf_values, width, label='Camber+Flap', alpha=0.8, color='red')
        
        # Add value labels
        for i, (bar1, bar2) in enumerate(zip(bars1, bars2)):
            for bar, value in [(bar1, std_values[i]), (bar2, cf_values[i])]:
                if not np.isnan(value) and value != 0:
                    ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 0.02,
                           f'{value:.3f}', ha='center', va='bottom', fontsize=8)
        
        ax.set_ylabel('Coefficient Value')
        ax.set_title('Performance Summary')
        ax.set_xticks(x_pos)
        ax.set_xticklabels(list(metrics.keys()), rotation=15)
        ax.legend()
        ax.grid(True, alpha=0.3, axis='y')
    
    def print_comparison_summary(self, data):
        """Print detailed comparison summary"""
        lift_std = data['standard']['lift']
        lift_cf = data['camber_flap']['lift']
        
        print("\n" + "="*70)
        print("JOUKOWSKI AIRFOIL COMPARISON SUMMARY")
        print("="*70)
        
        print(f"\nCONFIGURATION PARAMETERS:")
        print(f"{'Parameter':<25} {'Standard':<15} {'Camber+Flap':<15}")
        print("-" * 55)
        print(f"{'Angle of Attack (°)':<25} {self.params_standard.alpha_deg:<15.1f} {self.params_camber_flap.alpha_deg:<15.1f}")
        print(f"{'Camber Height (% chord)':<25} {'0.0':<15} {self.params_camber_flap.h/self.params_camber_flap.c*100:<15.1f}")
        print(f"{'Flap Angle (°)':<25} {'0.0':<15} {self.params_camber_flap.flap_angle_deg:<15.1f}")
        
        print(f"\nLIFT COEFFICIENT COMPARISON:")
        print(f"{'Method':<25} {'Standard':<15} {'Camber+Flap':<15} {'Improvement':<15}")
        print("-" * 70)
        
        # Theory comparison
        improvement_theory = ((lift_cf['theory'] - lift_std['theory']) / abs(lift_std['theory'])) * 100
        print(f"{'Theoretical':<25} {lift_std['theory']:<15.4f} {lift_cf['theory']:<15.4f} {improvement_theory:<15.1f}%")
        
        # Kutta-Joukowski comparison
        improvement_kj = ((lift_cf['kutta_joukowski'] - lift_std['kutta_joukowski']) / abs(lift_std['kutta_joukowski'])) * 100
        print(f"{'Kutta-Joukowski':<25} {lift_std['kutta_joukowski']:<15.4f} {lift_cf['kutta_joukowski']:<15.4f} {improvement_kj:<15.1f}%")
        
        # Pressure integration comparison
        if not np.isnan(lift_std['pressure']) and not np.isnan(lift_cf['pressure_total']):
            improvement_press = ((lift_cf['pressure_total'] - lift_std['pressure']) / abs(lift_std['pressure'])) * 100
            print(f"{'Pressure Integration':<25} {lift_std['pressure']:<15.4f} {lift_cf['pressure_total']:<15.4f} {improvement_press:<15.1f}%")
        
        print(f"\nPHYSICAL EFFECTS BREAKDOWN:")
        print(f"{'Effect':<25} {'Contribution to CL':<20}")
        print("-" * 45)
        print(f"{'Base (α only)':<25} {lift_std['theory']:<20.4f}")
        print(f"{'Camber Addition':<25} {lift_cf['theory_camber'] - lift_std['theory']:<20.4f}")
        print(f"{'Flap Addition':<25} {lift_cf['theory_flap_effect']:<20.4f}")
        
        zero_alpha_lift = lift_cf['theory_camber'] - 2*np.pi*self.params_camber_flap.alpha
        print(f"{'Estimated Zero-α CL':<25} {zero_alpha_lift:<20.4f}")
        
        flap_effectiveness = lift_cf['theory_flap_effect'] / self.params_camber_flap.flap_angle * 180/np.pi
        print(f"{'Flap Effectiveness':<25} {flap_effectiveness:<20.2f} per degree")
        
        print("\n" + "="*70)

def main():
    """Main function to run the comparison"""
    print("Initializing Joukowski Airfoil Comparison...")
    
    # Create comparison instance
    comparison = JoukowskiComparison()
    
    # Generate and display comparison plots
    print("Generating comparison plots...")
    data = comparison.plot_comparison()
    
    # Print detailed summary
    comparison.print_comparison_summary(data)

if __name__ == "__main__":
    main()
