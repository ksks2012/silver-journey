import numpy as np
import matplotlib.pyplot as plt
from utils.joukowski_camber_flap import JoukowskiCamberFlapParams, JoukowskiCamberFlapCalculations

class JoukowskiParametricStudy:
    """Parametric study of Joukowski airfoil with camber and flap effects"""
    
    def __init__(self):
        self.base_params = JoukowskiCamberFlapParams()
    
    def camber_study(self, h_range=np.linspace(0, 0.1, 11), alpha_range=np.linspace(-5, 15, 9)):
        """Study the effect of camber height on lift coefficient"""
        print("Performing camber height parametric study...")
        
        H_grid, Alpha_grid = np.meshgrid(h_range, alpha_range)
        CL_grid = np.zeros_like(H_grid)
        CL_zero_alpha = np.zeros(len(h_range))
        
        # Keep flap angle constant for this study
        flap_angle_deg = 0.0  # No flap for pure camber study
        
        for i, h in enumerate(h_range):
            for j, alpha_deg in enumerate(alpha_range):
                # Create parameters for this configuration
                params = JoukowskiCamberFlapParams()
                params.h = h
                params.alpha_deg = alpha_deg
                params.alpha = np.deg2rad(alpha_deg)
                params.flap_angle_deg = flap_angle_deg
                params.flap_angle = np.deg2rad(flap_angle_deg)
                
                # Recalculate circulation with new parameters
                params.Gamma = 4 * np.pi * params.R * params.U_inf * np.sin(
                    params.alpha + np.arcsin(params.b/params.R) + np.arcsin(params.h/params.R)
                )
                
                # Calculate lift coefficient
                calc = JoukowskiCamberFlapCalculations(params)
                combined_contour = calc.generate_combined_airfoil_contour()
                lift_results = calc.calculate_lift_coefficients(combined_contour)
                
                CL_grid[j, i] = lift_results['theory']
            
            # Calculate zero angle of attack lift for this camber
            CL_zero_alpha[i] = 2 * np.pi * np.arcsin(h / self.base_params.R) if h > 0 else 0.0
        
        return h_range, alpha_range, H_grid, Alpha_grid, CL_grid, CL_zero_alpha
    
    def flap_study(self, flap_angles=np.linspace(0, 30, 16), alpha_range=np.linspace(-5, 15, 9)):
        """Study the effect of flap deflection on lift coefficient"""
        print("Performing flap deflection parametric study...")
        
        Flap_grid, Alpha_grid = np.meshgrid(flap_angles, alpha_range)
        CL_grid = np.zeros_like(Flap_grid)
        flap_effectiveness = np.zeros(len(flap_angles))
        
        # Keep camber constant for this study
        h = 0.05 * self.base_params.c  # 5% camber
        cl_baseline = None  # Initialize baseline
        
        for i, flap_deg in enumerate(flap_angles):
            cl_values = []
            for j, alpha_deg in enumerate(alpha_range):
                # Create parameters for this configuration
                params = JoukowskiCamberFlapParams()
                params.h = h
                params.alpha_deg = alpha_deg
                params.alpha = np.deg2rad(alpha_deg)
                params.flap_angle_deg = flap_deg
                params.flap_angle = np.deg2rad(flap_deg)
                
                # Recalculate circulation
                params.Gamma = 4 * np.pi * params.R * params.U_inf * np.sin(
                    params.alpha + np.arcsin(params.b/params.R) + np.arcsin(params.h/params.R)
                )
                
                # Calculate lift coefficient
                calc = JoukowskiCamberFlapCalculations(params)
                combined_contour = calc.generate_combined_airfoil_contour()
                lift_results = calc.calculate_lift_coefficients(combined_contour)
                
                CL_grid[j, i] = lift_results['theory']
                cl_values.append(lift_results['theory'])
            
            # Calculate flap effectiveness (dCL/dδ at α=5°)
            cl_at_5deg = np.interp(5.0, alpha_range, cl_values)
            
            if i == 0:  # First iteration (flap_deg = 0)
                cl_baseline = cl_at_5deg
            elif flap_deg > 0:
                flap_effectiveness[i] = (cl_at_5deg - cl_baseline) / flap_deg
        
        return flap_angles, alpha_range, Flap_grid, Alpha_grid, CL_grid, flap_effectiveness
    
    def combined_study(self, h_range=np.linspace(0, 0.08, 5), flap_range=np.linspace(0, 20, 5)):
        """Study combined effect of camber and flap"""
        print("Performing combined camber + flap parametric study...")
        
        H_grid, Flap_grid = np.meshgrid(h_range, flap_range)
        CL_grid = np.zeros_like(H_grid)
        
        alpha_deg = 5.0  # Fixed angle of attack
        
        for i, h in enumerate(h_range):
            for j, flap_deg in enumerate(flap_range):
                # Create parameters for this configuration
                params = JoukowskiCamberFlapParams()
                params.h = h
                params.alpha_deg = alpha_deg
                params.alpha = np.deg2rad(alpha_deg)
                params.flap_angle_deg = flap_deg
                params.flap_angle = np.deg2rad(flap_deg)
                
                # Recalculate circulation
                params.Gamma = 4 * np.pi * params.R * params.U_inf * np.sin(
                    params.alpha + np.arcsin(params.b/params.R) + np.arcsin(params.h/params.R)
                )
                
                # Calculate lift coefficient
                calc = JoukowskiCamberFlapCalculations(params)
                combined_contour = calc.generate_combined_airfoil_contour()
                lift_results = calc.calculate_lift_coefficients(combined_contour)
                
                CL_grid[j, i] = lift_results['theory']
        
        return h_range, flap_range, H_grid, Flap_grid, CL_grid
    
    def plot_camber_study(self, h_range, alpha_range, H_grid, Alpha_grid, CL_grid, CL_zero_alpha):
        """Plot results of camber parametric study"""
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(16, 12))
        
        # 1. CL contour plot vs camber and angle of attack
        contour1 = ax1.contourf(H_grid*100, Alpha_grid, CL_grid, levels=20, cmap='viridis')
        ax1.contour(H_grid*100, Alpha_grid, CL_grid, levels=contour1.levels[::2], colors='white', alpha=0.5, linewidths=0.5)
        cbar1 = plt.colorbar(contour1, ax=ax1)
        cbar1.set_label('CL')
        ax1.set_xlabel('Camber Height (% chord)')
        ax1.set_ylabel('Angle of Attack (°)')
        ax1.set_title('Lift Coefficient vs Camber & AoA')
        ax1.grid(True, alpha=0.3)
        
        # 2. Zero angle of attack lift vs camber
        ax2.plot(h_range*100, CL_zero_alpha, 'ro-', lw=2, markersize=6)
        ax2.set_xlabel('Camber Height (% chord)')
        ax2.set_ylabel('CL at α = 0°')
        ax2.set_title('Zero-α Lift vs Camber Height')
        ax2.grid(True, alpha=0.3)
        
        # Add theoretical line
        h_theory = np.linspace(0, np.max(h_range), 100)
        CL_theory = 2 * np.pi * np.arcsin(h_theory / self.base_params.R)
        ax2.plot(h_theory*100, CL_theory, 'b--', lw=2, label='Theoretical', alpha=0.7)
        ax2.legend()
        
        # 3. Lift curves for different cambers
        colors = plt.cm.plasma(np.linspace(0, 1, len(h_range[::2])))
        for i, (h, color) in enumerate(zip(h_range[::2], colors)):
            idx = i * 2
            ax3.plot(Alpha_grid[:, idx], CL_grid[:, idx], color=color, lw=2, 
                    label=f'h = {h*100:.1f}% chord', marker='o', markersize=4)
        
        ax3.set_xlabel('Angle of Attack (°)')
        ax3.set_ylabel('CL')
        ax3.set_title('Lift Curves for Different Cambers')
        ax3.grid(True, alpha=0.3)
        ax3.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
        
        # 4. Camber effectiveness (dCL/dh) vs angle of attack
        camber_effectiveness = np.gradient(CL_grid, h_range, axis=1)
        for i, alpha in enumerate(alpha_range[::2]):
            idx = i * 2
            ax4.plot(h_range*100, camber_effectiveness[idx, :], 'o-', lw=1.5, 
                    label=f'α = {alpha:.0f}°', markersize=4)
        
        ax4.set_xlabel('Camber Height (% chord)')
        ax4.set_ylabel('dCL/d(h/c)')
        ax4.set_title('Camber Effectiveness vs AoA')
        ax4.grid(True, alpha=0.3)
        ax4.legend()
        
        plt.tight_layout()
        plt.suptitle('Camber Height Parametric Study', fontsize=16, y=0.98)
        plt.show()
    
    def plot_flap_study(self, flap_angles, alpha_range, Flap_grid, Alpha_grid, CL_grid, flap_effectiveness):
        """Plot results of flap parametric study"""
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(16, 12))
        
        # 1. CL contour plot vs flap angle and angle of attack
        contour1 = ax1.contourf(Flap_grid, Alpha_grid, CL_grid, levels=20, cmap='plasma')
        ax1.contour(Flap_grid, Alpha_grid, CL_grid, levels=contour1.levels[::2], colors='white', alpha=0.5, linewidths=0.5)
        cbar1 = plt.colorbar(contour1, ax=ax1)
        cbar1.set_label('CL')
        ax1.set_xlabel('Flap Deflection (°)')
        ax1.set_ylabel('Angle of Attack (°)')
        ax1.set_title('Lift Coefficient vs Flap Deflection & AoA')
        ax1.grid(True, alpha=0.3)
        
        # 2. Flap effectiveness
        valid_mask = flap_effectiveness > 0
        ax2.plot(flap_angles[valid_mask], flap_effectiveness[valid_mask], 'ro-', lw=2, markersize=6)
        ax2.set_xlabel('Flap Deflection (°)')
        ax2.set_ylabel('dCL/dδ (per degree)')
        ax2.set_title('Flap Effectiveness vs Deflection Angle')
        ax2.grid(True, alpha=0.3)
        
        # 3. Lift curves for different flap angles
        colors = plt.cm.viridis(np.linspace(0, 1, len(flap_angles[::3])))
        for i, (flap, color) in enumerate(zip(flap_angles[::3], colors)):
            idx = i * 3
            ax3.plot(Alpha_grid[:, idx], CL_grid[:, idx], color=color, lw=2, 
                    label=f'δ = {flap:.0f}°', marker='o', markersize=4)
        
        ax3.set_xlabel('Angle of Attack (°)')
        ax3.set_ylabel('CL')
        ax3.set_title('Lift Curves for Different Flap Angles')
        ax3.grid(True, alpha=0.3)
        ax3.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
        
        # 4. Delta CL due to flap vs flap angle (at α=5°)
        alpha_5_idx = np.argmin(np.abs(alpha_range - 5.0))
        cl_at_5deg = CL_grid[alpha_5_idx, :]
        delta_cl_flap = cl_at_5deg - cl_at_5deg[0]  # Subtract no-flap case
        
        ax4.plot(flap_angles, delta_cl_flap, 'go-', lw=2, markersize=6)
        ax4.set_xlabel('Flap Deflection (°)')
        ax4.set_ylabel('ΔCL due to Flap')
        ax4.set_title(f'Flap Contribution to Lift (α = 5°)')
        ax4.grid(True, alpha=0.3)
        
        # Add theoretical curve
        delta_cl_theory = 2 * np.pi * self.base_params.flap_chord_ratio * np.sin(np.deg2rad(flap_angles))
        ax4.plot(flap_angles, delta_cl_theory, 'b--', lw=2, label='Theoretical', alpha=0.7)
        ax4.legend()
        
        plt.tight_layout()
        plt.suptitle('Flap Deflection Parametric Study', fontsize=16, y=0.98)
        plt.show()
    
    def plot_combined_study(self, h_range, flap_range, H_grid, Flap_grid, CL_grid):
        """Plot results of combined parametric study"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
        
        # 1. 3D surface plot
        ax1 = fig.add_subplot(121, projection='3d')
        surf = ax1.plot_surface(H_grid*100, Flap_grid, CL_grid, cmap='viridis', alpha=0.8)
        ax1.set_xlabel('Camber Height (% chord)')
        ax1.set_ylabel('Flap Deflection (°)')
        ax1.set_zlabel('CL')
        ax1.set_title('Combined Camber + Flap Effect\n(α = 5°)')
        
        # 2. 2D contour plot
        ax2 = fig.add_subplot(122)
        contour = ax2.contourf(H_grid*100, Flap_grid, CL_grid, levels=15, cmap='viridis')
        ax2.contour(H_grid*100, Flap_grid, CL_grid, levels=contour.levels, colors='white', alpha=0.5, linewidths=0.5)
        cbar = plt.colorbar(contour, ax=ax2)
        cbar.set_label('CL')
        ax2.set_xlabel('Camber Height (% chord)')
        ax2.set_ylabel('Flap Deflection (°)')
        ax2.set_title('CL Contours: Camber + Flap')
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.show()
    
    def run_full_study(self):
        """Run complete parametric study"""
        print("="*60)
        print("JOUKOWSKI AIRFOIL PARAMETRIC STUDY")
        print("="*60)
        
        # 1. Camber study
        print("\n1. Camber Height Study")
        h_range = np.linspace(0, 0.1, 11)  # 0 to 10% chord
        alpha_range = np.linspace(-5, 15, 9)
        h_data = self.camber_study(h_range, alpha_range)
        self.plot_camber_study(*h_data)
        
        # 2. Flap study  
        print("\n2. Flap Deflection Study")
        flap_angles = np.linspace(0, 30, 16)  # 0 to 30 degrees
        alpha_range = np.linspace(-5, 15, 9)
        flap_data = self.flap_study(flap_angles, alpha_range)
        self.plot_flap_study(*flap_data)
        
        # 3. Combined study
        print("\n3. Combined Camber + Flap Study")
        h_range_combined = np.linspace(0, 0.08, 6)  # 0 to 8% chord
        flap_range_combined = np.linspace(0, 25, 6)  # 0 to 25 degrees
        combined_data = self.combined_study(h_range_combined, flap_range_combined)
        self.plot_combined_study(*combined_data)
        
        # Print summary
        self.print_study_summary(h_data, flap_data, combined_data)
    
    def print_study_summary(self, h_data, flap_data, combined_data):
        """Print summary of parametric study results"""
        h_range, alpha_range, H_grid, Alpha_grid, CL_grid_camber, CL_zero_alpha = h_data
        flap_angles, alpha_range_f, Flap_grid, Alpha_grid_f, CL_grid_flap, flap_effectiveness = flap_data
        h_range_c, flap_range_c, H_grid_c, Flap_grid_c, CL_grid_combined = combined_data
        
        print("\n" + "="*60)
        print("PARAMETRIC STUDY SUMMARY")
        print("="*60)
        
        print(f"\nCAMBER EFFECTS:")
        print(f"  - Max camber tested: {np.max(h_range)*100:.1f}% chord")
        print(f"  - Max zero-α CL: {np.max(CL_zero_alpha):.3f}")
        print(f"  - CL increase per % camber: {np.max(CL_zero_alpha)/(np.max(h_range)*100):.3f}")
        
        print(f"\nFLAP EFFECTS:")
        print(f"  - Max flap angle tested: {np.max(flap_angles):.0f}°")
        max_effectiveness = np.max(flap_effectiveness[flap_effectiveness > 0])
        print(f"  - Max flap effectiveness: {max_effectiveness:.3f} per degree")
        
        # Find best configuration from combined study
        max_cl_idx = np.unravel_index(np.argmax(CL_grid_combined), CL_grid_combined.shape)
        best_flap = flap_range_c[max_cl_idx[0]]
        best_camber = h_range_c[max_cl_idx[1]]
        best_cl = CL_grid_combined[max_cl_idx]
        
        print(f"\nOPTIMAL CONFIGURATION (α = 5°):")
        print(f"  - Best camber: {best_camber*100:.1f}% chord")
        print(f"  - Best flap angle: {best_flap:.0f}°")
        print(f"  - Maximum CL: {best_cl:.3f}")
        
        # Compare with baseline (no camber, no flap)
        baseline_cl = CL_grid_combined[0, 0]  # No camber, no flap
        improvement = ((best_cl - baseline_cl) / baseline_cl) * 100
        print(f"  - Improvement over baseline: {improvement:.1f}%")
        
        print("="*60)

def main():
    """Main function to run parametric study"""
    study = JoukowskiParametricStudy()
    study.run_full_study()

if __name__ == "__main__":
    main()
