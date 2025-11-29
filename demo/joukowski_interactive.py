"""
Interactive Joukowski Airfoil - Separated Camber & Flap Control

This module provides an interactive interface to demonstrate the separated
effects of camber and flap on Joukowski airfoil performance.
"""

import numpy as np
import matplotlib.pyplot as plt
from utils.joukowski_separated import JoukowskiSeparatedParams, JoukowskiSeparatedCalculations

class InteractiveJoukowski:
    """Interactive controller for separated camber and flap effects"""
    
    def __init__(self):
        self.params = JoukowskiSeparatedParams()
        self.calc = JoukowskiSeparatedCalculations(self.params)
    
    def print_menu(self):
        """Print interactive menu"""
        print("\n" + "="*60)
        print("INTERACTIVE JOUKOWSKI - SEPARATED EFFECTS CONTROL")
        print("="*60)
        print("Current Configuration:")
        print(f"  Angle of Attack: {self.params.alpha_deg}°")
        print(f"  Camber: {'ON' if self.params.camber_enabled else 'OFF'}", end="")
        if self.params.camber_enabled:
            print(f" (h = {self.params.h/self.params.c*100:.1f}% chord)")
        else:
            print()
        print(f"  Flap: {'ON' if self.params.flap_enabled else 'OFF'}", end="")
        if self.params.flap_enabled:
            print(f" (δ = {self.params.flap_angle_deg}°)")
        else:
            print()
        
        print(f"\nCurrent Performance:")
        contours = self.calc.generate_all_contours()
        lift_results = self.calc.calculate_separated_lift_coefficients(contours)
        print(f"  Total CL (Theory): {lift_results['theory']['total']:.4f}")
        print(f"  Base CL: {lift_results['theory']['base']:.4f}")
        if self.params.camber_enabled:
            print(f"  Camber Contribution: +{lift_results['theory']['camber']:.4f}")
        if self.params.flap_enabled:
            print(f"  Flap Contribution: +{lift_results['theory']['flap']:.4f}")
        
        print(f"\nMenu Options:")
        print("1. Toggle Camber ON/OFF")
        print("2. Set Camber Height")
        print("3. Toggle Flap ON/OFF") 
        print("4. Set Flap Angle")
        print("5. Set Angle of Attack")
        print("6. Show Detailed Analysis")
        print("7. Show Performance Comparison")
        print("8. Generate Plots")
        print("9. Reset to Default")
        print("0. Exit")
        print("-" * 60)
    
    def toggle_camber(self):
        """Toggle camber on/off"""
        if self.params.camber_enabled:
            self.params.disable_camber()
            print("✓ Camber DISABLED")
        else:
            self.params.enable_camber()
            print(f"✓ Camber ENABLED (h = {self.params.h/self.params.c*100:.1f}% chord)")
        self.calc = JoukowskiSeparatedCalculations(self.params)
    
    def set_camber_height(self):
        """Set camber height"""
        try:
            h_percent = float(input("Enter camber height (% chord, 0-15): "))
            if 0 <= h_percent <= 15:
                h = h_percent / 100 * self.params.c
                self.params.set_camber_height(h)
                self.calc = JoukowskiSeparatedCalculations(self.params)
                print(f"✓ Camber height set to {h_percent:.1f}% chord")
            else:
                print("❌ Invalid range. Please enter 0-15%")
        except ValueError:
            print("❌ Invalid input. Please enter a number")
    
    def toggle_flap(self):
        """Toggle flap on/off"""
        if self.params.flap_enabled:
            self.params.disable_flap()
            print("✓ Flap DISABLED")
        else:
            self.params.enable_flap()
            print(f"✓ Flap ENABLED (δ = {self.params.flap_angle_deg}°)")
        self.calc = JoukowskiSeparatedCalculations(self.params)
    
    def set_flap_angle(self):
        """Set flap angle"""
        try:
            angle = float(input("Enter flap angle (degrees, -30 to +30): "))
            if -30 <= angle <= 30:
                self.params.set_flap_angle(angle)
                self.calc = JoukowskiSeparatedCalculations(self.params)
                print(f"✓ Flap angle set to {angle:.1f}°")
            else:
                print("❌ Invalid range. Please enter -30 to +30 degrees")
        except ValueError:
            print("❌ Invalid input. Please enter a number")
    
    def set_angle_of_attack(self):
        """Set angle of attack"""
        try:
            alpha = float(input("Enter angle of attack (degrees, -10 to +20): "))
            if -10 <= alpha <= 20:
                self.params.alpha_deg = alpha
                self.params.alpha = np.deg2rad(alpha)
                self.params._calculate_circulation_components()
                self.calc = JoukowskiSeparatedCalculations(self.params)
                print(f"✓ Angle of attack set to {alpha:.1f}°")
            else:
                print("❌ Invalid range. Please enter -10 to +20 degrees")
        except ValueError:
            print("❌ Invalid input. Please enter a number")
    
    def show_detailed_analysis(self):
        """Show detailed performance analysis"""
        print("\n" + "="*50)
        print("DETAILED ANALYSIS")
        print("="*50)
        
        contours = self.calc.generate_all_contours()
        lift_results = self.calc.calculate_separated_lift_coefficients(contours)
        
        print(f"\nGeometry Parameters:")
        print(f"  Chord length: {lift_results['chord']:.4f}")
        print(f"  Camber height: {self.params.h:.4f} ({self.params.h/self.params.c*100:.1f}% chord)")
        print(f"  Flap angle: {self.params.flap_angle_deg:.1f}°")
        
        print(f"\nCirculation Analysis:")
        print(f"  Γ_base = {self.params.Gamma_base:.4f} (angle of attack + thickness)")
        print(f"  Γ_camber = {self.params.Gamma_camber:.4f} (camber effect)")
        print(f"  Γ_flap = {self.params.Gamma_flap:.4f} (flap effect)")
        print(f"  Γ_total = {self.params.Gamma_total + self.params.Gamma_flap:.4f} (combined)")
        
        print(f"\nLift Coefficient Breakdown:")
        print(f"  CL_base = {lift_results['theory']['base']:.4f}")
        print(f"  CL_camber = {lift_results['theory']['camber']:.4f}")
        print(f"  CL_flap = {lift_results['theory']['flap']:.4f}")
        print(f"  CL_total = {lift_results['theory']['total']:.4f}")
        
        print(f"\nMethod Comparison:")
        print(f"  Theory:           CL = {lift_results['theory']['total']:.4f}")
        print(f"  Kutta-Joukowski:  CL = {lift_results['kutta_joukowski']['total']:.4f}")
        print(f"  Pressure (base):  CL = {lift_results['pressure']['base']:.4f}")
        
        # Zero angle of attack performance
        if self.params.camber_enabled or self.params.flap_enabled:
            zero_alpha_cl = lift_results['theory']['camber'] + lift_results['theory']['flap']
            print(f"\nZero Angle of Attack Performance:")
            print(f"  CL at α=0°: {zero_alpha_cl:.4f}")
        
        print("="*50)
    
    def show_performance_comparison(self):
        """Show comparison with different configurations"""
        print("\n" + "="*60)
        print("PERFORMANCE COMPARISON")
        print("="*60)
        
        # Store current configuration
        current_camber = self.params.camber_enabled
        current_h = self.params.h
        current_flap = self.params.flap_enabled
        current_flap_angle = self.params.flap_angle_deg
        
        configurations = [
            ("Base (no camber, no flap)", False, 0, False, 0),
            ("Current Configuration", current_camber, current_h, current_flap, current_flap_angle),
            ("Camber Only", True, current_h if current_camber else 0.05, False, 0),
            ("Flap Only", False, 0, True, current_flap_angle if current_flap else 10),
            ("Maximum (camber + flap)", True, 0.08, True, 15)
        ]
        
        print(f"{'Configuration':<25} {'CL':<8} {'Improvement':<12} {'Zero-α CL':<10}")
        print("-" * 55)
        
        baseline_cl = None
        
        for name, camber_on, h, flap_on, flap_angle in configurations:
            # Set configuration
            if camber_on:
                self.params.enable_camber(h)
            else:
                self.params.disable_camber()
            
            if flap_on:
                self.params.enable_flap(flap_angle)
            else:
                self.params.disable_flap()
            
            # Calculate
            calc_temp = JoukowskiSeparatedCalculations(self.params)
            contours = calc_temp.generate_all_contours()
            lift_results = calc_temp.calculate_separated_lift_coefficients(contours)
            
            cl_total = lift_results['theory']['total']
            zero_alpha_cl = lift_results['theory']['camber'] + lift_results['theory']['flap']
            
            if baseline_cl is None:
                baseline_cl = cl_total
                improvement = "Baseline"
            else:
                improvement = f"+{((cl_total - baseline_cl) / baseline_cl * 100):.1f}%"
            
            print(f"{name:<25} {cl_total:<8.4f} {improvement:<12} {zero_alpha_cl:<10.4f}")
        
        # Restore original configuration
        if current_camber:
            self.params.enable_camber(current_h)
        else:
            self.params.disable_camber()
            
        if current_flap:
            self.params.enable_flap(current_flap_angle)
        else:
            self.params.disable_flap()
        
        self.calc = JoukowskiSeparatedCalculations(self.params)
        print("="*60)
    
    def generate_plots(self):
        """Generate plots for current configuration"""
        print("\n📊 Generating plots for current configuration...")
        
        from utils.joukowski_separated import JoukowskiSeparatedPlotter
        
        contours = self.calc.generate_all_contours()
        lift_results = self.calc.calculate_separated_lift_coefficients(contours)
        
        plotter = JoukowskiSeparatedPlotter(self.params, self.calc)
        fig, axes = plotter.create_comparison_figure()
        
        # Create all plots
        plotter.plot_geometry_comparison(axes['geometry_comparison'], contours)
        plotter.plot_streamlines_comparison(axes['streamlines_base'], axes['streamlines_combined'], contours)
        plotter.plot_cp_comparison(axes['cp_base'], axes['cp_camber'], axes['cp_combined'], contours, lift_results)
        plotter.plot_lift_breakdown(axes['lift_breakdown'], lift_results)
        plotter.plot_circulation_analysis(axes['circulation_analysis'])
        plotter.plot_effect_isolation(axes['effect_isolation'], lift_results)
        
        # Update title with current configuration
        config_str = f"α={self.params.alpha_deg}°"
        if self.params.camber_enabled:
            config_str += f", Camber={self.params.h/self.params.c*100:.1f}%"
        if self.params.flap_enabled:
            config_str += f", Flap={self.params.flap_angle_deg}°"
        
        plt.suptitle(f'Separated Analysis - {config_str}', fontsize=14, y=0.98)
        plotter.finalize_plot()
        
        print("✓ Plots generated successfully!")
    
    def reset_to_default(self):
        """Reset to default configuration"""
        self.params = JoukowskiSeparatedParams()
        self.calc = JoukowskiSeparatedCalculations(self.params)
        print("✓ Reset to default configuration (α=5°, Camber=5%, Flap=10°)")
    
    def run_interactive_session(self):
        """Run the interactive session"""
        print("🚀 Starting Interactive Joukowski Airfoil Analysis")
        print("   Separated Camber & Flap Control")
        
        while True:
            try:
                self.print_menu()
                choice = input("Enter your choice (0-9): ").strip()
                
                if choice == '0':
                    print("\n👋 Goodbye! Thanks for using Interactive Joukowski!")
                    break
                elif choice == '1':
                    self.toggle_camber()
                elif choice == '2':
                    self.set_camber_height()
                elif choice == '3':
                    self.toggle_flap()
                elif choice == '4':
                    self.set_flap_angle()
                elif choice == '5':
                    self.set_angle_of_attack()
                elif choice == '6':
                    self.show_detailed_analysis()
                elif choice == '7':
                    self.show_performance_comparison()
                elif choice == '8':
                    self.generate_plots()
                elif choice == '9':
                    self.reset_to_default()
                else:
                    print("❌ Invalid choice. Please enter 0-9.")
                
                if choice != '0':
                    input("\nPress Enter to continue...")
                    
            except KeyboardInterrupt:
                print("\n\n👋 Goodbye! Thanks for using Interactive Joukowski!")
                break
            except Exception as e:
                print(f"\n❌ Error: {e}")
                input("Press Enter to continue...")

def quick_comparison_demo():
    """Quick demonstration of different effect combinations"""
    print("\n" + "="*70)
    print("QUICK COMPARISON DEMO - EFFECT COMBINATIONS")
    print("="*70)
    
    # Test different combinations
    test_cases = [
        {"name": "Symmetric Baseline", "camber": 0.0, "flap": 0.0, "alpha": 5.0},
        {"name": "Light Camber", "camber": 0.03, "flap": 0.0, "alpha": 5.0},
        {"name": "Medium Camber", "camber": 0.05, "flap": 0.0, "alpha": 5.0},
        {"name": "High Camber", "camber": 0.08, "flap": 0.0, "alpha": 5.0},
        {"name": "Small Flap", "camber": 0.0, "flap": 5.0, "alpha": 5.0},
        {"name": "Medium Flap", "camber": 0.0, "flap": 10.0, "alpha": 5.0},
        {"name": "Large Flap", "camber": 0.0, "flap": 20.0, "alpha": 5.0},
        {"name": "Balanced Combo", "camber": 0.04, "flap": 8.0, "alpha": 5.0},
        {"name": "High-Lift Combo", "camber": 0.06, "flap": 15.0, "alpha": 5.0},
        {"name": "Zero AoA Test", "camber": 0.08, "flap": 12.0, "alpha": 0.0}
    ]
    
    print(f"{'Configuration':<18} {'Camber':<8} {'Flap':<6} {'α':<4} {'CL':<8} {'Zero-α CL':<10} {'Notes':<15}")
    print("-" * 80)
    
    for test in test_cases:
        # Set up configuration
        params = JoukowskiSeparatedParams()
        params.alpha_deg = test["alpha"]
        params.alpha = np.deg2rad(test["alpha"])
        
        if test["camber"] > 0:
            params.set_camber_height(test["camber"])
        else:
            params.disable_camber()
        
        if test["flap"] > 0:
            params.set_flap_angle(test["flap"])
        else:
            params.disable_flap()
        
        # Calculate results
        calc = JoukowskiSeparatedCalculations(params)
        contours = calc.generate_all_contours()
        lift_results = calc.calculate_separated_lift_coefficients(contours)
        
        cl_total = lift_results['theory']['total']
        zero_alpha_cl = lift_results['theory']['camber'] + lift_results['theory']['flap']
        
        # Generate notes
        notes = []
        if test["camber"] > 0.06:
            notes.append("High-camber")
        if test["flap"] > 15:
            notes.append("High-flap")
        if test["alpha"] == 0:
            notes.append("Zero-α")
        
        camber_str = f"{test['camber']*100:.1f}%" if test["camber"] > 0 else "-"
        flap_str = f"{test['flap']:.0f}°" if test["flap"] > 0 else "-"
        notes_str = ", ".join(notes) if notes else "Standard"
        
        print(f"{test['name']:<18} {camber_str:<8} {flap_str:<6} {test['alpha']:<4.0f}° {cl_total:<8.4f} {zero_alpha_cl:<10.4f} {notes_str:<15}")
    
    print("\n💡 Key Observations:")
    print("   • Camber provides zero-angle-of-attack lift")
    print("   • Flap increases lift at all angles of attack") 
    print("   • Combined effects are approximately additive")
    print("   • Higher camber/flap = higher maximum lift capability")
    print("="*70)

def main():
    """Main function for interactive separated analysis"""
    print("Welcome to Interactive Joukowski Airfoil Analysis!")
    print("This tool demonstrates separated camber and flap effects.\n")
    
    choice = input("Choose mode:\n1. Interactive Session\n2. Quick Demo\n3. Both\nEnter choice (1-3): ").strip()
    
    if choice == '1' or choice == '3':
        interactive = InteractiveJoukowski()
        interactive.run_interactive_session()
    
    if choice == '2' or choice == '3':
        quick_comparison_demo()
    
    if choice not in ['1', '2', '3']:
        print("Invalid choice. Running quick demo...")
        quick_comparison_demo()

if __name__ == "__main__":
    main()
