#!/usr/bin/env python3
"""
Joukowski Airfoil Analysis - Quick Start Script

This script provides easy access to the integrated Joukowski airfoil analysis system.
Choose from predefined configurations or create custom ones.

Usage:
    python run_joukowski.py [--config CONFIG_TYPE] [--interactive]

Examples:
    python run_joukowski.py --config standard
    python run_joukowski.py --config combined
    python run_joukowski.py --interactive
    python run_joukowski.py  # Runs full suite
"""

import argparse
import sys
import os

# Add parent directory to path for src imports
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)
sys.path.insert(0, parent_dir)

from src.joukowski import JoukowskiAnalyzer, JoukowskiConfig


def run_single_config(config_type: str, **kwargs):
    """Run analysis for a single configuration"""
    print(f"Running {config_type} configuration analysis...")
    
    analyzer = JoukowskiAnalyzer()
    config = analyzer.add_configuration("main", config_type, **kwargs)
    results = analyzer.analyze_configuration("main", save_individual=True)
    
    return analyzer, results


def run_interactive_mode():
    """Run interactive configuration mode"""
    print("\n🔧 Interactive Joukowski Airfoil Configuration")
    print("=" * 50)
    
    # Get basic parameters
    print("\n1. Basic Parameters:")
    try:
        alpha_deg = float(input("Angle of attack (degrees, default=5.0): ") or "5.0")
        U_inf = float(input("Freestream velocity (default=1.0): ") or "1.0")
    except ValueError:
        print("Invalid input, using defaults.")
        alpha_deg = 5.0
        U_inf = 1.0
    
    # Camber configuration
    print("\n2. Camber Configuration:")
    enable_camber = input("Enable camber? (y/n, default=n): ").lower().startswith('y')
    h = 0.0
    if enable_camber:
        try:
            h_percent = float(input("Camber height (% chord, default=5.0): ") or "5.0")
            h = h_percent / 100.0
        except ValueError:
            print("Invalid input, using 5% camber.")
            h = 0.05
    
    # Flap configuration
    print("\n3. Flap Configuration:")
    enable_flap = input("Enable flap? (y/n, default=n): ").lower().startswith('y')
    flap_angle_deg = 0.0
    if enable_flap:
        try:
            flap_angle_deg = float(input("Flap angle (degrees, default=10.0): ") or "10.0")
        except ValueError:
            print("Invalid input, using 10° flap.")
            flap_angle_deg = 10.0
    
    # Determine configuration type
    if enable_camber and enable_flap:
        config_type = "combined"
    elif enable_camber:
        config_type = "camber"
    elif enable_flap:
        config_type = "flap"
    else:
        config_type = "standard"
    
    print(f"\n📋 Configuration Summary:")
    print(f"   Type: {config_type}")
    print(f"   Angle of attack: {alpha_deg}°")
    print(f"   Freestream velocity: {U_inf}")
    if enable_camber:
        print(f"   Camber: {h*100:.1f}% chord")
    if enable_flap:
        print(f"   Flap: {flap_angle_deg}°")
    
    # Run analysis
    return run_single_config(config_type, 
                           alpha_deg=alpha_deg, 
                           U_inf=U_inf, 
                           h=h, 
                           flap_angle_deg=flap_angle_deg)


def run_parametric_study():
    """Run parametric study"""
    print("\n📊 Running Parametric Study...")
    
    analyzer = JoukowskiAnalyzer()
    
    # Angle of attack study
    print("1. Angle of Attack Study (0° to 15°)")
    for alpha in [0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0]:
        name = f"alpha_{alpha:04.1f}".replace('.', '_')
        analyzer.add_configuration(name, "camber", alpha_deg=alpha, h=0.05)
        analyzer.analyze_configuration(name, save_individual=False)
    
    # Camber study
    print("2. Camber Study (0% to 8% chord)")
    for h_percent in [0, 2, 4, 6, 8]:
        name = f"camber_{h_percent}pct"
        analyzer.add_configuration(name, "camber", h=h_percent/100.0)
        analyzer.analyze_configuration(name, save_individual=False)
    
    # Flap study
    print("3. Flap Study (0° to 20°)")
    for flap_angle in [0, 5, 10, 15, 20]:
        name = f"flap_{flap_angle}deg"
        analyzer.add_configuration(name, "flap", flap_angle_deg=flap_angle)
        analyzer.analyze_configuration(name, save_individual=False)
    
    # Create overall comparison
    analyzer.compare_configurations()
    
    return analyzer


def main():
    parser = argparse.ArgumentParser(description="Joukowski Airfoil Analysis Tool")
    parser.add_argument("--config", 
                       choices=["standard", "camber", "flap", "combined", "separated"],
                       help="Configuration type to analyze")
    parser.add_argument("--interactive", action="store_true", 
                       help="Run in interactive mode")
    parser.add_argument("--parametric", action="store_true",
                       help="Run parametric study")
    parser.add_argument("--alpha", type=float, default=5.0,
                       help="Angle of attack in degrees (default: 5.0)")
    parser.add_argument("--camber", type=float, default=5.0,
                       help="Camber height as percentage of chord (default: 5.0)")
    parser.add_argument("--flap", type=float, default=10.0,
                       help="Flap angle in degrees (default: 10.0)")
    
    args = parser.parse_args()
    
    print("🛩️  Joukowski Airfoil Analysis Tool")
    print("=" * 50)
    
    try:
        if args.interactive:
            analyzer, results = run_interactive_mode()
        elif args.parametric:
            analyzer = run_parametric_study()
            results = analyzer.results
        elif args.config:
            # Single configuration with parameters
            kwargs = {"alpha_deg": args.alpha}
            if args.config in ["camber", "combined"]:
                kwargs["h"] = args.camber / 100.0
            if args.config in ["flap", "combined"]:
                kwargs["flap_angle_deg"] = args.flap
            
            analyzer, results = run_single_config(args.config, **kwargs)
        else:
            # Full suite
            analyzer = JoukowskiAnalyzer()
            results = analyzer.run_standard_analysis_suite()
        
        # Summary
        print(f"\n✅ Analysis Complete!")
        print(f"📂 Results saved to: var/")
        print(f"📊 Configurations analyzed: {len(results)}")
        
        # Quick results summary
        if len(results) == 1:
            name, result = next(iter(results.items()))
            print(f"\n📈 Quick Results for '{name}':")
            print(f"   CL (Theory): {result['theory']['total']:.4f}")
            print(f"   CL (Kutta-Joukowski): {result['kutta_joukowski']:.4f}")
            print(f"   Chord length: {result['chord']:.4f}")
        
    except KeyboardInterrupt:
        print("\n\n❌ Analysis interrupted by user")
    except Exception as e:
        print(f"\n❌ Error during analysis: {e}")
        return 1
    
    return 0


if __name__ == "__main__":
    exit(main())
