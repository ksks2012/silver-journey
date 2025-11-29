#!/usr/bin/env python3
"""
Joukowski Airfoil Analysis - Help and Examples

This script provides examples and help for using the integrated Joukowski system.
"""

def show_examples():
    """Show usage examples"""
    print("🛩️  Joukowski Airfoil Analysis - Usage Examples")
    print("=" * 60)
    
    examples = [
        {
            'title': '1. Standard Symmetric Airfoil',
            'command': 'python main.py --config standard --alpha 8.0',
            'description': 'Analyze a standard Joukowski airfoil at 8° angle of attack'
        },
        {
            'title': '2. Cambered Airfoil (5% chord)',
            'command': 'python main.py --config camber --alpha 5.0 --camber 5.0',
            'description': 'Analyze a cambered airfoil with 5% camber height'
        },
        {
            'title': '3. Airfoil with Flap (15° deflection)',
            'command': 'python main.py --config flap --alpha 5.0 --flap 15.0',
            'description': 'Analyze an airfoil with 15° flap deflection'
        },
        {
            'title': '4. Combined Configuration',
            'command': 'python main.py --config combined --alpha 6.0 --camber 3.0 --flap 12.0',
            'description': 'Combined analysis: 3% camber + 12° flap'
        },
        {
            'title': '5. Interactive Configuration',
            'command': 'python main.py --interactive',
            'description': 'Interactive mode - guided parameter input'
        },
        {
            'title': '6. Parametric Study',  
            'command': 'python main.py --parametric',
            'description': 'Systematic parameter variation study'
        },
        {
            'title': '7. Complete Analysis Suite',
            'command': 'python main.py',
            'description': 'Run all standard configurations with comparison'
        }
    ]
    
    for example in examples:
        print(f"\n{example['title']}")
        print(f"Command: {example['command']}")
        print(f"Description: {example['description']}")
        print("-" * 50)
    
    print("\n📊 Result Management:")
    print("Command: python scripts/manage_results.py --summary")
    print("Description: View summary of generated analysis results")
    print("Command: python scripts/manage_results.py --clean 7")
    print("Description: Remove files older than 7 days")
    print("Command: python scripts/manage_results.py --organize")
    print("Description: Organize files into subdirectories")
    
    print("\n📂 Output Location:")
    print("All plots are saved to: var/")
    print("File naming: joukowski_<config>_<type>_<timestamp>.png")
    print("=" * 60)

def show_parameter_guide():
    """Show parameter guide"""
    print("\n📋 Parameter Guide")
    print("=" * 40)
    
    params = [
        ('--alpha DEGREES', 'Angle of attack (0-15°, default: 5.0)'),
        ('--camber PERCENT', 'Camber height as % of chord (0-8%, default: 5.0)'),
        ('--flap DEGREES', 'Flap deflection angle (0-20°, default: 10.0)'),
        ('--config TYPE', 'Configuration: standard, camber, flap, combined'),
        ('--interactive', 'Interactive parameter input mode'),
        ('--parametric', 'Run systematic parameter studies')
    ]
    
    for param, desc in params:
        print(f"{param:<20}: {desc}")
    
    print("\n📈 Output Types:")
    outputs = [
        ('comprehensive', 'Full 9-subplot analysis'),
        ('geometry', 'Airfoil shape and configuration'),
        ('streamlines_zeta', 'ζ-plane flow visualization'),
        ('streamlines_z', 'Physical plane flow field'),
        ('pressure_analysis', 'Cp distribution and polar plot'),
        ('performance_comparison', 'Lift coefficient methods')
    ]
    
    for output, desc in outputs:
        print(f"{output:<20}: {desc}")

def show_theory_summary():
    """Show theoretical background"""
    print("\n🧮 Theoretical Background")
    print("=" * 40)
    
    print("Joukowski Transformation:")
    print("  z = ζ + c²/ζ")
    print("  Maps circle in ζ-plane to airfoil in z-plane")
    
    print("\nLift Calculation Methods:")
    print("  1. Theory: 2π(α + arcsin(b/R) + arcsin(h/R) + δ·cf)")
    print("  2. Kutta-Joukowski: L = ρU∞Γ")
    print("  3. Pressure Integration: ∮ Cp·n·ds")
    
    print("\nCirculation Components:")
    print("  Γ_base: Angle of attack + thickness effects")
    print("  Γ_camber: Camber contribution")
    print("  Γ_flap: Flap circulation source")
    
    print("\nKey Parameters:")
    print("  c = 1.0: Joukowski parameter")
    print("  b = 0.1: Circle center offset (thickness)")
    print("  R = c + b: Circle radius")
    print("  h: Camber height")
    print("  δ: Flap deflection angle")

def show_troubleshooting():
    """Show troubleshooting guide"""
    print("\n🔧 Troubleshooting")
    print("=" * 30)
    
    issues = [
        {
            'problem': 'ModuleNotFoundError: No module named matplotlib',
            'solution': 'Install required packages: pip install matplotlib numpy'
        },
        {
            'problem': 'Permission denied writing to var/',
            'solution': 'Check directory permissions: chmod 755 var/'
        },
        {
            'problem': 'Calculation divergence or NaN values',
            'solution': 'Reduce angle of attack or adjust geometry parameters'
        },
        {
            'problem': 'Memory usage too high',
            'solution': 'Reduce grid resolution in visualization settings'
        },
        {
            'problem': 'No plots generated',
            'solution': 'Check matplotlib backend: set MPLBACKEND=Agg'
        }
    ]
    
    for issue in issues:
        print(f"\nProblem: {issue['problem']}")
        print(f"Solution: {issue['solution']}")

def main():
    """Main function"""
    import argparse
    
    parser = argparse.ArgumentParser(description="Joukowski Analysis Help System")
    parser.add_argument("--examples", action="store_true", help="Show usage examples")
    parser.add_argument("--parameters", action="store_true", help="Show parameter guide")
    parser.add_argument("--theory", action="store_true", help="Show theoretical background")
    parser.add_argument("--troubleshooting", action="store_true", help="Show troubleshooting guide")
    
    args = parser.parse_args()
    
    # Show examples by default
    if not any([args.examples, args.parameters, args.theory, args.troubleshooting]):
        show_examples()
        show_parameter_guide()
    else:
        if args.examples:
            show_examples()
        if args.parameters:
            show_parameter_guide()
        if args.theory:
            show_theory_summary()
        if args.troubleshooting:
            show_troubleshooting()
    
    print(f"\n📚 For more information, see: README_integrated.md")
    print(f"📁 Project structure: {', '.join(['joukowski_integrated.py', 'run_joukowski.py', 'manage_results.py'])}")

if __name__ == "__main__":
    main()
