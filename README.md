# CFD - Computational Fluid Dynamics Library

A comprehensive Python library for computational fluid dynamics analysis, specializing in analytical solutions for airfoil flows with advanced Joukowski transformation implementations.

## Features

### Integrated Joukowski Airfoil Analysis System
- **Complete Airfoil Configurations**: Standard, cambered, flapped, and combined configurations
- **Multiple Analysis Methods**: Theoretical calculations, Kutta-Joukowski theorem, pressure integration
- **Advanced Visualizations**: Comprehensive 9-panel analysis plots with flow field visualization
- **Effect Separation**: Independent analysis of camber and flap contributions
- **Parametric Studies**: Systematic parameter variation and optimization analysis
- **Interactive Tools**: Command-line and programmatic interfaces with guided parameter input

## Installation

### Prerequisites
- Python 3.8+
- NumPy
- Matplotlib

### Setup
1. Clone the repository:
```bash
git clone <repository-url>
cd CFD
```

2. Activate virtual environment:
```bash
source ../rt-sandbox/bin/activate
```

3. Install dependencies:
```bash
pip install numpy matplotlib
```

## Quick Start

### Command Line Interface

```bash
# Run from project root - complete analysis suite
python main.py

# Standard symmetric airfoil
python main.py --config standard --alpha 5.0

# Cambered airfoil (4% chord)
python main.py --config camber --alpha 5.0 --camber 4.0

# Airfoil with flap (12° deflection)
python main.py --config flap --alpha 5.0 --flap 12.0

# Combined configuration (camber + flap)
python main.py --config combined --alpha 5.0 --camber 3.0 --flap 10.0

# Interactive mode with guided input
python main.py --interactive

# Parametric study
python main.py --parametric
```

### Programmatic Interface

```python
from src.joukowski import JoukowskiAnalyzer, JoukowskiConfig

# Create analyzer
analyzer = JoukowskiAnalyzer()

# Add configuration
config = analyzer.add_configuration("test", "combined", 
                                   alpha_deg=5.0, 
                                   h=0.04,  # 4% camber
                                   flap_angle_deg=10.0)

# Run analysis
results = analyzer.analyze_configuration("test", save_individual=True)

# Multiple configurations comparison
analyzer.add_configuration("baseline", "standard")
analyzer.analyze_configuration("baseline")
analyzer.compare_configurations(["test", "baseline"])
```

### Result Management

```bash
# View analysis results summary
python scripts/manage_results.py --summary

# Clean old files (7+ days)
python scripts/manage_results.py --clean 7

# Organize files by configuration type
python scripts/manage_results.py --organize
```

## Theory

### Joukowski Transformation
The Joukowski transformation maps a circle in the ζ-plane to an airfoil in the z-plane:

```
z = ζ + c²/ζ
```

Where:
- `c` is the Joukowski parameter
- `ζ` represents points in the complex ζ-plane
- `z` represents points in the physical z-plane

### Circle Configuration
- Circle center: `(-b, 0)` in ζ-plane
- Circle radius: `R = c + b`
- The circle passes through the point `ζ = c` (trailing edge)

### Exact Chord Length Calculation
The chord length is calculated analytically using:

```python
z_LE = -b - R + c²/(-b - R)    # Leading edge coordinate
chord = c - Re(z_LE)           # Trailing edge at c
```

This ensures accurate geometric properties for lift calculations.

### Flow Solution
The complex potential in the ζ-plane includes:
1. Uniform flow: `U_∞ e^(-iα) ζ`
2. Doublet: `U_∞ e^(+iα) R²/ζ`  
3. Circulation: `(iΓ/2π) ln(ζ)`

Where `Γ` is determined by the Kutta condition to ensure finite velocity at the trailing edge.

### Enhanced Airfoil Configurations

#### Cambered Airfoils
- Circle center offset: `(-b, -h)` where `h` is camber height
- Additional camber circulation: `Γ_camber = 4πR U_∞ sin(arcsin(h/R))`

#### Flapped Airfoils  
- Secondary circulation source at flap hinge location
- Flap circulation: `Γ_flap = 2πR_flap U_∞ sin(δ)` where `δ` is flap angle
- Geometric rotation applied for flap deflection visualization

#### Combined Effects
- Superposition of base, camber, and flap circulations
- Independent control and analysis of each contribution
- Effect separation for design optimization

### Lift Calculation Methods

#### 1. Theoretical Analysis
```
CL_total = CL_base + CL_camber + CL_flap
CL_base = 2π(α + arcsin(b/R))
CL_camber = 2π arcsin(h/R) 
CL_flap = 2π cf sin(δ)
```

#### 2. Kutta-Joukowski Theorem
```
CL = 2(Γ_total + Γ_flap)/(U_∞ × chord)
```

#### 3. Pressure Integration
Surface pressure integration with:
- Accurate surface normal vectors
- Proper lift direction alignment
- Joukowski transformation jacobian
- Numerical stability enhancements

## Results Accuracy

The implementation achieves high accuracy with typical results:
- Kutta-Joukowski CL vs Pressure Integration CL: < 3% difference
- Proper handling of singular points in Joukowski transformation
- Numerically stable pressure coefficient calculations

## Example Output

```
=== Joukowski Airfoil Configuration: COMBINED ===
Basic Parameters:
  Joukowski parameter c     = 1.000
  Circle offset b           = 0.100
  Circle radius R           = 1.100
  Freestream velocity U∞    = 1.000
  Angle of attack α         = 5.0°

Camber Configuration:
  Camber height h           = 0.0300 (3.0% chord)
  Camber circulation Γ_c    = 0.3770

Flap Configuration:
  Flap angle δ              = 10.0°
  Flap chord ratio          = 0.25
  Flap circulation Γ_f      = 0.2400

Circulation Summary:
  Base circulation Γ_base   = 2.4516
  Total circulation Γ_total = 2.8286
==================================================

=== Analysis Results ===
Chord length: 4.0331
Lift Coefficients:
  Theory (Total): 1.5644
    ├─ Base: 1.1203
    ├─ Camber: 0.1714
    └─ Flap: 0.2728
  Kutta-Joukowski: 1.5217
  Pressure Integration: 1.5053
=====================================
```

## Visualization Output

The system generates comprehensive visualizations saved to `var/` directory:

- **Comprehensive Analysis**: 9-panel plots with geometry, streamlines, pressure distribution, performance analysis
- **Individual Plots**: Detailed views of specific aspects (geometry, flow field, pressure analysis)
- **Comparison Plots**: Multi-configuration analysis with performance comparisons
- **Organized File Naming**: `joukowski_<config>_<type>_<timestamp>.png`

## Project Structure

```
CFD/
├── main.py                    # Main entry point
├── README.md                  # Project documentation
├── setup.py                   # Package setup
│
├── src/                       # Source code package
│   └── joukowski/
│       ├── __init__.py       # Package initialization
│       └── core.py           # Integrated analysis system
│
├── scripts/                   # Executable utilities
│   ├── run_joukowski.py      # Main analysis script
│   ├── manage_results.py     # Result management tools
│   └── help_joukowski.py     # Help system and documentation
│
├── examples/                  # Example implementations
│   ├── legacy/               # Original separate implementations
│   │   ├── joukowski.py      # Basic airfoil analysis
│   │   ├── joukowski_camber_flap.py
│   │   ├── joukowski_separated.py
│   │   ├── joukowski_comparison.py
│   │   └── joukowski_parametric_study.py
│   ├── joukowski_interactive.py
│   ├── joukowski_demo.py
│   └── README.md
│
├── docs/                      # Documentation
│   ├── README_integrated.md   # Detailed technical documentation
│   └── README.md             # Original documentation
│
├── var/                       # Output directory for plots
│   └── *.png                 # Generated analysis plots
│
└── utils/                     # Utility modules (legacy)
    └── __init__.py
```

## Available Configurations

- **`standard`**: Symmetric Joukowski airfoil
- **`camber`**: Airfoil with specified camber percentage
- **`flap`**: Airfoil with trailing edge flap deflection  
- **`combined`**: Camber and flap configuration together
- **`separated`**: Independent analysis of camber and flap effects

## Help and Documentation

```bash
# Usage examples and parameter guide
python scripts/help_joukowski.py

# Specific help topics
python scripts/help_joukowski.py --examples
python scripts/help_joukowski.py --parameters
python scripts/help_joukowski.py --theory
python scripts/help_joukowski.py --troubleshooting
```

## Advanced Features

### Effect Separation Analysis
Analyze individual contributions of angle of attack, camber, and flap:
```python
config = JoukowskiConfig("separated")
config.set_camber(0.05, enable=True)   # Enable camber analysis
config.set_flap(10.0, enable=False)    # Disable flap for isolated camber study
```

### Parametric Studies
Systematic variation of parameters:
```bash
python main.py --parametric  # Runs predefined parameter sweeps
```

### Result Organization
Automatic timestamping and file organization prevents conflicts:
- Comprehensive plots: Full 9-subplot analysis
- Individual plots: Geometry, streamlines, pressure, performance
- Comparison plots: Multi-configuration analysis

## Accuracy and Validation

The implementation achieves high numerical accuracy:
- Multiple calculation methods cross-validation (typically < 3% difference)
- Proper handling of Joukowski transformation singularities
- Numerically stable pressure coefficient calculations
- Validated against analytical solutions for standard cases

## Contributing

1. Keep source code in `src/joukowski/` with English comments
2. Place executable scripts in `scripts/` directory  
3. Add examples and demos to `examples/` directory
4. Follow PEP 8 style guidelines with comprehensive docstrings
5. Ensure numerical accuracy and include validation tests

## License

This project is licensed under the MIT License.

## References

- Kuethe, A. M., & Chow, C. Y. (1997). Foundations of Aerodynamics: Bases of Aerodynamic Design
- Anderson, J. D. (2010). Fundamentals of Aerodynamics, 5th Edition
- Milne-Thomson, L. M. (1973). Theoretical Aerodynamics, 4th Edition
