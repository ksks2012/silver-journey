# CFD - Computational Fluid Dynamics Library

A Python library for computational fluid dynamics analysis, with a focus on analytical solutions for airfoil flows.

## Features

### Joukowski Airfoil Analysis
- Complete implementation of Joukowski transformation for airfoil generation
- Analytical solution for flow around Joukowski airfoils
- Accurate lift coefficient calculation using multiple methods:
  - Kutta-Joukowski theorem
  - Pressure integration
  - Thin airfoil theory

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

4. Install the package:
```bash
pip install -e .
```

## Usage

### Joukowski Airfoil Analysis

```python
from utils.joukowski import JoukowskiParams, JoukowskiCalculations, JoukowskiPlotter

# Initialize parameters
params = JoukowskiParams()
params.c = 1.0           # Joukowski parameter
params.b = 0.1           # Circle offset (controls thickness)
params.alpha_deg = 5.0   # Angle of attack (degrees)

# Perform calculations
calc = JoukowskiCalculations(params)
theta, zeta_circle, z_airfoil = calc.generate_airfoil_contour()
V_mag, Cp = calc.calculate_surface_properties(theta, zeta_circle, z_airfoil)
lift_results = calc.calculate_lift_coefficients(z_airfoil, Cp)

# Generate plots
plotter = JoukowskiPlotter(params, calc)
# ... plotting code
```

### Running Examples

Execute the complete Joukowski airfoil analysis:
```bash
python utils/joukowski.py
```

This will generate:
- Streamlines in both ζ-plane (circle) and z-plane (physical)
- Potential and stream function contours  
- Pressure coefficient distribution
- Velocity magnitude contours
- Lift coefficient calculations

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

### Lift Calculation Methods

#### 1. Kutta-Joukowski Theorem
```
CL = 2Γ/(U_∞ × chord)
```

#### 2. Pressure Integration
Surface pressure integration using correct:
- Surface normal vectors
- Lift direction (perpendicular to freestream)
- Joukowski transformation jacobian

#### 3. Thin Airfoil Theory
Approximate formula for comparison:
```
CL ≈ 2π(α + arcsin(b/R))
```

## Results Accuracy

The implementation achieves high accuracy with typical results:
- Kutta-Joukowski CL vs Pressure Integration CL: < 3% difference
- Proper handling of singular points in Joukowski transformation
- Numerically stable pressure coefficient calculations

## Example Output

```
=== Joukowski Airfoil Parameters ===
Joukowski parameter c     = 1.000
Circle offset b           = 0.100  
Circle radius R           = 1.100
Angle of attack α         = 5.0°
Circulation Gamma         = 2.4516
=====================================

=== Lift Coefficient Results ===
Gamma                        = 2.4516
Exact chord length           = 3.0333
Theoretical CL               ≈ 1.1203
CL from Kutta-Joukowski      = 1.6165
CL from pressure integration = 1.5802
=====================================
```

## Project Structure

```
CFD/
├── README.md
├── setup.py
├── utils/
│   ├── __init__.py
│   └── joukowski.py      # Joukowski airfoil analysis
```

## Contributing

1. Follow PEP 8 style guidelines
2. Add docstrings to all functions and classes
3. Include unit tests for new functionality
4. Ensure numerical accuracy in implementations

## License

This project is licensed under the MIT License.

## References

- Kuethe, A. M., & Chow, C. Y. (1997). Foundations of Aerodynamics
- Anderson, J. D. (2010). Fundamentals of Aerodynamics
