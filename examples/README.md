# Examples Directory

This directory contains example implementations and demonstrations of the Joukowski airfoil analysis system.

## Files

### Interactive Examples
- `joukowski_interactive.py` - Interactive analysis with real-time parameter adjustment
- `joukowski_demo.py` - Comprehensive demonstration of all features

### Legacy Implementations  
- `legacy/` - Original separate module implementations
  - `joukowski.py` - Basic symmetric airfoil analysis
  - `joukowski_camber_flap.py` - Combined camber and flap analysis
  - `joukowski_separated.py` - Separated effect analysis
  - `joukowski_comparison.py` - Configuration comparison tools
  - `joukowski_parametric_study.py` - Parameter variation studies

## Usage

These examples can be run independently or used as reference for custom implementations:

```bash
# Run interactive example
cd examples
python joukowski_interactive.py

# Run comprehensive demo
python joukowski_demo.py
```

The legacy implementations are preserved for reference and can be used to understand the evolution of the codebase to the current integrated system.
