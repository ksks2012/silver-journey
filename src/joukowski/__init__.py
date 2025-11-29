"""
Joukowski Airfoil Analysis Package

A comprehensive package for analyzing Joukowski airfoils with various configurations
including standard, cambered, and flapped airfoils.

Modules:
    core: Main integrated analysis system
    config: Configuration classes
    calculator: Calculation engines
    visualizer: Plotting and visualization
    analyzer: High-level analysis interface
"""

__version__ = "1.0.0"
__author__ = "Assistant"

from .core import (
    JoukowskiConfig,
    JoukowskiCalculator, 
    JoukowskiVisualizer,
    JoukowskiAnalyzer
)
