#!/usr/bin/env python3
"""
Joukowski Airfoil Analysis - Main Entry Point

This is the main entry point for the Joukowski airfoil analysis package.
It provides a convenient way to run analysis from the project root.

Usage:
    python main.py [arguments]
    
This script forwards all arguments to the main analysis script.
"""

import os
import sys
import subprocess

def main():
    """Main entry point that forwards to the analysis script"""
    # Get the directory containing this script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Path to the main analysis script
    analysis_script = os.path.join(script_dir, "scripts", "run_joukowski.py")
    
    # Forward all arguments to the analysis script
    cmd = [sys.executable, analysis_script] + sys.argv[1:]
    
    try:
        # Run the analysis script
        result = subprocess.run(cmd, cwd=script_dir)
        sys.exit(result.returncode)
    except KeyboardInterrupt:
        print("\n\nAnalysis interrupted by user")
        sys.exit(1)
    except Exception as e:
        print(f"Error running analysis: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
