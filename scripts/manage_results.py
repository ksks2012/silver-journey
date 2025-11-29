#!/usr/bin/env python3
"""
Joukowski Analysis Results Manager

This script helps manage the analysis results in the var/ directory.
It can organize, clean up, and summarize the generated plots.

Usage:
    python manage_results.py [--clean] [--organize] [--summary]
"""

import argparse
import os
from pathlib import Path
from datetime import datetime, timedelta
import shutil
import re

VAR_DIR = Path("var")

def get_file_info(filepath):
    """Extract information from filename"""
    name = filepath.stem
    
    # Parse filename pattern: joukowski_<config>_<type>_<timestamp>
    pattern = r'joukowski_([^_]+)_([^_]+)_(\d{8}_\d{6})'
    match = re.match(pattern, name)
    
    if match:
        config_type = match.group(1)
        plot_type = match.group(2)
        timestamp_str = match.group(3)
        
        # Parse timestamp
        try:
            timestamp = datetime.strptime(timestamp_str, "%Y%m%d_%H%M%S")
            return {
                'config_type': config_type,
                'plot_type': plot_type,
                'timestamp': timestamp,
                'timestamp_str': timestamp_str,
                'file': filepath
            }
        except ValueError:
            pass
    
    return None

def clean_old_files(days_old=7):
    """Remove files older than specified days"""
    if not VAR_DIR.exists():
        print(f"Directory {VAR_DIR} does not exist.")
        return
    
    cutoff_date = datetime.now() - timedelta(days=days_old)
    removed_count = 0
    
    print(f"Cleaning files older than {days_old} days (before {cutoff_date.strftime('%Y-%m-%d %H:%M:%S')})...")
    
    for file in VAR_DIR.glob("*.png"):
        info = get_file_info(file)
        if info and info['timestamp'] < cutoff_date:
            print(f"  Removing: {file.name}")
            file.unlink()
            removed_count += 1
    
    print(f"Removed {removed_count} old files.")

def organize_files():
    """Organize files into subdirectories by configuration type"""
    if not VAR_DIR.exists():
        print(f"Directory {VAR_DIR} does not exist.")
        return
    
    print("Organizing files by configuration type...")
    
    # Get all PNG files
    files = list(VAR_DIR.glob("*.png"))
    
    # Group by configuration type
    config_groups = {}
    for file in files:
        info = get_file_info(file)
        if info:
            config_type = info['config_type']
            if config_type not in config_groups:
                config_groups[config_type] = []
            config_groups[config_type].append(info)
    
    # Create directories and move files
    for config_type, file_infos in config_groups.items():
        config_dir = VAR_DIR / config_type
        config_dir.mkdir(exist_ok=True)
        
        print(f"  Moving {len(file_infos)} files to {config_type}/")
        for info in file_infos:
            dest_path = config_dir / info['file'].name
            shutil.move(str(info['file']), str(dest_path))
    
    print("Organization complete.")

def show_summary():
    """Show summary of generated files"""
    if not VAR_DIR.exists():
        print(f"Directory {VAR_DIR} does not exist.")
        return
    
    print("=== Joukowski Analysis Results Summary ===")
    
    # Get all PNG files recursively
    files = []
    for file in VAR_DIR.rglob("*.png"):
        if file.name != "test_plot.png":  # Skip test file
            info = get_file_info(file)
            if info:
                files.append(info)
    
    if not files:
        print("No analysis files found.")
        return
    
    # Sort by timestamp
    files.sort(key=lambda x: x['timestamp'], reverse=True)
    
    # Group by configuration
    config_stats = {}
    plot_type_stats = {}
    
    for info in files:
        config_type = info['config_type']
        plot_type = info['plot_type']
        
        if config_type not in config_stats:
            config_stats[config_type] = {'count': 0, 'latest': None}
        config_stats[config_type]['count'] += 1
        if config_stats[config_type]['latest'] is None or info['timestamp'] > config_stats[config_type]['latest']:
            config_stats[config_type]['latest'] = info['timestamp']
        
        if plot_type not in plot_type_stats:
            plot_type_stats[plot_type] = 0
        plot_type_stats[plot_type] += 1
    
    # Print summary
    print(f"\nTotal files: {len(files)}")
    print(f"Latest analysis: {files[0]['timestamp'].strftime('%Y-%m-%d %H:%M:%S')}")
    
    print("\n--- Configuration Types ---")
    for config_type, stats in sorted(config_stats.items()):
        print(f"  {config_type:<15}: {stats['count']:3d} files (latest: {stats['latest'].strftime('%Y-%m-%d %H:%M:%S')})")
    
    print("\n--- Plot Types ---")
    for plot_type, count in sorted(plot_type_stats.items()):
        print(f"  {plot_type:<20}: {count:3d} files")
    
    # Recent files
    print("\n--- Recent Files (last 10) ---")
    for i, info in enumerate(files[:10]):
        rel_path = info['file'].relative_to(VAR_DIR)
        print(f"  {i+1:2d}. {rel_path} ({info['timestamp'].strftime('%Y-%m-%d %H:%M:%S')})")
    
    # Disk usage
    total_size = sum(f['file'].stat().st_size for f in files)
    print(f"\nTotal disk usage: {total_size / 1024 / 1024:.1f} MB")
    
    print("=" * 45)

def create_latest_links():
    """Create symbolic links to latest files of each type"""
    if not VAR_DIR.exists():
        return
    
    print("Creating links to latest files...")
    
    # Get all files
    files = []
    for file in VAR_DIR.rglob("*.png"):
        if file.name != "test_plot.png":
            info = get_file_info(file)
            if info:
                files.append(info)
    
    # Find latest for each config+type combination
    latest_files = {}
    for info in files:
        key = (info['config_type'], info['plot_type'])
        if key not in latest_files or info['timestamp'] > latest_files[key]['timestamp']:
            latest_files[key] = info
    
    # Create links
    links_dir = VAR_DIR / "latest"
    links_dir.mkdir(exist_ok=True)
    
    # Remove old links
    for link in links_dir.glob("*"):
        if link.is_symlink() or link.is_file():
            link.unlink()
    
    for (config_type, plot_type), info in latest_files.items():
        link_name = f"latest_{config_type}_{plot_type}.png"
        link_path = links_dir / link_name
        
        # Create relative symlink
        rel_target = os.path.relpath(info['file'], links_dir)
        link_path.symlink_to(rel_target)
        print(f"  Created: {link_name} -> {rel_target}")
    
    print(f"Created {len(latest_files)} links in latest/")

def main():
    parser = argparse.ArgumentParser(description="Manage Joukowski analysis results")
    parser.add_argument("--clean", type=int, metavar="DAYS", 
                       help="Remove files older than DAYS days (default: 7)", 
                       nargs='?', const=7)
    parser.add_argument("--organize", action="store_true",
                       help="Organize files into subdirectories by type")
    parser.add_argument("--summary", action="store_true",
                       help="Show summary of generated files")
    parser.add_argument("--links", action="store_true",
                       help="Create links to latest files")
    
    args = parser.parse_args()
    
    # Default action is summary if no options given
    if not any([args.clean, args.organize, args.summary, args.links]):
        args.summary = True
    
    if args.clean is not None:
        clean_old_files(args.clean)
        print()
    
    if args.organize:
        organize_files()
        print()
    
    if args.links:
        create_latest_links()
        print()
    
    if args.summary:
        show_summary()

if __name__ == "__main__":
    main()
