#!/usr/bin/env python3
"""
Test script for the FLagSHyP .dat file parser.

This script tests the parser on various .dat files from the job_folder.
"""

import sys
import os

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from dat_parser import (
    parse_dat_file, 
    parse_all_dat_files, 
    export_to_numpy,
    summary,
    get_nodes,
    get_elements,
    FLagSHyPData,
)
import numpy as np
from pathlib import Path


def test_single_file(dat_file: str) -> bool:
    """Test parsing a single .dat file."""
    print(f"\n{'='*60}")
    print(f"Testing: {Path(dat_file).name}")
    print('='*60)
    
    try:
        data = parse_dat_file(dat_file)
        
        # Print summary
        print(summary(data))
        
        # Validate data
        print("\nValidation:")
        
        # Check geometry
        nodes = get_nodes(data)
        print(f"  Nodes shape: {nodes.shape} (expected: {data.geometry.npoin} x {data.geometry.ndime})")
        assert nodes.shape == (data.geometry.npoin, data.geometry.ndime), "Node shape mismatch"
        
        # Check elements  
        elements = get_elements(data)
        print(f"  Elements shape: {elements.shape} (expected: {data.fem.nelem} x {data.fem.n_nodes_elem})")
        assert elements.shape == (data.fem.nelem, data.fem.n_nodes_elem), "Element shape mismatch"
        
        # Check DOFs add up
        n_fixed = len(data.boundary_conditions.fixdof)
        n_free = len(data.boundary_conditions.freedof)
        n_total = data.fem.n_dofs
        print(f"  DOF check: {n_fixed} fixed + {n_free} free = {n_fixed + n_free} (total: {n_total})")
        assert n_fixed + n_free == n_total, "DOF count mismatch"
        
        # Check coordinate bounds
        x_min = nodes.min(axis=0)
        x_max = nodes.max(axis=0)
        print(f"  Coordinate bounds: min={x_min}, max={x_max}")
        
        # Check material properties
        print(f"  Material types: {data.materials.matyp}")
        print(f"  Material properties:\n{data.materials.props}")
        
        # Check loads
        if data.loads.n_point_loads > 0:
            load_mask = data.loads.nominal_external_load != 0
            print(f"  Non-zero load DOFs: {np.sum(load_mask)}")
        
        print("\n✓ All validations passed!")
        return True
        
    except Exception as e:
        print(f"\n✗ Error: {e}")
        import traceback
        traceback.print_exc()
        return False


def test_save_load(dat_file: str, output_dir: str) -> bool:
    """Test saving and loading data."""
    print(f"\n{'='*60}")
    print(f"Testing save/load for: {Path(dat_file).name}")
    print('='*60)
    
    try:
        # Parse
        data = parse_dat_file(dat_file)
        
        # Save
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        npz_file = str(output_path / f"{Path(dat_file).stem}.npz")
        data.save_npz(npz_file)
        print(f"Saved to: {npz_file}")
        
        # Load
        loaded = FLagSHyPData.load_npz(npz_file)
        print("Loaded successfully")
        
        # Verify
        assert data.title == loaded.title, "Title mismatch"
        assert data.geometry.npoin == loaded.geometry.npoin, "npoin mismatch"
        assert data.fem.nelem == loaded.fem.nelem, "nelem mismatch"
        assert np.allclose(data.geometry.x, loaded.geometry.x), "Coordinates mismatch"
        assert np.array_equal(data.fem.connectivity, loaded.fem.connectivity), "Connectivity mismatch"
        
        print("✓ Save/load verification passed!")
        return True
        
    except Exception as e:
        print(f"✗ Error: {e}")
        import traceback
        traceback.print_exc()
        return False


def main():
    # Find job folder
    script_dir = Path(__file__).parent
    base_dir = script_dir.parent.parent
    job_folder = base_dir / "job_folder"
    output_dir = script_dir.parent / "data" / "parsed"
    
    print(f"Job folder: {job_folder}")
    print(f"Output dir: {output_dir}")
    
    # Find all .dat files
    dat_files = list(job_folder.rglob("*.dat"))
    print(f"\nFound {len(dat_files)} .dat files")
    
    # Test each file
    results = {}
    for dat_file in sorted(dat_files):
        name = dat_file.stem
        results[name] = test_single_file(str(dat_file))
    
    # Test save/load on first successful file
    for dat_file in sorted(dat_files):
        if results[dat_file.stem]:
            test_save_load(str(dat_file), str(output_dir))
            break
    
    # Summary
    print(f"\n{'='*60}")
    print("TEST SUMMARY")
    print('='*60)
    
    passed = sum(results.values())
    total = len(results)
    
    for name, success in results.items():
        status = "✓" if success else "✗"
        print(f"  {status} {name}")
    
    print(f"\nPassed: {passed}/{total}")
    
    if passed == total:
        print("\n✓ All tests passed!")
        return 0
    else:
        print(f"\n✗ {total - passed} tests failed")
        return 1


if __name__ == "__main__":
    sys.exit(main())
