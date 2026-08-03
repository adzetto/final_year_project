#!/usr/bin/env python3
"""
Example: How to use the exported numpy arrays.

This script demonstrates loading and using the parsed .dat file data.
"""

import numpy as np
from pathlib import Path

# Example 1: Load individual numpy files
def example_load_individual():
    """Load individual .npy files."""
    print("=" * 60)
    print("Example 1: Loading individual .npy files")
    print("=" * 60)
    
    data_dir = Path(__file__).parent.parent / "data" / "numpy_export" / "trussed_frame_plastic"
    
    # Load coordinates
    coords = np.load(data_dir / "coordinates.npy")
    print(f"Coordinates shape: {coords.shape}  (ndime x npoin)")
    print(f"  Min: {coords.min(axis=1)}")
    print(f"  Max: {coords.max(axis=1)}")
    
    # Load connectivity
    connectivity = np.load(data_dir / "connectivity.npy")
    print(f"\nConnectivity shape: {connectivity.shape}  (n_nodes_elem x nelem)")
    print(f"  First 5 elements:\n{connectivity[:, :5]}")
    
    # Load boundary conditions
    fixed_dofs = np.load(data_dir / "fixed_dofs.npy")
    free_dofs = np.load(data_dir / "free_dofs.npy")
    print(f"\nFixed DOFs: {len(fixed_dofs)}")
    print(f"Free DOFs: {len(free_dofs)}")
    
    # Load external loads
    external_load = np.load(data_dir / "external_load.npy")
    nonzero_loads = np.where(external_load != 0)[0]
    print(f"\nExternal load: {len(nonzero_loads)} non-zero entries")
    if len(nonzero_loads) > 0:
        print(f"  DOFs with loads: {nonzero_loads + 1}")  # 1-based
        print(f"  Load values: {external_load[nonzero_loads]}")


# Example 2: Load all data from npz file
def example_load_npz():
    """Load all data from compressed .npz file."""
    print("\n" + "=" * 60)
    print("Example 2: Loading from compressed .npz file")
    print("=" * 60)
    
    npz_file = Path(__file__).parent.parent / "data" / "numpy_export" / "trussed_frame_plastic" / "all_data.npz"
    
    # Load all data at once
    data = np.load(npz_file, allow_pickle=True)
    
    print("Available arrays in .npz file:")
    for key in sorted(data.keys()):
        arr = data[key]
        if hasattr(arr, 'shape'):
            print(f"  {key}: {arr.shape} {arr.dtype}")
        else:
            print(f"  {key}: {arr}")


# Example 3: Use the parser directly
def example_use_parser():
    """Parse a .dat file directly using the parser module."""
    print("\n" + "=" * 60)
    print("Example 3: Using the parser directly")
    print("=" * 60)
    
    import sys
    sys.path.insert(0, str(Path(__file__).parent.parent / "src"))
    
    from dat_parser import parse_dat_file, summary, get_nodes, get_elements
    
    dat_file = Path(__file__).parent.parent.parent / "job_folder" / "trussed_frame_plastic" / "trussed_frame_plastic.dat"
    
    # Parse the file
    data = parse_dat_file(str(dat_file))
    
    # Print summary
    print(summary(data))
    
    # Access data directly
    nodes = get_nodes(data)  # (npoin, ndime)
    elements = get_elements(data)  # (nelem, n_nodes_elem)
    
    print(f"\nNodes: {nodes.shape}")
    print(f"Elements: {elements.shape}")
    print(f"Control: {data.control.nincr} increments, tol={data.control.cnorm}")


# Example 4: Working with element data
def example_element_analysis():
    """Analyze element data."""
    print("\n" + "=" * 60)
    print("Example 4: Element analysis")
    print("=" * 60)
    
    data_dir = Path(__file__).parent.parent / "data" / "numpy_export" / "trussed_frame_plastic"
    
    coords = np.load(data_dir / "coordinates.npy")
    connectivity = np.load(data_dir / "connectivity.npy")
    
    # Calculate element lengths (for truss elements)
    nelem = connectivity.shape[1]
    lengths = np.zeros(nelem)
    
    for e in range(nelem):
        n1, n2 = connectivity[:, e] - 1  # Convert to 0-based
        x1 = coords[:, n1]
        x2 = coords[:, n2]
        lengths[e] = np.linalg.norm(x2 - x1)
    
    print(f"Element lengths:")
    print(f"  Min: {lengths.min():.4f}")
    print(f"  Max: {lengths.max():.4f}")
    print(f"  Mean: {lengths.mean():.4f}")
    print(f"  Std: {lengths.std():.4f}")
    
    # Histogram
    unique_lengths, counts = np.unique(np.round(lengths, 4), return_counts=True)
    print(f"\nLength distribution:")
    for length, count in zip(unique_lengths, counts):
        print(f"  {length:.4f}: {count} elements")


# Example 5: Load metadata
def example_load_metadata():
    """Load and display metadata."""
    print("\n" + "=" * 60)
    print("Example 5: Loading metadata")
    print("=" * 60)
    
    import json
    
    # Load all jobs metadata
    metadata_file = Path(__file__).parent.parent / "data" / "numpy_export" / "all_jobs.json"
    
    with open(metadata_file) as f:
        all_jobs = json.load(f)
    
    print(f"Total jobs: {len(all_jobs)}")
    print("\nJob summary:")
    print(f"{'Job Name':<45} {'Type':<8} {'Nodes':>6} {'Elems':>6} {'DOFs':>6}")
    print("-" * 75)
    
    for name, meta in sorted(all_jobs.items()):
        print(f"{name:<45} {meta['element_type']:<8} {meta['npoin']:>6} {meta['nelem']:>6} {meta['n_dofs']:>6}")


def main():
    example_load_individual()
    example_load_npz()
    example_use_parser()
    example_element_analysis()
    example_load_metadata()


if __name__ == "__main__":
    main()
