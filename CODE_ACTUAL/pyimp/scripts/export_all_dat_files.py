#!/usr/bin/env python3
"""
Batch export all .dat files to numpy arrays.

This script parses all .dat files in the job_folder and exports them to:
1. Individual .npy files for each array
2. A single compressed .npz file containing all data
3. A summary JSON file with metadata

Usage:
    python export_all_dat_files.py [job_folder] [output_folder]
"""

import sys
import os
import json
from pathlib import Path

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from dat_parser import (
    parse_dat_file,
    export_to_numpy,
    summary,
    FLagSHyPData,
)
import numpy as np


def export_job(dat_file: Path, output_dir: Path) -> dict:
    """
    Export a single .dat file to numpy arrays.
    
    Returns metadata dict.
    """
    job_name = dat_file.stem
    job_output = output_dir / job_name
    job_output.mkdir(parents=True, exist_ok=True)
    
    # Parse
    data = parse_dat_file(str(dat_file))
    
    # Export individual arrays
    export_to_numpy(data, str(job_output))
    
    # Create metadata
    metadata = {
        'job_name': job_name,
        'title': data.title,
        'element_type': data.fem.element_type,
        'ndime': data.geometry.ndime,
        'npoin': data.geometry.npoin,
        'nelem': data.fem.nelem,
        'n_dofs': data.fem.n_dofs,
        'n_fixed_dofs': len(data.boundary_conditions.fixdof),
        'n_free_dofs': len(data.boundary_conditions.freedof),
        'n_materials': data.materials.nmats,
        'material_types': data.materials.matyp.tolist(),
        'n_point_loads': data.loads.n_point_loads,
        'n_pressure_loads': data.loads.n_pressure_loads,
        'n_increments': data.control.nincr,
        'files': [
            'coordinates.npy',
            'connectivity.npy',
            'dof_nodes.npy',
            'boundary_codes.npy',
            'fixed_dofs.npy',
            'free_dofs.npy',
            'prescribed_displacement.npy',
            'material_numbers.npy',
            'material_types.npy',
            'material_properties.npy',
            'gravity.npy',
            'external_load.npy',
            'pressure.npy',
            'all_data.npz',
        ],
    }
    
    # Save metadata
    with open(job_output / 'metadata.json', 'w') as f:
        json.dump(metadata, f, indent=2)
    
    return metadata


def main():
    # Parse arguments
    if len(sys.argv) >= 2:
        job_folder = Path(sys.argv[1])
    else:
        job_folder = Path(__file__).parent.parent.parent / "job_folder"
    
    if len(sys.argv) >= 3:
        output_dir = Path(sys.argv[2])
    else:
        output_dir = Path(__file__).parent.parent / "data" / "numpy_export"
    
    print(f"Job folder: {job_folder}")
    print(f"Output directory: {output_dir}")
    
    # Find all .dat files
    dat_files = list(job_folder.rglob("*.dat"))
    print(f"\nFound {len(dat_files)} .dat files\n")
    
    # Process each file
    all_metadata = {}
    for dat_file in sorted(dat_files):
        print(f"Processing: {dat_file.name}...")
        try:
            metadata = export_job(dat_file, output_dir)
            all_metadata[dat_file.stem] = metadata
            print(f"  -> Exported to {output_dir / dat_file.stem}")
        except Exception as e:
            print(f"  -> ERROR: {e}")
    
    # Save combined metadata
    with open(output_dir / 'all_jobs.json', 'w') as f:
        json.dump(all_metadata, f, indent=2)
    
    print(f"\n{'='*60}")
    print(f"Export complete!")
    print(f"{'='*60}")
    print(f"Total jobs exported: {len(all_metadata)}")
    print(f"Output directory: {output_dir}")
    print(f"\nFiles created per job:")
    print(f"  - coordinates.npy       : Nodal coordinates (ndime x npoin)")
    print(f"  - connectivity.npy      : Element connectivity (n_nodes_elem x nelem)")
    print(f"  - dof_nodes.npy         : DOF numbering (ndime x npoin)")
    print(f"  - boundary_codes.npy    : Boundary codes per node (npoin,)")
    print(f"  - fixed_dofs.npy        : Fixed DOF indices (n_fixed,)")
    print(f"  - free_dofs.npy         : Free DOF indices (n_free,)")
    print(f"  - prescribed_displacement.npy : Prescribed values (n_dofs,)")
    print(f"  - material_numbers.npy  : Material per element (nelem,)")
    print(f"  - material_types.npy    : Material types (nmats,)")
    print(f"  - material_properties.npy : Material props (6 x nmats)")
    print(f"  - gravity.npy           : Gravity vector (ndime,)")
    print(f"  - external_load.npy     : External load vector (n_dofs,)")
    print(f"  - pressure.npy          : Pressure values (n_pressure,)")
    print(f"  - all_data.npz          : All data in compressed format")
    print(f"  - metadata.json         : Job metadata and file list")
    print(f"\nGlobal files:")
    print(f"  - all_jobs.json         : Metadata for all jobs")


if __name__ == "__main__":
    main()
