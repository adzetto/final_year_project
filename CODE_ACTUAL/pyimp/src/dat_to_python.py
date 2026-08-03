"""
Convert FLagSHyP .dat files to Python files with numpy arrays.

Generates a .py file with all arrays defined as:
    COORD = np.array([...])
    CONNECTIVITY = np.array([...])
    etc.
"""

import numpy as np
from pathlib import Path
import sys

# Handle both module and script execution
try:
    from .dat_parser import parse_dat_file
except ImportError:
    from dat_parser import parse_dat_file


def _array_to_code(name: str, arr: np.ndarray) -> str:
    """
    Convert a numpy array to Python code string.
    
    Parameters
    ----------
    name : str
        Variable name
    arr : np.ndarray
        Array to convert
        
    Returns
    -------
    str
        Python code defining the array
    """
    if arr.size == 0:
        return f'{name} = np.array([])'
    
    # Format array contents nicely
    if arr.ndim == 1:
        # 1D array - one line if short, otherwise multiline
        if arr.size <= 10:
            arr_str = ', '.join(str(x) for x in arr)
            return f'{name} = np.array([{arr_str}])'
        else:
            lines = [f'{name} = np.array([']
            for i in range(0, len(arr), 10):
                chunk = arr[i:i+10]
                chunk_str = ', '.join(str(x) for x in chunk)
                lines.append(f'    {chunk_str},')
            lines.append('])')
            return '\n'.join(lines)
    else:
        # 2D array - format as rows
        lines = [f'{name} = np.array([']
        for row in arr:
            row_str = ', '.join(f'{x:g}' if isinstance(x, float) else str(x) for x in row)
            lines.append(f'    [{row_str}],')
        lines.append('])')
        return '\n'.join(lines)


def dat_to_python(dat_path: str, output_path: str = None) -> str:
    """
    Convert a .dat file to a Python file with numpy arrays.
    
    Parameters
    ----------
    dat_path : str
        Path to the .dat file
    output_path : str, optional
        Output .py file path. If None, uses same name as .dat
        
    Returns
    -------
    str
        Path to the generated .py file
    """
    dat_path = Path(dat_path)
    
    if output_path is None:
        output_path = dat_path.with_suffix('.py')
    else:
        output_path = Path(output_path)
    
    # Parse the .dat file
    data = parse_dat_file(str(dat_path))
    
    # Extract data from FLagSHyPData object
    geom = data.geometry
    fem = data.fem
    bc = data.boundary_conditions
    mat = data.materials
    loads = data.loads
    ctrl = data.control
    
    # Build the Python file content
    lines = [
        '"""',
        f'FLagSHyP data from: {dat_path.name}',
        f'Title: {data.title}',
        f'Element type: {fem.element_type}',
        f'Nodes: {geom.npoin}, Elements: {fem.nelem}, Materials: {mat.nmats}',
        '"""',
        '',
        'import numpy as np',
        '',
        '# ============================================================',
        '# Job metadata',
        '# ============================================================',
        f'TITLE = "{data.title}"',
        f'ELEMENT_TYPE = "{fem.element_type}"',
        f'N_NODES = {geom.npoin}',
        f'N_ELEMS = {fem.nelem}',
        f'N_DIMS = {geom.ndime}',
        f'N_NODES_ELEM = {fem.n_nodes_elem}',
        f'N_DOFS = {fem.n_dofs}',
        f'N_MATS = {mat.nmats}',
        '',
    ]
    
    # Node coordinates
    lines.append('# ============================================================')
    lines.append('# Node coordinates (n_dims x n_nodes)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('COORD', geom.x))
    lines.append('')
    
    # Element connectivity
    lines.append('# ============================================================')
    lines.append('# Element connectivity (n_nodes_elem x n_elems), 1-indexed')
    lines.append('# ============================================================')
    lines.append(_array_to_code('CONNECTIVITY', fem.connectivity))
    lines.append('')
    
    # DOFs per node
    lines.append('# ============================================================')
    lines.append('# DOFs per node')
    lines.append('# ============================================================')
    lines.append(_array_to_code('DOF_NODES', fem.dof_nodes))
    lines.append('')
    
    # Boundary codes
    lines.append('# ============================================================')
    lines.append('# Boundary condition codes (0=free, 1=fix x, 2=fix y, 3=fix xy, 4=fix z, 7=all)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('BOUNDARY_CODES', bc.icode))
    lines.append('')
    
    # Fixed and free DOFs
    lines.append('# ============================================================')
    lines.append('# Fixed DOF indices (1-indexed)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('FIXED_DOFS', bc.fixdof))
    lines.append('')
    
    lines.append('# ============================================================')
    lines.append('# Free DOF indices (1-indexed)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('FREE_DOFS', bc.freedof))
    lines.append('')
    
    # Prescribed displacements
    lines.append('# ============================================================')
    lines.append('# Prescribed displacements (n_dims x n_nodes)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('PRESCRIBED_DISP', bc.presc_displacement))
    lines.append('')
    
    # Material data
    lines.append('# ============================================================')
    lines.append('# Material number for each element (n_elems,)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('MAT_NUMBERS', mat.matno))
    lines.append('')
    
    lines.append('# ============================================================')
    lines.append('# Material types per material (n_mats,)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('MAT_TYPES', mat.matyp))
    lines.append('')
    
    lines.append('# ============================================================')
    lines.append('# Material properties (max_props x n_mats)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('MAT_PROPS', mat.props))
    lines.append('')
    
    # Load data
    lines.append('# ============================================================')
    lines.append('# Gravity vector (n_dims,)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('GRAVITY', loads.gravity))
    lines.append('')
    
    lines.append('# ============================================================')
    lines.append('# External point loads (n_dims x n_nodes)')
    lines.append('# ============================================================')
    lines.append(_array_to_code('EXTERNAL_LOAD', loads.nominal_external_load))
    lines.append('')
    
    # Pressure loads
    lines.append('# ============================================================')
    lines.append('# Pressure load data')
    lines.append('# ============================================================')
    lines.append(f'N_PRESSURE_LOADS = {loads.n_pressure_loads}')
    lines.append(_array_to_code('PRESSURE', loads.pressure))
    lines.append(_array_to_code('PRESSURE_ELEMENTS', loads.pressure_element))
    lines.append('')
    
    # Control parameters
    lines.append('# ============================================================')
    lines.append('# Solution control parameters')
    lines.append('# ============================================================')
    lines.append(f'NINCR = {ctrl.nincr}  # Number of load increments')
    lines.append(f'XLMAX = {ctrl.xlmax}  # Maximum load parameter')
    lines.append(f'DLAMB = {ctrl.dlamb}  # Load increment')
    lines.append(f'MITER = {ctrl.miter}  # Maximum iterations')
    lines.append(f'CNORM = {ctrl.cnorm}  # Convergence tolerance')
    lines.append(f'SEARC = {ctrl.searc}  # Line search parameter')
    lines.append(f'ARCLN = {ctrl.arcln}  # Arc-length parameter')
    lines.append('')
    
    # Write the file
    content = '\n'.join(lines)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(content)
    
    return str(output_path)


def export_all_to_python(job_folder: str, output_folder: str) -> list:
    """
    Export all .dat files in job_folder to Python files.
    
    Parameters
    ----------
    job_folder : str
        Path to folder containing job subdirectories with .dat files
    output_folder : str
        Path to output folder for .py files
        
    Returns
    -------
    list
        List of generated .py file paths
    """
    job_folder = Path(job_folder)
    output_folder = Path(output_folder)
    output_folder.mkdir(parents=True, exist_ok=True)
    
    generated = []
    
    for job_dir in sorted(job_folder.iterdir()):
        if not job_dir.is_dir():
            continue
            
        # Find .dat file
        dat_files = list(job_dir.glob('*.dat'))
        if not dat_files:
            continue
            
        dat_file = dat_files[0]
        output_py = output_folder / f'{job_dir.name}.py'
        
        try:
            result = dat_to_python(str(dat_file), str(output_py))
            generated.append(result)
            print(f'Exported: {job_dir.name}')
        except Exception as e:
            print(f'Error in {job_dir.name}: {e}')
    
    return generated


if __name__ == '__main__':
    import sys
    
    if len(sys.argv) > 1:
        # Convert single file
        dat_path = sys.argv[1]
        output_path = sys.argv[2] if len(sys.argv) > 2 else None
        result = dat_to_python(dat_path, output_path)
        print(f'Generated: {result}')
    else:
        # Export all job files
        script_dir = Path(__file__).parent.parent
        job_folder = script_dir.parent / 'job_folder'
        output_folder = script_dir / 'data' / 'python_export'
        
        print(f'Exporting all .dat files to Python...')
        print(f'Input: {job_folder}')
        print(f'Output: {output_folder}')
        print()
        
        generated = export_all_to_python(str(job_folder), str(output_folder))
        print(f'\nGenerated {len(generated)} Python files.')
