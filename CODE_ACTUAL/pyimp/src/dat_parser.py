"""
FLagSHyP .dat file parser - Reads FEM input files and exports as numpy arrays.

This module parses the .dat input files used by the FLagSHyP MATLAB code and
converts them to Python data structures with numpy arrays.

File Format Structure:
1. Title (string)
2. Element type (truss2, quad4, tria3, tria6, tetr4, tetr10, hexa8)
3. Number of nodes
4. Node data: node_id, boundary_code, x, y [, z]
5. Number of elements  
6. Element data: elem_id, material_id, node1, node2, ...
7. Number of materials
8. Material data: material_id, material_type, properties...
9. Load data: n_point_loads, n_prescribed_displacements, n_pressure_loads, gravity
10. Point loads: node_id, fx, fy [, fz]
11. Prescribed displacements: node_id, dof, value
12. Pressure loads: elem_id, face_nodes..., pressure
13. Control parameters
"""

import numpy as np
from dataclasses import dataclass, field
from typing import Optional, List, Dict, Any, Tuple
from pathlib import Path
import re


# Element type configurations
ELEMENT_CONFIG = {
    'truss2': {'ndime': 3, 'n_nodes_elem': 2, 'n_face_nodes': 0},
    'tria3': {'ndime': 2, 'n_nodes_elem': 3, 'n_face_nodes': 2},
    'tria6': {'ndime': 2, 'n_nodes_elem': 6, 'n_face_nodes': 3},
    'quad4': {'ndime': 2, 'n_nodes_elem': 4, 'n_face_nodes': 2},
    'tetr4': {'ndime': 3, 'n_nodes_elem': 4, 'n_face_nodes': 3},
    'tetr10': {'ndime': 3, 'n_nodes_elem': 10, 'n_face_nodes': 6},
    'hexa8': {'ndime': 3, 'n_nodes_elem': 8, 'n_face_nodes': 4},
}

# Material type property counts
MATERIAL_PROPERTIES = {
    1: 3,   # Neo-Hookean
    2: 6,   # Elasto-plastic
    3: 3,   # Standard 
    4: 4,   # 4 property material
    5: 3,   # Nearly incompressible
    6: 3,   # Standard
    7: 3,   # Nearly incompressible
    17: 5,  # Special nearly incompressible
}


@dataclass
class GeometryData:
    """Geometry/mesh data container."""
    ndime: int                          # Number of spatial dimensions
    npoin: int                          # Number of nodes
    x: np.ndarray                       # Nodal coordinates (ndime x npoin)
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'ndime': self.ndime,
            'npoin': self.npoin,
            'coordinates': self.x,
        }


@dataclass
class FEMData:
    """Finite element mesh data container."""
    element_type: str                   # Element type string
    n_nodes_elem: int                   # Nodes per element
    n_face_nodes_elem: int              # Nodes per face
    nelem: int                          # Number of elements
    connectivity: np.ndarray            # Element connectivity (n_nodes_elem x nelem)
    n_dofs: int                         # Total degrees of freedom
    dof_nodes: np.ndarray               # DOF numbering for nodes
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'element_type': self.element_type,
            'n_nodes_elem': self.n_nodes_elem,
            'n_face_nodes_elem': self.n_face_nodes_elem,
            'nelem': self.nelem,
            'connectivity': self.connectivity,
            'n_dofs': self.n_dofs,
            'dof_nodes': self.dof_nodes,
        }


@dataclass
class BoundaryConditions:
    """Boundary conditions data container."""
    icode: np.ndarray                   # Boundary codes per node
    fixdof: np.ndarray                  # Fixed DOF indices (1-based)
    freedof: np.ndarray                 # Free DOF indices (1-based)
    presc_displacement: np.ndarray      # Prescribed displacement values
    n_prescribed_displacements: int     # Number of prescribed displacements
    dof_prescribed: np.ndarray          # DOFs with prescribed values
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'boundary_codes': self.icode,
            'fixed_dofs': self.fixdof,
            'free_dofs': self.freedof,
            'prescribed_displacement': self.presc_displacement,
            'n_prescribed_displacements': self.n_prescribed_displacements,
            'dof_prescribed': self.dof_prescribed,
        }


@dataclass
class MaterialData:
    """Material properties data container."""
    nmats: int                          # Number of materials
    matno: np.ndarray                   # Material number per element
    matyp: np.ndarray                   # Material type per material
    props: np.ndarray                   # Material properties (6 x nmats)
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'nmats': self.nmats,
            'material_numbers': self.matno,
            'material_types': self.matyp,
            'properties': self.props,
        }


@dataclass
class LoadData:
    """Load data container."""
    n_point_loads: int                  # Number of point loads
    n_pressure_loads: int               # Number of pressure loads
    gravity: np.ndarray                 # Gravity vector
    pressure: np.ndarray                # Pressure values
    pressure_element: np.ndarray        # Elements with pressure
    connectivity_faces: np.ndarray      # Face connectivity for pressure
    nominal_external_load: np.ndarray   # External load vector
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'n_point_loads': self.n_point_loads,
            'n_pressure_loads': self.n_pressure_loads,
            'gravity': self.gravity,
            'pressure': self.pressure,
            'pressure_elements': self.pressure_element,
            'face_connectivity': self.connectivity_faces,
            'nominal_external_load': self.nominal_external_load,
        }


@dataclass
class ControlParameters:
    """Solution control parameters container."""
    nincr: int                          # Number of load increments
    xlmax: float                        # Maximum load parameter
    dlamb: float                        # Load increment
    miter: int                          # Maximum iterations
    cnorm: float                        # Convergence tolerance
    searc: float                        # Line search parameter
    arcln: float                        # Arc-length parameter
    incout: int                         # Output increment
    itarget: int                        # Target iterations
    nwant: int                          # Output node
    iwant: int                          # Output DOF
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'n_increments': self.nincr,
            'max_load': self.xlmax,
            'load_increment': self.dlamb,
            'max_iterations': self.miter,
            'convergence_tolerance': self.cnorm,
            'line_search': self.searc,
            'arc_length': self.arcln,
            'output_increment': self.incout,
            'target_iterations': self.itarget,
            'output_node': self.nwant,
            'output_dof': self.iwant,
        }


@dataclass
class FLagSHyPData:
    """Complete FLagSHyP input data container."""
    title: str
    geometry: GeometryData
    fem: FEMData
    boundary_conditions: BoundaryConditions
    materials: MaterialData
    loads: LoadData
    control: ControlParameters
    
    def to_dict(self) -> Dict[str, Any]:
        """Convert all data to a dictionary with numpy arrays."""
        return {
            'title': self.title,
            'geometry': self.geometry.to_dict(),
            'fem': self.fem.to_dict(),
            'boundary_conditions': self.boundary_conditions.to_dict(),
            'materials': self.materials.to_dict(),
            'loads': self.loads.to_dict(),
            'control': self.control.to_dict(),
        }
    
    def save_npz(self, filepath: str):
        """Save all data to a compressed numpy file."""
        data = {}
        # Flatten nested structure for npz
        data['title'] = self.title
        
        # Geometry
        data['geom_ndime'] = self.geometry.ndime
        data['geom_npoin'] = self.geometry.npoin
        data['geom_coordinates'] = self.geometry.x
        
        # FEM
        data['fem_element_type'] = self.fem.element_type
        data['fem_n_nodes_elem'] = self.fem.n_nodes_elem
        data['fem_n_face_nodes_elem'] = self.fem.n_face_nodes_elem
        data['fem_nelem'] = self.fem.nelem
        data['fem_connectivity'] = self.fem.connectivity
        data['fem_n_dofs'] = self.fem.n_dofs
        data['fem_dof_nodes'] = self.fem.dof_nodes
        
        # Boundary conditions
        data['bc_icode'] = self.boundary_conditions.icode
        data['bc_fixdof'] = self.boundary_conditions.fixdof
        data['bc_freedof'] = self.boundary_conditions.freedof
        data['bc_presc_displacement'] = self.boundary_conditions.presc_displacement
        data['bc_n_prescribed'] = self.boundary_conditions.n_prescribed_displacements
        data['bc_dof_prescribed'] = self.boundary_conditions.dof_prescribed
        
        # Materials
        data['mat_nmats'] = self.materials.nmats
        data['mat_matno'] = self.materials.matno
        data['mat_matyp'] = self.materials.matyp
        data['mat_props'] = self.materials.props
        
        # Loads
        data['load_n_point_loads'] = self.loads.n_point_loads
        data['load_n_pressure_loads'] = self.loads.n_pressure_loads
        data['load_gravity'] = self.loads.gravity
        data['load_pressure'] = self.loads.pressure
        data['load_pressure_element'] = self.loads.pressure_element
        data['load_connectivity_faces'] = self.loads.connectivity_faces
        data['load_nominal_external'] = self.loads.nominal_external_load
        
        # Control
        data['ctrl_nincr'] = self.control.nincr
        data['ctrl_xlmax'] = self.control.xlmax
        data['ctrl_dlamb'] = self.control.dlamb
        data['ctrl_miter'] = self.control.miter
        data['ctrl_cnorm'] = self.control.cnorm
        data['ctrl_searc'] = self.control.searc
        data['ctrl_arcln'] = self.control.arcln
        data['ctrl_incout'] = self.control.incout
        data['ctrl_itarget'] = self.control.itarget
        data['ctrl_nwant'] = self.control.nwant
        data['ctrl_iwant'] = self.control.iwant
        
        np.savez_compressed(filepath, **data)
    
    @classmethod
    def load_npz(cls, filepath: str) -> 'FLagSHyPData':
        """Load data from a compressed numpy file."""
        data = np.load(filepath, allow_pickle=True)
        
        geometry = GeometryData(
            ndime=int(data['geom_ndime']),
            npoin=int(data['geom_npoin']),
            x=data['geom_coordinates'],
        )
        
        fem = FEMData(
            element_type=str(data['fem_element_type']),
            n_nodes_elem=int(data['fem_n_nodes_elem']),
            n_face_nodes_elem=int(data['fem_n_face_nodes_elem']),
            nelem=int(data['fem_nelem']),
            connectivity=data['fem_connectivity'],
            n_dofs=int(data['fem_n_dofs']),
            dof_nodes=data['fem_dof_nodes'],
        )
        
        bc = BoundaryConditions(
            icode=data['bc_icode'],
            fixdof=data['bc_fixdof'],
            freedof=data['bc_freedof'],
            presc_displacement=data['bc_presc_displacement'],
            n_prescribed_displacements=int(data['bc_n_prescribed']),
            dof_prescribed=data['bc_dof_prescribed'],
        )
        
        materials = MaterialData(
            nmats=int(data['mat_nmats']),
            matno=data['mat_matno'],
            matyp=data['mat_matyp'],
            props=data['mat_props'],
        )
        
        loads = LoadData(
            n_point_loads=int(data['load_n_point_loads']),
            n_pressure_loads=int(data['load_n_pressure_loads']),
            gravity=data['load_gravity'],
            pressure=data['load_pressure'],
            pressure_element=data['load_pressure_element'],
            connectivity_faces=data['load_connectivity_faces'],
            nominal_external_load=data['load_nominal_external'],
        )
        
        control = ControlParameters(
            nincr=int(data['ctrl_nincr']),
            xlmax=float(data['ctrl_xlmax']),
            dlamb=float(data['ctrl_dlamb']),
            miter=int(data['ctrl_miter']),
            cnorm=float(data['ctrl_cnorm']),
            searc=float(data['ctrl_searc']),
            arcln=float(data['ctrl_arcln']),
            incout=int(data['ctrl_incout']),
            itarget=int(data['ctrl_itarget']),
            nwant=int(data['ctrl_nwant']),
            iwant=int(data['ctrl_iwant']),
        )
        
        return cls(
            title=str(data['title']),
            geometry=geometry,
            fem=fem,
            boundary_conditions=bc,
            materials=materials,
            loads=loads,
            control=control,
        )


class DatFileTokenizer:
    """Tokenizer for .dat files - handles whitespace-separated values."""
    
    def __init__(self, content: str):
        # Remove comments and split into tokens
        lines = content.split('\n')
        self.tokens = []
        self.line_indices = []  # Track which line each token came from
        
        for line_num, line in enumerate(lines):
            # Remove inline comments (if any)
            line = line.strip()
            if not line:
                continue
            # Split line into tokens
            parts = line.split()
            for part in parts:
                self.tokens.append(part)
                self.line_indices.append(line_num)
        
        self.pos = 0
        self.lines = lines
    
    def read_line(self) -> str:
        """Read a complete line (for title and element type)."""
        if self.pos >= len(self.tokens):
            return ""
        
        # Get the line number of current token
        line_num = self.line_indices[self.pos]
        result = self.lines[line_num].strip()
        
        # Advance past all tokens on this line
        while self.pos < len(self.tokens) and self.line_indices[self.pos] == line_num:
            self.pos += 1
        
        return result
    
    def read_int(self) -> int:
        """Read next token as integer."""
        if self.pos >= len(self.tokens):
            raise ValueError("Unexpected end of file while reading integer")
        token = self.tokens[self.pos]
        self.pos += 1
        return int(float(token))  # Handle scientific notation
    
    def read_float(self) -> float:
        """Read next token as float."""
        if self.pos >= len(self.tokens):
            raise ValueError("Unexpected end of file while reading float")
        token = self.tokens[self.pos]
        self.pos += 1
        return float(token)
    
    def read_floats(self, n: int) -> List[float]:
        """Read n floats."""
        return [self.read_float() for _ in range(n)]
    
    def read_ints(self, n: int) -> List[int]:
        """Read n integers."""
        return [self.read_int() for _ in range(n)]
    
    def peek(self) -> Optional[str]:
        """Peek at next token without consuming it."""
        if self.pos >= len(self.tokens):
            return None
        return self.tokens[self.pos]
    
    def has_more(self) -> bool:
        """Check if more tokens are available."""
        return self.pos < len(self.tokens)


def decode_boundary_code(code: int, ndime: int) -> List[int]:
    """
    Decode boundary condition code to list of constrained DOFs.
    
    For 2D (ndime=2):
        0: free, 1: x fixed, 2: y fixed, 3: x,y fixed
    For 3D (ndime=3):
        0: free, 1: x fixed, 2: y fixed, 3: x,y fixed,
        4: z fixed, 5: x,z fixed, 6: y,z fixed, 7: x,y,z fixed
    """
    constrained = []
    if ndime == 2:
        if code & 1:
            constrained.append(1)
        if code & 2:
            constrained.append(2)
    elif ndime == 3:
        if code & 1:
            constrained.append(1)
        if code & 2:
            constrained.append(2)
        if code & 4:
            constrained.append(3)
    return constrained


def find_fixed_free_dofs(icode: np.ndarray, ndime: int, npoin: int) -> Tuple[np.ndarray, np.ndarray]:
    """
    Find fixed and free DOFs from boundary codes.
    
    Returns 1-based DOF indices matching MATLAB convention.
    """
    fixed_dofs = []
    
    for node in range(npoin):
        code = int(icode[node])
        constrained_local = decode_boundary_code(code, ndime)
        for local_dof in constrained_local:
            global_dof = node * ndime + local_dof  # 1-based
            fixed_dofs.append(global_dof)
    
    all_dofs = set(range(1, npoin * ndime + 1))
    fixed_set = set(fixed_dofs)
    free_dofs = sorted(all_dofs - fixed_set)
    
    return np.array(sorted(fixed_dofs), dtype=np.int32), np.array(free_dofs, dtype=np.int32)


def parse_dat_file(filepath: str) -> FLagSHyPData:
    """
    Parse a FLagSHyP .dat input file.
    
    Args:
        filepath: Path to the .dat file
        
    Returns:
        FLagSHyPData object containing all parsed data
    """
    with open(filepath, 'r') as f:
        content = f.read()
    
    tokenizer = DatFileTokenizer(content)
    
    # 1. Read title
    title = tokenizer.read_line()
    
    # 2. Read element type
    element_type = tokenizer.read_line().lower()
    
    if element_type not in ELEMENT_CONFIG:
        raise ValueError(f"Unknown element type: {element_type}")
    
    config = ELEMENT_CONFIG[element_type]
    ndime = config['ndime']
    n_nodes_elem = config['n_nodes_elem']
    n_face_nodes = config['n_face_nodes']
    
    # 3. Read number of nodes
    npoin = tokenizer.read_int()
    
    # 4. Read node data: node_id, boundary_code, x, y [, z]
    x = np.zeros((ndime, npoin))
    icode = np.zeros(npoin, dtype=np.int32)
    
    for _ in range(npoin):
        node_id = tokenizer.read_int() - 1  # Convert to 0-based
        icode[node_id] = tokenizer.read_int()
        for d in range(ndime):
            x[d, node_id] = tokenizer.read_float()
    
    # Create DOF numbering (1-based, matching MATLAB)
    n_dofs = npoin * ndime
    dof_nodes = np.arange(1, n_dofs + 1).reshape(ndime, npoin, order='F')
    
    # 5. Read number of elements
    nelem = tokenizer.read_int()
    
    # 6. Read element data: elem_id, material_id, node1, node2, ...
    connectivity = np.zeros((n_nodes_elem, nelem), dtype=np.int32)
    matno = np.zeros(nelem, dtype=np.int32)
    
    for _ in range(nelem):
        elem_id = tokenizer.read_int() - 1  # Convert to 0-based
        matno[elem_id] = tokenizer.read_int()
        for n in range(n_nodes_elem):
            connectivity[n, elem_id] = tokenizer.read_int()
    
    # 7. Read number of materials
    nmats = tokenizer.read_int()
    
    # 8. Read material properties
    props = np.zeros((6, nmats))
    matyp = np.zeros(nmats, dtype=np.int32)
    
    for _ in range(nmats):
        mat_id = tokenizer.read_int() - 1  # Convert to 0-based
        matyp[mat_id] = tokenizer.read_int()
        
        # Determine number of properties based on material type
        n_props = MATERIAL_PROPERTIES.get(matyp[mat_id], 3)
        
        for p in range(n_props):
            props[p, mat_id] = tokenizer.read_float()
        
        # Special handling for matyp 17
        if matyp[mat_id] == 17:
            mu = props[1, mat_id]
            lam = props[2, mat_id]
            kappa = lam + 2/3 * mu
            props[3, mat_id] = kappa
    
    # 9. Read load counts and gravity
    n_point_loads = tokenizer.read_int()
    n_prescribed_displacements = tokenizer.read_int()
    n_pressure_loads = tokenizer.read_int()
    gravity = np.array(tokenizer.read_floats(ndime))
    
    # Initialize load arrays
    nominal_external_load = np.zeros(n_dofs)
    presc_displacement = np.zeros(n_dofs)
    dof_prescribed = np.array([], dtype=np.int32)
    
    # 10. Read point loads: node_id, fx, fy [, fz]
    for _ in range(n_point_loads):
        node_id = tokenizer.read_int()  # 1-based
        forces = tokenizer.read_floats(ndime)
        for d in range(ndime):
            global_dof = (node_id - 1) * ndime + d  # 0-based for array
            nominal_external_load[global_dof] = forces[d]
    
    # 11. Read prescribed displacements: node_id, local_dof, value
    dof_prescribed_list = []
    for _ in range(n_prescribed_displacements):
        node_id = tokenizer.read_int()  # 1-based
        local_dof = tokenizer.read_int()  # 1-based
        value = tokenizer.read_float()
        global_dof = (node_id - 1) * ndime + local_dof - 1  # 0-based for array
        presc_displacement[global_dof] = value
        dof_prescribed_list.append(global_dof + 1)  # Store as 1-based
    
    dof_prescribed = np.array(dof_prescribed_list, dtype=np.int32)
    
    # 12. Read pressure loads
    pressure = np.zeros(max(n_pressure_loads, 1))
    pressure_element = np.zeros(max(n_pressure_loads, 1), dtype=np.int32)
    connectivity_faces = np.zeros((n_face_nodes, max(n_pressure_loads, 1)), dtype=np.int32)
    
    for i in range(n_pressure_loads):
        pressure_element[i] = tokenizer.read_int()
        for fn in range(n_face_nodes):
            connectivity_faces[fn, i] = tokenizer.read_int()
        pressure[i] = tokenizer.read_float()
    
    # Find fixed and free DOFs
    fixdof, freedof = find_fixed_free_dofs(icode, ndime, npoin)
    
    # 13. Read control parameters
    nincr = tokenizer.read_int()
    xlmax = tokenizer.read_float()
    dlamb = tokenizer.read_float()
    miter = tokenizer.read_int()
    cnorm = tokenizer.read_float()
    searc = tokenizer.read_float()
    arcln = tokenizer.read_float()
    incout = tokenizer.read_int()
    itarget = tokenizer.read_int()
    nwant = tokenizer.read_int()
    iwant = tokenizer.read_int()
    
    # Create data objects
    geometry = GeometryData(ndime=ndime, npoin=npoin, x=x)
    
    fem = FEMData(
        element_type=element_type,
        n_nodes_elem=n_nodes_elem,
        n_face_nodes_elem=n_face_nodes,
        nelem=nelem,
        connectivity=connectivity,
        n_dofs=n_dofs,
        dof_nodes=dof_nodes,
    )
    
    bc = BoundaryConditions(
        icode=icode,
        fixdof=fixdof,
        freedof=freedof,
        presc_displacement=presc_displacement,
        n_prescribed_displacements=n_prescribed_displacements,
        dof_prescribed=dof_prescribed,
    )
    
    materials = MaterialData(
        nmats=nmats,
        matno=matno,
        matyp=matyp,
        props=props,
    )
    
    loads = LoadData(
        n_point_loads=n_point_loads,
        n_pressure_loads=n_pressure_loads,
        gravity=gravity,
        pressure=pressure,
        pressure_element=pressure_element,
        connectivity_faces=connectivity_faces,
        nominal_external_load=nominal_external_load,
    )
    
    control = ControlParameters(
        nincr=nincr,
        xlmax=xlmax,
        dlamb=dlamb,
        miter=miter,
        cnorm=cnorm,
        searc=searc,
        arcln=arcln,
        incout=incout,
        itarget=itarget,
        nwant=nwant,
        iwant=iwant,
    )
    
    return FLagSHyPData(
        title=title,
        geometry=geometry,
        fem=fem,
        boundary_conditions=bc,
        materials=materials,
        loads=loads,
        control=control,
    )


def parse_all_dat_files(job_folder: str) -> Dict[str, FLagSHyPData]:
    """
    Parse all .dat files in a job folder.
    
    Args:
        job_folder: Path to the job folder containing .dat files
        
    Returns:
        Dictionary mapping job names to FLagSHyPData objects
    """
    job_path = Path(job_folder)
    results = {}
    
    for dat_file in job_path.rglob('*.dat'):
        job_name = dat_file.stem
        try:
            data = parse_dat_file(str(dat_file))
            results[job_name] = data
            print(f"Successfully parsed: {job_name}")
        except Exception as e:
            print(f"Failed to parse {job_name}: {e}")
    
    return results


def export_to_numpy(data: FLagSHyPData, output_dir: str, prefix: str = ""):
    """
    Export parsed data to individual numpy files.
    
    Args:
        data: FLagSHyPData object
        output_dir: Output directory path
        prefix: Optional prefix for output files
    """
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    if prefix:
        prefix = f"{prefix}_"
    
    # Geometry
    np.save(output_path / f"{prefix}coordinates.npy", data.geometry.x)
    
    # FEM
    np.save(output_path / f"{prefix}connectivity.npy", data.fem.connectivity)
    np.save(output_path / f"{prefix}dof_nodes.npy", data.fem.dof_nodes)
    
    # Boundary conditions
    np.save(output_path / f"{prefix}boundary_codes.npy", data.boundary_conditions.icode)
    np.save(output_path / f"{prefix}fixed_dofs.npy", data.boundary_conditions.fixdof)
    np.save(output_path / f"{prefix}free_dofs.npy", data.boundary_conditions.freedof)
    np.save(output_path / f"{prefix}prescribed_displacement.npy", 
            data.boundary_conditions.presc_displacement)
    
    # Materials
    np.save(output_path / f"{prefix}material_numbers.npy", data.materials.matno)
    np.save(output_path / f"{prefix}material_types.npy", data.materials.matyp)
    np.save(output_path / f"{prefix}material_properties.npy", data.materials.props)
    
    # Loads
    np.save(output_path / f"{prefix}gravity.npy", data.loads.gravity)
    np.save(output_path / f"{prefix}external_load.npy", data.loads.nominal_external_load)
    np.save(output_path / f"{prefix}pressure.npy", data.loads.pressure)
    
    # Save all in one compressed file
    data.save_npz(str(output_path / f"{prefix}all_data.npz"))
    
    print(f"Exported data to {output_dir}")


# Convenience functions for quick access
def get_nodes(data: FLagSHyPData) -> np.ndarray:
    """Get nodal coordinates as (npoin, ndime) array."""
    return data.geometry.x.T


def get_elements(data: FLagSHyPData) -> np.ndarray:
    """Get element connectivity as (nelem, n_nodes_elem) array."""
    return data.fem.connectivity.T


def get_fixed_nodes(data: FLagSHyPData) -> np.ndarray:
    """Get indices of fully fixed nodes."""
    ndime = data.geometry.ndime
    full_fix_code = (1 << ndime) - 1  # All DOFs fixed
    return np.where(data.boundary_conditions.icode == full_fix_code)[0]


def summary(data: FLagSHyPData) -> str:
    """Generate a summary string of the parsed data."""
    lines = [
        f"Title: {data.title}",
        f"Element type: {data.fem.element_type}",
        f"Dimensions: {data.geometry.ndime}D",
        f"Nodes: {data.geometry.npoin}",
        f"Elements: {data.fem.nelem}",
        f"DOFs: {data.fem.n_dofs}",
        f"Fixed DOFs: {len(data.boundary_conditions.fixdof)}",
        f"Free DOFs: {len(data.boundary_conditions.freedof)}",
        f"Materials: {data.materials.nmats}",
        f"Point loads: {data.loads.n_point_loads}",
        f"Pressure loads: {data.loads.n_pressure_loads}",
        f"Load increments: {data.control.nincr}",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python dat_parser.py <dat_file_or_folder> [output_dir]")
        sys.exit(1)
    
    input_path = sys.argv[1]
    output_dir = sys.argv[2] if len(sys.argv) > 2 else "./parsed_data"
    
    path = Path(input_path)
    
    if path.is_file():
        # Parse single file
        data = parse_dat_file(str(path))
        print(summary(data))
        print()
        export_to_numpy(data, output_dir, path.stem)
    elif path.is_dir():
        # Parse all files in directory
        results = parse_all_dat_files(str(path))
        for name, data in results.items():
            print(f"\n=== {name} ===")
            print(summary(data))
            export_to_numpy(data, output_dir, name)
    else:
        print(f"Path not found: {input_path}")
        sys.exit(1)
