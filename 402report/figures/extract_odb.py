"""
Extract S11 (Cauchy stress, Abaqus convention: nominal/Cauchy depending on
geometric nonlinearity) at nodal positions on the bottom face (z = 0) at
the final increment of an Abaqus output database, plus the reaction-force
history on the loaded face.

Run with the Abaqus Python interpreter:
    abaqus python extract_odb.py <odb_file> <out_prefix>

Outputs:
    <out_prefix>_s11.dat       -- columns: x y s11   (one row per quad node)
    <out_prefix>_s11_quads.dat -- pgfplots patch-plot data: x y s11
                                  with one blank line between quads
    <out_prefix>_reaction.dat  -- columns: t ux Rx
"""

import sys
import os
from odbAccess import openOdb
from abaqusConstants import ELEMENT_NODAL

if len(sys.argv) < 3:
    print('usage: abaqus python extract_odb.py <odb> <out_prefix>')
    sys.exit(1)

odb_path = sys.argv[1]
prefix   = sys.argv[2]

odb = openOdb(odb_path, readOnly=True)
inst = odb.rootAssembly.instances[odb.rootAssembly.instances.keys()[0]]
step = odb.steps[odb.steps.keys()[-1]]
last_frame = step.frames[-1]
TOL = 1.0e-6

# Map node label -> (x, y, z) reference coordinates
node_coords = {}
for n in inst.nodes:
    x, y, z = n.coordinates
    node_coords[n.label] = (float(x), float(y), float(z))

# Identify nodes on the bottom face (z = 0)
bottom_nodes = set(lab for lab, (x, y, z) in node_coords.items() if abs(z) < TOL)

# Gather extrapolated nodal stress S11 from the element-stress field
sf = last_frame.fieldOutputs['S']
nodal_s11 = {}
counts = {}
# Element-nodal extrapolation: getSubset(position=ELEMENT_NODAL)
sub = sf.getSubset(position=ELEMENT_NODAL)
for v in sub.values:
    nl = v.nodeLabel
    if nl in bottom_nodes:
        nodal_s11.setdefault(nl, 0.0)
        counts.setdefault(nl, 0)
        nodal_s11[nl] += float(v.data[0])  # S11
        counts[nl]    += 1
for nl in nodal_s11:
    nodal_s11[nl] /= counts[nl]

# Write per-node table (x y s11) for nodes at z = 0
with open(prefix + '_s11.dat', 'w') as f:
    f.write('x  y  s11\n')
    for nl, val in sorted(nodal_s11.items()):
        x, y, z = node_coords[nl]
        f.write('{:.6f}  {:.6f}  {:.6e}\n'.format(x, y, val))

# Write quad-patch data for pgfplots: 4 corner rows then a blank line per element
elements = inst.elements
with open(prefix + '_s11_quads.dat', 'w') as f:
    f.write('x  y  s11\n')
    for e in elements:
        ns = e.connectivity
        if len(ns) < 8:
            continue
        base = ns[:4]
        if not all(nl in bottom_nodes and nl in nodal_s11 for nl in base):
            continue
        for nl in base:
            x, y, z = node_coords[nl]
            f.write('{:.6f}  {:.6f}  {:.6e}\n'.format(x, y, nodal_s11[nl]))
        f.write('\n')

# Reaction-force history: sum RF1 over the BC_FIX_FACE node set across frames
fix_set = None
for setname in odb.rootAssembly.nodeSets.keys():
    if setname.upper().endswith('BC_FIX_FACE') or setname.upper() == 'BC_FIX_FACE':
        fix_set = odb.rootAssembly.nodeSets[setname]
        break
if fix_set is None:
    # Try instance-scoped
    for setname in inst.nodeSets.keys():
        if setname.upper().endswith('BC_FIX_FACE'):
            fix_set = inst.nodeSets[setname]
            break

with open(prefix + '_reaction.dat', 'w') as f:
    f.write('t  ux  Rx\n')
    for frame in step.frames:
        t = float(frame.frameValue)
        rf = frame.fieldOutputs['RF']
        if fix_set is not None:
            rf = rf.getSubset(region=fix_set)
        rx = 0.0
        for v in rf.values:
            rx += float(v.data[0])
        f.write('{:.6f}  {:.6f}  {:.6e}\n'.format(t, 2.0 * t, rx))

print('extracted',
      len(nodal_s11), 'bottom-face nodes;',
      'wrote', prefix + '_s11.dat,', prefix + '_s11_quads.dat,',
      prefix + '_reaction.dat')
odb.close()
