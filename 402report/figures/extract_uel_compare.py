"""
Pair the Cauchy-stress fields from modelABQ.odb (S on the built-in
C3D8) and modelUEL.odb (UVARM1..UVARM6 on the shadow C3D8 mesh,
mirroring the COMMON block Brick_stress that the user element fills
in elem_calc) on the bottom-face nodes.

Run with the Abaqus python interpreter from the abaqus_runs/ directory:
    abaqus python extract_uel_compare.py
"""

import os
from odbAccess import openOdb
from abaqusConstants import ELEMENT_NODAL

ROOT = r'C:\Users\lenovo\Desktop\402report'
RUNS = os.path.join(ROOT, 'abaqus_runs')
OUT  = os.path.join(ROOT, 'figures')

ABQ_ODB = os.path.join(RUNS, 'modelABQ.odb')
UEL_ODB = os.path.join(RUNS, 'modelUEL.odb')

TOL = 1.0e-6
COMPONENTS = ['11', '22', '33', '12', '13', '23']


def open_with_face(path):
    odb = openOdb(path, readOnly=True)
    inst = odb.rootAssembly.instances[
        list(odb.rootAssembly.instances.keys())[0]
    ]
    coords = {}
    for n in inst.nodes:
        x, y, z = n.coordinates
        coords[n.label] = (float(x), float(y), float(z))
    bottom = set(lab for lab, (x, y, z) in coords.items() if abs(z) < TOL)
    last_frame = odb.steps.values()[-1].frames[-1]
    return odb, inst, coords, bottom, last_frame


def gather_scalar(field, bottom):
    """Element-nodal-extrapolate a scalar field to its node averages."""
    sub = field.getSubset(position=ELEMENT_NODAL)
    nodal = {}
    for v in sub.values:
        nl = v.nodeLabel
        if nl in bottom:
            nodal.setdefault(nl, [0.0, 0])
            nodal[nl][0] += float(v.data)
            nodal[nl][1] += 1
    return {nid: s / c for nid, (s, c) in nodal.items() if c}


def gather_vector_component(field, bottom, comp_idx):
    sub = field.getSubset(position=ELEMENT_NODAL)
    nodal = {}
    for v in sub.values:
        nl = v.nodeLabel
        if nl in bottom:
            nodal.setdefault(nl, [0.0, 0])
            nodal[nl][0] += float(v.data[comp_idx])
            nodal[nl][1] += 1
    return {nid: s / c for nid, (s, c) in nodal.items() if c}


# --- ABQ run: vector S, six components -----------------------------------
print('extracting modelABQ.odb (S, integration-point stress) ...')
odb, inst, coords_abq, bot_abq, frame = open_with_face(ABQ_ODB)
S = frame.fieldOutputs['S']
abq = {ck: gather_vector_component(S, bot_abq, i)
       for i, ck in enumerate(COMPONENTS)}
elems_abq = [(e.label, list(e.connectivity)) for e in inst.elements]
odb.close()

# --- UEL run: six scalar UVARM fields ------------------------------------
print('extracting modelUEL.odb (UVARM, COMMON block Brick_stress) ...')
odb, inst, coords_uel, bot_uel, frame = open_with_face(UEL_ODB)
field_names = list(frame.fieldOutputs.keys())
print('  modelUEL fields:', field_names)
uel = {}
for i, ck in enumerate(COMPONENTS):
    key = 'UVARM{0}'.format(i + 1)
    if key in frame.fieldOutputs:
        uel[ck] = gather_scalar(frame.fieldOutputs[key], bot_uel)
    else:
        print('  missing', key)
        uel[ck] = {}
elems_uel = [(e.label, list(e.connectivity))
             for e in inst.elements
             if len(e.connectivity) >= 8 and e.label <= 3680]
print('  shadow C3D8 elements kept:', len(elems_uel))
odb.close()

# --- pair on common nodes ------------------------------------------------
common = sorted(bot_abq & bot_uel)
print('paired bottom-face nodes:', len(common))

paired_path = os.path.join(OUT, 'stress_pair.dat')
with open(paired_path, 'w') as f:
    f.write('x y')
    for ck in COMPONENTS:
        f.write(' s{0}_abq s{0}_uel d{0}'.format(ck))
    f.write('\n')
    for nid in common:
        x, y, _ = coords_abq[nid]
        row = ['{:.6f}'.format(x), '{:.6f}'.format(y)]
        for ck in COMPONENTS:
            a = abq[ck].get(nid, 0.0)
            u = uel[ck].get(nid, 0.0)
            row.extend(['{:.6e}'.format(a),
                        '{:.6e}'.format(u),
                        '{:.6e}'.format(u - a)])
        f.write(' '.join(row) + '\n')

print('component   max|abq|     max|uel|     max|uel-abq|   max rel %')
for ck in COMPONENTS:
    a = [abq[ck].get(n, 0.0) for n in common]
    u = [uel[ck].get(n, 0.0) for n in common]
    d = [uu - aa for uu, aa in zip(u, a)]
    ma = max(abs(v) for v in a) or 1.0
    mu = max(abs(v) for v in u)
    md = max(abs(v) for v in d)
    print('  S{0}   {1:12.4e} {2:12.4e} {3:12.4e}  {4:8.4f}'
          .format(ck, max(abs(v) for v in a), mu, md, 100.0 * md / ma))

# spot-check: print a handful of values
print('\nspot-check (first 6 paired nodes, S11):')
print('  nid     x         y          ABQ S11        UEL UVARM1     diff')
for nid in common[:6]:
    x, y, _ = coords_abq[nid]
    a = abq['11'].get(nid, 0.0)
    u = uel['11'].get(nid, 0.0)
    print('  {0:5d}  {1:7.3f}  {2:7.3f}   {3:13.4e}  {4:13.4e}  {5:13.4e}'
          .format(nid, x, y, a, u, u - a))


# --- write triangulated patch data (UEL S11 + diff) -----------------------
def emit_tri(path, nodal_field, conn, coords, bottom):
    with open(path, 'w') as f:
        f.write('x y v\n')
        for _, ns in conn:
            base = ns[:4]
            if not all(b in bottom and b in nodal_field for b in base):
                continue
            for tri in [(0, 1, 2), (0, 2, 3)]:
                for k in tri:
                    nid = base[k]
                    x, y, _ = coords[nid]
                    f.write('{:.6f} {:.6f} {:.6e}\n'
                            .format(x, y, nodal_field[nid]))


print('writing UEL S11 patch data ...')
emit_tri(os.path.join(OUT, 'uel_s11_tri.dat'),
         uel['11'], elems_uel, coords_uel, bot_uel)

print('writing diff S11 patch data ...')
diff11 = {nid: uel['11'].get(nid, 0.0) - abq['11'].get(nid, 0.0)
          for nid in common}
emit_tri(os.path.join(OUT, 'diff_s11_tri.dat'),
         diff11, elems_abq, coords_abq, bot_abq)

# also rewrite the ABQ S11 patch in the same triangulation for parity
print('writing ABQ S11 patch data (paired triangulation) ...')
emit_tri(os.path.join(OUT, 'abq_s11_tri_paired.dat'),
         abq['11'], elems_abq, coords_abq, bot_abq)

print('done.')
