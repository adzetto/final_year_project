"""
Extract the reaction-force history on the clamped face from four Abaqus
output databases (built-in C3D8 reference plus the user element with
material identifiers 1, 2, 3) and merge them into one pgfplots table.

Run with the Abaqus Python interpreter:
    abaqus python extract_reaction_matid.py <abq.odb> <m1.odb> <m2.odb> <m3.odb> <out.dat>

The reaction R_x is the negated sum of RF1 over the node set
BC_FIX_FACE at every frame of the last step, i.e. the total force the
block transmits to its support (positive in tension).  With the
prescribed ramp u_x = 2 t the frames of the four runs share the same
time points, so the histories are merged row by row.

Output columns:
    t  ux  R_abq  R_m1  R_m2  R_m3  d1  d2  d3
where d_i = 100 (R_mi - R_abq) / R_abq  (zero row at t = 0).
"""

import sys
from odbAccess import openOdb


def reaction_history(odb_path):
    """Return list of (t, Rx) for every frame of the last step."""
    odb = openOdb(odb_path, readOnly=True)
    step = odb.steps[list(odb.steps.keys())[-1]]

    fix_set = None
    for name in odb.rootAssembly.nodeSets.keys():
        if name.upper().endswith('BC_FIX_FACE'):
            fix_set = odb.rootAssembly.nodeSets[name]
            break
    if fix_set is None:
        raise RuntimeError('BC_FIX_FACE node set not found in ' + odb_path)

    hist = []
    for frame in step.frames:
        rf = frame.fieldOutputs['RF'].getSubset(region=fix_set)
        rx = 0.0
        for v in rf.values:
            rx += float(v.data[0])
        hist.append((float(frame.frameValue), -rx))
    odb.close()
    return hist


if len(sys.argv) < 6:
    print('usage: abaqus python extract_reaction_matid.py '
          '<abq.odb> <m1.odb> <m2.odb> <m3.odb> <out.dat>')
    sys.exit(1)

paths = sys.argv[1:5]
out = sys.argv[5]

histories = [reaction_history(p) for p in paths]
n = min(len(h) for h in histories)
print('frames per odb:', [len(h) for h in histories], '-> using', n)

with open(out, 'w') as f:
    f.write('t  ux  R_abq  R_m1  R_m2  R_m3  d1  d2  d3\n')
    for i in range(n):
        t = histories[0][i][0]
        for h in histories[1:]:
            if abs(h[i][0] - t) > 1.0e-8:
                raise RuntimeError('frame times differ at row %d' % i)
        r = [h[i][1] for h in histories]
        if abs(r[0]) > 1.0e-9:
            d = [100.0 * (ri - r[0]) / r[0] for ri in r[1:]]
        else:
            d = [0.0, 0.0, 0.0]
        f.write('{:.6f}  {:.6f}  {:.6e}  {:.6e}  {:.6e}  {:.6e}'
                '  {:.4e}  {:.4e}  {:.4e}\n'
                .format(t, 2.0 * t, r[0], r[1], r[2], r[3],
                        d[0], d[1], d[2]))

print('wrote', out)
