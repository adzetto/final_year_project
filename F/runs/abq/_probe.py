from odbAccess import openOdb
odb = openOdb('abq.odb', readOnly=True)
print('steps:', list(odb.steps.keys()))
step = odb.steps[list(odb.steps.keys())[-1]]
print('frames:', len(step.frames))
names = [n for n in odb.rootAssembly.nodeSets.keys()]
print('assembly nodeSets:', names)
fix = None
for n in names:
    if n.upper().endswith('BC_FIX_FACE'):
        fix = odb.rootAssembly.nodeSets[n]
print('fix set found:', fix is not None)
fr = step.frames[-1]
rf = fr.fieldOutputs['RF'].getSubset(region=fix)
rx = sum(float(v.data[0]) for v in rf.values)
print('last-frame Rx =', rx, 'nvals =', len(rf.values))
odb.close()
