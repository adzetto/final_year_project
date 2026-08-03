"""
Pair the Cauchy stresses at the integration points of the same
physical element between modelABQ.odb (S, vector field on the
built-in C3D8) and modelUEL.odb (UVARM1..UVARM6 on the shadow
C3D8 mesh, mirroring the COMMON block Brick_stress).

INTEGRATION_POINT data avoid the element-nodal extrapolation, so
this is the most direct check of the COMMON block storage path.

Output:
    figures/ip_pair.dat    -- one line per (eid, ipt):
                              ip_idx s11_abq s11_uel d11 ...
    component-wise summary on stdout.
"""

import os
from odbAccess import openOdb
from abaqusConstants import INTEGRATION_POINT

ROOT = r'C:\Users\lenovo\Desktop\402report'
RUNS = os.path.join(ROOT, 'abaqus_runs')
OUT  = os.path.join(ROOT, 'figures')

ABQ_ODB = os.path.join(RUNS, 'modelABQ.odb')
UEL_ODB = os.path.join(RUNS, 'modelUEL.odb')

COMPONENTS = ['11', '22', '33', '12', '13', '23']

# --- ABQ S vector at integration points ----------------------------------
print('extracting modelABQ.odb (S, integration-point) ...')
odb = openOdb(ABQ_ODB, readOnly=True)
last = odb.steps.values()[-1].frames[-1]
S = last.fieldOutputs['S'].getSubset(position=INTEGRATION_POINT)

# build dict: (eid, ipt) -> (s11..s23)
abq_ip = {}
for v in S.values:
    eid = v.elementLabel
    ipt = v.integrationPoint
    abq_ip[(eid, ipt)] = tuple(float(c) for c in v.data)
odb.close()
print('  ABQ IP samples:', len(abq_ip))

# --- UEL UVARM scalar fields at integration points -----------------------
print('extracting modelUEL.odb (UVARM, integration-point) ...')
odb = openOdb(UEL_ODB, readOnly=True)
last = odb.steps.values()[-1].frames[-1]
uel_ip = {}
for i, ck in enumerate(COMPONENTS):
    key = 'UVARM{0}'.format(i + 1)
    fld = last.fieldOutputs[key].getSubset(position=INTEGRATION_POINT)
    for v in fld.values:
        eid = v.elementLabel
        if eid > 3680:
            continue  # only shadow elements
        ipt = v.integrationPoint
        uel_ip.setdefault((eid, ipt), [0.0] * 6)
        uel_ip[(eid, ipt)][i] = float(v.data)
odb.close()
print('  UEL IP samples:', len(uel_ip))

# --- compare on common (eid, ipt) ----------------------------------------
common = sorted(set(abq_ip.keys()) & set(uel_ip.keys()))
print('common IP samples:', len(common))

# --- per-component aggregate over all common IPs -------------------------
print('component   max|abq|     max|uel|     max|uel-abq|   max rel %')
for i, ck in enumerate(COMPONENTS):
    diffs = []
    avals = []
    uvals = []
    for k in common:
        a = abq_ip[k][i]
        u = uel_ip[k][i]
        avals.append(a)
        uvals.append(u)
        diffs.append(u - a)
    ma = max(abs(v) for v in avals) or 1.0
    mu = max(abs(v) for v in uvals)
    md = max(abs(v) for v in diffs)
    print('  S{0}   {1:12.4e} {2:12.4e} {3:12.4e}  {4:8.4f}'
          .format(ck, max(abs(v) for v in avals), mu, md, 100.0 * md / ma))

# --- per-IP-index: does the discrepancy depend on IP index? --------------
print('\nper-IP S11 discrepancy:')
print(' ipt    max|d11|     mean|d11|   count')
from collections import defaultdict
by_ipt = defaultdict(list)
for k in common:
    eid, ipt = k
    by_ipt[ipt].append(uel_ip[k][0] - abq_ip[k][0])
for ipt in sorted(by_ipt):
    vals = by_ipt[ipt]
    md = max(abs(v) for v in vals)
    mn = sum(abs(v) for v in vals) / len(vals)
    print('  {0}   {1:12.4e}  {2:12.4e}  {3}'.format(ipt, md, mn, len(vals)))

# --- spot-check at one element across all 8 IPs --------------------------
print('\nspot-check element 1, all 8 IPs (S11):')
print(' ipt  ABQ S11        UEL UVARM1     diff')
for ipt in range(1, 9):
    k = (1, ipt)
    if k in abq_ip and k in uel_ip:
        a = abq_ip[k][0]
        u = uel_ip[k][0]
        print('  {0}   {1:13.4e}  {2:13.4e}  {3:13.4e}'
              .format(ipt, a, u, u - a))

# --- write paired data file --------------------------------------------
print('\nwriting figures/ip_pair.dat ...')
with open(os.path.join(OUT, 'ip_pair.dat'), 'w') as f:
    f.write('eid ipt')
    for ck in COMPONENTS:
        f.write(' s{0}_abq s{0}_uel d{0}'.format(ck))
    f.write('\n')
    for k in common:
        eid, ipt = k
        a_row = abq_ip[k]
        u_row = uel_ip[k]
        f.write('{0} {1}'.format(eid, ipt))
        for i in range(6):
            f.write(' {:.6e} {:.6e} {:.6e}'.format(
                a_row[i], u_row[i], u_row[i] - a_row[i]))
        f.write('\n')

print('done.')
