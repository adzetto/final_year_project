"""
Project every exterior face of the actual UEL mesh into a cabinet
axonometric view and emit a TikZ data block (figures/iso_data.tex).

Reads:
    F/includes/nodes.inp
    F/includes/elements_c3d8.inp

Projection (cabinet, theta = 30 deg, alpha = 0.5):
    screen_u = x + 0.433 z
    screen_v = y + 0.250 z

Camera looks along the direction
    (-0.387, -0.224, +0.894),
so the visible exterior of the body consists of the loaded face
(x = 5), the top face (y = 0), and the z = 0 face which carries
the circular hole.

Output: TikZ \\fill + \\draw commands, painter sorted back to front
by face centroid in the view direction.  Each face carries a
classification (loaded / encastre / mid / hole) so the host TikZ
file can colour BCs distinctly.
"""

import os
import math

ROOT = r'C:\Users\lenovo\Desktop\402report'
NODES_FILE = os.path.join(ROOT, 'F', 'includes', 'nodes.inp')
ELEMS_FILE = os.path.join(ROOT, 'F', 'includes', 'elements_c3d8.inp')
OUT_FILE   = os.path.join(ROOT, 'figures', 'iso_data.tex')

# ---- read mesh -----------------------------------------------------------
nodes = {}
with open(NODES_FILE) as f:
    for line in f:
        if line.lstrip().startswith('*') or not line.strip():
            continue
        parts = [p.strip() for p in line.split(',')]
        if len(parts) >= 4:
            nid = int(parts[0])
            nodes[nid] = (float(parts[1]), float(parts[2]), float(parts[3]))

elems = []
with open(ELEMS_FILE) as f:
    for line in f:
        if line.lstrip().startswith('*') or not line.strip():
            continue
        parts = [p.strip() for p in line.split(',')]
        if len(parts) >= 9:
            eid = int(parts[0])
            ns  = [int(p) for p in parts[1:9]]
            elems.append((eid, ns))

print('nodes', len(nodes), 'elements', len(elems))

# ---- enumerate the six faces of an Abaqus C3D8 hex (local indices) ------
FACE_LOCAL = [
    (0, 1, 2, 3),   # bottom in local zeta
    (4, 5, 6, 7),   # top in local zeta
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
]

# count how many elements share each face; exterior faces have count 1
face_count = {}
face_first = {}
for eid, ns in elems:
    for fl in FACE_LOCAL:
        face_nodes = tuple(ns[i] for i in fl)
        key = tuple(sorted(face_nodes))
        if key in face_count:
            face_count[key] += 1
        else:
            face_count[key] = 1
            face_first[key] = face_nodes

ext_faces = [face_first[k] for k, c in face_count.items() if c == 1]
print('exterior faces', len(ext_faces))

# ---- projection ----------------------------------------------------------
COS30 = math.cos(math.radians(30.0))
SIN30 = math.sin(math.radians(30.0))
ALPHA = 0.5  # cabinet foreshortening on the depth axis

def project(p):
    x, y, z = p
    return (x + ALPHA * COS30 * z,
            y + ALPHA * SIN30 * z)

# camera direction (the way the camera looks at the scene); a 3D point
# with larger projection on this axis is FARTHER from the camera, so it
# must be painted first
CAM = (-ALPHA * COS30, -ALPHA * SIN30, 1.0)
CN  = math.sqrt(CAM[0] ** 2 + CAM[1] ** 2 + CAM[2] ** 2)
CAM = (CAM[0] / CN, CAM[1] / CN, CAM[2] / CN)
def depth(p):
    return CAM[0] * p[0] + CAM[1] * p[1] + CAM[2] * p[2]

# ---- classify each face by which boundary it lies on --------------------
TOL  = 1.0e-6
HOLE_C = (2.5, -2.5)
HOLE_R = 0.5

def classify(pts):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    zs = [p[2] for p in pts]
    if all(abs(x) < TOL for x in xs):
        return 'fix'   # x = 0, encastre  (hidden in this view)
    if all(abs(x - 5.0) < TOL for x in xs):
        return 'pull'  # x = 5, loaded face
    if all(abs(y) < TOL for y in ys):
        return 'topY'  # y = 0  (top of plate, visible)
    if all(abs(y + 5.0) < TOL for y in ys):
        return 'botY'  # y = -5 (hidden)
    if all(abs(z) < TOL for z in zs):
        return 'frontZ'  # z = 0 (visible, with hole)
    if all(abs(z - 10.0) < TOL for z in zs):
        return 'backZ'   # z = 10 (hidden)
    rs = [math.hypot(p[0] - HOLE_C[0], p[1] - HOLE_C[1]) for p in pts]
    if all(abs(r - HOLE_R) < 0.05 for r in rs):
        return 'hole'
    return 'mid'

# ---- back-face culling ---------------------------------------------------
# face's outward normal is computed from its 3D vertex order; a face is
# kept only when this normal has a negative dot product with the camera
# view direction (i.e. the face points back toward the camera)
def face_normal(pts):
    p0, p1, p2, p3 = pts
    a = (p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2])
    b = (p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2])
    nx = a[1] * b[2] - a[2] * b[1]
    ny = a[2] * b[0] - a[0] * b[2]
    nz = a[0] * b[1] - a[1] * b[0]
    return (nx, ny, nz)

# the body centre is used to flip the normal to outward orientation when
# the local node ordering is the wrong way round
BODY_C = (2.5, -2.5, 5.0)

def outward_normal(pts):
    n = face_normal(pts)
    cx = sum(p[0] for p in pts) / 4.0
    cy = sum(p[1] for p in pts) / 4.0
    cz = sum(p[2] for p in pts) / 4.0
    out = (cx - BODY_C[0], cy - BODY_C[1], cz - BODY_C[2])
    if n[0] * out[0] + n[1] * out[1] + n[2] * out[2] < 0.0:
        n = (-n[0], -n[1], -n[2])
    nm = math.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2)
    if nm == 0.0:
        return (0.0, 0.0, 0.0)
    return (n[0] / nm, n[1] / nm, n[2] / nm)

# but for hole-wall faces, the outward normal of the BODY points
# RADIALLY INWARD toward the cylinder axis, which is the opposite of
# (centroid - BODY_C); detect this and flip
def outward_normal_for_class(pts, cls):
    if cls == 'hole':
        cx = sum(p[0] for p in pts) / 4.0
        cy = sum(p[1] for p in pts) / 4.0
        # outward of the body on a hole wall points from the surface point
        # toward the cylinder axis (the body's exterior is the void
        # inside the hole)
        rx = HOLE_C[0] - cx
        ry = HOLE_C[1] - cy
        rn = math.hypot(rx, ry)
        if rn == 0.0:
            return (0.0, 0.0, 0.0)
        return (rx / rn, ry / rn, 0.0)
    return outward_normal(pts)

# ---- assemble face records -----------------------------------------------
records = []
for fn in ext_faces:
    pts = [nodes[nid] for nid in fn]
    cls = classify(pts)
    n   = outward_normal_for_class(pts, cls)
    # cull faces that point away from the camera (n . cam_dir > 0)
    cull = (n[0] * CAM[0] + n[1] * CAM[1] + n[2] * CAM[2]) > 1.0e-6
    if cull:
        continue
    centroid = (sum(p[0] for p in pts) / 4.0,
                sum(p[1] for p in pts) / 4.0,
                sum(p[2] for p in pts) / 4.0)
    d = depth(centroid)
    proj = [project(p) for p in pts]
    records.append((d, cls, proj))

# painter sort: largest depth (farthest) first
records.sort(key=lambda r: -r[0])
print('rendered faces', len(records))

# ---- emit ----------------------------------------------------------------
STYLE = {
    'fix':   'faceFix',
    'pull':  'facePull',
    'topY':  'faceTop',
    'botY':  'faceMid',
    'frontZ':'faceFront',
    'backZ': 'faceMid',
    'hole':  'faceHole',
    'mid':   'faceMid',
}

with open(OUT_FILE, 'w') as g:
    g.write('% Auto-generated cabinet axonometric of the actual UEL mesh.\n')
    g.write('% {0} exterior faces of {1} elements, painter sorted.\n'
            .format(len(records), len(elems)))
    for _d, cls, proj in records:
        s = STYLE.get(cls, 'faceMid')
        coords = ' -- '.join('({:.4f},{:.4f})'.format(u, v)
                             for u, v in proj)
        g.write('\\fill[{0}] {1} -- cycle;\n'.format(s, coords))
        g.write('\\draw[meshline] {0} -- cycle;\n'.format(coords))

print('wrote', OUT_FILE)
