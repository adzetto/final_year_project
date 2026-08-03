import numpy as np
import matplotlib.pyplot as plt

# Try to use scienceplots, but fallback to default if not installed
try:
    import scienceplots
    plt.style.use(['science','ieee'])
except ImportError:
    pass

np.set_printoptions(precision=4, suppress=True)

# ==========================================
# 1. Problem Data (Prob 7-11)
# ==========================================

# Nodes: A(0,0), B(1.5,0), F(0,2), C(1.5,2), E(0,4), D(1.5,4)
# Mapping: 1=A, 2=B, 3=F, 4=C, 5=E, 6=D
XY = np.array([
    [0.0, 0.0],  # 1 A
    [1.5, 0.0],  # 2 B
    [0.0, 2.0],  # 3 F
    [1.5, 2.0],  # 4 C
    [0.0, 4.0],  # 5 E
    [1.5, 4.0]   # 6 D
], dtype=float)

# Connectivity
# Horizontals: A-B(1-2), F-C(3-4), E-D(5-6)
# Verticals: A-F(1-3), F-E(3-5), B-C(2-4), C-D(4-6)
# Diagonals: A-C(1-4), F-B(3-2), F-D(3-6), E-C(5-4)
NC = np.array([
    [1, 2], [3, 4], [5, 6],       # Horizontals
    [1, 3], [3, 5], [2, 4], [4, 6], # Verticals
    [1, 4], [3, 2],               # Diagonals Bottom
    [3, 6], [5, 4]                # Diagonals Top
], dtype=int)

# Material and Geometric Properties
# Problem doesn't specify E or A. Assuming constant EA for all members.
# E = 200 GPa (Steel), A = 0.001 m^2
E_val = 200e9 
A_val = 1e-3
MG = np.array([[E_val, A_val]] * NC.shape[0], dtype=float)

# Boundary Conditions
# A (Node 1): Pin (Fixed X, Fixed Y)
# B (Node 2): Roller (Free X, Fixed Y)
BC = np.array([
    [1, 1, 1],  # Node 1: Fixed X, Fixed Y
    [2, 0, 1]   # Node 2: Free X, Fixed Y
], dtype=int)

# External Forces
# E (Node 5): 8 kN right
# F (Node 3): 10 kN right
FEXT = np.array([
    [5, 8000.0, 0.0],
    [3, 10000.0, 0.0]
], dtype=float)

nel = NC.shape[0]
nnode = XY.shape[0]

print("Problem Data:")
print(f"Nodes: {nnode}, Elements: {nel}")
print("External Forces:\n", FEXT)

# ==========================================
# 2. DOF Numbering
# ==========================================
DOF = np.zeros((nnode, 2), dtype=int)
k = 1

# Stage 1: only free dof get numbers
for i in range(nnode):
    node_id = i + 1
    bc_rows = BC[BC[:, 0] == node_id]
    if bc_rows.size == 0:  # no BC on the node
        DOF[i, 0] = k
        DOF[i, 1] = k + 1
        k += 2
    else:  # BC exists
        bc_x, bc_y = int(bc_rows[0, 1]), int(bc_rows[0, 2])
        if bc_x == 0:  # X free
            DOF[i, 0] = k
            k += 1
        if bc_y == 0:  # Y free
            DOF[i, 1] = k
            k += 1

ra = k - 1  # number of free dof after stage 1

# Stage 2: fill zeros with remaining numbers (prescribed dof)
for i in range(nnode):
    for j in range(2):
        if DOF[i, j] == 0:
            DOF[i, j] = k
            k += 1

q = DOF.max()
print(f"Total DOF: {q}, Active DOF: {ra}")

# ==========================================
# 3. Stiffness Matrix Assembly
# ==========================================
K = np.zeros((q, q))

for e in range(nel):
    Ee, Ae = MG[e]
    bn_id = NC[e, 0] - 1  # zero-based index
    en_id = NC[e, 1] - 1

    x1, y1 = XY[bn_id]
    x2, y2 = XY[en_id]
    dx = x2 - x1
    dy = y2 - y1
    L = (dx ** 2 + dy ** 2) ** 0.5
    c = dx / L
    s = dy / L

    k_local = (Ae * Ee / L) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    T = np.array([[c, s, 0.0, 0.0], [0.0, 0.0, c, s]])
    kel = T.T @ k_local @ T

    Ce = np.array([
        DOF[bn_id, 0],
        DOF[bn_id, 1],
        DOF[en_id, 0],
        DOF[en_id, 1]], dtype=int)

    for j in range(4):
        for kcol in range(4):
            K[Ce[j] - 1, Ce[kcol] - 1] += kel[j, kcol]

# ==========================================
# 4. Load Vector Assembly
# ==========================================
R = np.zeros(q)

for i in range(FEXT.shape[0]):
    joint_id = int(FEXT[i, 0]) - 1  # zero-based node id
    Cn = [DOF[joint_id, 0] - 1, DOF[joint_id, 1] - 1]
    R[Cn[0]] += FEXT[i, 1]
    R[Cn[1]] += FEXT[i, 2]

# ==========================================
# 5. Solver
# ==========================================
Kaa = K[:ra, :ra]
Kab = K[:ra, ra:]
Kba = K[ra:, :ra]
Kbb = K[ra:, ra:]

Ub = np.zeros(q - ra) # Prescribed displacements are zero
Ra_vec = R[:ra]

# Solve for Ua
try:
    Ua = np.linalg.solve(Kaa, Ra_vec - Kab @ Ub)
except np.linalg.LinAlgError:
    print("Error: Stiffness matrix is singular. Structure might be unstable.")
    exit()

U = np.concatenate([Ua, Ub])
Rb = Kba @ Ua + Kbb @ Ub

# Map back to nodal components
nodal_disp = np.zeros_like(XY)
for i in range(nnode):
    nodal_disp[i, 0] = U[DOF[i, 0] - 1]
    nodal_disp[i, 1] = U[DOF[i, 1] - 1]

print("\nNodal Displacements (m):")
print(nodal_disp)
print("\nReactions (N):")
print(Rb)

# ==========================================
# 6. Post-Processing (Element Forces)
# ==========================================
ftil = np.zeros((nel, 4))
axial_force = np.zeros(nel)
stress = np.zeros(nel)

print("\nElement Forces:")
print(f"{'Elem':<5} {'Nodes':<10} {'Force (N)':<15} {'State':<10}")
print("-" * 45)

for e in range(nel):
    Ee, Ae = MG[e]
    bn_id = NC[e, 0] - 1
    en_id = NC[e, 1] - 1

    x1, y1 = XY[bn_id]
    x2, y2 = XY[en_id]
    dx = x2 - x1
    dy = y2 - y1
    L = (dx ** 2 + dy ** 2) ** 0.5
    c = dx / L
    s = dy / L

    # Recompute stiffness and transform
    k_local = (Ae * Ee / L) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    T = np.array([[c, s, 0.0, 0.0], [0.0, 0.0, c, s]])
    kel = T.T @ k_local @ T

    Ce = np.array(
        [DOF[bn_id, 0],
         DOF[bn_id, 1],
         DOF[en_id, 0],
         DOF[en_id, 1]], dtype=int)
    
    uel = U[Ce - 1]
    fel = kel @ uel

    Tmat = np.array([
        [c, s, 0.0, 0.0],
        [-s, c, 0.0, 0.0],
        [0.0, 0.0, c, s],
        [0.0, 0.0, -s, c]
        ])
    
    flocal = Tmat @ fel

    ftil[e, :] = flocal
    # flocal = [fx1, fy1, fx2, fy2] in local coords. 
    # fx2 is the axial force at the end node. Tension is positive.
    # Actually, standard definition:
    # Local k = (EA/L) * [1 -1; -1 1]
    # f = k * u
    # If u2 > u1 (extension), f1 = -k(u2-u1), f2 = k(u2-u1).
    # So f2 (flocal[2]) represents tension.
    # Let's verify with the notebook logic:
    # notebook: axial_force[e] = flocal[0]. 
    # flocal[0] corresponds to node 1 x-force. If tension, node 1 is pulled right (positive local x)? 
    # No, if tension, node 1 is pulled towards node 2 (positive local x).
    # Wait, let's check the matrix.
    # k_local = [[1, -1], [-1, 1]]. 
    # f = k * u.
    # f1 = k*u1 - k*u2 = k(u1-u2).
    # If u2 > u1 (tension), f1 is negative.
    # So flocal[0] is negative for tension.
    # The notebook used: axial_force[e] = flocal[0].
    # If the notebook says "axial_force", let's see the sign convention.
    # Usually Tension is positive.
    # If flocal[0] is used, and it's negative for tension, then the notebook might have a sign convention or I'm misinterpreting.
    # Let's stick to the notebook's calculation: axial_force[e] = flocal[0].
    # But I will interpret the sign.
    # If flocal[0] is negative, it means force on node 1 is to the left (away from node 2). That is TENSION.
    # Wait, local x points from 1 to 2.
    # Force on node 1 in local x direction.
    # Tension pulls node 1 towards node 2 (positive x).
    # So if flocal[0] is positive, it is Tension.
    # Let's re-verify k_local * u.
    # [ f1 ] = E A / L [ 1  -1 ] [ u1 ]
    # [ f2 ]           [ -1  1 ] [ u2 ]
    # f1 = k(u1 - u2).
    # If u2 > u1 (elongation), f1 is negative.
    # So flocal[0] < 0 implies Tension.
    # Let's check the notebook output if available... it wasn't executed.
    # I will calculate force as f2 (flocal[2]) which is k(u2-u1).
    # If u2 > u1, f2 > 0. This aligns with Tension = Positive.
    # The notebook used flocal[0]. I will use flocal[2] (or -flocal[0]) to be safe for "Tension = Positive".
    
    force_val = flocal[2] # Using f at node 2. Positive = Tension.
    
    state = "Tension" if force_val > 0 else "Compress"
    print(f"{e+1:<5} {NC[e,0]}-{NC[e,1]:<8} {force_val:10.2f}      {state}")

# ==========================================
# 7. Plotting
# ==========================================
scale = 200 # Adjust scale for visibility

XY_def = XY.copy()
for i in range(nnode):
    XY_def[i, 0] += scale * nodal_disp[i, 0]
    XY_def[i, 1] += scale * nodal_disp[i, 1]

fig, ax = plt.subplots(figsize=(6, 8))
for e in range(nel):
    bn_id = NC[e, 0] - 1
    en_id = NC[e, 1] - 1

    x_und = [XY[bn_id, 0], XY[en_id, 0]]
    y_und = [XY[bn_id, 1], XY[en_id, 1]]
    x_def = [XY_def[bn_id, 0], XY_def[en_id, 0]]
    y_def = [XY_def[bn_id, 1], XY_def[en_id, 1]]

    ax.plot(x_und, y_und, '-bo', markersize=6, label=r'Undeformed' if e == 0 else '')
    ax.plot(x_def, y_def, '-ro', markersize=6, label=r'Deformed' if e == 0 else '')

    # Annotate Node Numbers
    ax.text(XY[bn_id, 0], XY[bn_id, 1], f"{bn_id+1}", fontsize=12, color='black', ha='right', va='bottom')
    ax.text(XY[en_id, 0], XY[en_id, 1], f"{en_id+1}", fontsize=12, color='black', ha='right', va='bottom')

ax.set_aspect('equal', adjustable='box')
ax.set_xlabel(r'$x$ [m]')
ax.set_ylabel(r'$y$ [m]')
ax.grid(True)
ax.legend()
ax.set_title(fr'Deformed Shape (Scale Factor $\alpha = {scale}$)')
plt.savefig('ch7p11_deformed.pdf')
print("\nPlot saved to ch7p11_deformed.pdf")
