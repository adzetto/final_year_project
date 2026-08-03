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
# 1. Problem Data (Prob 14-8)
# ==========================================

# Nodes: 
# 1: (0,0)
# 2: (2,0)
# 3: (4,0)
# 4: (2,2)
# 5: (0,2)
XY = np.array([
    [0.0, 0.0],  # 1
    [2.0, 0.0],  # 2
    [4.0, 0.0],  # 3
    [2.0, 2.0],  # 4
    [0.0, 2.0]   # 5
], dtype=float)

# Connectivity (Based on numbered squares in diagram)
# 1: 1-2
# 2: 2-3
# 3: 4-3
# 4: 2-4
# 5: 1-4
# 6: 5-4
NC = np.array([
    [1, 2], # Member 1
    [2, 3], # Member 2
    [4, 3], # Member 3
    [2, 4], # Member 4
    [1, 4], # Member 5
    [5, 4]  # Member 6
], dtype=int)

# Material and Geometric Properties
# E = 200 GPa, A = 0.0015 m^2
E_val = 200e9 
A_val = 0.0015
MG = np.array([[E_val, A_val]] * NC.shape[0], dtype=float)

# Boundary Conditions
# Node 1: Pin (Fixed X, Fixed Y)
# Node 5: Pin (Fixed X, Fixed Y)
BC = np.array([
    [1, 1, 1],  # Node 1
    [5, 1, 1]   # Node 5
], dtype=int)

# External Forces
# Node 3: 30 kN Down
FEXT = np.array([
    [3, 0.0, -30000.0]
], dtype=float)

nel = NC.shape[0]
nnode = XY.shape[0]

print("Problem Data (14-8):")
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

# Specific Answers for Problem 14-8
# Vertical displacement at joint 2
disp_2_y = nodal_disp[1, 1] # Node 2 is index 1
print(f"\n>>> Vertical displacement at joint 2: {disp_2_y:.6f} m")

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
    
    # flocal[2] is force at end node along local x. Positive = Tension.
    force_val = flocal[2] 
    
    state = "Tension" if force_val > 0 else "Compress"
    print(f"{e+1:<5} {NC[e,0]}-{NC[e,1]:<8} {force_val:10.2f}      {state}")
    
    if e + 1 == 5:
        print(f">>> Force in Member 5: {force_val:.2f} N ({state})")

# ==========================================
# 7. Plotting
# ==========================================
scale = 200 # Adjust scale for visibility

XY_def = XY.copy()
for i in range(nnode):
    XY_def[i, 0] += scale * nodal_disp[i, 0]
    XY_def[i, 1] += scale * nodal_disp[i, 1]

fig, ax = plt.subplots(figsize=(8, 6))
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
plt.savefig('ch14p8_deformed.pdf')
print("\nPlot saved to ch14p8_deformed.pdf")
