import numpy as np
import matplotlib.pyplot as plt

# Try to use scienceplots
try:
    import scienceplots
    plt.style.use(['science','ieee'])
except ImportError:
    pass

np.set_printoptions(precision=4, suppress=True)

# ==========================================
# 1. Problem Data (Prob 3-31)
# ==========================================

# Coordinates
# A at (0,0)
# C at (6,0)
# F at (0,6)
# D at (6,6)
# B at (3, 3*tan(30))
# E at (3, 6 + 3*tan(30))

tan30 = np.tan(np.deg2rad(30))
y_B = 3.0 * tan30
y_E = 6.0 + 3.0 * tan30

# Nodes: 1=A, 2=C, 3=F, 4=D, 5=B, 6=E
# Mapping for array (0-based):
# 0: A (0,0)
# 1: C (6,0)
# 2: F (0,6)
# 3: D (6,6)
# 4: B (3, y_B)
# 5: E (3, y_E)

XY = np.array([
    [0.0, 0.0],   # 0: A
    [6.0, 0.0],   # 1: C
    [0.0, 6.0],   # 2: F
    [6.0, 6.0],   # 3: D
    [3.0, y_B],   # 4: B
    [3.0, y_E]    # 5: E
], dtype=float)

# Connectivity
# 1: A-F (0-2)
# 2: F-E (2-5)
# 3: E-D (5-3)
# 4: D-C (3-1)
# 5: A-B (0-4)
# 6: B-C (4-1)
# 7: B-E (4-5)
# 8: A-D (0-3)  <-- Crossing 1
# 9: F-C (2-1)  <-- Crossing 2

NC = np.array([
    [1, 3], # A-F (Nodes 1-3 in diagram? Let's stick to my 0-based map)
            # Map: 1->A, 2->C, 3->F, 4->D, 5->B, 6->E (User might prefer this)
            # Let's use 1-based indexing for NC to match standard FEM, then convert.
            # A=1, C=2, F=3, D=4, B=5, E=6
    [1, 3], # A-F
    [3, 6], # F-E
    [6, 4], # E-D
    [4, 2], # D-C
    [1, 5], # A-B
    [5, 2], # B-C
    [5, 6], # B-E
    [1, 4], # A-D
    [3, 2]  # F-C
], dtype=int)

# Adjust to 0-based for calculation
# A=0, C=1, F=2, D=3, B=4, E=5
# My XY array was: 0:A, 1:C, 2:F, 3:D, 4:B, 5:E.
# So:
# 1(A) -> 0
# 2(C) -> 1
# 3(F) -> 2
# 4(D) -> 3
# 5(B) -> 4
# 6(E) -> 5

# Re-map NC to match XY indices exactly
# A-F: 0-2
# F-E: 2-5
# E-D: 5-3
# D-C: 3-1
# A-B: 0-4
# B-C: 4-1
# B-E: 4-5
# A-D: 0-3
# F-C: 2-1

NC_0 = np.array([
    [0, 2],
    [2, 5],
    [5, 3],
    [3, 1],
    [0, 4],
    [4, 1],
    [4, 5],
    [0, 3],
    [2, 1]
], dtype=int)

# Properties (Arbitrary for determinate truss forces)
E_val = 1.0
A_val = 1.0
MG = np.array([[E_val, A_val]] * NC_0.shape[0], dtype=float)

# Boundary Conditions
# A (Node 0): Pin (1, 1)
# C (Node 1): Roller (0, 1)
BC = np.array([
    [1, 1, 1], # Node 1 (A)
    [2, 0, 1]  # Node 2 (C)
], dtype=int)

# External Forces
# E (Node 6 -> Index 5): 4 kN Right
FEXT = np.array([
    [6, 4000.0, 0.0]
], dtype=float)

nel = NC_0.shape[0]
nnode = XY.shape[0]

print("Problem Data (3-31):")
print(f"Nodes: {nnode}, Elements: {nel}")

# ==========================================
# 2. DOF Numbering
# ==========================================
DOF = np.zeros((nnode, 2), dtype=int)
k = 1

for i in range(nnode):
    node_id = i + 1
    bc_rows = BC[BC[:, 0] == node_id]
    if bc_rows.size == 0:
        DOF[i, 0] = k
        DOF[i, 1] = k + 1
        k += 2
    else:
        bc_x, bc_y = int(bc_rows[0, 1]), int(bc_rows[0, 2])
        if bc_x == 0:
            DOF[i, 0] = k
            k += 1
        if bc_y == 0:
            DOF[i, 1] = k
            k += 1

ra = k - 1
for i in range(nnode):
    for j in range(2):
        if DOF[i, j] == 0:
            DOF[i, j] = k
            k += 1

q = DOF.max()

# ==========================================
# 3. Stiffness Matrix
# ==========================================
K = np.zeros((q, q))

for e in range(nel):
    Ee, Ae = MG[e]
    bn_id = NC_0[e, 0]
    en_id = NC_0[e, 1]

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
# 4. Load Vector
# ==========================================
R = np.zeros(q)

for i in range(FEXT.shape[0]):
    joint_id = int(FEXT[i, 0]) - 1
    # Map joint_id (0-based) to DOF
    # My node mapping: 1->0, 2->1, 3->2, 4->3, 5->4, 6->5
    # FEXT uses 1-based node numbers.
    # So joint_id 5 (Node 6) is correct index 5.
    # Wait, FEXT[i,0] is 6. int(6)-1 = 5. Correct.
    
    # But wait, my XY map was:
    # 0: A (1)
    # 1: C (2)
    # 2: F (3)
    # 3: D (4)
    # 4: B (5)
    # 5: E (6)
    # So Node 6 is index 5. Correct.
    
    # Check BC map:
    # Node 1 (A) -> Index 0.
    # Node 2 (C) -> Index 1.
    # Correct.
    
    real_node_idx = joint_id # Since I used 1-based in FEXT and BC
    
    # But wait, in BC loop: node_id = i + 1.
    # i=0 -> node_id=1. BC checks for 1. Correct.
    # i=1 -> node_id=2. BC checks for 2. Correct.
    
    # In FEXT loop:
    # joint_id = 6 - 1 = 5.
    # DOF[5, 0] and DOF[5, 1]. Correct.
    
    Cn = [DOF[real_node_idx, 0] - 1, DOF[real_node_idx, 1] - 1]
    R[Cn[0]] += FEXT[i, 1]
    R[Cn[1]] += FEXT[i, 2]

# ==========================================
# 5. Solver
# ==========================================
Kaa = K[:ra, :ra]
Kab = K[:ra, ra:]
Kba = K[ra:, :ra]
Kbb = K[ra:, ra:]

Ub = np.zeros(q - ra)
Ra_vec = R[:ra]

try:
    Ua = np.linalg.solve(Kaa, Ra_vec - Kab @ Ub)
except np.linalg.LinAlgError:
    print("Singular Matrix!")
    exit()

U = np.concatenate([Ua, Ub])
Rb = Kba @ Ua + Kbb @ Ub

# ==========================================
# 6. Forces
# ==========================================
print("\nMember Forces:")
print(f"{'Mem':<5} {'Nodes':<10} {'Force (kN)':<15} {'State':<10}")
print("-" * 45)

member_names = [
    "AF", "FE", "ED", "DC", "AB", "BC", "BE", "AD", "FC"
]

for e in range(nel):
    Ee, Ae = MG[e]
    bn_id = NC_0[e, 0]
    en_id = NC_0[e, 1]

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
    force_val = flocal[2] # Tension positive
    
    state = "T" if force_val > 1e-5 else ("C" if force_val < -1e-5 else "0")
    
    # Map indices back to letters for display
    # 0:A, 1:C, 2:F, 3:D, 4:B, 5:E
    node_map = {0:'A', 1:'C', 2:'F', 3:'D', 4:'B', 5:'E'}
    n1 = node_map[bn_id]
    n2 = node_map[en_id]
    
    print(f"{e+1:<5} {n1}-{n2:<8} {force_val:10.4f}      {state}")

# ==========================================
# 7. Plot
# ==========================================
scale = 100 # Arbitrary scale since E,A are 1. Displacements will be large.
# Actually, since E=1, A=1, U will be huge (Force/1).
# We should normalize scale based on max displacement.
max_disp = np.max(np.abs(U))
if max_disp > 0:
    scale = 1.0 / max_disp # Scale to 1m visual
    
XY_def = XY.copy()
for i in range(nnode):
    XY_def[i, 0] += scale * U[DOF[i, 0] - 1]
    XY_def[i, 1] += scale * U[DOF[i, 1] - 1]

fig, ax = plt.subplots(figsize=(6, 8))
for e in range(nel):
    bn_id = NC_0[e, 0]
    en_id = NC_0[e, 1]
    
    x_und = [XY[bn_id, 0], XY[en_id, 0]]
    y_und = [XY[bn_id, 1], XY[en_id, 1]]
    x_def = [XY_def[bn_id, 0], XY_def[en_id, 0]]
    y_def = [XY_def[bn_id, 1], XY_def[en_id, 1]]
    
    ax.plot(x_und, y_und, '-bo', markersize=4, alpha=0.6)
    ax.plot(x_def, y_def, '-r', linewidth=2)

# Labels
node_map = {0:'A', 1:'C', 2:'F', 3:'D', 4:'B', 5:'E'}
for i in range(nnode):
    ax.text(XY[i,0], XY[i,1], node_map[i], fontsize=12, fontweight='bold')

ax.set_aspect('equal')
ax.grid(True)
ax.set_title("Deformed Shape (Red)")
plt.savefig('ch3p31_deformed.pdf')
