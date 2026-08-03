import numpy as np
import matplotlib.pyplot as plt

# Problem 3-27 Data
# Units: kN, m
# Nodes:
# Top: 0:A, 1:L, 2:K, 3:J, 4:I, 5:H, 6:G
# Bot: 7:B, 8:C, 9:D, 10:E, 11:F

nodes = np.array([
    [0, 0],   # 0: A
    [3, 0],   # 1: L
    [6, 0],   # 2: K
    [9, 0],   # 3: J
    [12, 0],  # 4: I
    [15, 0],  # 5: H
    [18, 0],  # 6: G
    [3, -1],  # 7: B
    [6, -2],  # 8: C
    [9, -3],  # 9: D
    [12, -2], # 10: E
    [15, -1]  # 11: F
])

# Connectivity
elements = np.array([
    # Top Chord
    [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], # AL, LK, KJ, JI, IH, HG
    # Bottom Chord
    [0, 7], [7, 8], [8, 9], [9, 10], [10, 11], [11, 6], # AB, BC, CD, DE, EF, FG
    # Verticals
    [1, 7], [2, 8], [3, 9], [4, 10], [5, 11], # LB, KC, JD, IE, HF
    # Diagonals
    [7, 2], [8, 3], [9, 4], [10, 5] # BK, CJ, DI, EH
])

# Material Properties
E = 1.0e6 # kN/m^2
A = 1.0   # m^2

# Boundary Conditions
# A: Pin (Fixed x, y) -> DOFs 0, 1
# G: Roller (Fixed y) -> DOF 13 (Node 6 y)
restrained_dofs = [0, 1, 13]

# Loads
# A(5), L(15), K(15), J(30), I(20), H(10), G(5) kN down
forces = np.zeros(2 * len(nodes))
forces[2*0 + 1] = -5.0
forces[2*1 + 1] = -15.0
forces[2*2 + 1] = -15.0
forces[2*3 + 1] = -30.0
forces[2*4 + 1] = -20.0
forces[2*5 + 1] = -10.0
forces[2*6 + 1] = -5.0

# Direct Stiffness Method Implementation
n_nodes = len(nodes)
n_elements = len(elements)
dof = 2 * n_nodes

K_global = np.zeros((dof, dof))

def element_stiffness(n1, n2, E, A):
    L = np.linalg.norm(n2 - n1)
    c = (n2[0] - n1[0]) / L
    s = (n2[1] - n1[1]) / L
    k = (E * A / L) * np.array([
        [c*c, c*s, -c*c, -c*s],
        [c*s, s*s, -c*s, -s*s],
        [-c*c, -c*s, c*c, c*s],
        [-c*s, -s*s, c*s, s*s]
    ])
    return k, L

for i, elem in enumerate(elements):
    n1_idx = elem[0]
    n2_idx = elem[1]
    n1 = nodes[n1_idx]
    n2 = nodes[n2_idx]
    k_local, L = element_stiffness(n1, n2, E, A)
    
    indices = [2*n1_idx, 2*n1_idx+1, 2*n2_idx, 2*n2_idx+1]
    for row in range(4):
        for col in range(4):
            K_global[indices[row], indices[col]] += k_local[row, col]

free_dofs = [i for i in range(dof) if i not in restrained_dofs]
K_reduced = K_global[np.ix_(free_dofs, free_dofs)]
F_reduced = forces[free_dofs]

U_reduced = np.linalg.solve(K_reduced, F_reduced)

U_global = np.zeros(dof)
U_global[free_dofs] = U_reduced

print("Member Forces (Positive = Tension, Negative = Compression):")
for i, elem in enumerate(elements):
    n1_idx = elem[0]
    n2_idx = elem[1]
    n1 = nodes[n1_idx]
    n2 = nodes[n2_idx]
    
    u1 = U_global[2*n1_idx:2*n1_idx+2]
    u2 = U_global[2*n2_idx:2*n2_idx+2]
    
    L = np.linalg.norm(n2 - n1)
    c = (n2[0] - n1[0]) / L
    s = (n2[1] - n1[1]) / L
    
    deformation = (u2[0] - u1[0])*c + (u2[1] - u1[1])*s
    force = (E * A / L) * deformation
    
    print(f"Member {n1_idx}-{n2_idx}: {force:.2f} kN")

# Plotting
plt.figure(figsize=(12, 4))
scale = 100.0

for i, elem in enumerate(elements):
    n1 = nodes[elem[0]]
    n2 = nodes[elem[1]]
    plt.plot([n1[0], n2[0]], [n1[1], n2[1]], 'b-', alpha=0.5, linewidth=1)

deformed_nodes = nodes + U_global.reshape(-1, 2) * scale
for i, elem in enumerate(elements):
    n1 = deformed_nodes[elem[0]]
    n2 = deformed_nodes[elem[1]]
    plt.plot([n1[0], n2[0]], [n1[1], n2[1]], 'r-', linewidth=2)

plt.plot(nodes[:,0], nodes[:,1], 'bo', label='Original')
plt.plot(deformed_nodes[:,0], deformed_nodes[:,1], 'ro', label='Deformed')
plt.legend()
plt.title(f'Problem 3-27 Deformed Shape (Scale {scale}x)')
plt.axis('equal')
plt.grid(True)
plt.savefig('ch3p27_deformed.pdf')
