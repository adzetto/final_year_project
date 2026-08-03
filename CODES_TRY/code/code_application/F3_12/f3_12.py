import numpy as np
import matplotlib.pyplot as plt

# Problem F3-12 Data
# Units: lb, ft
# Nodes:
# 0: A(0,0)
# 1: B(4,0)
# 2: C(8,0)
# 3: D(12,0)
# 4: E(16,0)
# 5: H(4,2)
# 6: G(8,4)
# 7: F(12,2)

nodes = np.array([
    [0, 0],   # 0: A
    [4, 0],   # 1: B
    [8, 0],   # 2: C
    [12, 0],  # 3: D
    [16, 0],  # 4: E
    [4, 2],   # 5: H
    [8, 4],   # 6: G
    [12, 2]   # 7: F
])

# Connectivity
elements = np.array([
    # Top Chord
    [0, 5], [5, 6], [6, 7], [7, 4], # AH, HG, GF, FE
    # Bottom Chord
    [0, 1], [1, 2], [2, 3], [3, 4], # AB, BC, CD, DE
    # Verticals
    [1, 5], [2, 6], [3, 7],         # BH, CG, DF
    # Diagonals
    [5, 2], [6, 3]                  # HC, GD
])

# Material Properties
E = 1.0e6 # lb/ft^2
A = 1.0   # ft^2

# Boundary Conditions
# A: Pin (Fixed x, y) -> DOFs 0, 1
# E: Roller (Fixed y) -> DOF 9 (Node 4 y)
restrained_dofs = [0, 1, 9]

# Loads
# B, C, D: 500 lb down
forces = np.zeros(2 * len(nodes))
forces[2*1 + 1] = -500.0
forces[2*2 + 1] = -500.0
forces[2*3 + 1] = -500.0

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
    
    print(f"Member {n1_idx}-{n2_idx}: {force:.2f} lb")

# Plotting
plt.figure(figsize=(10, 5))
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
plt.title(f'Problem F3-12 Deformed Shape (Scale {scale}x)')
plt.axis('equal')
plt.grid(True)
plt.savefig('f3_12_deformed.pdf')
