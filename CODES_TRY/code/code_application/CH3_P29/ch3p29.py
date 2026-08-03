import numpy as np
import matplotlib.pyplot as plt

# Problem 3-29 Data
# Units: k, ft
# Nodes:
# 0: A(0,0)
# 1: B(6,0)
# 2: C(18,0)
# 3: D(24,0)
# 4: E(24,6)
# 5: G(0,6)
# 6: L(0,12)
# 7: K(12,12)
# 8: J(24,12)
# 9: I(2.4, 7.2)
# 10: H(21.6, 7.2)
# 11: F(7.714, 3.429)
# 12: M(16.286, 3.429)

nodes = np.array([
    [0, 0],         # 0: A
    [6, 0],         # 1: B
    [18, 0],        # 2: C
    [24, 0],        # 3: D
    [24, 6],        # 4: E
    [0, 6],         # 5: G
    [0, 12],        # 6: L
    [12, 12],       # 7: K
    [24, 12],       # 8: J
    [2.4, 7.2],     # 9: I
    [21.6, 7.2],    # 10: H
    [7.714, 3.429], # 11: F
    [16.286, 3.429] # 12: M
])

# Connectivity
elements = np.array([
    # Frame
    [0, 1], [1, 2], [2, 3], # A-B, B-C, C-D
    [3, 4], [4, 8],         # D-E, E-J
    [8, 7], [7, 6],         # J-K, K-L
    [6, 5], [5, 0],         # L-G, G-A
    
    # Cross 1 (Top Left)
    [6, 9], [9, 1], # L-I, I-B
    [5, 9], [9, 7], # G-I, I-K
    
    # Cross 2 (Top Right)
    [8, 10], [10, 2], # J-H, H-C
    [4, 10], [10, 7], # E-H, H-K
    
    # Cross 3 (Bot Left)
    [5, 11], [11, 2], # G-F, F-C
    [1, 11], [11, 7], # B-F, F-K
    
    # Cross 4 (Bot Right)
    [4, 12], [12, 1], # E-M, M-B
    [7, 12], [12, 2]  # K-M, M-C
])

# Material Properties
E = 1.0e6 # k/ft^2
A = 1.0   # ft^2

# Boundary Conditions
# A: Pin (Fixed x, y) -> DOFs 0, 1
# D: Roller (Fixed y) -> DOF 7 (Node 3 y)
restrained_dofs = [0, 1, 7]

# Loads
# B (Node 1): 2k down
forces = np.zeros(2 * len(nodes))
forces[2*1 + 1] = -2.0 # Fy at Node 1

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
    
    print(f"Member {n1_idx}-{n2_idx}: {force:.2f} k")

# Plotting
plt.figure(figsize=(12, 6))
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
plt.title(f'Problem 3-29 Deformed Shape (Scale {scale}x)')
plt.axis('equal')
plt.grid(True)
plt.savefig('ch3p29_deformed.pdf')
