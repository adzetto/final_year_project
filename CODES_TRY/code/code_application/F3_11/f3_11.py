import numpy as np
import matplotlib.pyplot as plt

# Problem F3-11 Data
# Units: kN, m
# Nodes:
# 0: A(0,0)
# 1: B(1.5, 1.5)
# 2: G(0,3)
# 3: C(4.5, 1.5)
# 4: D(6,0)
# 5: E(6,3)
# 6: F(3,3)

nodes = np.array([
    [0, 0],     # 0: A
    [1.5, 1.5], # 1: B
    [0, 3],     # 2: G
    [4.5, 1.5], # 3: C
    [6, 0],     # 4: D
    [6, 3],     # 5: E
    [3, 3]      # 6: F
])

# Connectivity
elements = np.array([
    [0, 2], # AG
    [2, 6], # GF
    [6, 5], # FE
    [5, 4], # ED
    [0, 1], # AB
    [1, 2], # BG
    [1, 6], # BF
    [1, 3], # BC
    [3, 6], # CF
    [3, 5], # CE
    [3, 4]  # CD
])

# Material Properties
E = 1.0e6 # kN/m^2
A = 1.0   # m^2

# Boundary Conditions
# A: Pin (Fixed x, y) -> DOFs 0, 1
# D: Roller (Fixed y) -> DOF 9 (Node 4 y)
restrained_dofs = [0, 1, 9]

# Loads
# G(2kN), F(4kN), E(2kN) down
forces = np.zeros(2 * len(nodes))
forces[2*2 + 1] = -2.0 # Fy at G
forces[2*6 + 1] = -4.0 # Fy at F
forces[2*5 + 1] = -2.0 # Fy at E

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
plt.figure(figsize=(8, 4))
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
plt.title(f'Problem F3-11 Deformed Shape (Scale {scale}x)')
plt.axis('equal')
plt.grid(True)
plt.savefig('f3_11_deformed.pdf')
