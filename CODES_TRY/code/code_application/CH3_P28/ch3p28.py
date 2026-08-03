import numpy as np
import matplotlib.pyplot as plt

# Problem 3-28 Data
# Units: lb, ft
# Nodes: A(0,0), B(6,-6), C(12,0), D(12,12), E(6, 15.464), F(0,12)
nodes = np.array([
    [0, 0],         # 0: A
    [6, -6],        # 1: B
    [12, 0],        # 2: C
    [12, 12],       # 3: D
    [6, 12 + 6*np.tan(np.radians(30))], # 4: E
    [0, 12]         # 5: F
])

# Connectivity
# Members: AB, BC, CD, DE, EF, FA, EB, AD, FC
elements = np.array([
    [0, 1], # A-B
    [1, 2], # B-C
    [2, 3], # C-D
    [3, 4], # D-E
    [4, 5], # E-F
    [5, 0], # F-A
    [4, 1], # E-B (Vertical)
    [0, 3], # A-D (Diagonal)
    [5, 2]  # F-C (Diagonal)
])

# Material Properties (Arbitrary for Determinate Truss)
E = 1.0e6 # lb/ft^2
A = 1.0   # ft^2

# Boundary Conditions
# A: Pin (Fixed x, y) -> DOFs 0, 1
# C: Roller (Fixed y) -> DOF 5 (Node 2 y)
restrained_dofs = [0, 1, 5]

# Loads
# E (Node 4): 600 lb in +x
forces = np.zeros(2 * len(nodes))
forces[2*4] = 600 # Fx at Node 4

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

element_forces = []

for i, elem in enumerate(elements):
    n1_idx = elem[0]
    n2_idx = elem[1]
    n1 = nodes[n1_idx]
    n2 = nodes[n2_idx]
    k_local, L = element_stiffness(n1, n2, E, A)
    
    # Assemble into global K
    indices = [2*n1_idx, 2*n1_idx+1, 2*n2_idx, 2*n2_idx+1]
    for row in range(4):
        for col in range(4):
            K_global[indices[row], indices[col]] += k_local[row, col]

# Apply Boundary Conditions
free_dofs = [i for i in range(dof) if i not in restrained_dofs]
K_reduced = K_global[np.ix_(free_dofs, free_dofs)]
F_reduced = forces[free_dofs]

# Solve for Displacements
U_reduced = np.linalg.solve(K_reduced, F_reduced)

U_global = np.zeros(dof)
U_global[free_dofs] = U_reduced

# Calculate Member Forces
print("Member Forces (Positive = Tension, Negative = Compression):")
results = []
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
    
    # Force = EA/L * (u2 - u1) dot direction
    deformation = (u2[0] - u1[0])*c + (u2[1] - u1[1])*s
    force = (E * A / L) * deformation
    
    print(f"Member {n1_idx}-{n2_idx}: {force:.2f} lb")
    results.append(force)

# Plotting
plt.figure(figsize=(8, 10))
scale = 1000.0 # Magnification factor for deformation

# Plot Original
for i, elem in enumerate(elements):
    n1 = nodes[elem[0]]
    n2 = nodes[elem[1]]
    plt.plot([n1[0], n2[0]], [n1[1], n2[1]], 'b-', alpha=0.5, linewidth=1)

# Plot Deformed
deformed_nodes = nodes + U_global.reshape(-1, 2) * scale
for i, elem in enumerate(elements):
    n1 = deformed_nodes[elem[0]]
    n2 = deformed_nodes[elem[1]]
    plt.plot([n1[0], n2[0]], [n1[1], n2[1]], 'r-', linewidth=2)

plt.plot(nodes[:,0], nodes[:,1], 'bo', label='Original')
plt.plot(deformed_nodes[:,0], deformed_nodes[:,1], 'ro', label='Deformed')
plt.legend()
plt.title(f'Problem 3-28 Deformed Shape (Scale {scale}x)')
plt.axis('equal')
plt.grid(True)
plt.savefig('ch3p28_deformed.pdf')
# plt.show()
