# Bonet & Wood (2nd ed.) — Detailed Analysis and Derivations
## Chapter 8, §8.5 through the end of Chapter 8 (Exercises)

**Scope.** This document analyses and *derives*, in full index notation and in the book's own notation, the equations

$$
(8.32),\quad (8.47),\ (8.48),\ (8.49),\quad (8.55),\quad (8.57),\quad \text{and Exercise 8.5,}
$$

together with the surrounding theory of §8.5 (linearized external virtual work) and §8.6 (variational methods and incompressibility). Each result is built up algebraically from the prerequisite kinematic, stress and constitutive identities of Chapters 4–6, which are collected first so the derivations are self-contained.

---

## 0. The big picture — why we are doing any of this

The equilibrium of a deforming solid is stated *weakly* through the **principle of virtual work** (Ch. 5):

$$
\delta W(\boldsymbol\phi,\delta\boldsymbol v)=\int_v \boldsymbol\sigma:\delta\boldsymbol d\,dv-\int_v\boldsymbol f\cdot\delta\boldsymbol v\,dv-\int_{\partial v}\boldsymbol t\cdot\delta\boldsymbol v\,da=0 .
\tag{8.1}
$$

Read this as a *residual*: "internal virtual work minus external virtual work". A configuration $\boldsymbol\phi$ is in equilibrium when this residual vanishes for **every** admissible virtual velocity $\delta\boldsymbol v$.

Equation (8.1) is **nonlinear** in the unknown motion $\boldsymbol\phi$ — through the geometry (the domain $v$, the operators $\delta\boldsymbol d$, $\mathrm{div}$ all live on the *unknown* deformed body) and through the material ($\boldsymbol\sigma$ is a nonlinear function of $\boldsymbol\phi$). The standard cure is **Newton–Raphson**: take a trial configuration $\boldsymbol\phi_k$, compute the residual $\delta W(\boldsymbol\phi_k,\delta\boldsymbol v)$, and correct it with the *directional derivative* (the tangent):

$$
\delta W(\boldsymbol\phi_k,\delta\boldsymbol v)+D\,\delta W(\boldsymbol\phi_k,\delta\boldsymbol v)[\boldsymbol u]=0 .
\tag{8.2}
$$

Solving (8.2) for the increment $\boldsymbol u$, then updating $\boldsymbol\phi_{k+1}=\boldsymbol\phi_k+\boldsymbol u$, and repeating, drives the residual to zero quadratically.

**The entire purpose of Chapter 8 is to compute $D\,\delta W[\boldsymbol u]$** — because, once discretized (Ch. 9), it becomes the **tangent stiffness matrix** $\mathbf K$. The work splits as

$$
D\,\delta W(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]=\underbrace{D\,\delta W_{\rm int}[\boldsymbol u]}_{\text{material + geometry}}-\underbrace{D\,\delta W_{\rm ext}[\boldsymbol u]}_{\text{load following}} .
\tag{8.3}
$$

- §8.3–8.4 handle $D\,\delta W_{\rm int}$ → tangent terms $\mathbf K_{\rm c}$ (constitutive) and $\mathbf K_{\sigma}$ (initial-stress/geometric).
- **§8.5** handles $D\,\delta W_{\rm ext}$ → the **load-stiffness** $\mathbf K_{\rm ext}$ (only nonzero for *follower* loads).
- **§8.6** rebuilds everything from a **variational (energy) principle** and uses it to treat **incompressibility** — the source of the equations you asked about.

A one-line mnemonic for §8.6: *incompressibility is a constraint; a pure-displacement element cannot satisfy it without locking; so we enrich the energy functional with extra fields (pressure $p$, dilatation $\bar J$) and take stationarity with respect to each. Each stationarity condition is one of the equations below.*

---

## 1. Notation and prerequisite identities (book notation)

**Index convention.** Upper-case indices $I,J,K,L$ are *material* (reference) components; lower-case $i,j,k,l$ are *spatial* (current) components. Summation over repeated indices is implied.

**Kinematics.**

$$
\boldsymbol x=\boldsymbol\phi(\boldsymbol X,t),\qquad
\boldsymbol F=\frac{\partial\boldsymbol x}{\partial\boldsymbol X},\quad F_{iI}=\frac{\partial x_i}{\partial X_I},\qquad
J=\det\boldsymbol F,
$$

$$
\boldsymbol C=\boldsymbol F^{T}\boldsymbol F,\ \ C_{IJ}=F_{iI}F_{iJ},\qquad
\boldsymbol E=\tfrac12(\boldsymbol C-\boldsymbol I),\ \ E_{IJ}=\tfrac12(C_{IJ}-\delta_{IJ}),
$$

$$
\boldsymbol\nabla_0(\cdot)=\frac{\partial(\cdot)}{\partial\boldsymbol X},\qquad
\boldsymbol\nabla(\cdot)=\frac{\partial(\cdot)}{\partial\boldsymbol x},\qquad
\mathrm{div}\,\boldsymbol u=\frac{\partial u_i}{\partial x_i}=\mathrm{tr}(\boldsymbol\nabla\boldsymbol u).
$$

The **small (linear) strain** built on an increment $\boldsymbol u$ and the **rate of deformation** built on $\delta\boldsymbol v$:

$$
\boldsymbol\varepsilon=\tfrac12\big(\boldsymbol\nabla\boldsymbol u+(\boldsymbol\nabla\boldsymbol u)^{T}\big),\qquad
\delta\boldsymbol d=\tfrac12\big(\boldsymbol\nabla\delta\boldsymbol v+(\boldsymbol\nabla\delta\boldsymbol v)^{T}\big).
\tag{8.11a,b}
$$

### 1.1 Linearization (directional-derivative) identities — Chapter 4

$$
D\boldsymbol F[\boldsymbol u]=\frac{\partial\boldsymbol u}{\partial\boldsymbol X}=\boldsymbol\nabla_0\boldsymbol u=(\boldsymbol\nabla\boldsymbol u)\boldsymbol F,
\tag{4.69, 4.70}
$$

$$
D\boldsymbol E[\boldsymbol u]=\tfrac12\boldsymbol F^{T}\!\big[\boldsymbol\nabla\boldsymbol u+(\boldsymbol\nabla\boldsymbol u)^{T}\big]\boldsymbol F=\boldsymbol F^{T}\boldsymbol\varepsilon\,\boldsymbol F=\boldsymbol\phi_*^{-1}[\boldsymbol\varepsilon],
\tag{4.71, 4.72}
$$

$$
D\boldsymbol C[\boldsymbol u]=2\boldsymbol F^{T}\boldsymbol\varepsilon\,\boldsymbol F=2\,D\boldsymbol E[\boldsymbol u]\qquad(\text{since }\boldsymbol C=2\boldsymbol E+\boldsymbol I).
\tag{4.74a}
$$

The **linearized Jacobian** — the single most-used identity in §8.6:

$$
\boxed{\,DJ[\boldsymbol u]=J\,\mathrm{tr}\Big(\boldsymbol F^{-1}\tfrac{\partial\boldsymbol u}{\partial\boldsymbol X}\Big)=J\,\mathrm{tr}\,\boldsymbol\nabla\boldsymbol u=J\,\mathrm{div}\,\boldsymbol u\,}
\tag{4.76}
$$

and equivalently, in terms of the linear strain, $DJ[\boldsymbol u]=J\,\mathrm{tr}\,\boldsymbol\varepsilon$ (4.77). Its rate counterpart, used to push the pressure term to the spatial frame,

$$
\dot J=J\,\mathrm{div}\,\boldsymbol v,\qquad \dot J=\tfrac12 J\,\boldsymbol C^{-1}:\dot{\boldsymbol C}=J\boldsymbol C^{-1}:\dot{\boldsymbol E}.
\tag{4.128, 4.129}
$$

The **volume element**:

$$
dv=J\,dV.
\tag{4.124}
$$

The **second variation of strain** (linearization of $\delta\boldsymbol E=D\boldsymbol E[\delta\boldsymbol v]$ in direction $\boldsymbol u$) — this generates the geometric/initial-stress stiffness:

$$
D\,\delta\dot{\boldsymbol E}[\boldsymbol u]=\tfrac12\big[(\boldsymbol\nabla_0\delta\boldsymbol v)^{T}\boldsymbol\nabla_0\boldsymbol u+(\boldsymbol\nabla_0\boldsymbol u)^{T}\boldsymbol\nabla_0\delta\boldsymbol v\big],
\tag{8.8}
$$

and, because $\boldsymbol S$ is **symmetric**,

$$
\boldsymbol S:D\,\delta\dot{\boldsymbol E}[\boldsymbol u]=\boldsymbol S:\big[(\boldsymbol\nabla_0\boldsymbol u)^{T}\boldsymbol\nabla_0\delta\boldsymbol v\big].
\tag{from 8.8→8.9}
$$

### 1.2 Stress decomposition — §5.5.4

The Cauchy stress splits into **deviatoric** + **hydrostatic (pressure)** parts,

$$
\boldsymbol\sigma=\boldsymbol\sigma'+p\,\boldsymbol I,\qquad p=\tfrac13\,\mathrm{tr}\,\boldsymbol\sigma=\tfrac13\,\boldsymbol\sigma:\boldsymbol I,\qquad \mathrm{tr}\,\boldsymbol\sigma'=0,
\tag{5.49a,b}
$$

and pulls back to the second Piola–Kirchhoff stress as

$$
\boldsymbol S=\boldsymbol S'+pJ\boldsymbol C^{-1},\qquad \boldsymbol S'=J\boldsymbol F^{-1}\boldsymbol\sigma'\boldsymbol F^{-T},\qquad p=\tfrac13 J^{-1}\boldsymbol S:\boldsymbol C.
\tag{5.50b, 5.52b}
$$

### 1.3 Hyperelastic constitution — Chapter 6

$$
\dot\Psi=\frac{\partial\Psi}{\partial\boldsymbol C}:\dot{\boldsymbol C}=\tfrac12\boldsymbol S:\dot{\boldsymbol C},\qquad
\boldsymbol S=2\frac{\partial\Psi}{\partial\boldsymbol C}=\frac{\partial\Psi}{\partial\boldsymbol E},\qquad
D\boldsymbol S[\boldsymbol u]=\boldsymbol{\mathcal C}:D\boldsymbol E[\boldsymbol u],\ \ \boldsymbol{\mathcal C}=2\frac{\partial\boldsymbol S}{\partial\boldsymbol C}.
\tag{6.7, 6.9}
$$

For **(nearly) incompressible** materials the energy is split into a **distortional** part $\hat\Psi$ (a function of the distortional $\hat{\boldsymbol C}=III_{\boldsymbol C}^{-1/3}\boldsymbol C$) and a **volumetric** part $U(J)$:

$$
\Psi(\boldsymbol C)=\hat\Psi(\boldsymbol C)+U(J),\qquad U(J)=\tfrac12\kappa(J-1)^2 .
\tag{6.60, 6.61}
$$

Differentiating gives a *deviatoric* + *pressure* stress and identifies the pressure with the volumetric derivative:

$$
\boldsymbol S=2\frac{\partial\hat\Psi}{\partial\boldsymbol C}+pJ\boldsymbol C^{-1},\qquad
\boldsymbol S'=2\frac{\partial\hat\Psi}{\partial\boldsymbol C},\qquad
p=\frac{dU}{dJ}\ \big(=\kappa(J-1)\big).
\tag{6.51, 6.62, 6.63, 6.64}
$$

The **material elasticity tensor** splits accordingly:

$$
\boldsymbol{\mathcal C}=2\frac{\partial\boldsymbol S}{\partial\boldsymbol C}=\hat{\boldsymbol{\mathcal C}}+\boldsymbol{\mathcal C}_p,\qquad
\hat{\boldsymbol{\mathcal C}}=2\frac{\partial\boldsymbol S'}{\partial\boldsymbol C}=4\frac{\partial^2\hat\Psi}{\partial\boldsymbol C\,\partial\boldsymbol C},\qquad
\boldsymbol{\mathcal C}_p=2p\frac{\partial(J\boldsymbol C^{-1})}{\partial\boldsymbol C}.
\tag{6.56}
$$

### 1.4 Two derivative identities that produce $\boldsymbol{\mathcal C}_p$

These standard tensor-calculus results (book Ch. 2/6) are needed for (8.37c) and (8.57). With $J=(\det\boldsymbol C)^{1/2}$,

$$
\frac{\partial J}{\partial C_{KL}}=\tfrac12 J\,C^{-1}_{KL},\qquad
\frac{\partial C^{-1}_{IJ}}{\partial C_{KL}}=-\tfrac12\big(C^{-1}_{IK}C^{-1}_{JL}+C^{-1}_{IL}C^{-1}_{JK}\big)\equiv-\mathcal I_{IJKL}.
\tag{$\ast$}
$$

Hence, by the product rule,

$$
\frac{\partial(JC^{-1}_{IJ})}{\partial C_{KL}}
=\frac{\partial J}{\partial C_{KL}}C^{-1}_{IJ}+J\frac{\partial C^{-1}_{IJ}}{\partial C_{KL}}
=\tfrac12 J\,C^{-1}_{IJ}C^{-1}_{KL}-J\,\mathcal I_{IJKL}
=\tfrac12 J\big[C^{-1}_{IJ}C^{-1}_{KL}-2\mathcal I_{IJKL}\big],
$$

so that

$$
\boxed{\ \boldsymbol{\mathcal C}_p=2p\frac{\partial(J\boldsymbol C^{-1})}{\partial\boldsymbol C}=pJ\big[\boldsymbol C^{-1}\!\otimes\!\boldsymbol C^{-1}-2\boldsymbol{\mathcal I}\big]\ }
\tag{8.37c}
$$

with $(\boldsymbol C^{-1}\!\otimes\!\boldsymbol C^{-1})_{IJKL}=C^{-1}_{IJ}C^{-1}_{KL}$ and $\mathcal I_{IJKL}=\tfrac12(C^{-1}_{IK}C^{-1}_{JL}+C^{-1}_{IL}C^{-1}_{JK})$.

### 1.5 Three push-forward identities (used everywhere in §8.6)

These three little lemmas convert *material* integrands into *spatial* ones. Prove each once; reuse forever.

**(L1)  Deviatoric stress power is invariant under push-forward.**
With $\boldsymbol S'=J\boldsymbol F^{-1}\boldsymbol\sigma'\boldsymbol F^{-T}$ (5.50b) and $D\boldsymbol E[\delta\boldsymbol v]=\boldsymbol F^{T}\delta\boldsymbol d\,\boldsymbol F$ (8.11b):

$$
S'_{IJ}\,DE_{IJ}[\delta\boldsymbol v]
=\big(JF^{-1}_{Ii}\sigma'_{ij}F^{-1}_{Jj}\big)\big(F_{kI}\delta d_{kl}F_{lJ}\big)
=J\sigma'_{ij}\delta d_{kl}\underbrace{(F_{kI}F^{-1}_{Ii})}_{\delta_{ki}}\underbrace{(F_{lJ}F^{-1}_{Jj})}_{\delta_{lj}}
=J\,\sigma'_{ij}\delta d_{ij},
$$

therefore, using $dv=J\,dV$,

$$
\boxed{\ \int_V\boldsymbol S':D\boldsymbol E[\delta\boldsymbol v]\,dV=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv\ }
\tag{L1}
$$

**(L2)  The "$J\boldsymbol C^{-1}$" contraction is the divergence.**
With $C^{-1}_{IJ}=F^{-1}_{Im}F^{-1}_{Jm}$,

$$
JC^{-1}_{IJ}\,DE_{IJ}[\delta\boldsymbol v]
=JC^{-1}_{IJ}F_{kI}\delta d_{kl}F_{lJ}
=J\,\delta d_{kl}\underbrace{(F_{kI}F^{-1}_{Im})(F_{lJ}F^{-1}_{Jm})}_{\delta_{km}\delta_{lm}=\delta_{kl}}
=J\,\delta d_{kk}=J\,\mathrm{tr}\,\delta\boldsymbol d=J\,\mathrm{div}\,\delta\boldsymbol v.
$$

$$
\boxed{\ J\boldsymbol C^{-1}:D\boldsymbol E[\delta\boldsymbol v]=J\,\mathrm{div}\,\delta\boldsymbol v\quad\Longrightarrow\quad \int_V J\boldsymbol C^{-1}:D\boldsymbol E[\delta\boldsymbol v]\,dV=\int_v\mathrm{div}\,\delta\boldsymbol v\,dv\ }
\tag{L2}
$$

**(L3)  Divergence is the trace of $\delta\boldsymbol d$.**  Because $2\delta\boldsymbol d=\boldsymbol\nabla\delta\boldsymbol v+(\boldsymbol\nabla\delta\boldsymbol v)^T$,

$$
\mathrm{tr}\,\delta\boldsymbol d=\mathrm{tr}(\boldsymbol\nabla\delta\boldsymbol v)=\mathrm{div}\,\delta\boldsymbol v=\boldsymbol I:\delta\boldsymbol d.
\tag{L3}
$$

---

## 2. §8.5 — Linearized External Virtual Work

The external virtual work (8.4b) is $\displaystyle\delta W_{\rm ext}=\int_v\boldsymbol f\cdot\delta\boldsymbol v\,dv+\int_{\partial v}\boldsymbol t\cdot\delta\boldsymbol v\,da$. The question §8.5 answers is: **does the load contribute to the tangent stiffness?** The answer depends on whether the load *follows* the deforming body.

### 2.1 Body forces (§8.5.1) — dead load gives **no** stiffness

For gravity, $\boldsymbol f=\rho\boldsymbol g$. Using mass conservation $\rho=\rho_0/J$ (4.59) and $dv=J\,dV$,

$$
\delta W^{\boldsymbol f}_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=\int_v\frac{\rho_0}{J}\,\boldsymbol g\cdot\delta\boldsymbol v\,dv
=\int_V\frac{\rho_0}{J}\,\boldsymbol g\cdot\delta\boldsymbol v\,J\,dV
=\int_V\rho_0\,\boldsymbol g\cdot\delta\boldsymbol v\,dV .
\tag{8.17}
$$

The right-hand side contains **only reference quantities** ($\rho_0$, $\boldsymbol g$, $\delta\boldsymbol v$, $dV$ — none depend on the current configuration). Therefore

$$
D\,\delta W^{\boldsymbol f}_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]=0 .
$$

*Intuition.* The total weight of the body is fixed; gravity neither rotates nor rescales as the body deforms, so a dead body force is *configuration-independent* and adds nothing to the stiffness.

### 2.2 Surface (uniform pressure) forces (§8.5.2) — follower load gives **load stiffness**

A uniform pressure $p$ exerts a traction $\boldsymbol t=p\boldsymbol n$ that *always points along the current normal $\boldsymbol n$ and is scaled by the current area $da$* — both of which move with the body. Hence

$$
\delta W^{p}_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=\int_a p\,\boldsymbol n\cdot\delta\boldsymbol v\,da .
\tag{8.18}
$$

Parametrize the loaded surface by $(\xi,\eta)$ (think of it as one isoparametric element). The current normal and area element are

$$
\boldsymbol n=\frac{\partial\boldsymbol x/\partial\xi\times\partial\boldsymbol x/\partial\eta}{\|\partial\boldsymbol x/\partial\xi\times\partial\boldsymbol x/\partial\eta\|},\qquad
da=\Big\|\frac{\partial\boldsymbol x}{\partial\xi}\times\frac{\partial\boldsymbol x}{\partial\eta}\Big\|\,d\xi\,d\eta .
\tag{8.19}
$$

The norm **cancels** in the product $\boldsymbol n\,da=(\partial\boldsymbol x/\partial\xi\times\partial\boldsymbol x/\partial\eta)\,d\xi\,d\eta$, leaving the clean parametric form

$$
\delta W^{p}_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=\int_{A_\xi}p\,\delta\boldsymbol v\cdot\Big(\frac{\partial\boldsymbol x}{\partial\xi}\times\frac{\partial\boldsymbol x}{\partial\eta}\Big)\,d\xi\,d\eta .
\tag{8.20}
$$

**Linearization.** Only $\partial\boldsymbol x/\partial\xi$ and $\partial\boldsymbol x/\partial\eta$ depend on the motion, and they linearize to $\partial\boldsymbol u/\partial\xi$ and $\partial\boldsymbol u/\partial\eta$. The product rule on the scalar triple product gives two terms:

$$
D\,\delta W^{p}_{\rm ext}[\boldsymbol u]
=\int_{A_\xi}p\Big[\delta\boldsymbol v\cdot\Big(\tfrac{\partial\boldsymbol u}{\partial\xi}\times\tfrac{\partial\boldsymbol x}{\partial\eta}\Big)+\delta\boldsymbol v\cdot\Big(\tfrac{\partial\boldsymbol x}{\partial\xi}\times\tfrac{\partial\boldsymbol u}{\partial\eta}\Big)\Big]d\xi\,d\eta .
$$

Now use the cyclic identity $\boldsymbol a\cdot(\boldsymbol b\times\boldsymbol c)=\boldsymbol b\cdot(\boldsymbol c\times\boldsymbol a)=\boldsymbol c\cdot(\boldsymbol a\times\boldsymbol b)$ on each term:

- $\delta\boldsymbol v\cdot(\tfrac{\partial\boldsymbol x}{\partial\xi}\times\tfrac{\partial\boldsymbol u}{\partial\eta})=\tfrac{\partial\boldsymbol x}{\partial\xi}\cdot(\tfrac{\partial\boldsymbol u}{\partial\eta}\times\delta\boldsymbol v)$,
- $\delta\boldsymbol v\cdot(\tfrac{\partial\boldsymbol u}{\partial\xi}\times\tfrac{\partial\boldsymbol x}{\partial\eta})=\tfrac{\partial\boldsymbol x}{\partial\eta}\cdot(\delta\boldsymbol v\times\tfrac{\partial\boldsymbol u}{\partial\xi})=-\tfrac{\partial\boldsymbol x}{\partial\eta}\cdot(\tfrac{\partial\boldsymbol u}{\partial\xi}\times\delta\boldsymbol v)$,

giving the book's form

$$
D\,\delta W^{p}_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]
=\int_{A_\xi}p\Big[\frac{\partial\boldsymbol x}{\partial\xi}\cdot\Big(\frac{\partial\boldsymbol u}{\partial\eta}\times\delta\boldsymbol v\Big)-\frac{\partial\boldsymbol x}{\partial\eta}\cdot\Big(\frac{\partial\boldsymbol u}{\partial\xi}\times\delta\boldsymbol v\Big)\Big]d\xi\,d\eta .
\tag{8.21}
$$

**Symmetry.** Equation (8.21) is **unsymmetric** in $\boldsymbol u\leftrightarrow\delta\boldsymbol v$ — a follower-pressure load generally produces a *nonsymmetric* tangent. However, using the surface integration theorem (book §2.4.2; Example 8.2) one rewrites (8.21) as

$$
D\,\delta W^{p}_{\rm ext}[\boldsymbol u]
=\int_{A_\xi}p\Big[\frac{\partial\boldsymbol x}{\partial\xi}\cdot\Big(\frac{\partial\delta\boldsymbol v}{\partial\eta}\times\boldsymbol u\Big)-\frac{\partial\boldsymbol x}{\partial\eta}\cdot\Big(\frac{\partial\delta\boldsymbol v}{\partial\xi}\times\boldsymbol u\Big)\Big]d\xi\,d\eta
+\oint_{\partial A_\xi}p(\boldsymbol u\times\delta\boldsymbol v)\cdot\Big(\nu_\eta\frac{\partial\boldsymbol x}{\partial\xi}-\nu_\xi\frac{\partial\boldsymbol x}{\partial\eta}\Big)dl .
\tag{8.22}
$$

If the loaded boundary $\partial a$ is **closed or fixed** (so $\boldsymbol u=\delta\boldsymbol v=\boldsymbol 0$ on $\partial A_\xi$), the line integral vanishes. Averaging (8.21) and (8.22) then yields a **symmetric** load stiffness:

$$
D\,\delta W^{p}_{\rm ext}[\boldsymbol u]
=\tfrac12\int_{A_\xi}p\,\frac{\partial\boldsymbol x}{\partial\xi}\cdot\Big[\Big(\tfrac{\partial\boldsymbol u}{\partial\eta}\times\delta\boldsymbol v\Big)+\Big(\tfrac{\partial\delta\boldsymbol v}{\partial\eta}\times\boldsymbol u\Big)\Big]d\xi\,d\eta
-\tfrac12\int_{A_\xi}p\,\frac{\partial\boldsymbol x}{\partial\eta}\cdot\Big[\Big(\tfrac{\partial\boldsymbol u}{\partial\xi}\times\delta\boldsymbol v\Big)+\Big(\tfrac{\partial\delta\boldsymbol v}{\partial\xi}\times\boldsymbol u\Big)\Big]d\xi\,d\eta .
\tag{8.23}
$$

*Intuition.* A pressure load is a **follower load**: as the surface tilts and stretches, the force changes direction and magnitude, so it stores/releases work during the increment — that is exactly a stiffness. The asymmetry of (8.21) reflects "configuration-dependent loading"; only when the load wraps a closed boundary (or that boundary is held) does the system remain conservative and the stiffness symmetric.

---

## 3. §8.6.1 — Total potential energy (the variational backbone)

Define the **total potential energy** functional (dead loads assumed):

$$
\Pi(\boldsymbol\phi)=\int_V\Psi(\boldsymbol C)\,dV-\int_V\boldsymbol f_0\cdot\boldsymbol\phi\,dV-\int_{\partial V}\boldsymbol t_0\cdot\boldsymbol\phi\,dA .
\tag{8.24}
$$

Its stationarity reproduces virtual work:

$$
D\Pi(\boldsymbol\phi)[\delta\boldsymbol v]=\int_V\frac{\partial\Psi}{\partial\boldsymbol C}:D\boldsymbol C[\delta\boldsymbol v]\,dV-\int_V\boldsymbol f_0\cdot\delta\boldsymbol v\,dV-\int_{\partial V}\boldsymbol t_0\cdot\delta\boldsymbol v\,dA
=\int_V\boldsymbol S:D\boldsymbol E[\delta\boldsymbol v]\,dV-\cdots=\delta W(\boldsymbol\phi,\delta\boldsymbol v),
\tag{8.25, 8.26}
$$

where $\boldsymbol S=2\partial\Psi/\partial\boldsymbol C$ (6.7) was used. Consequently the **tangent is the second variation**, automatically symmetric:

$$
D\,\delta W(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]=D^2\Pi(\boldsymbol\phi)[\delta\boldsymbol v,\boldsymbol u].
\tag{8.27}
$$

This is *why* the displacement stiffness is symmetric, and it is the template for all of §8.6: **add fields to $\Pi$, take stationarity, read off equations.**

---

## 4. §8.6.2 + DERIVATION OF (8.32)

### 4.1 The Lagrange-multiplier functional

For an incompressible material the constitutive response depends only on the **distortional** deformation, so $\hat\Psi(\boldsymbol C)=\Psi(\hat{\boldsymbol C})$, and the constraint $J=1$ must be imposed explicitly. Augment (8.24) with a Lagrange multiplier $p$ (which will turn out to be the pressure):

$$
\Pi_L(\boldsymbol\phi,p)=\hat\Pi(\boldsymbol\phi)+\int_V p(J-1)\,dV,
\tag{8.28}
$$

$$
\hat\Pi(\boldsymbol\phi)=\int_V\hat\Psi(\boldsymbol C)\,dV-\int_V\boldsymbol f_0\cdot\boldsymbol\phi\,dV-\int_{\partial V}\boldsymbol t_0\cdot\boldsymbol\phi\,dA,\qquad \hat\Psi(\boldsymbol C)=\Psi(\hat{\boldsymbol C}).
\tag{8.29}
$$

**Stationarity w.r.t. $p$** (constraint enforcement). Only the multiplier term depends on $p$:

$$
D\Pi_L(\boldsymbol\phi,p)[\delta p]=\int_V\delta p\,(J-1)\,dV=0\quad\Longrightarrow\quad J=1.
\tag{8.30}
$$

**Stationarity w.r.t. the motion $\boldsymbol\phi$** in direction $\delta\boldsymbol v$:

$$
D\Pi_L(\boldsymbol\phi,p)[\delta\boldsymbol v]=D\hat\Pi(\boldsymbol\phi)[\delta\boldsymbol v]+\int_V p\,DJ[\delta\boldsymbol v]\,dV=0 .
\tag{8.31}
$$

### 4.2 Deriving (8.32a) — assemble the raw derivative

Differentiate each piece of $\hat\Pi$:

- **Stored energy.** $dV$ is fixed during linearization, so by the chain rule
$$
D\!\left(\int_V\hat\Psi\,dV\right)[\delta\boldsymbol v]=\int_V\frac{\partial\hat\Psi}{\partial\boldsymbol C}:D\boldsymbol C[\delta\boldsymbol v]\,dV .
$$
- **Loads.** Since $D\boldsymbol\phi[\delta\boldsymbol v]=\delta\boldsymbol v$ and $\boldsymbol f_0,\boldsymbol t_0$ are deformation-independent,
$$
D\!\left(-\int_V\boldsymbol f_0\cdot\boldsymbol\phi\,dV-\int_{\partial V}\boldsymbol t_0\cdot\boldsymbol\phi\,dA\right)[\delta\boldsymbol v]
=-\int_V\boldsymbol f_0\cdot\delta\boldsymbol v\,dV-\int_{\partial V}\boldsymbol t_0\cdot\delta\boldsymbol v\,dA=-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v).
$$
- **Constraint term.** By (4.76), $DJ[\delta\boldsymbol v]=J\,\mathrm{div}\,\delta\boldsymbol v$, hence $\displaystyle\int_V p\,DJ[\delta\boldsymbol v]\,dV=\int_V Jp\,\mathrm{div}\,\delta\boldsymbol v\,dV$.

Collecting,

$$
\boxed{\,D\Pi_L(\boldsymbol\phi,p)[\delta\boldsymbol v]=\int_V\frac{\partial\hat\Psi}{\partial\boldsymbol C}:D\boldsymbol C[\delta\boldsymbol v]\,dV+\int_V Jp\,\mathrm{div}\,\delta\boldsymbol v\,dV-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v).}
\tag{8.32a}
$$

### 4.3 (8.32a) → (8.32b) — introduce the deviatoric stress, push the pressure term

**First term.** In index notation, with $D\boldsymbol C[\delta\boldsymbol v]=2D\boldsymbol E[\delta\boldsymbol v]$ (4.74a) and $\boldsymbol S'=2\,\partial\hat\Psi/\partial\boldsymbol C$ (6.51):

$$
\frac{\partial\hat\Psi}{\partial C_{IJ}}\,DC_{IJ}[\delta\boldsymbol v]
=\frac{\partial\hat\Psi}{\partial C_{IJ}}\,2\,DE_{IJ}[\delta\boldsymbol v]
=\Big(2\frac{\partial\hat\Psi}{\partial C_{IJ}}\Big)DE_{IJ}[\delta\boldsymbol v]
=S'_{IJ}\,DE_{IJ}[\delta\boldsymbol v]=\boldsymbol S':D\boldsymbol E[\delta\boldsymbol v].
$$

**Second term.** $dv=J\,dV$ converts the material integral to a spatial one: $\displaystyle\int_V Jp\,\mathrm{div}\,\delta\boldsymbol v\,dV=\int_v p\,\mathrm{div}\,\delta\boldsymbol v\,dv$. Thus

$$
D\Pi_L(\boldsymbol\phi,p)[\delta\boldsymbol v]=\int_V\boldsymbol S':D\boldsymbol E[\delta\boldsymbol v]\,dV+\int_v p\,\mathrm{div}\,\delta\boldsymbol v\,dv-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v).
\tag{8.32b}
$$

### 4.4 (8.32b) → (8.32c) — push everything to the spatial frame

By Lemma **(L1)**, $\displaystyle\int_V\boldsymbol S':D\boldsymbol E[\delta\boldsymbol v]\,dV=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv$.
By Lemma **(L3)**, $\mathrm{div}\,\delta\boldsymbol v=\boldsymbol I:\delta\boldsymbol d$, so $\displaystyle\int_v p\,\mathrm{div}\,\delta\boldsymbol v\,dv=\int_v p\boldsymbol I:\delta\boldsymbol d\,dv$. Therefore

$$
D\Pi_L(\boldsymbol\phi,p)[\delta\boldsymbol v]=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv+\int_v p\boldsymbol I:\delta\boldsymbol d\,dv-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v).
\tag{8.32c}
$$

### 4.5 (8.32c) → (8.32d) — recompose the Cauchy stress

Add the two spatial integrands and use the decomposition $\boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I$ (5.49a):

$$
\boldsymbol\sigma':\delta\boldsymbol d+p\boldsymbol I:\delta\boldsymbol d=(\boldsymbol\sigma'+p\boldsymbol I):\delta\boldsymbol d=\boldsymbol\sigma:\delta\boldsymbol d,
$$

giving the principle of virtual work

$$
\boxed{\,D\Pi_L(\boldsymbol\phi,p)[\delta\boldsymbol v]=\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=0.\,}
\tag{8.32d}
$$

**Interpretation.** Equation (8.32c) *proves* that the Lagrange multiplier is exactly the hydrostatic pressure: the term $p\boldsymbol I:\delta\boldsymbol d$ is the spherical (pressure) contribution to the stress power, so $p$ is the spherical part of $\boldsymbol\sigma$. The multiplier introduced abstractly in (8.28) has acquired clear physical meaning.

### 4.6 The companion linearizations (8.33–8.39) — for completeness

For Newton–Raphson on the two-field problem $(\boldsymbol\phi,p)$, both (8.30) and (8.32) are linearized:

$$
D^2\Pi_L[\delta p,\Delta p]=0,\qquad D^2\Pi_L[\delta p,\boldsymbol u]=\int_v\delta p\,\mathrm{div}\,\boldsymbol u\,dv,
\tag{8.33}
$$

$$
D^2\Pi_L[\delta\boldsymbol v,\Delta p]=\int_v\Delta p\,\mathrm{div}\,\delta\boldsymbol v\,dv,
\tag{8.34}
$$

(the symmetry of (8.33b) and (8.34) gives a symmetric tangent), and the $\boldsymbol\phi$–$\boldsymbol\phi$ block, reverting to the material description $\boldsymbol S=\boldsymbol S'+pJ\boldsymbol C^{-1}$ (8.35),

$$
D^2\Pi_L[\delta\boldsymbol v,\boldsymbol u]=\int_V D\boldsymbol E[\delta\boldsymbol v]:\boldsymbol{\mathcal C}:D\boldsymbol E[\boldsymbol u]\,dV+\int_V\boldsymbol S:\big[(\boldsymbol\nabla_0\boldsymbol u)^{T}\boldsymbol\nabla_0\delta\boldsymbol v\big]\,dV,
\tag{8.36}
$$

with $\boldsymbol{\mathcal C}=\hat{\boldsymbol{\mathcal C}}+\boldsymbol{\mathcal C}_p$ (8.37). Note: **here $p$ is an independent variable held fixed during the $\boldsymbol\phi$-linearization**, so no $Dp[\boldsymbol u]$ appears in (8.36); the coupling is carried by the separate block (8.34). Contrast this with the mean-dilatation case (8.57) below, where $p$ has been *condensed* into a function of $\boldsymbol\phi$ and the coupling re-enters the $\boldsymbol\phi$–$\boldsymbol\phi$ block. The spatial form of (8.36) is

$$
D^2\Pi_L[\delta\boldsymbol v,\boldsymbol u]=\int_v\delta\boldsymbol d:\mathsf{c}:\boldsymbol\varepsilon\,dv+\int_v\boldsymbol\sigma:\big[(\boldsymbol\nabla\boldsymbol u)^{T}\boldsymbol\nabla\delta\boldsymbol v\big]\,dv,\qquad \mathsf{c}=\hat{\mathsf c}+\mathsf c_p .
\tag{8.38, 8.39}
$$

---

## 5. §8.6.3 — Penalty / perturbed Lagrangian (context for Exercise 8.5)

Penalty methods eliminate $p$ as an independent unknown. Perturb (8.28):

$$
\Pi_P(\boldsymbol\phi,p)=\Pi_L(\boldsymbol\phi,p)-\int_V\frac{1}{2\kappa}p^2\,dV,\qquad \Pi_P\to\Pi_L\ \text{as}\ \kappa\to\infty .
\tag{8.40}
$$

**Stationarity w.r.t. $p$:**

$$
D\Pi_P(\boldsymbol\phi,p)[\delta p]=\int_V\delta p\Big[(J-1)-\frac{p}{\kappa}\Big]\,dV=0 .
\tag{8.41}
$$

Enforcing this **pointwise** (for arbitrary $\delta p$) gives the *nearly incompressible* constitutive relation

$$
p=\kappa(J-1),
\tag{8.42}
$$

i.e. $\kappa$ plays the role of the **bulk modulus** (cf. 6.64). The $\boldsymbol\phi$-stationarity is again identical to virtual work (8.32-form), with the spatial tangent modulus now $\mathsf c=\hat{\mathsf c}+\mathsf c_p+\mathsf c_\kappa$ (8.43). Exercise 8.5 (Section 8 below) shows what happens if (8.41) is enforced **not pointwise but with a single constant $p$ per element**.

---

## 6. §8.6.4 + DERIVATION OF (8.47), (8.48), (8.49)

### 6.1 The Hu–Washizu three-field functional

Pure-displacement (or even the two-field Lagrange) elements **lock**: the discretized kinematics cannot distort while satisfying $J=1$ at every point, producing catastrophic artificial stiffening. The cure is to let the **volumetric** response be described by an *independent* dilatation field $\bar J$, tied to the true $J$ by a Lagrange multiplier $p$. First split the energy into distortional + volumetric (8.44),

$$
\Pi(\boldsymbol\phi)=\int_V\hat\Psi(\boldsymbol C)\,dV+\int_V U(J)\,dV-\Pi_{\rm ext}(\boldsymbol\phi),
$$

then promote $\bar J$ to an independent variable and enforce $\bar J=J$ weakly:

$$
\boxed{\ \Pi_{HW}(\boldsymbol\phi,\bar J,p)=\int_V\hat\Psi(\boldsymbol C)\,dV+\int_V U(\bar J)\,dV+\int_V p\,(J-\bar J)\,dV-\Pi_{\rm ext}(\boldsymbol\phi).\ }
\tag{8.45}
$$

Three independent fields → three stationarity conditions.

### 6.2 Stationarity w.r.t. the motion $\boldsymbol\phi$ → (8.47)

Only $\hat\Psi(\boldsymbol C)$, $p\,J$ and $\Pi_{\rm ext}$ depend on $\boldsymbol\phi$. Differentiating (note $D\bar J[\delta\boldsymbol v]=0$ because $\bar J$ is an *independent* field, not a function of $\boldsymbol\phi$):

$$
D\Pi_{HW}(\boldsymbol\phi,\bar J,p)[\delta\boldsymbol v]=\int_V\frac{\partial\hat\Psi}{\partial\boldsymbol C}:D\boldsymbol C[\delta\boldsymbol v]\,dV+\int_V p\,DJ[\delta\boldsymbol v]\,dV-D\Pi_{\rm ext}(\boldsymbol\phi)[\delta\boldsymbol v].
\tag{8.46}
$$

This is **structurally identical to (8.31)/(8.32a)** — the same $\hat\Psi$, the same $p\,DJ[\delta\boldsymbol v]$. So the algebra of §4.2–4.5 (Lemmas L1–L3, $\boldsymbol S'=2\partial\hat\Psi/\partial\boldsymbol C$, $\boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I$) carries over verbatim:

$$
\int_V\frac{\partial\hat\Psi}{\partial\boldsymbol C}:D\boldsymbol C[\delta\boldsymbol v]\,dV+\int_V p\,DJ[\delta\boldsymbol v]\,dV
=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv+\int_v p\boldsymbol I:\delta\boldsymbol d\,dv
=\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv .
$$

Hence

$$
\boxed{\ D\Pi_{HW}(\boldsymbol\phi,\bar J,p)[\delta\boldsymbol v]=\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=0.\ }
\tag{8.47}
$$

The *only* difference from (8.32) is that here $p$ is the multiplier enforcing $J=\bar J$ (volumetric tying), not $J=1$.

### 6.3 Stationarity w.r.t. the dilatation $\bar J$ → (8.48)

Only $U(\bar J)$ and $-p\bar J$ depend on $\bar J$. With $DU(\bar J)[\delta\bar J]=(dU/d\bar J)\,\delta\bar J$ and $D(-p\bar J)[\delta\bar J]=-p\,\delta\bar J$:

$$
D\Pi_{HW}(\boldsymbol\phi,\bar J,p)[\delta\bar J]=\int_V\Big(\frac{dU}{d\bar J}-p\Big)\delta\bar J\,dV=0 .
\tag{8.48}
$$

For arbitrary $\delta\bar J$ this is the **constitutive equation for the pressure**, $\,p=dU/d\bar J\,$.

### 6.4 Stationarity w.r.t. the multiplier $p$ → (8.49)

Only $p\,(J-\bar J)$ depends on $p$:

$$
D\Pi_{HW}(\boldsymbol\phi,\bar J,p)[\delta p]=\int_V(J-\bar J)\,\delta p\,dV=0 .
\tag{8.49}
$$

For arbitrary $\delta p$ this is the **kinematic tying** $\,\bar J=J\,$.

**Reading the trio together.** (8.49) says the independent dilatation equals the real one; (8.48) says the pressure is the volumetric energy derivative evaluated at that dilatation; (8.47) is ordinary equilibrium with $\boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I$. If one naively discretizes $\bar J$, $p$ with the *same* interpolation as $\boldsymbol\phi$, nothing is gained and locking persists; choosing **lower-order (e.g. constant) interpolations** for $\bar J,p$ is what defeats locking. The simplest choice — $\bar J,p$ *constant per element* — is the **mean dilatation method** (§8.6.5).

---

## 7. §8.6.5 + DERIVATION OF (8.55) and (8.57)

### 7.1 From Hu–Washizu to mean dilatation

Take $p,\bar J,\delta p,\delta\bar J$ **constant** over the integration volume $V$ (one value per element). Then (8.48)–(8.49) integrate trivially:

$$
\bar J=\frac1V\int_V J\,dV=\frac{v}{V},\qquad p=\frac{dU}{d\bar J}\Big|_{\bar J=v/V}.
\tag{8.50a,b}
$$

So the surrogate Jacobian $\bar J$ is the **volume-averaged** $J$ (since $\int_V J\,dV=\int_v dv=v$), and the pressure is computed from it. For $U(\bar J)=\tfrac12\kappa(\bar J-1)^2$ (8.51),

$$
p(\bar J)=\kappa\Big(\frac{v-V}{V}\Big).
\tag{8.52}
$$

Substituting this *constant, volume-based* pressure into the equilibrium statement (8.47) gives the **mean dilatation principle of virtual work**:

$$
\delta\overline W(\boldsymbol\phi,\delta\boldsymbol v)=\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=0,\quad \boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I,\quad p=\frac{dU}{d\bar J}\Big|_{\bar J=v/V},
\tag{8.53}
$$

or, pulled back to the reference configuration,

$$
\delta\overline W(\boldsymbol\phi,\delta\boldsymbol v)=\int_V\boldsymbol S:D\boldsymbol E[\delta\boldsymbol v]\,dV-\delta W_{\rm ext}=0,\qquad \boldsymbol S=\boldsymbol S'+pJ\boldsymbol C^{-1}.
\tag{8.54}
$$

### 7.2 DERIVATION OF (8.55) — pull the constant pressure out of the integral

Start from (8.53) and substitute $\boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I$:

$$
\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv+\int_v p\,(\boldsymbol I:\delta\boldsymbol d)\,dv
\stackrel{\rm (L3)}{=}\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv+\int_v p\,\mathrm{div}\,\delta\boldsymbol v\,dv .
$$

Because $p$ is **constant** over $v$, it leaves the integral; introduce the **average divergence** (8.56)

$$
\overline{\mathrm{div}}\,\delta\boldsymbol v=\frac1v\int_v\mathrm{div}\,\delta\boldsymbol v\,dv
\quad\Longrightarrow\quad
\int_v p\,\mathrm{div}\,\delta\boldsymbol v\,dv=p\int_v\mathrm{div}\,\delta\boldsymbol v\,dv=p\,v\,(\overline{\mathrm{div}}\,\delta\boldsymbol v).
$$

Therefore

$$
\boxed{\ \delta\overline W(\boldsymbol\phi,\delta\boldsymbol v)=\int_v\boldsymbol\sigma':\delta\boldsymbol d\,dv+p\,v\,(\overline{\mathrm{div}}\,\delta\boldsymbol v)-\delta W_{\rm ext}(\boldsymbol\phi,\delta\boldsymbol v)=0.\ }
\tag{8.55}
$$

*Intuition.* The deviatoric part is integrated pointwise (it does not lock), while the volumetric part feels only the **element-average** volume change $\overline{\mathrm{div}}\,\delta\boldsymbol v$. Replacing the pointwise constraint by its average is precisely what relieves volumetric locking.

### 7.3 DERIVATION OF (8.57) — linearizing the mean dilatation work

We now linearize the internal part of (8.54),

$$
\delta\overline W_{\rm int}(\boldsymbol\phi,\delta\boldsymbol v)=\int_V\boldsymbol S:D\boldsymbol E[\delta\boldsymbol v]\,dV,\qquad \boldsymbol S=\boldsymbol S'+pJ\boldsymbol C^{-1},
$$

in the direction of an increment $\boldsymbol u$. The integrand $\boldsymbol S:D\boldsymbol E[\delta\boldsymbol v]=S_{IJ}\,DE_{IJ}[\delta\boldsymbol v]$ depends on $\boldsymbol\phi$ through (i) $\boldsymbol S$ (via $\boldsymbol C$ **and** via $p$, which depends on the current volume $v$), and (ii) $D\boldsymbol E[\delta\boldsymbol v]$ (via $\boldsymbol F$). Product rule:

$$
D\big(\boldsymbol S:D\boldsymbol E[\delta\boldsymbol v]\big)[\boldsymbol u]=D\boldsymbol S[\boldsymbol u]:D\boldsymbol E[\delta\boldsymbol v]+\boldsymbol S:D\big(D\boldsymbol E[\delta\boldsymbol v]\big)[\boldsymbol u].
$$

**Geometric (initial-stress) term.** $D(D\boldsymbol E[\delta\boldsymbol v])[\boldsymbol u]=D\,\delta\dot{\boldsymbol E}[\boldsymbol u]$, and by (8.8) plus symmetry of $\boldsymbol S$,

$$
\boldsymbol S:D\,\delta\dot{\boldsymbol E}[\boldsymbol u]=\boldsymbol S:\big[(\boldsymbol\nabla_0\boldsymbol u)^{T}\boldsymbol\nabla_0\delta\boldsymbol v\big].
$$

**Material term.** Differentiate $\boldsymbol S=\boldsymbol S'+pJ\boldsymbol C^{-1}$ treating $p$ as a function of $\boldsymbol\phi$:

$$
D\boldsymbol S[\boldsymbol u]=\underbrace{D\boldsymbol S'[\boldsymbol u]}_{\text{distortional}}+\underbrace{p\,D(J\boldsymbol C^{-1})[\boldsymbol u]}_{\text{pressure, }p\text{ fixed}}+\underbrace{(Dp[\boldsymbol u])\,J\boldsymbol C^{-1}}_{\text{NEW: }p=p(v)} .
$$

Now convert each $\boldsymbol C$-derivative to an $\boldsymbol E$-derivative through $D\boldsymbol C[\boldsymbol u]=2D\boldsymbol E[\boldsymbol u]$:

- $D\boldsymbol S'[\boldsymbol u]=\dfrac{\partial\boldsymbol S'}{\partial\boldsymbol C}:D\boldsymbol C[\boldsymbol u]=2\dfrac{\partial\boldsymbol S'}{\partial\boldsymbol C}:D\boldsymbol E[\boldsymbol u]=\hat{\boldsymbol{\mathcal C}}:D\boldsymbol E[\boldsymbol u]$, with $\hat{\boldsymbol{\mathcal C}}=2\partial\boldsymbol S'/\partial\boldsymbol C$ (6.56);
- $p\,D(J\boldsymbol C^{-1})[\boldsymbol u]=p\dfrac{\partial(J\boldsymbol C^{-1})}{\partial\boldsymbol C}:D\boldsymbol C[\boldsymbol u]=2p\dfrac{\partial(J\boldsymbol C^{-1})}{\partial\boldsymbol C}:D\boldsymbol E[\boldsymbol u]=\boldsymbol{\mathcal C}_p:D\boldsymbol E[\boldsymbol u]$, with $\boldsymbol{\mathcal C}_p=pJ[\boldsymbol C^{-1}\!\otimes\!\boldsymbol C^{-1}-2\boldsymbol{\mathcal I}]$ (8.37c).

Contract with $D\boldsymbol E[\delta\boldsymbol v]$ (the scalar $Dp[\boldsymbol u]$ factors out of its term):

$$
D\boldsymbol S[\boldsymbol u]:D\boldsymbol E[\delta\boldsymbol v]
=D\boldsymbol E[\delta\boldsymbol v]:\big(\hat{\boldsymbol{\mathcal C}}+\boldsymbol{\mathcal C}_p\big):D\boldsymbol E[\boldsymbol u]
+\big(Dp[\boldsymbol u]\big)\big(J\boldsymbol C^{-1}:D\boldsymbol E[\delta\boldsymbol v]\big).
$$

Assembling, and noting that in the mean dilatation method $Dp[\boldsymbol u]$ is **constant over $V$** (so it leaves the integral), the linearized internal virtual work is

$$
\boxed{\;
\begin{aligned}
D\,\delta\overline W_{\rm int}(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]
=\;&\int_V D\boldsymbol E[\delta\boldsymbol v]:\big(\hat{\boldsymbol{\mathcal C}}+\boldsymbol{\mathcal C}_p\big):D\boldsymbol E[\boldsymbol u]\,dV\\[2pt]
&+\int_V\boldsymbol S:\big[(\boldsymbol\nabla_0\boldsymbol u)^{T}\boldsymbol\nabla_0\delta\boldsymbol v\big]\,dV
+\big(Dp[\boldsymbol u]\big)\!\int_V D\boldsymbol E[\delta\boldsymbol v]:J\boldsymbol C^{-1}\,dV .
\end{aligned}\;}
\tag{8.57}
$$

The intermediate book line is exactly our middle step:

$$
D\,\delta\overline W_{\rm int}[\boldsymbol u]
=\int_V D\boldsymbol E[\delta\boldsymbol v]:2\Big(\frac{\partial\boldsymbol S'}{\partial\boldsymbol C}+p\frac{\partial(J\boldsymbol C^{-1})}{\partial\boldsymbol C}\Big):D\boldsymbol E[\boldsymbol u]\,dV
+\int_V\big(D\boldsymbol E[\delta\boldsymbol v]:J\boldsymbol C^{-1}\big)Dp[\boldsymbol u]\,dV
+\int_V\boldsymbol S:D\,\delta\dot{\boldsymbol E}[\boldsymbol u]\,dV .
$$

**The three terms of (8.57), physically:**
1. **Constitutive tangent** $\hat{\boldsymbol{\mathcal C}}+\boldsymbol{\mathcal C}_p$ — distortional stiffness + the pressure's geometric contribution at fixed $p$ (the same modulus as 8.36/8.37).
2. **Initial-stress (geometric) stiffness** $\boldsymbol S:[(\boldsymbol\nabla_0\boldsymbol u)^T\boldsymbol\nabla_0\delta\boldsymbol v]$ — present whenever the body is stressed.
3. **Dilatation / pressure–volume coupling** $Dp[\boldsymbol u]\int_V D\boldsymbol E[\delta\boldsymbol v]:J\boldsymbol C^{-1}\,dV$ — the genuinely new term, arising because in mean dilatation the pressure is an *explicit function of the current element volume*.

**Why (8.57) differs from (8.36).** In the Lagrange/Hu–Washizu form with an independent $p$, the pressure is frozen while linearizing $\boldsymbol\phi$, so term 3 is absent and the coupling lives in a separate off-diagonal block (8.34). The mean dilatation method has already *condensed* $p=dU/d\bar J|_{\bar J=v/V}$, making $p=p(\boldsymbol\phi)$; term 3 is precisely that condensation re-entering the displacement tangent.

### 7.4 Closing the loop (8.58–8.61) — the spatial, symmetric form

Push term 3 to the spatial frame. By **(L2)**, $\int_V D\boldsymbol E[\delta\boldsymbol v]:J\boldsymbol C^{-1}\,dV=\int_v\mathrm{div}\,\delta\boldsymbol v\,dv=v\,\overline{\mathrm{div}}\,\delta\boldsymbol v$. And linearizing the constant pressure $p=dU/d\bar J|_{\bar J=v/V}$ (8.50b):

$$
Dp[\boldsymbol u]=\frac{d^2U}{d\bar J^2}\Big|_{\bar J=v/V}D\!\Big(\frac vV\Big)[\boldsymbol u]
=\frac{1}{V}\frac{d^2U}{d\bar J^2}\int_V DJ[\boldsymbol u]\,dV
=\frac{1}{V}\frac{d^2U}{d\bar J^2}\int_v\mathrm{div}\,\boldsymbol u\,dv
=\bar\kappa\,\overline{\mathrm{div}}\,\boldsymbol u,
$$

$$
\bar\kappa=\frac vV\frac{d^2U}{d\bar J^2}\Big|_{\bar J=v/V}\quad\Big(=\frac{v\kappa}{V}\ \text{for }U=\tfrac12\kappa(\bar J-1)^2\Big).
\tag{8.59, 8.61}
$$

Therefore term 3 becomes $\bar\kappa\,v\,(\overline{\mathrm{div}}\,\delta\boldsymbol v)(\overline{\mathrm{div}}\,\boldsymbol u)$ — manifestly **symmetric** in $\boldsymbol u\leftrightarrow\delta\boldsymbol v$ — and the whole tangent reads (8.60)

$$
D\,\delta\overline W_{\rm int}(\boldsymbol\phi,\delta\boldsymbol v)[\boldsymbol u]
=\int_v\delta\boldsymbol d:(\hat{\mathsf c}+\mathsf c_p):\boldsymbol\varepsilon\,dv
+\int_v\boldsymbol\sigma:\big[(\boldsymbol\nabla\boldsymbol u)^{T}\boldsymbol\nabla\delta\boldsymbol v\big]\,dv
+\bar\kappa\,v\,(\overline{\mathrm{div}}\,\delta\boldsymbol v)(\overline{\mathrm{div}}\,\boldsymbol u).
\tag{8.60}
$$

---

## 8. EXERCISE 8.5 — constant-pressure penalty ≡ mean dilatation

> **Statement.** *Prove that by assuming a constant pressure interpolation over the integration volume in Equation (8.41), a constant pressure technique equivalent to the mean dilatation method is obtained.*

**Starting point.** The penalty (perturbed-Lagrangian) stationarity w.r.t. $p$, Eq. (8.41):

$$
D\Pi_P(\boldsymbol\phi,p)[\delta p]=\int_V\delta p\Big[(J-1)-\frac{p}{\kappa}\Big]\,dV=0 .
$$

**Assumption.** Interpolate $p$ — and hence its variation $\delta p$ — as a **single constant over the element volume $V$** (rather than pointwise). Then $\delta p$ is a constant scalar and factors out of the integral. Since $\delta p$ is arbitrary,

$$
\int_V\Big[(J-1)-\frac{p}{\kappa}\Big]\,dV=0 .
$$

**Evaluate the integrals.** Split and use $\int_V J\,dV=\int_v dv=v$ (because $dv=J\,dV$) and $\int_V dV=V$:

$$
\int_V(J-1)\,dV-\frac{p}{\kappa}\int_V dV
=\Big(\int_V J\,dV-V\Big)-\frac{p}{\kappa}V
=(v-V)-\frac{p}{\kappa}V=0 .
$$

**Solve for the (constant) pressure.**

$$
\frac{p}{\kappa}=\frac{v-V}{V}\qquad\Longrightarrow\qquad
\boxed{\,p=\kappa\Big(\frac{v}{V}-1\Big).\,}
$$

**Identify with mean dilatation.** Recall the mean dilatation surrogate Jacobian $\bar J=\dfrac1V\displaystyle\int_V J\,dV=\dfrac vV$ (8.50a). Then

$$
p=\kappa(\bar J-1)=\frac{dU}{d\bar J}\Big|_{\bar J=v/V},\qquad U(\bar J)=\tfrac12\kappa(\bar J-1)^2 ,
$$

which is **exactly** the mean dilatation pressure (8.50b)/(8.52). $\;\blacksquare$

**Equivalence of the full formulations.** The $\boldsymbol\phi$-stationarity of the penalty functional is the principle of virtual work (8.32-form), $\int_v\boldsymbol\sigma:\delta\boldsymbol d\,dv-\delta W_{\rm ext}=0$ with $\boldsymbol\sigma=\boldsymbol\sigma'+p\boldsymbol I$. With the constant pressure $p=\kappa(v/V-1)$ just derived, this is **identical** to the mean dilatation equilibrium (8.53)/(8.55). Hence "constant-pressure penalty" and "mean dilatation" coincide — they produce the same pressure–volume law *and* the same equilibrium/tangent equations.

**Contrast with the pointwise penalty.** Enforcing (8.41) *pointwise* gives $p=\kappa(J-1)$ at every point (8.42) — a near-incompressible material that still **locks** with low-order displacement elements. The single difference made by Exercise 8.5 is the *constant-over-element* interpolation: it replaces the pointwise $J$ by the element average $\bar J=v/V$, which is exactly the locking-curing ingredient of mean dilatation.

*Intuition.* The bulk modulus $\kappa$ in the penalty method is the same $\kappa$ in $U(\bar J)=\tfrac12\kappa(\bar J-1)^2$. "Constant pressure per element" is the discrete content of the mean-dilatation assumption "constant $p$ and $\bar J$ per element." Both methods keep displacements as the only global unknowns (the pressure is condensed at element level), while sensing volume change only in an averaged sense.

---

## 9. Synthesis — how §8.5–8.6 feed Chapter 9

Everything derived above is a **continuous** linearized virtual work statement. Chapter 9 inserts the isoparametric interpolation $\boldsymbol x=\sum_a N_a\boldsymbol x_a$, $\delta\boldsymbol v=\sum_a N_a\delta\boldsymbol v_a$, $\boldsymbol u=\sum_b N_b\boldsymbol u_b$ (9.1–9.5) and reads off element matrices:

| Continuous term (Ch. 8) | Discrete tangent (Ch. 9) | Origin |
|---|---|---|
| $\int_v\delta\boldsymbol d:\mathsf c:\boldsymbol\varepsilon\,dv$ (8.38) | $\mathbf K_{c}$ constitutive | material modulus $\mathsf c$ |
| $\int_v\boldsymbol\sigma:[(\boldsymbol\nabla\boldsymbol u)^T\boldsymbol\nabla\delta\boldsymbol v]\,dv$ (8.38) | $\mathbf K_{\sigma}$ initial-stress/geometric | current stress $\boldsymbol\sigma$ |
| (8.21)/(8.23) follower pressure | $\mathbf K_{\rm ext}$ load stiffness | §8.5.2 |
| $\bar\kappa v(\overline{\mathrm{div}}\,\delta\boldsymbol v)(\overline{\mathrm{div}}\,\boldsymbol u)$ (8.60) | $\mathbf K_{p}$ dilatation | mean dilatation |

The conceptual arc you should retain:

1. **Equilibrium = vanishing virtual-work residual; tangent = its directional derivative** (Newton–Raphson). [(8.1)–(8.3)]
2. **External loads** add stiffness **only if they follow the body**: dead body forces do not (8.17), follower pressure does (8.21–8.23).
3. **Equilibrium is the first variation of a potential**, so the tangent is a symmetric second variation (8.24–8.27).
4. **Incompressibility is a constraint** handled by enriching that potential:
   - Lagrange multiplier $p$ = pressure → (8.28)–(8.39); the φ-equilibrium is (8.32).
   - Penalty $\kappa$ = bulk modulus → (8.40)–(8.43).
   - Hu–Washizu independent $\bar J,p$ → (8.45); its three stationarity conditions are (8.47)–(8.49).
   - **Mean dilatation** = Hu–Washizu with constant $\bar J,p$ per element → (8.50)–(8.61); equilibrium (8.55), tangent (8.57)/(8.60).
5. **Constant-pressure penalty ≡ mean dilatation** (Exercise 8.5) — the same averaged pressure law $p=\kappa(v/V-1)$.

All roads lead to the same destination: a discretizable, (where appropriate) symmetric tangent stiffness that respects the (near-)incompressibility constraint *in an averaged sense*, thereby avoiding volumetric locking.
