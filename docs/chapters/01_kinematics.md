# Chapter 1: Kinematics

Kinematics describes *how* a continuum body moves and deforms, independent of the forces causing that motion or the material's constitutive response. This chapter introduces the reference and current configurations, the deformation gradient, Cauchy–Green and finite strain tensors, geometric maps for lines/areas/volumes, tensor push-forward and pull-back operations, deformation rates, and frame indifference.

---

## 1.1 Reference vs. Current Configuration & the Motion Map

A solid body is modeled as a continuous collection of material particles:

* **Reference configuration ($\Omega_0$):** The undeformed starting geometry of the body. Each particle is permanently labeled by its initial position vector $\mathbf{X} \in \Omega_0$.
* **Current configuration ($\Omega$):** The deformed geometry occupied by the body at time $t$. Particles occupy spatial coordinates $\mathbf{x} \in \Omega$.
* **Motion map ($\boldsymbol{\chi}$):** A smooth, invertible mapping relating reference labels to current positions over time:

$$
\mathbf{x} = \boldsymbol{\chi}(\mathbf{X}, t) = \mathbf{X} + \mathbf{u}(\mathbf{X}, t)
$$

where $\mathbf{u}(\mathbf{X}, t)$ is the **displacement field**. Because matter cannot interpenetrate or tear spontaneously in continuum kinematics, $\boldsymbol{\chi}(\cdot, t)$ is assumed bijective and sufficiently smooth (typically a diffeomorphism onto $\Omega$).

---

## 1.2 The Deformation Gradient ($\mathbf{F}$)

The **deformation gradient** is the Jacobian of the motion map with respect to reference coordinates:

$$
\mathbf{F}(\mathbf{X}, t) = \frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \frac{\partial \boldsymbol{\chi}}{\partial \mathbf{X}} = \mathbf{I} + \nabla_0 \mathbf{u}, \qquad F_{iI} = \frac{\partial x_i}{\partial X_I}
$$

It is a **two-point tensor** ($\Omega_0 \to \Omega$): it takes infinitesimal material line elements $d\mathbf{X}$ in the reference configuration and maps them linearly to their deformed counterparts $d\mathbf{x}$ in the current configuration:

$$
d\mathbf{x} = \mathbf{F}\, d\mathbf{X}
$$

### Key Properties

* **Pure translation / no deformation:** $\mathbf{u}$ is spatially constant $\implies \nabla_0 \mathbf{u} = \mathbf{0} \implies \mathbf{F} = \mathbf{I}$.
* **Pure rigid rotation:** $\mathbf{F} = \mathbf{R} \in SO(3)$, where $\mathbf{R}^T \mathbf{R} = \mathbf{I}$ and $\det \mathbf{R} = 1$. Notably, $\mathbf{F} \neq \mathbf{I}$ even though distances and angles between material fibers are unchanged.
* **Local volume ratio (Jacobian determinant):**

$$
J = \det \mathbf{F} = \frac{dV}{dV_0}
$$

Physical admissibility requires $J > 0$ (local orientation cannot invert and volume cannot collapse to zero). Isochoric (volume-preserving) deformation satisfies $J = 1$.

---

## 1.3 Cauchy–Green Deformation Tensors ($\mathbf{C}, \mathbf{b}$)

Because $\mathbf{F}$ mixes rigid rotation with stretching and shearing, rotation-free measures of deformation are constructed by comparing squared lengths of infinitesimal material vectors.

### Right Cauchy–Green Tensor ($\mathbf{C}$)

$$
\mathbf{C} = \mathbf{F}^T \mathbf{F} \qquad (\Omega_0 \to \Omega_0, \; C_{IJ} = F_{iI} F_{iJ})
$$

* Computes the **deformed squared length** of a reference vector $d\mathbf{X}$:

$$
\|d\mathbf{x}\|^2 = d\mathbf{X}^T (\mathbf{F}^T \mathbf{F})\, d\mathbf{X} = d\mathbf{X}^T \mathbf{C}\, d\mathbf{X}
$$

* Symmetric positive definite (SPD); unstrained $\iff \mathbf{C} = \mathbf{I}$.
* Invariant under superimposed spatial rotations: $\mathbf{F} \to \mathbf{Q}\mathbf{F} \implies \mathbf{C} \to \mathbf{C}$ for all $\mathbf{Q} \in SO(3)$.

### Left Cauchy–Green Tensor ($\mathbf{b}$)

$$
\mathbf{b} = \mathbf{F} \mathbf{F}^T \qquad (\Omega \to \Omega, \; b_{ij} = F_{iI} F_{jI})
$$

* Its inverse $\mathbf{b}^{-1} = \mathbf{F}^{-T} \mathbf{F}^{-1}$ computes the **reference squared length** of a deformed vector $d\mathbf{x}$:

$$
\|d\mathbf{X}\|^2 = d\mathbf{x}^T (\mathbf{F}^{-T} \mathbf{F}^{-1})\, d\mathbf{x} = d\mathbf{x}^T \mathbf{b}^{-1}\, d\mathbf{x}
$$

* Symmetric positive definite (SPD); unstrained $\iff \mathbf{b} = \mathbf{I}$.
* Rotates with superimposed spatial rotations: $\mathbf{F} \to \mathbf{Q}\mathbf{F} \implies \mathbf{b} \to \mathbf{Q}\mathbf{b}\mathbf{Q}^T$.

### Polar Decomposition & Principal Stretches

Any invertible $\mathbf{F}$ with $\det \mathbf{F} > 0$ admits unique right and left polar decompositions:

$$
\mathbf{F} = \mathbf{R}\mathbf{U} = \mathbf{V}\mathbf{R}
$$

where $\mathbf{R} \in SO(3)$ is a proper orthogonal rotation tensor and $\mathbf{U}, \mathbf{V}$ are SPD right and left stretch tensors (in $\Omega_0$ and $\Omega$, respectively). Consequently:

$$
\mathbf{C} = \mathbf{U}^2, \qquad \mathbf{b} = \mathbf{V}^2 = \mathbf{R}\mathbf{C}\mathbf{R}^T
$$

Both $\mathbf{C}$ and $\mathbf{b}$ share the eigenvalues $\lambda_1^2, \lambda_2^2, \lambda_3^2$ ($\lambda_i > 0$), where $\lambda_i$ are the **principal stretches** along orthonormal principal directions $\mathbf{N}_i$ (in $\Omega_0$) and $\mathbf{n}_i = \mathbf{R}\mathbf{N}_i$ (in $\Omega$).

---

## 1.4 Finite Strain Measures ($\mathbf{E}, \mathbf{e}, \mathbf{E}^{(0)}, \boldsymbol{\varepsilon}$)

Finite strain tensors are defined to vanish under rigid-body motion ($\mathbf{F} = \mathbf{R} \implies \text{strain} = \mathbf{0}$) and recover the infinitesimal strain tensor $\frac{1}{2}(\nabla \mathbf{u} + \nabla \mathbf{u}^T)$ when displacement gradients are small.

### Green–Lagrange Strain ($\mathbf{E}$)

$$
\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I}) = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I}) = \frac{1}{2}\!\left(\nabla_0 \mathbf{u} + \nabla_0 \mathbf{u}^T + \nabla_0 \mathbf{u}^T \nabla_0 \mathbf{u}\right)
$$

* Lives in $\Omega_0$; measures the change in inner product between reference line elements:

$$
d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2 = 2\, d\mathbf{X}_1^T \mathbf{E}\, d\mathbf{X}_2
$$

* Pure polynomial in $\nabla_0 \mathbf{u}$ (no matrix square root required), making it natural for Total Lagrangian formulations.

### Euler–Almansi Strain ($\mathbf{e}$)

$$
\mathbf{e} = \frac{1}{2}(\mathbf{I} - \mathbf{b}^{-1}) = \frac{1}{2}(\mathbf{I} - \mathbf{F}^{-T}\mathbf{F}^{-1}) = \frac{1}{2}\!\left(\nabla \mathbf{u} + \nabla \mathbf{u}^T - \nabla \mathbf{u}^T \nabla \mathbf{u}\right)
$$

* Lives in $\Omega$; measures the same change in inner product in terms of deformed line elements:

$$
d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2 = 2\, d\mathbf{x}_1^T \mathbf{e}\, d\mathbf{x}_2
$$

* Spatial counterpart to $\mathbf{E}$, naturally associated with Updated Lagrangian descriptions.

### Logarithmic (Hencky) Strain ($\mathbf{E}^{(0)}, \boldsymbol{\varepsilon}$)

Applying the natural logarithm to the eigenvalues of the stretch tensors yields the 3D generalization of 1D true strain $\varepsilon = \int_{L_0}^L \frac{d\ell}{\ell} = \ln \lambda$:

$$
\mathbf{E}^{(0)} = \ln \mathbf{U} = \frac{1}{2}\ln \mathbf{C} = \sum_{i=1}^{3} \ln(\lambda_i)\,\mathbf{N}_i \otimes \mathbf{N}_i \qquad (\Omega_0 \to \Omega_0)
$$

$$
\boldsymbol{\varepsilon} = \ln \mathbf{V} = \frac{1}{2}\ln \mathbf{b} = \sum_{i=1}^{3} \ln(\lambda_i)\,\mathbf{n}_i \otimes \mathbf{n}_i \qquad (\Omega \to \Omega)
$$

with $\boldsymbol{\varepsilon} = \mathbf{R}\mathbf{E}^{(0)}\mathbf{R}^T$. Key properties:

* Symmetric between tension and compression: $\ln(\lambda) = -\ln(1/\lambda)$.
* Exact additive volumetric–deviatoric split: $\operatorname{tr}(\boldsymbol{\varepsilon}) = \sum_{i=1}^3 \ln(\lambda_i) = \ln J$, so

$$
\boldsymbol{\varepsilon} = \frac{1}{3}(\ln J)\,\mathbf{I} + \operatorname{dev}(\boldsymbol{\varepsilon})
$$

---

## 1.5 Polar Decomposition & Simple Shear

*In progress — worked derivation, static plot, and animation of simple shear ($\mathbf{F} = \mathbf{R}\mathbf{U} = \mathbf{V}\mathbf{R}$) coming next.*

## 1.6 Line, Area, and Volume Maps (Nanson's Formula)

*Planned — derivation of $\mathbf{n}\,dA = J\mathbf{F}^{-T}\mathbf{N}\,dA_0$ and $\frac{\partial J}{\partial \mathbf{F}} = J\mathbf{F}^{-T}$ with geometric illustration.*

## 1.7 Pull-Back & Push-Forward Operations

*Planned — mapping tensors cleanly between $\Omega_0$ and $\Omega$, connecting $\mathbf{E} \leftrightarrow \mathbf{e}$ and $\mathbf{C} \leftrightarrow \mathbf{b}$.*

## 1.8 Rate Kinematics ($\mathbf{L}, \mathbf{D}, \mathbf{W}$)

*Planned — velocity gradient $\mathbf{L} = \dot{\mathbf{F}}\mathbf{F}^{-1} = \mathbf{D} + \mathbf{W}$, rate of volume change $\dot{J} = J\operatorname{tr}(\mathbf{D})$, and $\dot{\mathbf{E}} = \mathbf{F}^T\mathbf{D}\mathbf{F}$.*

## 1.9 Isochoric–Volumetric Split

*Planned — multiplicative decomposition $\mathbf{F} = J^{1/3}\bar{\mathbf{F}}$ and unimodular tensors $\bar{\mathbf{C}}, \bar{\mathbf{b}}$.*

## 1.10 Frame Indifference (Objectivity) for Kinematics

*Planned — transformation rules under superimposed rigid-body motions $\mathbf{x}^* = \mathbf{Q}(t)\mathbf{x} + \mathbf{c}(t)$.*
