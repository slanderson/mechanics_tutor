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
J = \det \mathbf{F} = \frac{dv}{dV}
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

with $\boldsymbol{\varepsilon} = \mathbf{R}\mathbf{E}^{(0)}\mathbf{R}^T$.

#### Why Logarithmic Strain?

All three strain measures ($\mathbf{E}$, $\mathbf{e}$, and $\boldsymbol{\varepsilon}$) reduce to the infinitesimal strain tensor $\frac{1}{2}(\nabla\mathbf{u} + \nabla\mathbf{u}^T)$ when displacement gradients are small, yet they behave very differently at finite stretches:

* **Tension–compression symmetry and physical limits:** Under extreme compression ($\lambda \to 0^+$), the 1D Green–Lagrange strain saturates at $E = \frac{1}{2}(\lambda^2 - 1) \to -0.5$; under extreme tension ($\lambda \to \infty$), Euler–Almansi strain saturates at $e = \frac{1}{2}(1 - \lambda^{-2}) \to +0.5$. Logarithmic strain satisfies $\ln(\lambda) = -\ln(1/\lambda)$, treating tension and compression symmetrically and diverging at both physical limits ($\lambda \to 0^+$ and $\lambda \to \infty$).
* **Additivity for sequential coaxial stretches:** If a bar is stretched sequentially by $\lambda_1$ and then $\lambda_2$ (total stretch $\lambda = \lambda_2\lambda_1$), $\ln(\lambda_2\lambda_1) = \ln\lambda_2 + \ln\lambda_1$, unlike engineering strain, $E$, or $e$. *(In 3D, matrix additivity $\ln(\mathbf{U}_2\mathbf{U}_1) = \ln\mathbf{U}_2 + \ln\mathbf{U}_1$ holds only when $\mathbf{U}_1$ and $\mathbf{U}_2$ commute, i.e., when principal stretch axes do not rotate.)*
* **Exact volumetric–deviatoric split:** Because $\operatorname{tr}(\boldsymbol{\varepsilon}) = \sum_{i=1}^3 \ln(\lambda_i) = \ln(\lambda_1\lambda_2\lambda_3) = \ln J$, logarithmic strain cleanly separates volume change from distortion at arbitrarily large strains:

$$
\boldsymbol{\varepsilon} = \frac{1}{3}(\ln J)\,\mathbf{I} + \operatorname{dev}(\boldsymbol{\varepsilon})
$$

By contrast, consider a volume-preserving ($J = 1$) uniaxial stretch $\lambda_1 = 2, \lambda_2 = \lambda_3 = 1/\sqrt{2}$: $\operatorname{tr}(\mathbf{E}) = +1.0 \neq 0$ and $\operatorname{tr}(\mathbf{e}) = -0.625 \neq 0$, whereas $\operatorname{tr}(\boldsymbol{\varepsilon}) = \ln(1) = 0$.

* **Computational trade-off:** Green–Lagrange strain $\mathbf{E} = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$ is a low-degree polynomial in $\mathbf{F}$ with simple derivatives. Computing $\ln\mathbf{U}$ or $\ln\mathbf{V}$ requires a $3 \times 3$ symmetric eigendecomposition at every material point (and careful handling of coalescent eigenvalues when differentiating for tangent stiffness).

![Comparison of 1D finite strain measures versus stretch](../assets/ch01_strain_measures.svg)

#### Unifying View: The Seth–Hill Strain Family

Material strain tensors belong to the one-parameter **Seth–Hill generalized strain family**:

$$
\mathbf{E}^{(m)} = \begin{cases}
\dfrac{1}{m}\left(\mathbf{U}^m - \mathbf{I}\right), & m \neq 0 \\[6pt]
\ln \mathbf{U}, & m = 0
\end{cases}
$$

which recovers Green–Lagrange strain at $m = 2$, Biot (engineering stretch) strain at $m = 1$, logarithmic (Hencky) strain in the limit $m \to 0$ (via $\lim_{m \to 0} \frac{\lambda^m - 1}{m} = \ln\lambda$), and the material counterpart of Euler–Almansi strain $\frac{1}{2}(\mathbf{I} - \mathbf{C}^{-1})$ at $m = -2$.

---

## 1.5 Line, Area, and Volume Maps (Nanson's Formula)

Converting geometry, integrals, and boundary conditions between the reference configuration ($\Omega_0$) and current configuration ($\Omega$) relies on three transformation rules—all built directly from $\mathbf{F}$:

| Geometric Object | Reference ($\Omega_0$) | Current ($\Omega$) | Mapping Rule |
| --- | --- | --- | --- |
| **Line element** | $d\mathbf{X}$ | $d\mathbf{x}$ | $d\mathbf{x} = \mathbf{F}\,d\mathbf{X}$ |
| **Volume element** | $dV$ | $dv$ | $dv = J\,dV$, where $J = \det\mathbf{F}$ |
| **Oriented area patch** | $\mathbf{N}\,dA$ | $\mathbf{n}\,da$ | $\mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA$ *(Nanson's formula)* |

Here $\mathbf{N}$ and $\mathbf{n}$ are outward unit normal vectors, while $dA$ and $da$ are the corresponding infinitesimal patch areas.

![Geometric intuition for Nanson's formula](../assets/ch01_nanson_maps.svg)

### Why Oriented Areas Transform by $J\mathbf{F}^{-T}$

* **Direction ($\mathbf{F}^{-T}\mathbf{N}$):** Surface normals are not material fibers—they are defined by staying perpendicular to every tangent vector in the surface (**Panel A**). Material tangents map forward as $d\mathbf{x}_t = \mathbf{F}\,d\mathbf{X}_t$, so preserving orthogonality requires:

    $$
    \mathbf{N} \cdot d\mathbf{X}_t = 0 \quad\Longrightarrow\quad (\mathbf{F}^{-T}\mathbf{N}) \cdot (\mathbf{F}\,d\mathbf{X}_t) = 0
    $$

    Because $\mathbf{F}^{-1}$ cancels $\mathbf{F}$, the deformed normal direction is $\mathbf{n} \propto \mathbf{F}^{-T}\mathbf{N}$ (not $\mathbf{F}\mathbf{N}$, which generally tilts off-normal under shear).

* **Magnitude ($J$, Nanson's formula):** Consider an infinitesimal prism erected on the base patch with an arbitrary edge $d\mathbf{X}_3$ (**Panel B**). Using volume $=$ base area $\times$ perpendicular height, $dv = (\mathbf{n}\,da)\cdot(\mathbf{F}\,d\mathbf{X}_3) = (\mathbf{F}^T\mathbf{n}\,da)\cdot d\mathbf{X}_3$ must equal $J\,dV = J(\mathbf{N}\,dA)\cdot d\mathbf{X}_3$ for every $d\mathbf{X}_3$. Matching coefficients yields **Nanson's formula**:

    $$
    \mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA
    $$

* **Area ratio and unit normal:** In general $\mathbf{F}^{-T}\mathbf{N}$ is not a unit vector. Taking the norm gives the local area ratio, and normalizing recovers $\mathbf{n}$:

    $$
    \frac{da}{dA} = \left\|J\mathbf{F}^{-T}\mathbf{N}\right\|, \qquad \mathbf{n} = \frac{\mathbf{F}^{-T}\mathbf{N}}{\left\|\mathbf{F}^{-T}\mathbf{N}\right\|}
    $$

    As a sanity check, for a pure axis-aligned stretch $(\lambda_1, \lambda_2, \lambda_3)$, a face normal to axis $1$ scales in area by $J / \lambda_1 = \lambda_2\lambda_3$.

### Related Identity: Derivative of the Volume Ratio

The same cofactor tensor $J\mathbf{F}^{-T}$ gives the derivative of $J = \det\mathbf{F}$ with respect to the deformation gradient:

$$
\frac{\partial J}{\partial \mathbf{F}} = J\mathbf{F}^{-T}
$$

Together, Nanson's formula and $\frac{\partial J}{\partial \mathbf{F}}$ bridge directly into stress transformations (Chapter 2) and volumetric terms in hyperelastic constitutive models (Chapter 3).

## 1.6 Pull-Back & Push-Forward Operations

Rather than treating reference and spatial tensors as unrelated definitions, finite-strain continuum mechanics connects them through two inverse transport operations:

* **Push-forward ($\Omega_0 \to \Omega$):** expresses a reference object in the current configuration.
* **Pull-back ($\Omega \to \Omega_0$):** expresses a current object in the reference configuration.

![Pull-back and push-forward transport map between Ω₀ and Ω](../assets/ch01_pullback_pushforward.svg)

### Vectors: Two Basic Rules

* **Line / tangent elements** push forward with $\mathbf{F}$:

    $$
    d\mathbf{x} = \mathbf{F}\,d\mathbf{X}, \qquad d\mathbf{X} = \mathbf{F}^{-1}d\mathbf{x}
    $$

* **Gradients / surface normals** push forward with $\mathbf{F}^{-T}$ (matching Nanson's normal direction, since a gradient $\nabla\psi$ is normal to level surfaces of $\psi$):

    $$
    \nabla\psi = \mathbf{F}^{-T}\nabla_0\psi, \qquad \nabla_0\psi = \mathbf{F}^{T}\nabla\psi
    $$

### Second-Order Tensors: Two Dual Flavors

The right transformation rule for a second-order tensor depends on what it acts on:

* **Strain / metric flavor (*covariant*):** Acts on two line elements ($d\mathbf{X}_1^T (\cdot)\, d\mathbf{X}_2$ or $d\mathbf{x}_1^T (\cdot)\, d\mathbf{x}_2$) to produce an invariant length or angle measurement. Pulling back uses $\mathbf{F}^T(\,\cdot\,)\mathbf{F}$, and pushing forward uses $\mathbf{F}^{-T}(\,\cdot\,)\mathbf{F}^{-1}$.
* **Dual / flux flavor (*contravariant*):** Acts on normals or gradients, and pairs with a strain-flavor tensor under double contraction (`:`) so the factors of $\mathbf{F}$ cancel to leave an invariant scalar. Pushing forward uses $\mathbf{F}(\,\cdot\,)\mathbf{F}^T$, and pulling back uses $\mathbf{F}^{-1}(\,\cdot\,)\mathbf{F}^{-T}$.

### Concrete Tensor Pairs

| Flavor | Reference ($\Omega_0$) | Current ($\Omega$) | Transport Check | Shared Geometric Meaning |
| --- | --- | --- | --- | --- |
| Metric (*covariant*) | $\mathbf{C} = \mathbf{F}^T\mathbf{F}$ | $\mathbf{I}$ | $\mathbf{C} = \mathbf{F}^T\mathbf{I}\,\mathbf{F}$ | Deformed squared length $\|d\mathbf{x}\|^2$ |
| Metric (*covariant*) | $\mathbf{I}$ | $\mathbf{b}^{-1} = \mathbf{F}^{-T}\mathbf{F}^{-1}$ | $\mathbf{b}^{-1} = \mathbf{F}^{-T}\mathbf{I}\,\mathbf{F}^{-1}$ | Reference squared length $\|d\mathbf{X}\|^2$ |
| Metric (*covariant*) | $\mathbf{E} = \tfrac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$ | $\mathbf{e} = \tfrac{1}{2}(\mathbf{I} - \mathbf{F}^{-T}\mathbf{F}^{-1})$ | $\mathbf{e} = \mathbf{F}^{-T}\mathbf{E}\,\mathbf{F}^{-1}$ | Change in dot product $d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2$ |
| Dual (*contravariant*) | $\mathbf{I}$ | $\mathbf{b} = \mathbf{F}\mathbf{F}^T$ | $\mathbf{b} = \mathbf{F}\mathbf{I}\,\mathbf{F}^T$ | Reference gradient squared length $\|\nabla_0\psi\|^2$ |
| Dual (*contravariant*) | $\mathbf{C}^{-1} = \mathbf{F}^{-1}\mathbf{F}^{-T}$ | $\mathbf{I}$ | $\mathbf{C}^{-1} = \mathbf{F}^{-1}\mathbf{I}\,\mathbf{F}^{-T}$ | Deformed normal/gradient length — e.g., $(da/dA)^2 = J^2\,\mathbf{N}^T\mathbf{C}^{-1}\mathbf{N}$ |

The same pattern extends directly to upcoming chapters: strain rates $\dot{\mathbf{E}} \leftrightarrow \mathbf{D}$ belong to the metric flavor (Section 1.7), while stresses $\mathbf{S} \leftrightarrow \boldsymbol{\tau}$ belong to the dual flavor (Chapter 2), ensuring $\mathbf{S}:\dot{\mathbf{E}} = \boldsymbol{\tau}:\mathbf{D}$.

### Two-Point Tensors & Non-$\mathbf{F}$ Caveat

* **Two-point tensors ($\mathbf{F}, \mathbf{P}$):** Because they carry one leg in $\Omega$ and one leg in $\Omega_0$, transforming only one leg converts between full-reference, two-point, and full-spatial representations (for example, $\mathbf{P} = \mathbf{F}\mathbf{S} = \boldsymbol{\tau}\mathbf{F}^{-T}$ in Chapter 2).
* **Rotation-related tensors:** Not every reference/spatial pair transforms via $\mathbf{F}$. Logarithmic (Hencky) strains ($\mathbf{E}^{(0)} = \ln\mathbf{U}$ and $\boldsymbol{\varepsilon} = \ln\mathbf{V}$) live on the orthonormal principal-stretch frames and are related purely by the rigid rotation $\mathbf{R}$: $\boldsymbol{\varepsilon} = \mathbf{R}\,\mathbf{E}^{(0)}\,\mathbf{R}^T$.

## 1.7 Rate Kinematics & Frame Indifference

Rate kinematics extends the snapshot comparisons of $\Omega_0$ and $\Omega$ to instantaneous velocities, volume-change rates, and strain rates. Frame indifference (objectivity) then establishes which of those objects are independent of a moving or spinning observer.

![Rate kinematics and frame indifference overview](../assets/ch01_rates_objectivity.svg)

### Spatial Velocity Gradient ($\mathbf{L}$)

Let $\mathbf{v}(\mathbf{x}, t) = \dot{\mathbf{x}}$ be the particle velocity field (material time derivative holding $\mathbf{X}$ fixed). The **spatial velocity gradient** is defined as the Jacobian of velocity with respect to current spatial coordinates $\mathbf{x}$:

$$
\mathbf{L} \equiv \nabla\mathbf{v} = \frac{\partial \mathbf{v}}{\partial \mathbf{x}}, \qquad L_{ij} = \frac{\partial v_i}{\partial x_j}
$$

Two direct consequences follow:

* **Link to $\dot{\mathbf{F}}$:** Swapping time and reference derivatives on $\mathbf{F} = \frac{\partial \mathbf{x}}{\partial \mathbf{X}}$ and applying the chain rule gives $\dot{\mathbf{F}} = \frac{\partial \mathbf{v}}{\partial \mathbf{X}} = \frac{\partial \mathbf{v}}{\partial \mathbf{x}}\frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \mathbf{L}\mathbf{F}$, so:

    $$
    \mathbf{L} = \dot{\mathbf{F}}\mathbf{F}^{-1}
    $$

* **Evolution of line elements:** Differentiating $d\mathbf{x}(t) = \mathbf{F}(t)\,d\mathbf{X}$ (with fixed $d\mathbf{X}$) and substituting $d\mathbf{X} = \mathbf{F}^{-1}d\mathbf{x}$ yields $\frac{d}{dt}(d\mathbf{x}) = \mathbf{L}\,d\mathbf{x}$.

### Stretching vs. Spin ($\mathbf{L} = \mathbf{D} + \mathbf{W}$)

Any velocity gradient decomposes uniquely into a symmetric **rate of deformation** ($\mathbf{D}$) and a skew-symmetric **spin tensor** ($\mathbf{W}$):

$$
\mathbf{L} = \mathbf{D} + \mathbf{W}, \qquad \mathbf{D} \equiv \frac{1}{2}(\mathbf{L} + \mathbf{L}^T), \qquad \mathbf{W} \equiv \frac{1}{2}(\mathbf{L} - \mathbf{L}^T)
$$

* **Rate of deformation ($\mathbf{D}$, symmetric):** Pure instantaneous stretching and shearing; vanishes under rigid-body motion.
* **Spin tensor ($\mathbf{W}$, skew-symmetric):** Pure instantaneous rigid rotation; produces zero change in fiber lengths or volume.

Why is polar decomposition multiplicative ($\mathbf{F} = \mathbf{R}\mathbf{U}$) while the rate split is additive ($\mathbf{L} = \mathbf{D} + \mathbf{W}$)? Over an infinitesimal step $\Delta t$, factoring $\Delta\mathbf{F} = \Delta\mathbf{R}\,\Delta\mathbf{U}$ with $\Delta\mathbf{R} = \mathbf{I} + \mathbf{W}\,\Delta t$ and $\Delta\mathbf{U} = \mathbf{I} + \mathbf{D}\,\Delta t$ gives $\Delta\mathbf{F} = \mathbf{I} + (\mathbf{D} + \mathbf{W})\,\Delta t + O(\Delta t^2)$: the non-commuting cross term $\mathbf{W}\mathbf{D}\,\Delta t^2$ vanishes to first order.

### Key Rate Identities

In both identities below, the skew-symmetric spin $\mathbf{W}$ drops out completely:

* **Rate of volume change ($\dot{J}$):** Applying the chain rule to $J = \det\mathbf{F}$ and substituting $\frac{\partial J}{\partial \mathbf{F}} = J\mathbf{F}^{-T}$ (Section 1.5), $\mathbf{A}:\mathbf{B} = \operatorname{tr}(\mathbf{A}^T\mathbf{B})$, $\operatorname{tr}(\mathbf{F}^{-1}\dot{\mathbf{F}}) = \operatorname{tr}(\dot{\mathbf{F}}\mathbf{F}^{-1}) = \operatorname{tr}(\mathbf{L})$, and $\operatorname{tr}(\mathbf{W}) = 0$:

    $$
    \dot{J} = \frac{\partial J}{\partial \mathbf{F}} : \dot{\mathbf{F}} = J\operatorname{tr}(\mathbf{L}) = J\operatorname{tr}(\mathbf{D}) = J\,(\nabla \cdot \mathbf{v})
    $$

    Isochoric (volume-preserving) motion satisfies $\operatorname{tr}(\mathbf{D}) = \nabla\cdot\mathbf{v} = 0$.

* **Green–Lagrange strain rate ($\dot{\mathbf{E}}$):** Differentiating $\mathbf{E} = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$ and substituting $\dot{\mathbf{F}} = \mathbf{L}\mathbf{F}$ gives:

    $$
    \dot{\mathbf{E}} = \frac{1}{2}\!\left(\dot{\mathbf{F}}^T\mathbf{F} + \mathbf{F}^T\dot{\mathbf{F}}\right) = \mathbf{F}^T\mathbf{D}\,\mathbf{F}
    $$

    This places $\dot{\mathbf{E}} \leftrightarrow \mathbf{D}$ in the metric-flavor (*covariant*) pull-back family from Section 1.6.

### Frame Indifference (Objectivity)

Superimpose a moving, rigidly rotating observer frame:

$$
\mathbf{x}^*(t) = \mathbf{Q}(t)\mathbf{x}(t) + \mathbf{c}(t), \qquad \mathbf{Q}(t) \in SO(3)
$$

Because reference labels $\mathbf{X}$ are unaffected, $\mathbf{F}^* = \mathbf{Q}(t)\mathbf{F}$. A tensor is **objective (frame-indifferent)** if:

* **Material tensors ($\Omega_0$)** are invariant: $\mathbf{A}^* = \mathbf{A}$.
* **Spatial tensors ($\Omega$)** simply rotate with the observer: $\mathbf{a}^* = \mathbf{Q}\mathbf{a}\mathbf{Q}^T$.

Differentiating $\mathbf{F}^* = \mathbf{Q}\mathbf{F}$ produces $\mathbf{L}^* = \dot{\mathbf{F}}^*(\mathbf{F}^*)^{-1} = \mathbf{Q}\mathbf{L}\mathbf{Q}^T + \dot{\mathbf{Q}}\mathbf{Q}^T$. Because $\dot{\mathbf{Q}}\mathbf{Q}^T$ is skew-symmetric (from differentiating $\mathbf{Q}\mathbf{Q}^T = \mathbf{I}$), it cancels in the symmetric part $\mathbf{D}^*$ but remains in the skew part $\mathbf{W}^*$:

| Tensor | Definition | Under $\mathbf{x}^* = \mathbf{Q}(t)\mathbf{x} + \mathbf{c}(t)$ | Objective? |
| --- | --- | --- | --- |
| $\mathbf{F}$ | $\partial \mathbf{x} / \partial \mathbf{X}$ | $\mathbf{F}^* = \mathbf{Q}\mathbf{F}$ | Two-point (rotates on left) |
| $\mathbf{C}$ | $\mathbf{F}^T\mathbf{F}$ | $\mathbf{C}^* = \mathbf{C}$ | Yes (material invariant) |
| $\mathbf{E}$ | $\tfrac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$ | $\mathbf{E}^* = \mathbf{E}$ | Yes (material invariant) |
| $\dot{\mathbf{E}}$ | $\mathbf{F}^T\mathbf{D}\,\mathbf{F}$ | $\dot{\mathbf{E}}^* = \dot{\mathbf{E}}$ | Yes (material invariant) |
| $\mathbf{b}$ | $\mathbf{F}\mathbf{F}^T$ | $\mathbf{b}^* = \mathbf{Q}\mathbf{b}\mathbf{Q}^T$ | Yes (spatial) |
| $\mathbf{e}$ | $\tfrac{1}{2}(\mathbf{I} - \mathbf{F}^{-T}\mathbf{F}^{-1})$ | $\mathbf{e}^* = \mathbf{Q}\mathbf{e}\mathbf{Q}^T$ | Yes (spatial) |
| $\mathbf{D}$ | $\tfrac{1}{2}(\mathbf{L} + \mathbf{L}^T)$ | $\mathbf{D}^* = \mathbf{Q}\mathbf{D}\mathbf{Q}^T$ | Yes (spatial) |
| $\mathbf{L}$ | $\nabla\mathbf{v} = \dot{\mathbf{F}}\mathbf{F}^{-1}$ | $\mathbf{L}^* = \mathbf{Q}\mathbf{L}\mathbf{Q}^T + \dot{\mathbf{Q}}\mathbf{Q}^T$ | **No** |
| $\mathbf{W}$ | $\tfrac{1}{2}(\mathbf{L} - \mathbf{L}^T)$ | $\mathbf{W}^* = \mathbf{Q}\mathbf{W}\mathbf{Q}^T + \dot{\mathbf{Q}}\mathbf{Q}^T$ | **No** |

### Bridge to Upcoming Chapters

* **Chapter 2 (Stress Power):** $\dot{\mathbf{E}} = \mathbf{F}^T\mathbf{D}\,\mathbf{F}$ yields work-conjugate stress–strain-rate pairs ($\boldsymbol{\tau}:\mathbf{D} = \mathbf{S}:\dot{\mathbf{E}} = \mathbf{P}:\dot{\mathbf{F}}$).
* **Chapter 3 (Hyperelasticity):** Objectivity $\psi(\mathbf{Q}\mathbf{F}) = \psi(\mathbf{F})$ forces strain energy to depend on $\mathbf{F}$ only through $\mathbf{C} = \mathbf{F}^T\mathbf{F}$.
* **Chapter 5 (Finite-Strain Plasticity):** Non-objectivity of ordinary spatial time derivatives motivates invariant/multiplicative formulations ($\mathbf{F} = \mathbf{F}^e\mathbf{F}^p$) or spin-corrected objective stress rates.
