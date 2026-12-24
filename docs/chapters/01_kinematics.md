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

*Reproducible plot and numerical identity checks: `scripts/ch01_strain_measures.py`.*

---

## 1.5 Polar Decomposition & Simple Shear

Any locally admissible deformation ($\det\mathbf{F} > 0$) breaks uniquely into a **pure stretch** along three mutually orthogonal material axes and a **rigid rotation**—and the two can be performed in either order:

$$
\mathbf{F} = \mathbf{R}\mathbf{U} = \mathbf{V}\mathbf{R}
$$

Simple shear ($x_1 = X_1 + \gamma X_2,\; x_2 = X_2,\; x_3 = X_3$) is the clearest geometric illustration of this split. Slide the top edge of a unit square rightward by $\gamma$ while keeping its bottom edge fixed:

![Simple shear evolution in reference and current configurations](../assets/ch01_simple_shear.gif)

Watch the two panels together as $\gamma$ grows from $0$ to $2$:

1. **Zero volume change, hidden rigid rotation:** The sheared parallelogram always has the same area as the starting square ($J = \det\mathbf{F} = 1$). Yet horizontal fibers stay flat while vertical fibers tip **clockwise**, so simple shear is *not* a pure stretch—it hides a clockwise rigid rotation ($\mathbf{R} \neq \mathbf{I}$).
2. **Principal axes rotate apart (non-coaxiality):** For tiny shear, tension pulls along the $+45^\circ$ diagonal and compression acts along $135^\circ$. As $\gamma$ grows, the deformed tension axis $\mathbf{n}_1$ rotates **clockwise** toward the horizontal shear direction, while the reference fiber $\mathbf{N}_1$ that ends up stretching the most shifts **counterclockwise** toward vertical. Because the principal stretch directions change continuously with $\gamma$, successive increments of simple shear do not share the same stretch axes (they are *non-coaxial*).
3. **Shear induces normal lengthening:** The dashed vertical centerline has zero vertical displacement, yet tilting it forces it to lengthen from $1$ to $\sqrt{1+\gamma^2}$—producing finite normal strains alongside shear strain.

At a fixed snapshot ($\gamma = 1.5$, where the principal stretches are exactly $\lambda_1 = 2$ and $\lambda_2 = 0.5$), both polar paths land on the identical deformed shape:

![Two equivalent polar decomposition paths for simple shear](../assets/ch01_polar_decomp.svg)

* **Top path ($\mathbf{F} = \mathbf{R}\mathbf{U}$, stretch then rotate):** First stretch along the fixed reference axes $\mathbf{N}_1, \mathbf{N}_2$ (turning the circle into an ellipse with no rotation), then rotate rigidly clockwise by $\theta$ so $\mathbf{N}_i \mapsto \mathbf{n}_i$.
* **Bottom path ($\mathbf{F} = \mathbf{V}\mathbf{R}$, rotate then stretch):** First rotate the undeformed square and circle rigidly clockwise by $\theta$ (zero distortion, carrying $\mathbf{N}_i \mapsto \mathbf{n}_i$), then apply the same stretches $\lambda_1, \lambda_2$ along the rotated axes $\mathbf{n}_1, \mathbf{n}_2$.

### Computing Polar Decomposition in Practice

Numerically, the polar factors follow directly from the singular value decomposition $\mathbf{F} = \mathbf{Q}_1 \boldsymbol{\Lambda} \mathbf{Q}_2^T$ (with $\det\mathbf{Q}_1 = \det\mathbf{Q}_2 = +1$):

$$
\mathbf{R} = \mathbf{Q}_1 \mathbf{Q}_2^T, \qquad \mathbf{U} = \mathbf{Q}_2 \boldsymbol{\Lambda} \mathbf{Q}_2^T, \qquad \mathbf{V} = \mathbf{Q}_1 \boldsymbol{\Lambda} \mathbf{Q}_1^T
$$

The diagonal entries of $\boldsymbol{\Lambda}$ are the principal stretches $\lambda_i$, the columns of $\mathbf{Q}_2$ are the reference axes $\mathbf{N}_i$, and the columns of $\mathbf{Q}_1 = \mathbf{R}\mathbf{Q}_2$ are the deformed axes $\mathbf{n}_i$.

<details markdown="1">
<summary>Closed-form formulas for 2D simple shear</summary>

For the in-plane $2 \times 2$ block with $\gamma > 0$:

$$
\mathbf{F} = \begin{pmatrix} 1 & \gamma \\ 0 & 1 \end{pmatrix}, \qquad J = \det\mathbf{F} = 1
$$

The clockwise rigid rotation angle $\theta$, principal stretches $\lambda_{1,2}$, and maximum-stretch axis angles (measured counterclockwise from $+X_1$) are:

$$
\tan\theta = \frac{\gamma}{2}, \qquad \lambda_{1,2} = \frac{\sqrt{4 + \gamma^2} \pm \gamma}{2}, \qquad \phi_0 = 45^\circ + \frac{\theta}{2}, \qquad \phi = 45^\circ - \frac{\theta}{2}
$$

The resulting Green–Lagrange and Euler–Almansi strain tensors show the $O(\gamma^2)$ normal components explicitly:

$$
\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I}) = \begin{pmatrix} 0 & \gamma/2 \\ \gamma/2 & \gamma^2/2 \end{pmatrix}, \qquad \mathbf{e} = \frac{1}{2}(\mathbf{I} - \mathbf{b}^{-1}) = \begin{pmatrix} 0 & \gamma/2 \\ \gamma/2 & -\gamma^2/2 \end{pmatrix}
$$

</details>

*Reproducible diagram, animation, and numerical verification: `scripts/ch01_simple_shear.py`.*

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
