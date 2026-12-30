# Chapter 3: Hyperelasticity & Linearization

Chapter 2 established the momentum balance weak forms in both $\Omega_0$ and $\Omega$, leaving the stress tensors unspecified. This chapter closes the system with finite-strain **hyperelastic constitutive laws** $\mathbf{F} \mapsto (\mathbf{S}, \mathbf{P}, \boldsymbol{\sigma})$, compares standard material models, and derives the elasticity tensors and consistent linearization needed by implicit nonlinear solvers.

---

## 3.1 Strain Energy Density ($\psi$), Objectivity, & Stress Derivation

![Hyperelasticity: objectivity, isotropy, and stress derivation pipeline](../assets/ch03_hyperelasticity.svg)

### Hyperelastic Potential & Thermodynamic Generality

A solid is **hyperelastic** (Green-elastic) if there exists a scalar **strain energy density** $\psi(\mathbf{F})$—stored elastic energy per unit reference volume $dV$—that depends only on the current deformation gradient $\mathbf{F}$ (and $\mathbf{X}$ if inhomogeneous).

This is not an obscure special case: any rate-independent, history-independent elastic material that conserves energy on closed deformation loops ($\oint \mathbf{P}:d\mathbf{F} = 0$, avoiding perpetual motion) **must** derive from a scalar potential $\psi(\mathbf{F})$. Physically, $\psi$ is the Helmholtz free energy—predominantly interatomic lattice bond energy in crystalline solids and polymer-chain conformational entropy in elastomers.

Equating the time rate of stored energy $\dot{\psi} = \frac{\partial\psi}{\partial F_{iI}}\dot{F}_{iI} = \frac{\partial\psi}{\partial\mathbf{F}}:\dot{\mathbf{F}}$ to the zero-dissipation internal stress power per unit $dV$ (Section 2.2), $\mathbf{P}:\dot{\mathbf{F}} = \mathbf{S}:\dot{\mathbf{E}} = \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}$, gives:

$$
\left(\mathbf{P} - \frac{\partial\psi}{\partial\mathbf{F}}\right) : \dot{\mathbf{F}} = 0 \quad\Longrightarrow\quad \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}} \qquad \left(P_{iI} = \frac{\partial\psi}{\partial F_{iI}}\right)
$$

because $\dot{\mathbf{F}}$ can be chosen arbitrarily at any deformation state $\mathbf{F}$ (the Coleman–Noll argument).

*(Generalizing aside: dissipative, path-dependent materials—plasticity, viscoelasticity, viscoplasticity, and damage—satisfy the isothermal dissipation inequality $\mathcal{D} = \mathbf{P}:\dot{\mathbf{F}} - \dot{\psi} \ge 0$ while retaining a scalar potential $\psi$ for their stored elastic energy. Rate-form **hypoelastic** laws $\overset{\circ}{\boldsymbol{\sigma}} = \mathbb{c}:\mathbf{D}$ are not generally integrable into a scalar $\psi$, as examined in Chapter 5.)*

### Objectivity (Frame Indifference) Forces $\psi = \hat{\psi}(\mathbf{C})$

Rigidly rotating the deformed body or observer ($\mathbf{x}^* = \mathbf{Q}\mathbf{x} + \mathbf{c}$ with $\mathbf{Q} \in SO(3)$, so $\mathbf{F}^* = \mathbf{Q}\mathbf{F}$) stretches no material bonds and therefore cannot alter stored elastic energy:

$$
\psi(\mathbf{Q}\mathbf{F}) = \psi(\mathbf{F}) \qquad \text{for all } \mathbf{Q} \in SO(3)
$$

This universal law holds for **all** materials, including strongly anisotropic ones. Substituting the right polar decomposition $\mathbf{F} = \mathbf{R}\mathbf{U}$ (Section 1.3) and choosing $\mathbf{Q} = \mathbf{R}^T$ strips out the rotation $\mathbf{R}$:

$$
\psi(\mathbf{F}) = \psi(\mathbf{R}\mathbf{U}) = \psi(\mathbf{R}^T\mathbf{R}\mathbf{U}) = \psi(\mathbf{U}) = \hat{\psi}(\mathbf{C}) = \tilde{\psi}(\mathbf{E})
$$

Here $\mathbf{C} = \mathbf{F}^T\mathbf{F} = \mathbf{U}^2$ uniquely determines the symmetric positive-definite stretch $\mathbf{U} = \mathbf{C}^{1/2}$ (avoiding matrix square roots), and $\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I})$ is the Green–Lagrange strain. Writing $\psi$ as a smooth function $\hat{\psi}(\mathbf{C})$ automatically guarantees **both** objectivity ($\mathbf{C}^* = (\mathbf{Q}\mathbf{F})^T(\mathbf{Q}\mathbf{F}) = \mathbf{C}$) and angular momentum balance ($\mathbf{S} = \mathbf{S}^T \implies \mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$).

### Stress Derivation for All Four Stress Tensors

Comparing the chain rule $\dot{\psi} = \frac{\partial\hat{\psi}}{\partial\mathbf{C}}:\dot{\mathbf{C}}$ with $\dot{\psi} = \mathbf{S}:\dot{\mathbf{E}} = \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}$ yields $\mathbf{S} = 2\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}} = \frac{\partial\tilde{\psi}}{\partial\mathbf{E}}$. Independently, applying the chain rule directly to $C_{KL} = F_{mK}F_{mL}$ confirms the factor of $2$:

$$
P_{iI} = \frac{\partial\hat{\psi}}{\partial C_{KL}}\,\frac{\partial C_{KL}}{\partial F_{iI}} = \frac{\partial\hat{\psi}}{\partial C_{KL}}\bigl(\delta_{KI}F_{iL} + F_{iK}\delta_{LI}\bigr) = 2\,F_{iJ}\,\frac{\partial\hat{\psi}}{\partial C_{IJ}} \quad\Longrightarrow\quad \mathbf{P} = \mathbf{F}\mathbf{S}
$$

(assuming $\hat{\psi}$ is written symmetrically in $C_{IJ}$ and $C_{JI}$ so $\frac{\partial\hat{\psi}}{\partial\mathbf{C}}$ is symmetric). Combining with the spatial conversions $\boldsymbol{\tau} = J\boldsymbol{\sigma} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ ($J = \det\mathbf{F}$, Section 2.1) yields all four stresses:

$$
\mathbf{S} = 2\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}} = \frac{\partial\tilde{\psi}}{\partial\mathbf{E}}, \qquad \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}} = \mathbf{F}\mathbf{S}
$$

$$
\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = 2\,\mathbf{F}\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}}\,\mathbf{F}^T, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau} = \frac{2}{J}\,\mathbf{F}\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}}\,\mathbf{F}^T
$$

### Material Isotropy & Principal Invariants ($I_1, I_2, I_3$)

**Objectivity** and **isotropy** both involve orthogonal rotations, but they act on opposite sides of $\mathbf{F}$ (**Panel A**):

| Property | Transformation | Physical Operation | Applies To | Consequence |
| --- | --- | --- | --- | --- |
| **Objectivity** | $\mathbf{F} \to \mathbf{Q}\mathbf{F}$ (**left**) | Rotate deformed body / observer | **All** materials | $\psi = \hat{\psi}(\mathbf{C})$ |
| **Material isotropy** | $\mathbf{F} \to \mathbf{F}\mathbf{Q}_0$ (**right**) | Rotate undeformed sample before loading | Direction-independent materials only | $\psi = \psi(I_1, I_2, I_3)$ |

Under $\mathbf{F} \to \mathbf{F}\mathbf{Q}_0$ ($\mathbf{Q}_0 \in SO(3)$), $\mathbf{C} = \mathbf{F}^T\mathbf{F}$ transforms as $(\mathbf{F}\mathbf{Q}_0)^T(\mathbf{F}\mathbf{Q}_0) = \mathbf{Q}_0^T\mathbf{C}\mathbf{Q}_0$. Isotropy therefore demands $\hat{\psi}(\mathbf{Q}_0^T\mathbf{C}\mathbf{Q}_0) = \hat{\psi}(\mathbf{C})$ for all $\mathbf{Q}_0 \in SO(3)$, restricting $\psi$ to depend only on the eigenvalues $\lambda_1^2, \lambda_2^2, \lambda_3^2$ of $\mathbf{C}$—equivalently on its three **principal invariants** (identical to those of $\mathbf{b} = \mathbf{F}\mathbf{F}^T$):

$$
I_1 = \operatorname{tr}(\mathbf{C}) = \lambda_1^2 + \lambda_2^2 + \lambda_3^2, \qquad I_2 = \frac{1}{2}\!\left[(\operatorname{tr}\mathbf{C})^2 - \operatorname{tr}(\mathbf{C}^2)\right], \qquad I_3 = \det(\mathbf{C}) = J^2
$$

*(Generalizing aside: anisotropic solids—such as fiber-reinforced composites with unit reference fiber direction $\mathbf{a}_0$—remain objective via $\hat{\psi}(\mathbf{C})$ and augment $(I_1, I_2, I_3)$ with directional pseudo-invariants such as $I_4 = \mathbf{a}_0\cdot\mathbf{C}\mathbf{a}_0$.)*

### Key Invariant Derivatives & General Isotropic Stress

Using $\frac{\partial I_1}{\partial C_{IJ}} = \delta_{IJ}$, $\frac{\partial\operatorname{tr}(\mathbf{C}^2)}{\partial\mathbf{C}} = 2\mathbf{C}$, the determinant identity $\frac{\partial(\det\mathbf{C})}{\partial\mathbf{C}} = (\det\mathbf{C})\mathbf{C}^{-1}$ (Section 1.5, for symmetric $\mathbf{C}$), and $J = I_3^{1/2}$:

$$
\frac{\partial I_1}{\partial\mathbf{C}} = \mathbf{I}, \qquad \frac{\partial I_2}{\partial\mathbf{C}} = I_1\mathbf{I} - \mathbf{C}, \qquad \frac{\partial I_3}{\partial\mathbf{C}} = I_3\,\mathbf{C}^{-1}, \qquad \frac{\partial J}{\partial\mathbf{C}} = \frac{1}{2}J\,\mathbf{C}^{-1}, \qquad \frac{\partial(\ln J)}{\partial\mathbf{C}} = \frac{1}{2}\mathbf{C}^{-1}
$$

Applying the chain rule to $\psi(I_1, I_2, I_3)$ yields the general isotropic Second Piola–Kirchhoff stress:

$$
\mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = 2\!\left[\left(\frac{\partial\psi}{\partial I_1} + I_1\frac{\partial\psi}{\partial I_2}\right)\mathbf{I} - \frac{\partial\psi}{\partial I_2}\,\mathbf{C} + I_3\frac{\partial\psi}{\partial I_3}\,\mathbf{C}^{-1}\right]
$$

### Worked Example: Compressible Neo-Hookean

A standard compressible Neo-Hookean potential (with Lamé parameters $\mu, \lambda > 0$) is:

$$
\psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2
$$

Here $\frac{\mu}{2}(I_1 - 3)$ is both the entropic free energy of an ideal Gaussian polymer network and the lowest-order invariant vanishing at $\mathbf{C} = \mathbf{I}$; $-\mu\ln J$ cancels the rest-state stress so $\mathbf{S}(\mathbf{I}) = \mathbf{0}$; and $\frac{\lambda}{2}(\ln J)^2$ recovers small-strain Hooke's law ($\boldsymbol{\sigma} \approx 2\mu\,\boldsymbol{\varepsilon}_{\text{small}} + \lambda\operatorname{tr}(\boldsymbol{\varepsilon}_{\text{small}})\mathbf{I}$) while creating an infinite energy barrier as $J \to 0^+$.

Differentiating with $\frac{\partial I_1}{\partial\mathbf{C}} = \mathbf{I}$ and $\frac{\partial(\ln J)}{\partial\mathbf{C}} = \frac{1}{2}\mathbf{C}^{-1}$ gives:

$$
\mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = \mu(\mathbf{I} - \mathbf{C}^{-1}) + \lambda(\ln J)\,\mathbf{C}^{-1}
$$

Pushing forward via $\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ (using $\mathbf{F}\mathbf{I}\mathbf{F}^T = \mathbf{b}$ and $\mathbf{F}\mathbf{C}^{-1}\mathbf{F}^T = \mathbf{F}(\mathbf{F}^{-1}\mathbf{F}^{-T})\mathbf{F}^T = \mathbf{I}$) yields:

$$
\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = \mu(\mathbf{b} - \mathbf{I}) + \lambda(\ln J)\,\mathbf{I}, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau} = \frac{\mu}{J}(\mathbf{b} - \mathbf{I}) + \frac{\lambda\ln J}{J}\,\mathbf{I}
$$

---

## 3.2 Isochoric–Volumetric Split & Standard Hyperelastic Models

*Planned — multiplicative split $\mathbf{F} = J^{1/3}\bar{\mathbf{F}}$ and comparison of Saint Venant–Kirchhoff, Neo-Hookean variants, and Hencky/log-strain elasticity.*

## 3.3 Elasticity Tensors & Consistent Linearization

*Planned — material and spatial elasticity tensors ($\mathbb{C}, \mathbb{A}, \mathbb{c}$) and directional linearization of the weak form (material + geometric stiffness).*
