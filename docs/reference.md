# Finite-Strain Solid Mechanics: Reference Notes

Concise single-page summary of definitions, identities, and key results developed from first principles. For full derivations, worked examples, and figures, see the corresponding chapters.

---

## Outline

1. **Kinematics:** Motion map ($\boldsymbol{\chi}$), deformation gradient ($\mathbf{F}$), Cauchy–Green tensors ($\mathbf{C}, \mathbf{b}$), and finite strain measures (including logarithmic strain).
2. **Stress & Balance Laws:** Cauchy stress ($\boldsymbol{\sigma}$), First & Second Piola–Kirchhoff ($\mathbf{P}, \mathbf{S}$), Kirchhoff stress ($\boldsymbol{\tau}$), and weak-form momentum balance.
3. **Hyperelasticity:** Strain energy density ($\psi$), frame indifference (objectivity), stress derivation, and tangent stiffness.
4. **Small-Strain Plasticity (Warm-up):** Yield surface ($J_2$ / von Mises), hardening, flow rule, and KKT loading/unloading conditions.
5. **Finite-Strain Plasticity & Nonlinear FEA:** Kröner–Lee split ($\mathbf{F} = \mathbf{F}^e \mathbf{F}^p$), radial return mapping in principal/log-strain space, algorithmic tangent, and Total/Updated Lagrangian Newton assembly.

---

## 1. Kinematics

### 1.1 Reference vs. Current Configuration & the Motion Map

* **Reference configuration ($\Omega_0$):** The undeformed starting shape of the body; material particles are labeled by their initial coordinates $\mathbf{X}$.
* **Current configuration ($\Omega$):** The deformed shape at time $t$; particles occupy spatial coordinates $\mathbf{x}$.
* **Motion map / deformation map ($\boldsymbol{\chi}$):** The smooth, invertible mapping that tracks where each particle moves over time:

    $$
    \mathbf{x} = \boldsymbol{\chi}(\mathbf{X}, t) = \mathbf{X} + \mathbf{u}(\mathbf{X}, t)
    $$

    where $\mathbf{u}(\mathbf{X}, t)$ is the displacement field.

### 1.2 The Deformation Gradient ($\mathbf{F}$)

* **Definition:** The Jacobian of the motion map with respect to reference coordinates:

    $$
    \mathbf{F} = \frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \frac{\partial \boldsymbol{\chi}}{\partial \mathbf{X}} = \mathbf{I} + \frac{\partial \mathbf{u}}{\partial \mathbf{X}}
    $$

* **Physical meaning:** Maps infinitesimal material line elements from the reference body to the deformed body:

    $$
    d\mathbf{x} = \mathbf{F}\, d\mathbf{X}
    $$

    It is the fundamental local measure of how an infinitesimal neighborhood translates, rotates, stretches, and shears.

* **Key properties:**
    * **Pure translation / no deformation:** $\mathbf{u}$ is constant $\implies \frac{\partial \mathbf{u}}{\partial \mathbf{X}} = \mathbf{0} \implies \mathbf{F} = \mathbf{I}$.
    * **Pure rigid rotation:** $\mathbf{F} = \mathbf{R} \in SO(3)$ (an orthogonal matrix with $\mathbf{R}^T \mathbf{R} = \mathbf{I}$ and $\det \mathbf{R} = 1$). Notice that $\mathbf{F} \neq \mathbf{I}$ even though the material experiences zero strain.
    * **Local volume ratio:**

        $$
        J = \det \mathbf{F} = \frac{dv}{dV}
        $$

        Physically, $J > 0$ (matter cannot invert or vanish). Incompressibility corresponds to $J = 1$.

* **Significance of $\mathbf{F}$:** Almost every subsequent object in finite-strain solid mechanics is built directly from $\mathbf{F}$—including rotation-free strain tensors (stripping out $\mathbf{R}$), volume/area mappings for converting integrals between $\Omega_0$ and $\Omega$, and the multiplicative split $\mathbf{F} = \mathbf{F}^e \mathbf{F}^p$ in finite plasticity.

### 1.3 Cauchy–Green Deformation Tensors ($\mathbf{C}, \mathbf{b}$)

Because $\mathbf{F}$ mixes rigid rotation with stretching and shearing ($\mathbf{F} = \mathbf{R} \neq \mathbf{I}$ under pure rotation), we construct symmetric, positive-definite deformation tensors by comparing squared lengths of infinitesimal material vectors.

#### Right Cauchy–Green Tensor ($\mathbf{C} = \mathbf{F}^T \mathbf{F}$)

* **Domain:** Reference configuration ($\Omega_0 \rightarrow \Omega_0$; acts on $d\mathbf{X}$).
* **Geometric meaning:** Computes the **deformed squared length** of a reference vector $d\mathbf{X}$:

    $$
    \|d\mathbf{x}\|^2 = d\mathbf{X}^T (\mathbf{F}^T \mathbf{F})\, d\mathbf{X} = d\mathbf{X}^T \mathbf{C}\, d\mathbf{X}
    $$

* **Key properties:** Symmetric positive definite; unstrained $\iff \mathbf{C} = \mathbf{I}$; invariant under superimposed spatial rotations ($\mathbf{F} \to \mathbf{Q}\mathbf{F} \implies \mathbf{C} \to \mathbf{C}$).

#### Left Cauchy–Green Tensor ($\mathbf{b} = \mathbf{F} \mathbf{F}^T$)

* **Domain:** Current configuration ($\Omega \rightarrow \Omega$; acts on $d\mathbf{x}$).
* **Geometric meaning:** Its inverse $\mathbf{b}^{-1} = \mathbf{F}^{-T}\mathbf{F}^{-1}$ computes the **reference squared length** of a deformed vector $d\mathbf{x}$:

    $$
    \|d\mathbf{X}\|^2 = d\mathbf{x}^T (\mathbf{F}^{-T} \mathbf{F}^{-1})\, d\mathbf{x} = d\mathbf{x}^T \mathbf{b}^{-1}\, d\mathbf{x}
    $$

* **Key properties:** Symmetric positive definite; unstrained $\iff \mathbf{b} = \mathbf{I}$; transforms with superimposed spatial rotations ($\mathbf{F} \to \mathbf{Q}\mathbf{F} \implies \mathbf{b} \to \mathbf{Q}\mathbf{b}\mathbf{Q}^T$).

#### Polar Decomposition & Principal Stretches

Factoring $\mathbf{F} = \mathbf{R}\mathbf{U} = \mathbf{V}\mathbf{R}$ (with $\mathbf{R} \in SO(3)$ and symmetric positive-definite stretches $\mathbf{U}, \mathbf{V}$) gives:

$$
\mathbf{C} = \mathbf{U}^2, \qquad \mathbf{b} = \mathbf{V}^2 = \mathbf{R}\mathbf{C}\mathbf{R}^T
$$

$\mathbf{C}$ and $\mathbf{b}$ share identical eigenvalues $\lambda_1^2, \lambda_2^2, \lambda_3^2$ ($\lambda_i > 0$), where $\lambda_i$ are the **principal stretches** along three mutually orthogonal principal axes (in $\Omega_0$ for $\mathbf{C}$ and rotated by $\mathbf{R}$ into $\Omega$ for $\mathbf{b}$).

### 1.4 Finite Strain Measures ($\mathbf{E}, \mathbf{e}, \mathbf{E}^{(0)}, \boldsymbol{\varepsilon}$)

Because $\mathbf{C}$ and $\mathbf{b}$ equal $\mathbf{I}$ rather than $\mathbf{0}$ in the undeformed state, symmetric **strain tensors** are defined to vanish under rigid-body motion ($\mathbf{F} = \mathbf{R} \implies \text{strain} = \mathbf{0}$) and recover the small-strain tensor $\frac{1}{2}(\nabla \mathbf{u} + \nabla \mathbf{u}^T)$ when displacement gradients are small.

#### Green–Lagrange Strain ($\mathbf{E}$)

$$
\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I}) = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})
$$

* **Domain:** Reference configuration ($\Omega_0 \rightarrow \Omega_0$; acts on $d\mathbf{X}$).
* **Geometric meaning:** Measures the **change in dot product** (lengths and angles) of two reference vectors $d\mathbf{X}_1, d\mathbf{X}_2$:

    $$
    d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2 = 2\, d\mathbf{X}_1^T \mathbf{E}\, d\mathbf{X}_2
    $$

* **In terms of $\nabla_0 \mathbf{u} = \frac{\partial \mathbf{u}}{\partial \mathbf{X}}$:** $\mathbf{E} = \frac{1}{2}(\nabla_0 \mathbf{u} + \nabla_0 \mathbf{u}^T + \nabla_0 \mathbf{u}^T \nabla_0 \mathbf{u})$.
* **Why squared lengths?** Using $\mathbf{F}^T\mathbf{F}$ strips out rotation $\mathbf{R}$ as a pure polynomial in $\nabla_0 \mathbf{u}$ without requiring a matrix square root, while still matching $\Delta L / L_0$ to first order.
* **Role:** Standard in Total Lagrangian formulations; work-conjugate to the Second Piola–Kirchhoff stress ($\mathbf{S}$).

#### Euler–Almansi Strain ($\mathbf{e}$)

$$
\mathbf{e} = \frac{1}{2}(\mathbf{I} - \mathbf{b}^{-1}) = \frac{1}{2}(\mathbf{I} - \mathbf{F}^{-T}\mathbf{F}^{-1})
$$

* **Domain:** Current configuration ($\Omega \rightarrow \Omega$; acts on $d\mathbf{x}$).
* **Geometric meaning:** Measures the exact same change in dot product, expressed in terms of deformed vectors $d\mathbf{x}_1, d\mathbf{x}_2$:

    $$
    d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2 = 2\, d\mathbf{x}_1^T \mathbf{e}\, d\mathbf{x}_2
    $$

* **In terms of $\nabla \mathbf{u} = \frac{\partial \mathbf{u}}{\partial \mathbf{x}}$:** $\mathbf{e} = \frac{1}{2}(\nabla \mathbf{u} + \nabla \mathbf{u}^T - \nabla \mathbf{u}^T \nabla \mathbf{u})$.
* **Role:** Spatial counterpart to $\mathbf{E}$ for Updated Lagrangian descriptions.

#### Logarithmic (Hencky) Strain ($\mathbf{E}^{(0)}, \boldsymbol{\varepsilon}$)

Motivated by 1D additive "true strain" $d\varepsilon = d\ell / \ell \implies \varepsilon = \int_{L_0}^{L} \frac{d\ell}{\ell} = \ln(\lambda)$, the 3D logarithmic strain applies the natural logarithm to the eigenvalues of the symmetric stretch tensors $\mathbf{U}$ and $\mathbf{V}$:

* **Reference configuration ($\Omega_0 \rightarrow \Omega_0$):**

    $$
    \mathbf{E}^{(0)} = \ln \mathbf{U} = \frac{1}{2}\ln \mathbf{C} = \sum_{i=1}^{3} \ln(\lambda_i)\,\mathbf{N}_i \otimes \mathbf{N}_i
    $$

* **Current configuration ($\Omega \rightarrow \Omega$):**

    $$
    \boldsymbol{\varepsilon} = \ln \mathbf{V} = \frac{1}{2}\ln \mathbf{b} = \sum_{i=1}^{3} \ln(\lambda_i)\,\mathbf{n}_i \otimes \mathbf{n}_i
    $$

    where $\mathbf{N}_i$ and $\mathbf{n}_i = \mathbf{R}\mathbf{N}_i$ are the orthonormal principal directions in $\Omega_0$ and $\Omega$, respectively, and $\boldsymbol{\varepsilon} = \mathbf{R}\mathbf{E}^{(0)}\mathbf{R}^T$.

* **Key properties:**
    * Symmetric between tension and compression ($\ln(2) = -\ln(0.5)$).
    * **Exact volumetric/deviatoric split:** $\operatorname{tr}(\boldsymbol{\varepsilon}) = \sum \ln(\lambda_i) = \ln(\lambda_1 \lambda_2 \lambda_3) = \ln J$, so:

        $$
        \boldsymbol{\varepsilon} = \frac{1}{3}(\ln J)\,\mathbf{I} + \operatorname{dev}(\boldsymbol{\varepsilon})
        $$

        This allows finite-strain $J_2$ plasticity to carry over the additive small-strain radial return structure directly into principal log-strain space.

### 1.5 Line, Area, and Volume Maps

* **Line element:** $d\mathbf{x} = \mathbf{F}\,d\mathbf{X}$
* **Volume element:** $dv = J\,dV$, with $J = \det\mathbf{F} > 0$
* **Oriented area (Nanson's formula):**

    $$
    \mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA
    $$

    giving area ratio $\frac{da}{dA} = \|J\mathbf{F}^{-T}\mathbf{N}\|$ and unit normal $\mathbf{n} = \frac{\mathbf{F}^{-T}\mathbf{N}}{\|\mathbf{F}^{-T}\mathbf{N}\|}$.

* **Related identity (derivative of $J$):**

    $$
    \frac{\partial J}{\partial \mathbf{F}} = J\mathbf{F}^{-T}
    $$

### 1.6 Pull-Back & Push-Forward

| Object | Push-forward ($\Omega_0 \to \Omega$) | Pull-back ($\Omega \to \Omega_0$) |
| --- | --- | --- |
| Line / tangent vector | $\mathbf{F}\,(\,\cdot\,)$ | $\mathbf{F}^{-1}(\,\cdot\,)$ |
| Gradient / normal vector | $\mathbf{F}^{-T}(\,\cdot\,)$ | $\mathbf{F}^{T}(\,\cdot\,)$ |
| Metric-flavor tensor (*covariant*) | $\mathbf{F}^{-T}(\,\cdot\,)\mathbf{F}^{-1}$ | $\mathbf{F}^{T}(\,\cdot\,)\mathbf{F}$ |
| Dual / flux-flavor tensor (*contravariant*) | $\mathbf{F}(\,\cdot\,)\mathbf{F}^{T}$ | $\mathbf{F}^{-1}(\,\cdot\,)\mathbf{F}^{-T}$ |

* **Key pairs:** $\mathbf{C} \leftrightarrow \mathbf{I}$, $\mathbf{I} \leftrightarrow \mathbf{b}^{-1}$, $\mathbf{E} \leftrightarrow \mathbf{e}$, and $\dot{\mathbf{E}} \leftrightarrow \mathbf{D}$ (*covariant*); $\mathbf{I} \leftrightarrow \mathbf{b}$, $\mathbf{C}^{-1} \leftrightarrow \mathbf{I}$, and $\mathbf{S} \leftrightarrow \boldsymbol{\tau}$ (*contravariant*).
* **Invariant dual contraction:** Contraction of a dual pair cancels $\mathbf{F}$ (e.g., $\mathbf{S}:\dot{\mathbf{E}} = \boldsymbol{\tau}:\mathbf{D}$).
* **Caveat:** Logarithmic strains relate by rigid rotation $\mathbf{R}$ ($\boldsymbol{\varepsilon} = \mathbf{R}\,\mathbf{E}^{(0)}\,\mathbf{R}^T$), not $\mathbf{F}$-pull-back.

### 1.7 Rate Kinematics & Frame Indifference

* **Spatial velocity gradient:** $\mathbf{L} = \nabla\mathbf{v} = \dot{\mathbf{F}}\mathbf{F}^{-1}$ (with $\frac{d}{dt}(d\mathbf{x}) = \mathbf{L}\,d\mathbf{x}$).
* **Additive split ($\mathbf{L} = \mathbf{D} + \mathbf{W}$):**

    $$
    \mathbf{D} = \frac{1}{2}(\mathbf{L} + \mathbf{L}^T) \quad (\text{rate of deformation}), \qquad \mathbf{W} = \frac{1}{2}(\mathbf{L} - \mathbf{L}^T) \quad (\text{spin tensor})
    $$

* **Rate identities (spin $\mathbf{W}$ drops out):**

    $$
    \dot{J} = J\operatorname{tr}(\mathbf{D}) = J\,(\nabla \cdot \mathbf{v}), \qquad \dot{\mathbf{E}} = \mathbf{F}^T\mathbf{D}\,\mathbf{F}
    $$

* **Objectivity under $\mathbf{x}^*(t) = \mathbf{Q}(t)\mathbf{x}(t) + \mathbf{c}(t)$ ($\mathbf{F}^* = \mathbf{Q}\mathbf{F}$):**

| Class | Tensors | Transformation | Objective? |
| --- | --- | --- | --- |
| Material ($\Omega_0$) | $\mathbf{C}, \mathbf{E}, \dot{\mathbf{E}}$ | $\mathbf{A}^* = \mathbf{A}$ | Yes |
| Spatial stretching ($\Omega$) | $\mathbf{b}, \mathbf{e}, \mathbf{D}$ | $\mathbf{a}^* = \mathbf{Q}\mathbf{a}\mathbf{Q}^T$ | Yes |
| Spin / velocity gradient ($\Omega$) | $\mathbf{L}, \mathbf{W}$ | $\mathbf{Q}(\cdot)\mathbf{Q}^T + \dot{\mathbf{Q}}\mathbf{Q}^T$ | No |

---

## 2. Stress & Balance Laws

### 2.1 Stress Tensors

| Tensor | Definition / Conversions | Domain | Symmetric? | Objective Form |
| --- | --- | --- | --- | --- |
| Cauchy ($\boldsymbol{\sigma}$) | $d\mathbf{f} = \boldsymbol{\sigma}\mathbf{n}\,da$;\; $\boldsymbol{\sigma} = \tfrac{1}{J}\mathbf{P}\mathbf{F}^T = \tfrac{1}{J}\mathbf{F}\mathbf{S}\mathbf{F}^T$ | $\Omega \to \Omega$ | Yes | $\mathbf{Q}\boldsymbol{\sigma}\mathbf{Q}^T$ |
| Kirchhoff ($\boldsymbol{\tau}$) | $\boldsymbol{\tau} = J\boldsymbol{\sigma} = \mathbf{F}\mathbf{S}\mathbf{F}^T = \mathbf{P}\mathbf{F}^T$ | $\Omega \to \Omega$ | Yes | $\mathbf{Q}\boldsymbol{\tau}\mathbf{Q}^T$ |
| 1st PK ($\mathbf{P}$) | $d\mathbf{f} = \mathbf{P}\mathbf{N}\,dA$;\; $\mathbf{P} = J\boldsymbol{\sigma}\mathbf{F}^{-T} = \mathbf{F}\mathbf{S} = \boldsymbol{\tau}\mathbf{F}^{-T}$ | $\Omega_0 \to \Omega$ | No ($\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$) | $\mathbf{Q}\mathbf{P}$ |
| 2nd PK ($\mathbf{S}$) | $\mathbf{F}^{-1}d\mathbf{f} = \mathbf{S}\mathbf{N}\,dA$;\; $\mathbf{S} = \mathbf{F}^{-1}\mathbf{P} = \mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T} = J\mathbf{F}^{-1}\boldsymbol{\sigma}\mathbf{F}^{-T}$ | $\Omega_0 \to \Omega_0$ | Yes | $\mathbf{S}$ |

*(Derived via Nanson's formula $\mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA$; $\mathbf{S} \leftrightarrow \boldsymbol{\tau}$ is an exact contravariant push-forward / pull-back pair.)*

### 2.2 Stress Power & Work Conjugacy

$$
\mathcal{P}_{\text{int}} = \int_{\Omega} \boldsymbol{\sigma}:\mathbf{D}\,dv = \int_{\Omega_0} \boldsymbol{\tau}:\mathbf{D}\,dV = \int_{\Omega_0} \mathbf{P}:\dot{\mathbf{F}}\,dV = \int_{\Omega_0} \mathbf{S}:\dot{\mathbf{E}}\,dV = \int_{\Omega_0} \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}\,dV
$$

| Stress | Conjugate Rate | Volume |
| --- | --- | --- |
| $\boldsymbol{\sigma}$ | $\mathbf{D}$ | Current $dv$ |
| $\boldsymbol{\tau} = J\boldsymbol{\sigma}$ | $\mathbf{D}$ | Reference $dV$ |
| $\mathbf{P} = J\boldsymbol{\sigma}\mathbf{F}^{-T}$ | $\dot{\mathbf{F}}$ | Reference $dV$ |
| $\mathbf{S} = \mathbf{F}^{-1}\mathbf{P}$ | $\dot{\mathbf{E}} = \tfrac{1}{2}\dot{\mathbf{C}}$ | Reference $dV$ |

* **Key consequences:** $\boldsymbol{\sigma}:\mathbf{W} = 0$ (spin does zero internal work); hyperelasticity uses $\mathbf{P} = \partial\psi/\partial\mathbf{F}$ and $\mathbf{S} = \partial\psi/\partial\mathbf{E} = 2\,\partial\psi/\partial\mathbf{C}$; replacing $\mathbf{v}$ with virtual displacement $\delta\mathbf{u}$ yields FEA internal virtual work. *(Isotropic materials also satisfy $\boldsymbol{\tau}:\mathbf{D} = \sum_i \tau_i \dot{\varepsilon}_i$ with $\boldsymbol{\varepsilon} = \ln\mathbf{V}$.)*

### 2.3 Balance Laws & Weak Forms

* **Conservation of mass:** $\rho J = \rho_0 \iff \rho\,dv = \rho_0\,dV$ (where $J = \det\mathbf{F}$); spatial continuity check: $\dot{\rho} + \rho\,(\nabla\cdot\mathbf{v}) = 0$.
* **Angular momentum (symmetry):** $\boldsymbol{\sigma} = \boldsymbol{\sigma}^T$, $\boldsymbol{\tau} = \boldsymbol{\tau}^T$, $\mathbf{S} = \mathbf{S}^T$, and $\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$.

| Formulation | Strong Form (Local PDE) | Weak Form (Virtual Work) | Internal Term Notes |
| --- | --- | --- | --- |
| **Total Lagrangian ($\Omega_0$)** | $\nabla_0\cdot\mathbf{P} + \rho_0\mathbf{b}_0 = \rho_0\ddot{\mathbf{u}}$ (index: $\frac{\partial P_{iI}}{\partial X_I} + \rho_0 b_{0i} = \rho_0\ddot{u}_i$) | $\int_{\Omega_0}\rho_0\ddot{\mathbf{u}}\cdot\delta\mathbf{u}\,dV + \int_{\Omega_0}\mathbf{P}:\delta\mathbf{F}\,dV = \int_{\Omega_0}\rho_0\mathbf{b}_0\cdot\delta\mathbf{u}\,dV + \int_{\Gamma_{0t}}\bar{\mathbf{t}}_0\cdot\delta\mathbf{u}\,dA$ | $\delta\mathbf{F} = \frac{\partial(\delta\mathbf{u})}{\partial\mathbf{X}}$;\; $\mathbf{P}:\delta\mathbf{F} = \mathbf{S}:\delta\mathbf{E}$ |
| **Updated Lagrangian ($\Omega$)** | $\nabla\cdot\boldsymbol{\sigma} + \rho\mathbf{b} = \rho\dot{\mathbf{v}}$ (index: $\frac{\partial \sigma_{ij}}{\partial x_j} + \rho b_i = \rho\dot{v}_i$) | $\int_{\Omega}\rho\dot{\mathbf{v}}\cdot\delta\mathbf{u}\,dv + \int_{\Omega}\boldsymbol{\sigma}:\delta\mathbf{D}\,dv = \int_{\Omega}\rho\mathbf{b}\cdot\delta\mathbf{u}\,dv + \int_{\Gamma_t}\bar{\mathbf{t}}\cdot\delta\mathbf{u}\,da$ | $\delta\mathbf{D} = \frac{1}{2}\!\bigl(\nabla\delta\mathbf{u} + (\nabla\delta\mathbf{u})^T\bigr)$;\; $\int_\Omega \boldsymbol{\sigma}:\delta\mathbf{D}\,dv = \int_{\Omega_0} \boldsymbol{\tau}:\delta\mathbf{D}\,dV$ |

* **BCs & loads:** $\delta\mathbf{u} = \mathbf{0}$ on $\Gamma_u$ ($\Gamma_{0u}$); $\dot{\mathbf{v}} = \ddot{\mathbf{u}}$ is the same material acceleration in both forms (set to $\mathbf{0}$ in quasi-statics); a follower pressure $\bar{\mathbf{t}} = -p\mathbf{n}$ pulls back via Nanson's formula ($\mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA$) to $\bar{\mathbf{t}}_0\,dA = -pJ\mathbf{F}^{-T}\mathbf{N}\,dA$.

---

## 3. Hyperelasticity & Linearization

### 3.1 Strain Energy Density, Objectivity, Isotropy & Stress

* **Potential & symmetry reductions:** Conservative reversible elasticity requires $\psi(\mathbf{F})$ per unit $dV$ ($\dot{\psi} = \mathbf{P}:\dot{\mathbf{F}} = \mathbf{S}:\dot{\mathbf{E}} = \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}$); objectivity $\psi(\mathbf{Q}\mathbf{F}) = \psi(\mathbf{F}) \implies \psi = \hat{\psi}(\mathbf{C}) = \tilde{\psi}(\mathbf{E})$ (guarantees $\mathbf{S} = \mathbf{S}^T$ and $\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$); isotropy $\psi(\mathbf{F}\mathbf{Q}_0) = \psi(\mathbf{F}) \implies \psi = \psi(I_1, I_2, I_3)$.
* **Stress relations** (with $\mathbf{C} = \mathbf{F}^T\mathbf{F}$, $\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I})$, $J = \det\mathbf{F}$):

    $$
    \mathbf{S} = 2\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}} = \frac{\partial\tilde{\psi}}{\partial\mathbf{E}}, \qquad \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}} = \mathbf{F}\mathbf{S}, \qquad \boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = 2\,\mathbf{F}\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}}\,\mathbf{F}^T, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau}
    $$

| Scalar | Definition | Derivative $\partial(\cdot)/\partial\mathbf{C}$ |
| --- | --- | --- |
| $I_1$ | $\operatorname{tr}(\mathbf{C}) = \lambda_1^2 + \lambda_2^2 + \lambda_3^2$ | $\mathbf{I}$ |
| $I_2$ | $\frac{1}{2}\!\left[(\operatorname{tr}\mathbf{C})^2 - \operatorname{tr}(\mathbf{C}^2)\right]$ | $I_1\mathbf{I} - \mathbf{C}$ |
| $I_3$ | $\det(\mathbf{C}) = J^2$ | $I_3\,\mathbf{C}^{-1}$ |
| $J$ | $\det\mathbf{F} = I_3^{1/2}$ | $\frac{1}{2}J\,\mathbf{C}^{-1}$ |
| $\ln J$ | $\frac{1}{2}\ln I_3$ | $\frac{1}{2}\mathbf{C}^{-1}$ |

* **General isotropic 2nd PK stress:**

    $$
    \mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = 2\!\left[\left(\frac{\partial\psi}{\partial I_1} + I_1\frac{\partial\psi}{\partial I_2}\right)\mathbf{I} - \frac{\partial\psi}{\partial I_2}\,\mathbf{C} + I_3\frac{\partial\psi}{\partial I_3}\,\mathbf{C}^{-1}\right]
    $$

### 3.2 Isochoric–Volumetric Split & Standard Hyperelastic Models

* **Small-strain Hooke's law & moduli:** $\boldsymbol{\sigma}_{\text{lin}} = \lambda(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})\mathbf{I} + 2\mu\,\boldsymbol{\varepsilon}_{\text{lin}} = \kappa(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})\mathbf{I} + 2\mu\,\operatorname{dev}(\boldsymbol{\varepsilon}_{\text{lin}})$ with $\mu = G = \frac{E}{2(1+\nu)}$, $\lambda = \frac{E\nu}{(1+\nu)(1-2\nu)} = \kappa - \frac{2}{3}\mu$, $\kappa = \frac{E}{3(1-2\nu)}$ ($\lambda, \kappa \to \infty$ as $\nu \to 0.5$).
* **Flory split & modified invariants:** $\mathbf{F} = J^{1/3}\bar{\mathbf{F}}$ ($\det\bar{\mathbf{F}} = 1$),\; $\bar{\mathbf{C}} = J^{-2/3}\mathbf{C}$,\; $\bar{\mathbf{b}} = J^{-2/3}\mathbf{b}$,\; $\bar{I}_1 = J^{-2/3}I_1$,\; $\bar{I}_2 = J^{-4/3}I_2$,\; $\bar{I}_3 = 1$;\; decoupled energy $\psi(\mathbf{C}) = \psi_{\text{iso}}(\bar{\mathbf{C}}) + U(J)$.
* **Spherical–deviatoric stress & pressure:** $\boldsymbol{\sigma} = \sigma_m\mathbf{I} + \operatorname{dev}(\boldsymbol{\sigma})$ with $\sigma_m = \frac{1}{3}\operatorname{tr}(\boldsymbol{\sigma})$ and tension-positive hydrostatic stress $p = U'(J)$ ($U(1) = U'(1) = 0$, $U''(1) = \kappa$).

| Model | Energy $\psi$ | Stress Formula |
| --- | --- | --- |
| **SVK** | $\frac{\lambda}{2}(\operatorname{tr}\mathbf{E})^2 + \mu\,\mathbf{E}:\mathbf{E}$ | $\mathbf{S} = \lambda(\operatorname{tr}\mathbf{E})\mathbf{I} + 2\mu\,\mathbf{E}$ |
| **Coupled Neo-Hookean** | $\frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2$ | $\boldsymbol{\tau} = \mu(\mathbf{b} - \mathbf{I}) + \lambda(\ln J)\mathbf{I}$ |
| **Decoupled Neo-Hookean** | $\frac{\mu}{2}(\bar{I}_1 - 3) + U(J)$ | $\boldsymbol{\tau} = \mu\,\operatorname{dev}(\bar{\mathbf{b}}) + Jp\,\mathbf{I}$ |
| **Hencky (Log-Strain)** | $\frac{\kappa}{2}(\ln J)^2 + \mu\,\|\operatorname{dev}\boldsymbol{\varepsilon}\|^2$ | $\boldsymbol{\tau} = \kappa(\ln J)\mathbf{I} + 2\mu\,\operatorname{dev}(\boldsymbol{\varepsilon})$ |

* **Standard $U(J)$ choices:** Simo–Miehe $\frac{\kappa}{2}\!\left(\frac{J^2 - 1}{2} - \ln J\right)$ [$p = \frac{\kappa}{2}(J - J^{-1})$]; quadratic log $\frac{\kappa}{2}(\ln J)^2$ [$p = \frac{\kappa\ln J}{J}$]; quadratic penalty $\frac{\kappa}{2}(J - 1)^2$ [$p = \kappa(J - 1)$].

### 3.3 Elasticity Tensors & Consistent Linearization

* **Directional linearization & Newton step:** $D f(\mathbf{u})[\Delta\mathbf{u}] \equiv \left.\frac{d}{d\epsilon}f(\mathbf{u} + \epsilon\,\Delta\mathbf{u})\right|_{\epsilon=0}$; solving $G(\mathbf{u}; \delta\mathbf{u}) + DG[\Delta\mathbf{u}] = 0$ gives $DG[\Delta\mathbf{u}] = -G(\mathbf{u}; \delta\mathbf{u})$, which in statics becomes $(\mathbf{K}_{\text{mat}} + \mathbf{K}_{\text{geo}})\,\Delta\mathbf{u}_h = -\mathbf{R}(\mathbf{u}_h)$ (with linear inertia $G_{\text{inert}}$ contributing $\mathbf{M}$, scaled by $\frac{1}{\beta\Delta t^2}$ in implicit dynamics).

| Tensor | Domain | Definition / Relation | Weak-Form Role |
| --- | --- | --- | --- |
| **Material ($\mathbb{C}$)** | $\Omega_0$ | $\frac{\partial\mathbf{S}}{\partial\mathbf{E}} = 2\,\frac{\partial\mathbf{S}}{\partial\mathbf{C}} = 4\,\frac{\partial^2\hat{\psi}}{\partial\mathbf{C}\partial\mathbf{C}}$ | TL $\mathbf{K}_{\text{mat}}$: $\int_{\Omega_0}\delta\mathbf{E}:\mathbb{C}:\Delta\mathbf{E}\,dV$ |
| **First ($\mathbb{A}$)** | $\Omega_0 \to \Omega$ | $\frac{\partial\mathbf{P}}{\partial\mathbf{F}} = \frac{\partial^2\psi}{\partial\mathbf{F}\partial\mathbf{F}}$;\; $\mathcal{A}_{iIjJ} = \delta_{ij}S_{IJ} + F_{iK}F_{jL}\mathcal{C}_{KILJ}$ | TL unified: $\int_{\Omega_0}\delta\mathbf{F}:\mathbb{A}:\Delta\mathbf{F}\,dV$ |
| **Spatial ($\mathbb{c}$)** | $\Omega$ | $c_{ijkl} = \frac{1}{J}F_{iI}F_{jJ}F_{kK}F_{lL}\mathcal{C}_{IJKL}$ | UL $\mathbf{K}_{\text{mat}}$: $\int_{\Omega}\delta\mathbf{D}:\mathbb{c}:\Delta\mathbf{D}\,dv$ |

* **Geometric stiffness ($\mathbf{K}_{\text{geo}}$):** TL $\int_{\Omega_0}(\Delta\mathbf{F}\,\mathbf{S}):\delta\mathbf{F}\,dV$ = UL $\int_{\Omega}\bigl((\nabla\Delta\mathbf{u})\,\boldsymbol{\sigma}\bigr):(\nabla\delta\mathbf{u})\,dv$ (tension stiffening $\mathbf{S} > 0$, compression softening/buckling $\mathbf{S} < 0$; vanishes at $\mathbf{S} = \mathbf{0}$). TL and UL give the exact same $\mathbf{K}_T$.
* **Symmetries:** Hyperelastic $\mathbb{C}, \mathbb{c}$ have minor + major symmetries $\implies$ symmetric $6\times 6$ Voigt matrix and $\mathbf{K}_T = \mathbf{K}_T^T$ under dead loads.
* **Coupled Neo-Hookean tangent:**

    $$
    \mathcal{C}_{IJKL} = \lambda\,C^{-1}_{IJ} C^{-1}_{KL} + (\mu - \lambda\ln J)\!\left(C^{-1}_{IK} C^{-1}_{JL} + C^{-1}_{IL} C^{-1}_{JK}\right), \qquad c_{ijkl} = \frac{\lambda}{J}\,\delta_{ij}\delta_{kl} + \frac{\mu - \lambda\ln J}{J}\!\left(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}\right)
    $$
