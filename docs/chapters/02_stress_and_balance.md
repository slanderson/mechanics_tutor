# Chapter 2: Stress & Balance Laws

Chapter 1 described how a body moves and deforms without mentioning forces. This chapter introduces the four finite-strain stress tensors, links them to strain rates through mechanical power (work conjugacy), and writes the strong and weak forms of momentum balance in both the current ($\Omega$, Updated Lagrangian) and reference ($\Omega_0$, Total Lagrangian) configurations.

---

## 2.1 Finite-Strain Stress Tensors ($\boldsymbol{\sigma}, \mathbf{P}, \mathbf{S}, \boldsymbol{\tau}$)

When deformation is large, surface patches stretch, tilt, and rotate ($da \neq dA$, $\mathbf{n} \neq \mathbf{N}$). Defining stress therefore requires two bookkeeping choices: **which area** to divide force by ($da$ vs. $dA$), and **which configuration** holds the force vector ($d\mathbf{f} \in \Omega$ vs. pulled-back $d\mathbf{f}_0 = \mathbf{F}^{-1}d\mathbf{f} \in \Omega_0$).

![Four finite-strain stress tensors and their relationships](../assets/ch02_stress_measures.svg)

### Cauchy Stress ($\boldsymbol{\sigma}$)

On a deformed internal cut with outward unit normal $\mathbf{n}$ and area $da$, the actual physical force $d\mathbf{f}$ defines the Cauchy traction vector $\mathbf{t} = d\mathbf{f}/da$ and the **Cauchy ("true") stress tensor** $\boldsymbol{\sigma}$ ($\Omega \to \Omega$):

$$
d\mathbf{f} = \mathbf{t}\,da = \boldsymbol{\sigma}\mathbf{n}\,da
$$

$\boldsymbol{\sigma}$ is symmetric ($\boldsymbol{\sigma} = \boldsymbol{\sigma}^T$, from angular momentum balance in Section 2.3) and spatial-objective ($\boldsymbol{\sigma}^* = \mathbf{Q}\boldsymbol{\sigma}\mathbf{Q}^T$). Its practical drawback is that integrals over $\partial\Omega$ depend on the unknown deformed geometry.

### First Piola–Kirchhoff Stress ($\mathbf{P}$)

To integrate force balance over the known reference configuration $\Omega_0$, divide the **same actual spatial force** $d\mathbf{f}$ on a mapped material patch ($dA \mapsto da$) by its reference area $dA$: $d\mathbf{f} = \mathbf{P}\mathbf{N}\,dA$. Substituting Nanson's formula $\mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA$ (where $J = \det\mathbf{F} = dv/dV$) into $d\mathbf{f} = \boldsymbol{\sigma}\mathbf{n}\,da$ gives:

$$
\mathbf{P} = J\boldsymbol{\sigma}\mathbf{F}^{-T}, \qquad \boldsymbol{\sigma} = \frac{1}{J}\mathbf{P}\mathbf{F}^T
$$

* **Two-point tensor ($\Omega_0 \to \Omega$):** Maps a reference normal $\mathbf{N} \in \Omega_0$ to a spatial force vector $d\mathbf{f} \in \Omega$.
* **Unsymmetric:** Symmetry of $J\boldsymbol{\sigma}$ yields $\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$ rather than $\mathbf{P} = \mathbf{P}^T$.
* **Observer rotation:** Under $\mathbf{x}^* = \mathbf{Q}(t)\mathbf{x} + \mathbf{c}(t)$, $\mathbf{P}^* = \mathbf{Q}\mathbf{P}$ (rotates on the left, like $\mathbf{F}$).
* **Role:** Natural stress for equilibrium on $\Omega_0$ (Total Lagrangian) and direct derivative $\mathbf{P} = \partial\psi/\partial\mathbf{F}$ in hyperelasticity (Chapter 3).

### Second Piola–Kirchhoff Stress ($\mathbf{S}$)

Pulling the spatial force vector itself back to the reference configuration ($d\mathbf{f}_0 \equiv \mathbf{F}^{-1}d\mathbf{f} = \mathbf{S}\mathbf{N}\,dA$) yields a purely material stress ($\Omega_0 \to \Omega_0$):

$$
\mathbf{S} = \mathbf{F}^{-1}\mathbf{P} = J\mathbf{F}^{-1}\boldsymbol{\sigma}\mathbf{F}^{-T}, \qquad \mathbf{P} = \mathbf{F}\mathbf{S}
$$

* **Symmetric ($\mathbf{S} = \mathbf{S}^T$):** Inherited directly from $\boldsymbol{\sigma} = \boldsymbol{\sigma}^T$.
* **Material-invariant ($\mathbf{S}^* = \mathbf{S}$):** Under $\mathbf{F}^* = \mathbf{Q}\mathbf{F}$ and $\boldsymbol{\sigma}^* = \mathbf{Q}\boldsymbol{\sigma}\mathbf{Q}^T$, all $\mathbf{Q}$ factors cancel.
* **Role:** Although $d\mathbf{f}_0$ is a pulled-back pseudo-force rather than a directly measured load, $\mathbf{S}$ is the cleanest stress for material constitutive laws $\mathbf{S}(\mathbf{C})$ or $\mathbf{S}(\mathbf{E})$ in Total Lagrangian formulations.

### Kirchhoff Stress ($\boldsymbol{\tau}$)

Scaling Cauchy stress by the volume ratio $J = \det\mathbf{F} = dv/dV$ defines the **Kirchhoff stress** ($\Omega \to \Omega$):

$$
\boldsymbol{\tau} \equiv J\boldsymbol{\sigma} = \mathbf{F}\mathbf{S}\mathbf{F}^T, \qquad \mathbf{S} = \mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T}, \qquad \mathbf{P} = \boldsymbol{\tau}\mathbf{F}^{-T}
$$

Removing the factor of $J$ makes $\mathbf{S} \leftrightarrow \boldsymbol{\tau}$ an exact dual (*contravariant*) push-forward / pull-back pair (Section 1.6). $\boldsymbol{\tau}$ is symmetric, spatial-objective ($\boldsymbol{\tau}^* = \mathbf{Q}\boldsymbol{\tau}\mathbf{Q}^T$), and widely used in Updated Lagrangian and finite-strain plasticity formulations (Chapter 5).

### Geometric Example: Bent Cantilever Tip Element

Consider a cantilevered beam with one element through the thickness that bends so the tip element translates into previously empty air, rotates $30^\circ$ clockwise, stretches axially ($\lambda_1 = 1.25$), and thins ($\lambda_2 = 0.80$, $J = 1$) under a follower tension load $d\mathbf{f}$ normal to the deformed tip face:

![Cantilever tip element showing σ, P, and S](../assets/ch02_cantilever_tip.svg)

* **Same material particles ($\mathbf{X} \mapsto \mathbf{x}$):** $\mathbf{P}(\mathbf{X})$ and $\mathbf{S}(\mathbf{X})$ always stay attached to the *same* material element and painted tip patch $dA \mapsto da$ — never whatever unrelated particle sat at the deformed spatial coordinate at $t = 0$.
* **Why $\mathbf{P}$ is unsymmetric:** $\mathbf{P}$ keeps the real $-30^\circ$ force vector $d\mathbf{f}$ acting on the horizontal-normal reference face $\mathbf{N}$, producing both $P_{11}$ and $P_{21} \neq 0$ while the traction-free top/bottom faces force $P_{12} = 0$.
* **Why $\mathbf{S}$ ignores rotation:** Applying $\mathbf{F}^{-1}$ un-rotates $d\mathbf{f}$ by $+30^\circ$ back to horizontal and scales by $1/\lambda_1$, recovering a purely diagonal, rotation-blind stress $\mathbf{S} = \operatorname{diag}(0.64\sigma, 0)$.

### Summary Comparison

| Stress Tensor | Formula | Domain | Symmetric? | Under $\mathbf{x}^* = \mathbf{Q}\mathbf{x} + \mathbf{c}$ | Primary Role |
| --- | --- | --- | --- | --- | --- |
| **Cauchy** ($\boldsymbol{\sigma}$) | $d\mathbf{f} = \boldsymbol{\sigma}\mathbf{n}\,da$ | Spatial ($\Omega \to \Omega$) | Yes | $\mathbf{Q}\boldsymbol{\sigma}\mathbf{Q}^T$ | True physical stress; spatial equilibrium |
| **Kirchhoff** ($\boldsymbol{\tau}$) | $J\boldsymbol{\sigma} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ | Spatial ($\Omega \to \Omega$) | Yes | $\mathbf{Q}\boldsymbol{\tau}\mathbf{Q}^T$ | Push-forward of $\mathbf{S}$; plasticity & Updated Lagrangian |
| **1st PK** ($\mathbf{P}$) | $J\boldsymbol{\sigma}\mathbf{F}^{-T} = \mathbf{F}\mathbf{S}$ | Two-point ($\Omega_0 \to \Omega$) | **No** ($\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$) | $\mathbf{Q}\mathbf{P}$ | Reference equilibrium; $\partial\psi/\partial\mathbf{F}$ |
| **2nd PK** ($\mathbf{S}$) | $J\mathbf{F}^{-1}\boldsymbol{\sigma}\mathbf{F}^{-T} = \mathbf{F}^{-1}\mathbf{P}$ | Material ($\Omega_0 \to \Omega_0$) | Yes | $\mathbf{S}$ | Constitutive laws $\mathbf{S}(\mathbf{C})$; Total Lagrangian |

*(1D sanity check: for an incompressible $J=1$ bar of initial area $A$ stretched by $\lambda$ under axial load $f$, $\sigma_{11} = \tau_{11} = \lambda f/A$, $P_{11} = f/A$ [engineering stress], and $S_{11} = f/(\lambda A)$.)*

---

## 2.2 Stress Power & Work Conjugacy

Working with instantaneous **power** (rather than finite energy) remains valid even for dissipative, path-dependent materials like plasticity—and freezes the moving domain $\Omega(t)$ at an instant so the divergence theorem applies cleanly. The resulting stress–strain-rate pairings directly unlock hyperelastic constitutive laws (Chapter 3) and the FEA weak form (Section 2.3).

![Stress power and work-conjugate pairs](../assets/ch02_work_conjugacy.svg)

### Power Balance & Internal Stress Power

For a body occupying $\Omega(t)$ with traction $\mathbf{t} = \boldsymbol{\sigma}\mathbf{n}$ on $\partial\Omega$, body force $\rho\mathbf{b}$, and velocity $\mathbf{v}$, applying the divergence theorem to the external mechanical power gives:

$$
\mathcal{P}_{\text{ext}} = \int_{\partial\Omega} \mathbf{t}\cdot\mathbf{v}\,da + \int_{\Omega} \rho\mathbf{b}\cdot\mathbf{v}\,dv = \int_{\Omega} \underbrace{\bigl(\nabla\cdot\boldsymbol{\sigma} + \rho\mathbf{b}\bigr)}_{\rho\dot{\mathbf{v}}}\cdot\mathbf{v}\,dv + \int_{\Omega} \boldsymbol{\sigma}:\mathbf{L}\,dv
$$

where $\mathbf{L} = \nabla\mathbf{v} = \dot{\mathbf{F}}\mathbf{F}^{-1}$ is the spatial velocity gradient (Section 1.7).

* **Kinetic energy rate ($\dot{\mathcal{K}}$):** By conservation of mass ($\rho\,dv = \rho_0\,dV$), pulling the first integral back to the fixed domain $\Omega_0$ lets $\frac{d}{dt}$ pass inside without generating $\dot{\rho}$ or $\dot{J}$ terms:

    $$
    \int_{\Omega(t)} \rho\,\dot{\mathbf{v}}\cdot\mathbf{v}\,dv = \int_{\Omega_0} \rho_0\,\dot{\mathbf{v}}\cdot\mathbf{v}\,dV = \frac{d}{dt}\int_{\Omega_0} \frac{1}{2}\rho_0\|\mathbf{v}\|^2\,dV = \frac{d}{dt}\int_{\Omega(t)} \frac{1}{2}\rho\|\mathbf{v}\|^2\,dv = \dot{\mathcal{K}}
    $$

* **Internal stress power ($\mathcal{P}_{\text{int}}$):** Splitting $\mathbf{L} = \mathbf{D} + \mathbf{W}$ into symmetric rate of deformation $\mathbf{D} = \frac{1}{2}(\mathbf{L} + \mathbf{L}^T)$ and skew-symmetric spin $\mathbf{W} = \frac{1}{2}(\mathbf{L} - \mathbf{L}^T)$, symmetry of $\boldsymbol{\sigma}$ forces $\boldsymbol{\sigma}:\mathbf{W} = 0$ (spin does zero internal work):

    $$
    \mathcal{P}_{\text{int}} = \int_{\Omega} \boldsymbol{\sigma}:\mathbf{D}\,dv
    $$

### Work-Conjugate Pairs

A stress tensor and a deformation-rate tensor are **work-conjugate** when their double contraction equals the internal stress power per unit volume (either current $dv$ or reference $dV$). Using $dv = J\,dV$ ($J = \det\mathbf{F}$), all four standard pairings express the exact same total internal power:

$$
\mathcal{P}_{\text{int}} = \int_{\Omega} \boldsymbol{\sigma}:\mathbf{D}\,dv = \int_{\Omega_0} \boldsymbol{\tau}:\mathbf{D}\,dV = \int_{\Omega_0} \mathbf{P}:\dot{\mathbf{F}}\,dV = \int_{\Omega_0} \mathbf{S}:\dot{\mathbf{E}}\,dV = \int_{\Omega_0} \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}\,dV
$$

| Stress Tensor | Conjugate Rate | Volume Measure | Primary Role |
| --- | --- | --- | --- |
| Cauchy $\boldsymbol{\sigma}$ | $\mathbf{D} = \tfrac{1}{2}(\mathbf{L} + \mathbf{L}^T)$ | Current $dv$ | Updated Lagrangian weak form |
| Kirchhoff $\boldsymbol{\tau} = J\boldsymbol{\sigma}$ | $\mathbf{D} = \tfrac{1}{2}(\mathbf{L} + \mathbf{L}^T)$ | Reference $dV$ | Updated Lagrangian & finite plasticity |
| 1st PK $\mathbf{P} = J\boldsymbol{\sigma}\mathbf{F}^{-T} = \mathbf{F}\mathbf{S}$ | $\dot{\mathbf{F}} = \mathbf{L}\mathbf{F}$ | Reference $dV$ | Total Lagrangian weak form & $\partial\psi/\partial\mathbf{F}$ |
| 2nd PK $\mathbf{S} = \mathbf{F}^{-1}\mathbf{P} = \mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T}$ | $\dot{\mathbf{E}} = \mathbf{F}^T\mathbf{D}\,\mathbf{F} = \tfrac{1}{2}\dot{\mathbf{C}}$ | Reference $dV$ | Total Lagrangian constitutive laws & $2\,\partial\psi/\partial\mathbf{C}$ |

*(Quick algebraic checks: using $\boldsymbol{\tau}:\mathbf{W} = 0$, $\mathbf{L} = \dot{\mathbf{F}}\mathbf{F}^{-1}$, trace cycling, and $\mathbf{P}^T = \mathbf{F}^{-1}\boldsymbol{\tau}$ gives $\boldsymbol{\tau}:\mathbf{D} = \operatorname{tr}(\boldsymbol{\tau}\mathbf{L}) = \operatorname{tr}(\boldsymbol{\tau}\dot{\mathbf{F}}\mathbf{F}^{-1}) = \operatorname{tr}(\mathbf{F}^{-1}\boldsymbol{\tau}\dot{\mathbf{F}}) = \operatorname{tr}(\mathbf{P}^T\dot{\mathbf{F}}) = \mathbf{P}:\dot{\mathbf{F}}$; similarly, inserting $\mathbf{F}^{-1}\mathbf{F} = \mathbf{I}$ and $\mathbf{F}^{-T}\mathbf{F}^T = \mathbf{I}$ gives $\boldsymbol{\tau}:\mathbf{D} = \operatorname{tr}\!\bigl(\mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T}\mathbf{F}^T\mathbf{D}\,\mathbf{F}\bigr) = \bigl(\mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T}\bigr):\bigl(\mathbf{F}^T\mathbf{D}\,\mathbf{F}\bigr) = \mathbf{S}:\dot{\mathbf{E}}$.)*

### Caveats & Immediate Payoff

* **Do not mix-and-match arbitrarily:** $\boldsymbol{\sigma}$ is not work-conjugate to $\dot{\mathbf{F}}$ or to the Euler–Almansi rate $\dot{\mathbf{e}}$. For *isotropic* materials (where $\boldsymbol{\tau}$ and $\mathbf{b} = \mathbf{V}^2$ share principal axes), $\boldsymbol{\tau}:\mathbf{D} = \sum_{i=1}^3 \tau_i\,\dot{\varepsilon}_i$, pairing Kirchhoff stress with principal logarithmic strain $\boldsymbol{\varepsilon} = \ln\mathbf{V}$ (Chapter 5).
* **Hyperelastic stress relations (Chapter 3):** With strain energy density $\psi$ per unit reference volume $dV$ and zero dissipation ($\dot{\psi} = \dot{w}_{\text{int}}$):

    $$
    \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}}, \qquad \mathbf{S} = \frac{\partial\psi}{\partial\mathbf{E}} = 2\,\frac{\partial\psi}{\partial\mathbf{C}}
    $$

* **Internal virtual work (Section 2.3):** Replacing velocity $\mathbf{v}$ with an admissible virtual displacement $\delta\mathbf{u}$ turns the exact same identity into the FEA internal virtual work:

    $$
    \int_{\Omega} \boldsymbol{\sigma}:\delta\mathbf{D}\,dv = \int_{\Omega_0} \mathbf{P}:\delta\mathbf{F}\,dV = \int_{\Omega_0} \mathbf{S}:\delta\mathbf{E}\,dV
    $$

## 2.3 Balance Laws (Strong & Weak Forms)

Conservation of mass, linear momentum, and angular momentum govern every deformable solid and yield local partial differential equations (**strong forms**) in both the reference ($\Omega_0$) and current ($\Omega$) configurations. Converting those PDEs into integral **weak forms** (the Principle of Virtual Work) produces the exact starting point for both Total Lagrangian and Updated Lagrangian FEA.

![Balance laws and strong-to-weak form pipeline](../assets/ch02_balance_laws.svg)

### Conservation of Mass

Following any material sub-region $\mathcal{P}_0 \subset \Omega_0$ as it deforms into $\mathcal{P} \subset \Omega$, total mass is conserved. Substituting the volume map $dv = J\,dV$ ($J = \det\mathbf{F} > 0$) transfers the spatial integral onto $\mathcal{P}_0$:

$$
\int_{\mathcal{P}} \rho\,dv = \int_{\mathcal{P}_0} \rho J\,dV = \int_{\mathcal{P}_0} \rho_0\,dV \quad\Longrightarrow\quad \rho J = \rho_0 \qquad (\text{equivalently } \rho\,dv = \rho_0\,dV)
$$

Because $\mathcal{P}_0$ is arbitrary, the integrand $\rho J - \rho_0$ must vanish pointwise.

*(Check: differentiating $\rho J = \rho_0$ in time with $\dot{J} = J\,(\nabla\cdot\mathbf{v})$ from Section 1.7 yields $\dot{\rho}J + \rho J\,(\nabla\cdot\mathbf{v}) = 0$; dividing by $J > 0$ recovers the spatial continuity equation $\dot{\rho} + \rho\,(\nabla\cdot\mathbf{v}) = 0$.)*

### Balance of Linear Momentum (Strong Forms)

For the same material sub-region $\mathcal{P}_0 \mapsto \mathcal{P}$, Newton's second law balances the rate of change of linear momentum against surface traction forces $d\mathbf{f}$ and body force per unit mass $\mathbf{b}$:

$$
\frac{d}{dt}\int_{\mathcal{P}(t)} \rho\mathbf{v}\,dv = \int_{\partial\mathcal{P}} d\mathbf{f} + \int_{\mathcal{P}} \rho\mathbf{b}\,dv
$$

Using conservation of mass ($\rho\,dv = \rho_0\,dV$) to move the left-hand side onto the fixed domain $\mathcal{P}_0$ lets $\frac{d}{dt}$ pass straight inside:

$$
\frac{d}{dt}\int_{\mathcal{P}(t)} \rho\mathbf{v}\,dv = \frac{d}{dt}\int_{\mathcal{P}_0} \rho_0\mathbf{v}\,dV = \int_{\mathcal{P}_0} \rho_0\dot{\mathbf{v}}\,dV = \int_{\mathcal{P}(t)} \rho\dot{\mathbf{v}}\,dv
$$

Here $\mathbf{b}_0(\mathbf{X}, t) \equiv \mathbf{b}(\boldsymbol{\chi}(\mathbf{X}, t), t)$ is the body force per unit mass evaluated at the same particle (so $\rho_0\mathbf{b}_0\,dV = \rho\mathbf{b}\,dv$). Because every overdot denotes the material time derivative (following a fixed particle $\mathbf{X}$), $\mathbf{v} = \dot{\mathbf{u}}$ and $\dot{\mathbf{v}} = \ddot{\mathbf{u}}$ identically for a solid in both forms below.

Applying the divergence theorem to the surface traction integral and localizing over arbitrary sub-regions produces two equivalent strong forms:

* **Spatial (Updated Lagrangian, on $\Omega$):** Substitute $d\mathbf{f} = \boldsymbol{\sigma}\mathbf{n}\,da$ ($df_i = \sigma_{ij} n_j\,da$) and apply $\int_{\partial\mathcal{P}} \sigma_{ij} n_j\,da = \int_{\mathcal{P}} \frac{\partial\sigma_{ij}}{\partial x_j}\,dv$:

    $$
    \nabla \cdot \boldsymbol{\sigma} + \rho\mathbf{b} = \rho\dot{\mathbf{v}} \qquad \left(\frac{\partial \sigma_{ij}}{\partial x_j} + \rho b_i = \rho\dot{v}_i\right)
    $$

* **Reference (Total Lagrangian, on $\Omega_0$):** Substitute $d\mathbf{f} = \mathbf{P}\mathbf{N}\,dA$ ($df_i = P_{iI} N_I\,dA$) and apply $\int_{\partial\mathcal{P}_0} P_{iI} N_I\,dA = \int_{\mathcal{P}_0} \frac{\partial P_{iI}}{\partial X_I}\,dV$:

    $$
    \nabla_0 \cdot \mathbf{P} + \rho_0\mathbf{b}_0 = \rho_0\ddot{\mathbf{u}} \qquad \left(\frac{\partial P_{iI}}{\partial X_I} + \rho_0 b_{0i} = \rho_0\ddot{u}_i\right)
    $$

*(Why $\dot{\mathbf{v}}$ in one and $\ddot{\mathbf{u}}$ in the other? They represent the exact same particle acceleration. The spatial form conventionally uses $\dot{\mathbf{v}}$ because Cauchy's equation applies to all continua—including fluids with no reference displacement field $\mathbf{u}$, where $\dot{\mathbf{v}} = \frac{\partial\mathbf{v}}{\partial t}\big|_{\mathbf{x}} + (\nabla\mathbf{v})\mathbf{v}$—while the reference form on $\Omega_0$ is specific to solids solved for displacement $\mathbf{u}(\mathbf{X}, t)$.)*

Because $\mathbf{P}$ is unsymmetric, $\nabla_0 \cdot \mathbf{P}$ differentiates with respect to and contracts on the **second (reference) index $I$** ($\frac{\partial P_{iI}}{\partial X_I}$), matching $df_i = P_{iI} N_I\,dA$. For **quasi-static** problems, inertia is neglected ($\dot{\mathbf{v}} = \ddot{\mathbf{u}} = \mathbf{0}$).

### Balance of Angular Momentum (Stress Symmetry)

Balancing angular momentum on an infinitesimal cube of edge length $h$ in $\Omega$ (**Panel A**), opposing shear stresses $\sigma_{21}$ and $\sigma_{12}$ produce a net torque scaling as $(\sigma_{21} - \sigma_{12})h^3$, whereas rotational inertia scales as mass times radius squared ($\propto h^3 \cdot h^2 = h^5$). Dividing by $h^3$ and letting $h \to 0$ eliminates inertia and forces $\sigma_{21} = \sigma_{12}$, i.e., $\boldsymbol{\sigma} = \boldsymbol{\sigma}^T$.

Substituting the stress conversions $\boldsymbol{\tau} = J\boldsymbol{\sigma}$, $\boldsymbol{\sigma} = \frac{1}{J}\mathbf{P}\mathbf{F}^T$, and $\boldsymbol{\sigma} = \frac{1}{J}\mathbf{F}\mathbf{S}\mathbf{F}^T$ (Section 2.1) yields:

$$
\boldsymbol{\sigma} = \boldsymbol{\sigma}^T, \qquad \boldsymbol{\tau} = \boldsymbol{\tau}^T, \qquad \mathbf{S} = \mathbf{S}^T, \qquad \mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T
$$

The constraint $\mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$ is satisfied automatically whenever $\mathbf{P} = \mathbf{F}\mathbf{S}$ with symmetric $\mathbf{S}$.

### From Strong Form to Weak Form (Principle of Virtual Work)

Partition the reference boundary $\partial\Omega_0 = \Gamma_{0u} \cup \Gamma_{0t}$ (and its deformed image $\partial\Omega = \Gamma_u \cup \Gamma_t$) into non-overlapping parts (**Panel A**):

* **Essential (Dirichlet) boundary ($\Gamma_{0u}, \Gamma_u$):** displacement is prescribed ($\mathbf{u} = \bar{\mathbf{u}}$).
* **Natural (Neumann) boundary ($\Gamma_{0t}, \Gamma_t$):** traction is prescribed ($\mathbf{P}\mathbf{N} = \bar{\mathbf{t}}_0$ on $\Gamma_{0t}$, or $\boldsymbol{\sigma}\mathbf{n} = \bar{\mathbf{t}}$ on $\Gamma_t$).

Choose any smooth **virtual displacement (test function)** $\delta\mathbf{u}$ satisfying $\delta\mathbf{u} = \mathbf{0}$ on $\Gamma_u$ (equivalently $\Gamma_{0u}$). Here the **variation operator** $\delta(\cdot) \equiv \left.\frac{d}{d\epsilon}(\cdot)\right|_{\epsilon=0}$ denotes a directional (Gateaux) derivative along the perturbed field $\mathbf{u}_\epsilon = \mathbf{u} + \epsilon\,\delta\mathbf{u}$. Since $\mathbf{F} = \mathbf{I} + \frac{\partial\mathbf{u}}{\partial\mathbf{X}}$, differentiating at $\epsilon = 0$ gives:

$$
\mathbf{F}(\mathbf{u} + \epsilon\,\delta\mathbf{u}) = \mathbf{I} + \frac{\partial\mathbf{u}}{\partial\mathbf{X}} + \epsilon\,\frac{\partial(\delta\mathbf{u})}{\partial\mathbf{X}} \quad\Longrightarrow\quad \delta\mathbf{F} = \frac{\partial(\delta\mathbf{u})}{\partial\mathbf{X}} \qquad \left(\delta F_{iI} = \frac{\partial(\delta u_i)}{\partial X_I}\right)
$$

#### Total Lagrangian Weak Form (on $\Omega_0$)

Dot the reference strong form with $\delta\mathbf{u}$ and integrate over $\Omega_0$. For the stress-divergence term, integrate by parts in 3D via the product rule $\frac{\partial(P_{iI}\delta u_i)}{\partial X_I} = \frac{\partial P_{iI}}{\partial X_I}\delta u_i + P_{iI}\frac{\partial(\delta u_i)}{\partial X_I}$ and the divergence theorem:

$$
\int_{\Omega_0} \frac{\partial P_{iI}}{\partial X_I}\,\delta u_i\,dV = \int_{\Omega_0} \frac{\partial(P_{iI}\delta u_i)}{\partial X_I}\,dV - \int_{\Omega_0} P_{iI}\frac{\partial(\delta u_i)}{\partial X_I}\,dV = \int_{\partial\Omega_0} P_{iI} N_I\,\delta u_i\,dA - \int_{\Omega_0} \mathbf{P}:\delta\mathbf{F}\,dV
$$

Applying $\delta\mathbf{u} = \mathbf{0}$ on $\Gamma_{0u}$ and $P_{iI} N_I = \bar{t}_{0i}$ on $\Gamma_{0t}$, then moving the internal term to the left-hand side, yields the **Total Lagrangian weak form**:

$$
\int_{\Omega_0} \rho_0\ddot{\mathbf{u}}\cdot\delta\mathbf{u}\,dV + \int_{\Omega_0} \mathbf{P}:\delta\mathbf{F}\,dV = \int_{\Omega_0} \rho_0\mathbf{b}_0\cdot\delta\mathbf{u}\,dV + \int_{\Gamma_{0t}} \bar{\mathbf{t}}_0\cdot\delta\mathbf{u}\,dA
$$

Using work conjugacy (Section 2.2) with $\mathbf{P} = \mathbf{F}\mathbf{S}$ and $\delta\mathbf{E} = \frac{1}{2}(\delta\mathbf{F}^T\mathbf{F} + \mathbf{F}^T\delta\mathbf{F})$, the internal virtual work is equivalently $\int_{\Omega_0} \mathbf{S}:\delta\mathbf{E}\,dV$.

#### Updated Lagrangian Weak Form (on $\Omega$)

Repeating the same steps on the current domain $\Omega$ (with $\delta\mathbf{u} = \mathbf{0}$ on $\Gamma_u$ and $\sigma_{ij} n_j = \bar{t}_i$ on $\Gamma_t$) replaces $\mathbf{P}:\delta\mathbf{F}$ with $\sigma_{ij}\frac{\partial(\delta u_i)}{\partial x_j} = \boldsymbol{\sigma}:\nabla\delta\mathbf{u}$. Because $\boldsymbol{\sigma} = \boldsymbol{\sigma}^T$, the skew-symmetric part of $\nabla\delta\mathbf{u}$ drops out, leaving only $\delta\mathbf{D} \equiv \frac{1}{2}\!\bigl(\nabla\delta\mathbf{u} + (\nabla\delta\mathbf{u})^T\bigr)$:

$$
\int_{\Omega} \rho\dot{\mathbf{v}}\cdot\delta\mathbf{u}\,dv + \int_{\Omega} \boldsymbol{\sigma}:\delta\mathbf{D}\,dv = \int_{\Omega} \rho\mathbf{b}\cdot\delta\mathbf{u}\,dv + \int_{\Gamma_t} \bar{\mathbf{t}}\cdot\delta\mathbf{u}\,da
$$

With Kirchhoff stress $\boldsymbol{\tau} = J\boldsymbol{\sigma}$ and $dv = J\,dV$, the internal term also satisfies $\int_{\Omega} \boldsymbol{\sigma}:\delta\mathbf{D}\,dv = \int_{\Omega_0} \boldsymbol{\tau}:\delta\mathbf{D}\,dV$ (Section 2.2).

### Why FEA Uses the Weak Form & Load Types

* **Reduced continuity requirement:** The strong form differentiates $\mathbf{P}$ or $\boldsymbol{\sigma}$ (which already depend on first derivatives of $\mathbf{u}$), requiring second derivatives of $\mathbf{u}$. Integration by parts shifts one derivative onto $\delta\mathbf{u}$, so standard continuous ($C^0$) finite elements suffice.
* **Natural BCs & discrete equations:** Prescribed tractions $\bar{\mathbf{t}}_0$ (or $\bar{\mathbf{t}}$) enter directly as right-hand-side integrals. Inserting finite-element shape functions $\delta\mathbf{u} = \sum_a N_a\,\delta\mathbf{u}_a$ for arbitrary nodal variations $\delta\mathbf{u}_a$ yields the semi-discrete system $\mathbf{M}\ddot{\mathbf{u}} + \mathbf{f}_{\text{int}}(\mathbf{u}) = \mathbf{f}_{\text{ext}}$ (or $\mathbf{f}_{\text{int}}(\mathbf{u}) = \mathbf{f}_{\text{ext}}$ in statics; Chapter 6).
* **Dead vs. follower loads:** A **dead load** has prescribed nominal traction $\bar{\mathbf{t}}_0$ on $\Gamma_{0t}$ independent of $\mathbf{u}$, so $\mathbf{f}_{\text{ext}}$ is constant in Total Lagrangian. A **follower load** (such as pressure $\bar{\mathbf{t}} = -p\mathbf{n}$ acting on the deformed surface $\Gamma_t$) depends on $\mathbf{u}$; pulling it back via Nanson's formula $\mathbf{n}\,da = J\mathbf{F}^{-T}\mathbf{N}\,dA$ gives $\bar{\mathbf{t}}_0\,dA = -pJ\mathbf{F}^{-T}\mathbf{N}\,dA$, so its linearization contributes a load-stiffness term in Newton's method.
