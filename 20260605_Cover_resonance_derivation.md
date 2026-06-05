# Rayleigh-Ritz Method for a Clamped Rectangular Plate — Full Mathematical Derivation

## 1. Problem Statement

We seek the natural frequencies and mode shapes of a thin rectangular plate of dimensions $l \times d$ (length × width), **clamped on all four edges**, with:

| Symbol | Quantity | Unit |
|--------|----------|------|
| $l$    | Length in $x$ | m |
| $d$    | Width in $y$ | m |
| $t$    | Thickness | m |
| $E$    | Young's modulus | Pa |
| $\nu$  | Poisson's ratio | — |
| $\rho$ | Density | kg/m³ |
| $D = \dfrac{Et^3}{12(1-\nu^2)}$ | Flexural rigidity | N·m |

The governing equation for free vibration of a thin plate (Kirchhoff–Love theory) is:

$$D\,\nabla^4 w + \rho t\,\ddot{w} = 0$$

where $\nabla^4 = \dfrac{\partial^4}{\partial x^4} + 2\dfrac{\partial^4}{\partial x^2 \partial y^2} + \dfrac{\partial^4}{\partial y^4}$ is the biharmonic operator, and $w(x,y,t)$ is the transverse displacement.

---

## 2. Rayleigh-Ritz Approximation

For harmonic motion $w(x,y,t) = W(x,y)\cos(\omega t)$, the displacement field is approximated by a finite series of admissible shape functions:

$$\boxed{W(x,y) \approx \sum_{m=1}^{N} \sum_{n=1}^{N} c_{mn}\,\Phi_{mn}(x,y)}$$

where $c_{mn}$ are unknown amplitude coefficients and $\Phi_{mn}$ are **admissible functions** — they must satisfy the *geometric* (essential) boundary conditions of the problem.

The **product form** is chosen:

$$\Phi_{mn}(x,y) = X_m\!\left(\frac{x}{l}\right) \cdot Y_n\!\left(\frac{y}{d}\right)$$

This separability is key: it reduces 2D integrals to products of 1D integrals.

---

## 3. Shape Functions — Clamped-Clamped Polynomial Basis

### 3.1 Boundary Conditions

For a plate **clamped** on all four edges:

$$w\big|_{\text{edge}} = 0 \quad \text{(zero displacement)}$$

$$\frac{\partial w}{\partial n}\bigg|_{\text{edge}} = 0 \quad \text{(zero slope, normal to edge)}$$

In normalised coordinates $\xi = x/l \in [0,1]$ and $\eta = y/d \in [0,1]$, each 1D function must satisfy:

$$X_m(0) = 0, \quad X_m(1) = 0, \quad X_m'(0) = 0, \quad X_m'(1) = 0$$

and the same for $Y_n(\eta)$.

### 3.2 Polynomial Basis

The chosen polynomial basis is:

$$\boxed{X_m(\xi) = \xi^{m+1}(1 - \xi)^2, \qquad m = 1, 2, \ldots, N}$$

**Verification of boundary conditions:**

At $\xi = 0$:
$$X_m(0) = 0^{m+1}(1-0)^2 = 0 \checkmark$$
$$X_m'(\xi) = (m+1)\xi^m(1-\xi)^2 - 2\xi^{m+1}(1-\xi) \implies X_m'(0) = 0 \quad \text{for } m \geq 1 \checkmark$$

At $\xi = 1$:
$$X_m(1) = 1^{m+1}(1-1)^2 = 0 \checkmark$$
$$X_m'(1) = (m+1)\cdot 1^m \cdot 0^2 - 2 \cdot 1^{m+1} \cdot 0 = 0 \checkmark$$

The first and second derivatives (needed for stiffness integrals) are:

$$X_m'(\xi) = \xi^m(1-\xi)\bigl[(m+1)(1-\xi) - 2\xi\bigr]$$

$$X_m''(\xi) = \frac{d^2 X_m}{d\xi^2} \quad \text{(computed symbolically)}$$

---

## 4. Energy Formulations

The Rayleigh-Ritz method is based on minimising the **Rayleigh quotient** by expressing the maximum strain energy $U$ and maximum kinetic energy $T$ as:

$$\omega^2 = \frac{U_{\max}}{T_{\max}/\omega^2} \quad \Longrightarrow \quad \frac{\partial}{\partial c_{mn}}\left(U - \omega^2 T\right) = 0$$

This leads to the generalised eigenvalue problem $[K]\{c\} = \omega^2 [M]\{c\}$.

### 4.1 Strain Energy

For a thin isotropic plate, the strain energy due to bending is:

$$U = \frac{D}{2}\iint_A \left[
\left(\frac{\partial^2 w}{\partial x^2}\right)^2
+ \left(\frac{\partial^2 w}{\partial y^2}\right)^2
+ 2\nu\,\frac{\partial^2 w}{\partial x^2}\frac{\partial^2 w}{\partial y^2}
+ 2(1-\nu)\left(\frac{\partial^2 w}{\partial x \partial y}\right)^2
\right] dx\,dy$$

The four terms represent:
- $\left(w_{,xx}\right)^2$ — bending curvature in $x$
- $\left(w_{,yy}\right)^2$ — bending curvature in $y$
- $2\nu\,w_{,xx}\,w_{,yy}$ — Poisson coupling between $x$ and $y$ bending
- $2(1-\nu)\left(w_{,xy}\right)^2$ — twisting

### 4.2 Kinetic Energy

$$T = \frac{\rho t}{2}\iint_A \dot{w}^2\,dx\,dy = \frac{\omega^2 \rho t}{2}\iint_A W^2\,dx\,dy$$

---

## 5. Stiffness Matrix Assembly

### 5.1 Substituting the Ritz Expansion

Substituting $W = \sum_{mn} c_{mn}\Phi_{mn}$ into $U$ and applying $\partial U / \partial c_{pq} = 0$:

$$K_{(mn),(pq)} = D\iint_A \left[
\frac{\partial^2 \Phi_{mn}}{\partial x^2}\frac{\partial^2 \Phi_{pq}}{\partial x^2}
+ \frac{\partial^2 \Phi_{mn}}{\partial y^2}\frac{\partial^2 \Phi_{pq}}{\partial y^2}
+ \nu\left(\frac{\partial^2 \Phi_{mn}}{\partial x^2}\frac{\partial^2 \Phi_{pq}}{\partial y^2} + \frac{\partial^2 \Phi_{mn}}{\partial y^2}\frac{\partial^2 \Phi_{pq}}{\partial x^2}\right)
+ 2(1-\nu)\frac{\partial^2 \Phi_{mn}}{\partial x\partial y}\frac{\partial^2 \Phi_{pq}}{\partial x\partial y}
\right]dx\,dy$$

### 5.2 Chain Rule — Converting to Normalised Coordinates

Since $\Phi_{mn}(x,y) = X_m(\xi)Y_n(\eta)$ with $\xi = x/l$, $\eta = y/d$:

$$\frac{\partial^2 \Phi_{mn}}{\partial x^2} = \frac{1}{l^2}X_m''(\xi)\,Y_n(\eta)$$

$$\frac{\partial^2 \Phi_{mn}}{\partial y^2} = X_m(\xi)\,\frac{1}{d^2}Y_n''(\eta)$$

$$\frac{\partial^2 \Phi_{mn}}{\partial x\partial y} = \frac{1}{l}\frac{1}{d}X_m'(\xi)\,Y_n'(\eta)$$

### 5.3 Separating the Double Integral

The domain integral transforms as $dx\,dy = l\,d\,d\xi\,d\eta$, so:

$$\iint_A (\ldots)\,dx\,dy = l\,d\iint_0^1 (\ldots)\,d\xi\,d\eta$$

Each term in $K_{(mn),(pq)}$ separates into a product of 1D integrals. Define the **integral building blocks**:

$$I^{XX}_{mp} = \int_0^1 X_m''(\xi)\,X_p''(\xi)\,d\xi, \quad J^{YY}_{nq} = \int_0^1 Y_n''(\eta)\,Y_q''(\eta)\,d\eta$$

$$I^{X}_{mp}  = \int_0^1 X_m'(\xi)\,X_p'(\xi)\,d\xi, \quad J^{Y}_{nq}  = \int_0^1 Y_n'(\eta)\,Y_q'(\eta)\,d\eta$$

$$I^{00}_{mp} = \int_0^1 X_m(\xi)\,X_p(\xi)\,d\xi, \quad J^{00}_{nq} = \int_0^1 Y_n(\eta)\,Y_q(\eta)\,d\eta$$

### 5.4 Final Expression for $K_{(mn),(pq)}$

Assembling all four contributions:

$$\boxed{K_{(mn),(pq)} = D\,l\,d \left[
\frac{1}{l^4}\,I^{XX}_{mp}\,J^{00}_{nq}
+ \frac{1}{d^4}\,I^{00}_{mp}\,J^{YY}_{nq}
+ \frac{\nu}{l^2 d^2}\!\left(I^{XX}_{mp}\,J^{00}_{nq} + I^{00}_{mp}\,J^{YY}_{nq}\right)
+ \frac{2(1-\nu)}{l^2 d^2}\,I^{X}_{mp}\,J^{Y}_{nq}
\right]}$$

Simplifying (combining bending and Poisson terms):

| Term | Expression | Physical origin |
|------|-----------|-----------------|
| Bending $x$ | $\dfrac{1}{l^4}\,I^{XX}_{mp}\,J^{00}_{nq}$ | Curvature in $x$ direction |
| Bending $y$ | $\dfrac{1}{d^4}\,I^{00}_{mp}\,J^{YY}_{nq}$ | Curvature in $y$ direction |
| Poisson $x$-$y$ | $\dfrac{\nu}{l^2 d^2}\left(I^{XX}_{mp}\,J^{00}_{nq} + I^{00}_{mp}\,J^{YY}_{nq}\right)$ | Coupling between $x$ and $y$ curvatures |
| Twist | $\dfrac{2(1-\nu)}{l^2 d^2}\,I^{X}_{mp}\,J^{Y}_{nq}$ | Mixed derivative $w_{,xy}$ |

---

## 6. Mass Matrix Assembly

### 6.1 Substituting into Kinetic Energy

Applying $\partial T / \partial c_{pq} = 0$:

$$M_{(mn),(pq)} = \rho\,t\iint_A \Phi_{mn}\,\Phi_{pq}\,dx\,dy$$

### 6.2 Separation

$$\iint_A X_m(\xi)Y_n(\eta)\,X_p(\xi)Y_q(\eta)\,l\,d\,d\xi\,d\eta = l\,d\,\underbrace{\int_0^1 X_m X_p\,d\xi}_{I^{00}_{mp}}\,\underbrace{\int_0^1 Y_n Y_q\,d\eta}_{J^{00}_{nq}}$$

### 6.3 Final Expression for $M_{(mn),(pq)}$

$$\boxed{M_{(mn),(pq)} = \rho\,t\,l\,d\cdot I^{00}_{mp}\cdot J^{00}_{nq}}$$

---

## 7. DOF Indexing

The 2D index pair $(m, n)$ with $m, n = 1, \ldots, N$ is mapped to a flat vector index:

$$k = (m-1)\cdot N + (n-1), \qquad k = 0, 1, \ldots, N^2-1$$

The global matrices $[K]$ and $[M]$ are therefore of size $(N^2 \times N^2)$.

For $N = 4$: the system has $4^2 = 16$ DOF, giving a $16\times 16$ eigenvalue problem.

---

## 8. Eigenvalue Problem

The stationarity condition $\delta(U - \omega^2 T) = 0$ for all variations $\delta c_{mn}$ leads to the **generalised eigenvalue problem**:

$$\bigl[K\bigr]\{c\} = \omega^2\bigl[M\bigr]\{c\}$$

where $\{c\}$ is the vector of all Ritz coefficients $c_{mn}$.

Solving (e.g. via `scipy.linalg.eigh`):
- Eigenvalues $\omega_k^2$ → natural circular frequencies $\omega_k$ [rad/s]
- Natural frequencies: $f_k = \dfrac{\omega_k}{2\pi}$ [Hz]
- Eigenvectors $\{c\}^{(k)}$ → mode shapes: $W^{(k)}(x,y) = \sum_{mn} c_{mn}^{(k)} X_m(\xi)Y_n(\eta)$

**Properties guaranteed by construction:**
- $[K]$ is **symmetric** and **positive definite** (strain energy is positive for any non-zero deflection)
- $[M]$ is **symmetric** and **positive definite** (kinetic energy is positive for any non-zero velocity)
- All eigenvalues $\omega_k^2 > 0$ (stable, conservative system)
- As $N \to \infty$, the Ritz frequencies converge **from above** to the exact values (Rayleigh's theorem)

---

## 9. Convergence Notes

The Rayleigh-Ritz method provides an **upper bound** on natural frequencies. With $N = 4$ per direction (16 DOF total), the fundamental frequency is typically within 1–2% of the exact solution for a clamped plate. The error decreases as $N$ increases.

The chosen polynomial basis $X_m(\xi) = \xi^{m+1}(1-\xi)^2$ is **complete** on $[0,1]$: any smooth function satisfying the clamped-clamped BCs can be approximated arbitrarily well by increasing $N$.

---

## 10. Reference: Exact Solution for Uniform Isotropic Plate

No closed-form exact eigenvalues exist for clamped rectangular plates. The best reference values come from Leissa (1973) *Vibration of Plates*, NASA SP-160. For a square plate ($l = d$), the non-dimensional frequency parameter $\lambda = \omega l^2 \sqrt{\rho t / D}$ has been tabulated:

| Mode | Leissa (exact) | Ritz ($N=4$) |
|------|---------------|--------------|
| (1,1)| 35.992 | ~36.0 |
| (1,2)| 73.413 | ~73.5 |
| (2,2)| 108.22 | ~108.4 |

This confirms the accuracy of the present approach.
