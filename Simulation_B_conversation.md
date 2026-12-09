# Electromagnetic Theory — Simulation B

**Charge–monopole system: field angular momentum integral**  
**Conversation:** December 7, 2026  
**Format:** Markdown study record, organized in chronological order by user question and assistant response. The mathematical content, code and main explanations are preserved; repeated passages and interactive interface elements are represented by static text. This is an adapted record, not a verbatim platform export.

---

## 1. User

> dame el codigo base para la simulacion B en python para google collab

## Assistant — Base code

The simulation must compute the field angular momentum numerically in cylindrical coordinates, verify that only the axial component survives, test independence of the separation, and study grid-resolution and integration-cutoff convergence. These requirements correspond to Simulation B, Part 2 of `monopoleProject.pdf`.

### Mathematical background

Assume a magnetic monopole at the origin and an electric charge at $z=d$, with $d>0$.

$$
\mathbf E(\rho,z)=\frac{q}{4\pi\epsilon_0}\frac{\rho\hat{\boldsymbol\rho}+(z-d)\hat{\mathbf z}}{[\rho^2+(z-d)^2]^{3/2}},
$$
$$
\mathbf B(\rho,z)=\frac{\mu_0q_m}{4\pi}\frac{\rho\hat{\boldsymbol\rho}+z\hat{\mathbf z}}{(\rho^2+z^2)^{3/2}}.
$$

Their cross product is

$$
\mathbf E\times\mathbf B=-\frac{\mu_0qq_m}{16\pi^2\epsilon_0}\frac{d\rho}{(\rho^2+z^2)^{3/2}[\rho^2+(z-d)^2]^{3/2}}\hat{\boldsymbol\phi}.
$$

Using the field angular momentum definition and cylindrical volume element,

$$
\mathbf L_{\rm field}=\epsilon_0\int \mathbf r\times(\mathbf E\times\mathbf B)\,d^3r,\qquad d^3r=\rho\,d\rho\,d\phi\,dz,
$$

we obtain

$$
L_z=-\frac{\mu_0qq_m}{8\pi}\int_{-\infty}^{\infty}\int_0^\infty\frac{d\,\rho^3}{(\rho^2+z^2)^{3/2}[\rho^2+(z-d)^2]^{3/2}}\,d\rho\,dz.
$$

The expected analytical result is

$$
\mathbf L_{\rm field}=-\frac{\mu_0qq_m}{4\pi}\hat{\mathbf z}.
$$

Defining $L_0=\mu_0qq_m/(4\pi)$ gives $L_z/L_0=-1$.

### Cell 1 — Imports and parameters

```python
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

L_exact = -1.0
d = 1.0
R = 20.0
N = 500
```

### Cell 2 — Integration grid (original version)

```python
def create_grid(d, R, N):
    drho = R / N
    dz = 2 * R / N
    rho = (np.arange(N) + 0.5) * drho
    z = -R + (np.arange(N) + 0.5) * dz
    RHO, Z = np.meshgrid(rho, z, indexing='ij')
    return RHO, Z, drho, dz
```

The midpoint grid avoids evaluating the singular source positions on the axis. The domain is $0\leq\rho\leq R$, $-R\leq z\leq R$.

### Cell 3 — Integrand

```python
def integrand(rho, z, d):
    r_m = np.sqrt(rho**2 + z**2)
    r_q = np.sqrt(rho**2 + (z - d)**2)
    f = -0.5 * d * rho**3 / (r_m**3 * r_q**3)
    return f
```

The Jacobian is already included. Do not multiply by `rho` again.

### Cell 4 — Numerical integration (original version)

```python
def compute_Lz(d, R, N):
    RHO, Z, drho, dz = create_grid(d, R, N)
    F = integrand(RHO, Z, d)
    Lz = np.sum(F) * drho * dz
    return Lz

Lz = compute_Lz(d, R, N)
error = abs(Lz - L_exact)
print(f"Separation: {d}")
print(f"Numerical Lz: {Lz:.8f}")
print(f"Analytical Lz: {L_exact:.8f}")
print(f"Absolute error: {error:.8e}")
print(f"Percentage error: {100 * error:.4f}%")
```

### Cell 5 — Full vector

```python
def compute_L_vector(d, R, N, Nphi=360):
    RHO, Z, drho, dz = create_grid(d, R, N)
    r_m = np.sqrt(RHO**2 + Z**2)
    r_q = np.sqrt(RHO**2 + (Z - d)**2)
    denominator = r_m**3 * r_q**3
    dphi = 2 * np.pi / Nphi
    phi = (np.arange(Nphi) + 0.5) * dphi
    I_cos = np.sum(np.cos(phi)) * dphi
    I_sin = np.sum(np.sin(phi)) * dphi
    I_phi = np.sum(np.ones_like(phi)) * dphi
    F_perp = d * Z * RHO**2 / (4 * np.pi * denominator)
    F_z = -d * RHO**3 / (4 * np.pi * denominator)
    Lx = np.sum(F_perp) * drho * dz * I_cos
    Ly = np.sum(F_perp) * drho * dz * I_sin
    Lz = np.sum(F_z) * drho * dz * I_phi
    return np.array([Lx, Ly, Lz])

L = compute_L_vector(d=1, R=20, N=500)
print(f"Lx = {L[0]:.8e}")
print(f"Ly = {L[1]:.8e}")
print(f"Lz = {L[2]:.8f}")
print(f"|L| = {np.linalg.norm(L):.8f}")
```

### Cell 6 — Independence of separation

```python
d_values = np.array([0.25, 0.5, 1, 2, 3, 5, 10])
L_values = []
for d_test in d_values:
    R_test = 50 * d_test
    Lz = compute_Lz(d_test, R_test, N=1000)
    L_values.append(Lz)
L_values = np.array(L_values)
results = pd.DataFrame({
    'Separation d': d_values,
    'Numerical Lz': L_values,
    'Analytical Lz': L_exact,
    'Absolute error': np.abs(L_values - L_exact)
})
display(results)

plt.figure(figsize=(8, 5))
plt.plot(d_values, L_values, 'o-', label='Numerical result')
plt.axhline(L_exact, linestyle='--', label='Analytical result')
plt.xlabel('Separation d')
plt.ylabel(r'$L_z/L_0$')
plt.title('Field angular momentum vs separation')
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()
```

This test uses geometrically scaled grids. A complementary fixed-cutoff test is useful:

```python
for d_test in d_values:
    Lz = compute_Lz(d_test, R=50, N=1500)
    print(f"d = {d_test:5.2f}, Lz = {Lz:.8f}")
```

### Cell 7 — Grid resolution convergence

```python
d_fixed = 1.0
R_fixed = 20.0
N_values = np.array([50, 100, 200, 400, 800, 1600])
L_grid = []
for N_test in N_values:
    L_grid.append(compute_Lz(d_fixed, R_fixed, N_test))
L_grid = np.array(L_grid)
grid_errors = np.abs(L_grid - L_exact)
grid_results = pd.DataFrame({
    'N': N_values,
    'Grid spacing rho': R_fixed / N_values,
    'Numerical Lz': L_grid,
    'Absolute error': grid_errors
})
display(grid_results)
plt.figure(figsize=(8, 5))
plt.loglog(N_values, grid_errors, 'o-')
plt.xlabel('Grid resolution N')
plt.ylabel('Absolute error')
plt.title('Grid resolution convergence')
plt.grid(True, which='both', alpha=0.3)
plt.tight_layout()
plt.show()

L_reference = L_grid[-1]
discretization_error = np.abs(L_grid[:-1] - L_reference)
plt.figure(figsize=(8, 5))
plt.loglog(N_values[:-1], discretization_error, 'o-')
plt.xlabel('Grid resolution N')
plt.ylabel('Estimated discretization error')
plt.title('Discretization error at fixed cutoff')
plt.grid(True, which='both', alpha=0.3)
plt.tight_layout()
plt.show()
```

At fixed $R$, truncation error remains even as $N$ increases. The finest-grid reference is not exact.

### Cell 8 — Cutoff convergence

```python
d_fixed = 1.0
R_values = np.array([2, 5, 10, 20, 40, 80])
h = 0.05
L_cutoff = []
N_cutoff = []
for R_test in R_values:
    N_test = int(np.ceil(R_test / h))
    L_cutoff.append(compute_Lz(d_fixed, R_test, N_test))
    N_cutoff.append(N_test)
L_cutoff = np.array(L_cutoff)
cutoff_errors = np.abs(L_cutoff - L_exact)
cutoff_results = pd.DataFrame({
    'Cutoff R': R_values,
    'Grid resolution N': N_cutoff,
    'Numerical Lz': L_cutoff,
    'Absolute error': cutoff_errors
})
display(cutoff_results)
plt.figure(figsize=(8, 5))
plt.loglog(R_values, cutoff_errors, 'o-')
plt.xlabel('Integration cutoff R')
plt.ylabel('Absolute error')
plt.title('Integration cutoff convergence')
plt.grid(True, which='both', alpha=0.3)
plt.tight_layout()
plt.show()
```

Keep the grid spacing approximately fixed while increasing the domain, rather than keeping N fixed and mixing errors.

### Cell 9 — Spatial distribution

```python
d_plot = 1.0
R_plot = 3.0
N_plot = 600
RHO, Z, drho, dz = create_grid(d_plot, R_plot, N_plot)
F = integrand(RHO, Z, d_plot)
plt.figure(figsize=(7, 8))
F_log = np.log10(np.abs(F) + 1e-16)
plt.pcolormesh(RHO, Z, F_log, shading='auto', cmap='viridis')
plt.colorbar(label=r'$\log_{10}|f(\rho,z)|$')
plt.scatter(0, 0, color='red', label='Magnetic monopole', clip_on=False)
plt.scatter(0, d_plot, color='white', edgecolors='black', label='Electric charge', clip_on=False)
plt.xlabel(r'$\rho$')
plt.ylabel('z')
plt.title('Field angular momentum integrand')
plt.legend()
plt.axis('equal')
plt.tight_layout()
plt.show()
```

This is the reduced integrand, not the physical density per unit volume. The logarithmic offset is only for visualization.

### Validation checklist

- Verify the sign against Part 1.
- Run the integration and inspect errors.
- Compare all three components.
- Test independence of separation with both cutoff strategies.
- Identify discretization and truncation regimes.
- Examine convergence near the singularities.
- Document numerical decisions and include the conversation in `AI_LOG.md`.

The initial decisions were normalized units, a uniform midpoint grid, and a finite cylindrical domain. The original response did not execute the cells; predicted behaviors were analytical expectations, not verified numerical outputs.

---

## 2. User

> 1. como escoges los parametros iniciales, 2. lo del integration grid vendria a ser como sumas de Riemann?

## Assistant — Parameters and Riemann sums

Unlike Simulation A, Simulation B does not specify particular parameter values.

- `d=1.0`: reference length, chosen for convenience because the theoretical result is independent of positive separation.
- `R=20.0`: cutoff twenty times the separation. Its sufficiency must be demonstrated, not assumed. Test values such as 5, 10, 20, 40, 80.
- `N=500`: starting resolution, not an established optimum. The computational cost is $N^2=250000$ evaluations.
- `L_exact=-1.0`: follows from the analytical normalization, not arbitrary choice.

$$\Delta\rho=R/N=0.04,\qquad\Delta z=2R/N=0.08.$$

Increasing R at fixed N coarsens the grid. Increasing N at fixed R refines it.

### Riemann sums

Yes: the integration grid implements a two-dimensional Riemann sum, specifically the composite midpoint rule.

$$\int_a^b f(x)dx=\lim_{N\to\infty}\sum_i f(x_i^*)\Delta x,\quad x_i^*=a+(i+1/2)\Delta x.$$

In two dimensions, each rectangular cell has area $\Delta A=\Delta\rho\Delta z$:

$$I\approx\sum_{i,j} f(\rho_i,z_j)\Delta\rho\Delta z.$$

The `+0.5` selects each cell's midpoint. For R=4 and N=4, radial midpoints are 0.5, 1.5, 2.5, 3.5 and vertical midpoints are -3, -1, 1, 3.

`np.meshgrid(rho,z,indexing='ij')` generates all pairs, with `RHO[i,j]=rho[i]` and `Z[i,j]=z[j]`. `F = integrand(RHO,Z,d)` evaluates each pair. `np.sum(F)*drho*dz` performs the double sum.

The midpoint rule ensures $\rho_{\min}=\Delta\rho/2>0$, so no evaluation occurs directly at either source. The reduced axial integrand remains bounded near the charges but has direction-dependent limits. Avoiding the singular points alone does not establish convergence.

$$\frac{L_z}{L_0}=\lim_{R\to\infty}\lim_{N\to\infty}\sum_{i,j} f(\rho_i,z_j)\Delta\rho\Delta z.$$

### Notebook-ready notes

The field angular momentum integral is approximated using a two-dimensional composite midpoint rule. The infinite integration domain is truncated to a finite cylindrical region with cutoff R, which is discretized into N × N rectangular cells. The integrand is evaluated at the center of each cell and multiplied by its corresponding area.

The midpoint rule avoids evaluating the electromagnetic fields directly at the charge positions without introducing an artificial regularization parameter. The initial values d=1, R=20, and N=500 are chosen as a computational starting point. Their adequacy must subsequently be assessed through independent grid-resolution and integration-cutoff convergence studies.

---

## 3. User

> pausa, ayudame a visualizar el sistema. como funcionaria dicho monopolo

## Assistant — Physical visualization

A magnetic monopole would be an isolated magnetic charge, analogous to an electric point charge. Ordinary magnets have north and south poles; cutting them produces smaller dipoles, not isolated poles. A fundamental magnetic monopole remains hypothetical, without confirmed experimental detection.

A positive monopole produces an outward radial field:

$$\mathbf B=\frac{\mu_0q_m}{4\pi r^2}\hat{\mathbf r}.$$

The positive electric charge produces an outward radial electric field centered on its own position.

```text
                 z-axis
                    ↑
                 q  ●  z=d
                    |
                    | d
                qm  ●  z=0
```

At an off-axis point, the two fields generally have different directions. Their cross product is azimuthal, circulating around the line connecting the particles. The Poynting vector is

$$\mathbf S=\frac1{\mu_0}\mathbf E\times\mathbf B.$$

Even though both particles are at rest, the electromagnetic field has momentum density and stores angular momentum. The transverse components cancel by axial symmetry, leaving an axial total. For positive charges and d>0 it points along negative z.

If the charge moves in the fixed monopole field, Simulation A uses

$$m\dot{\mathbf v}=q\mathbf v\times\mathbf B.$$

The trajectory lies on the surface of a cone rather than generally in a plane. The static and moving systems must be distinguished: Simulation B concerns the static field angular momentum.

The visualization assumed positive q and qm and a monopole at the origin. Terms such as circulation refer to electromagnetic momentum/energy flux, not literal material motion or a geometrical twisting of spacetime.

---

## 4. User

> vamos desglozando las funciones del codigo, una a una

## Assistant — Function 1: `create_grid()`

The study order is `create_grid()`, `integrand()`, `compute_Lz()`, and `compute_L_vector()`.

### Revised function

```python
def create_grid(R, N):
    """Construct a two-dimensional midpoint grid in cylindrical coordinates."""
    drho = R / N
    dz = 2 * R / N
    rho = (np.arange(N) + 0.5) * drho
    z = -R + (np.arange(N) + 0.5) * dz
    RHO, Z = np.meshgrid(rho, z, indexing='ij')
    return RHO, Z, drho, dz
```

The original `d` argument is unnecessary because this uniform grid depends on R and N only. All subsequent calls must be updated accordingly. We are building the spatial domain, not calculating fields yet.

The radial coordinate is nonnegative, whereas z may be positive or negative. Consequently $\Delta z=2\Delta\rho$. Rectangular cells are not an error.

For R=N=4:

```text
RHO = [[0.5, 0.5, 0.5, 0.5],
       [1.5, 1.5, 1.5, 1.5],
       [2.5, 2.5, 2.5, 2.5],
       [3.5, 3.5, 3.5, 3.5]]
Z   = [[-3, -1, 1, 3],
       [-3, -1, 1, 3],
       [-3, -1, 1, 3],
       [-3, -1, 1, 3]]
```

For example, `[2,3]` corresponds to (2.5, 3). The first index corresponds to radial coordinates; the second corresponds to vertical coordinates.

The return values are two 2D arrays and two floats. The cell area is `drho*dz`.

### Test

```python
RHO, Z, drho, dz = create_grid(R=4, N=4)
print("RHO:\n", RHO)
print("Z:\n", Z)
print("Radial spacing:", drho)
print("Vertical spacing:", dz)
print("Cell area:", drho * dz)
print("Total grid points:", RHO.size)
```

### Conceptual questions

1. Why can we reduce the three-dimensional integration domain to two dimensions?
2. Why do we add 0.5 when constructing the coordinate arrays?
3. If we double R without changing N, what happens to spatial resolution?
4. Why is d unnecessary in `create_grid()` but necessary in `integrand()`?

---

## 5. User

> siguiente

## Assistant — Function 2: `integrand()`

### Geometry and code

```python
def integrand(rho, z, d):
    """Evaluate the normalized axial integrand; Jacobian and azimuthal integral included."""
    r_m = np.sqrt(rho**2 + z**2)
    r_q = np.sqrt(rho**2 + (z - d)**2)
    f = -(d * rho**3) / (2 * r_m**3 * r_q**3)
    return f
```

At a point P, the displacement from the monopole is $\mathbf r_m=\rho\hat{\boldsymbol\rho}+z\hat{\mathbf z}$, and the displacement from the electric charge is $\mathbf r_q=\rho\hat{\boldsymbol\rho}+(z-d)\hat{\mathbf z}$. Their magnitudes are

$$r_m=\sqrt{\rho^2+z^2},\qquad r_q=\sqrt{\rho^2+(z-d)^2}.$$

The field expressions contain cubic denominators because the displacement vector has magnitude r and the unit vector is obtained by dividing by r. Field magnitudes still decay as inverse square.

### Derive the integrand

Define $C_E=q/(4\pi\epsilon_0)$ and $C_B=\mu_0q_m/(4\pi)$. Then

$$
\mathbf E\times\mathbf B=\frac{C_EC_B}{r_q^3r_m^3}
\begin{vmatrix}
\hat{\boldsymbol\rho}&\hat{\boldsymbol\phi}&\hat{\mathbf z}\\
\rho&0&z-d\\
\rho&0&z
\end{vmatrix}
=-\frac{C_EC_B\rho d}{r_q^3r_m^3}\hat{\boldsymbol\phi}.
$$

The field momentum density is $\mathbf g=\epsilon_0\mathbf E\times\mathbf B$. The angular momentum density is $\boldsymbol\ell=\mathbf r\times\mathbf g$. Using $\hat{\boldsymbol\rho}\times\hat{\boldsymbol\phi}=\hat{\mathbf z}$ and $\hat{\mathbf z}\times\hat{\boldsymbol\phi}=-\hat{\boldsymbol\rho}$,

$$\boldsymbol\ell=-\frac{\mu_0qq_m}{16\pi^2}\frac{d\rho}{r_q^3r_m^3}(\rho\hat{\mathbf z}-z\hat{\boldsymbol\rho}).$$

$$\ell_z=-\frac{\mu_0qq_m}{16\pi^2}\frac{d\rho^2}{r_q^3r_m^3}.$$

Integrate with $dV=\rho\,d\rho\,d\phi\,dz$. Since the axial density does not depend on phi, the azimuthal integral is $2\pi$. Dividing by $L_0$ yields

$$\boxed{f(\rho,z;d)=-\frac{d\rho^3}{2r_m^3r_q^3}}.$$

| Factor | Origin |
|---|---|
| Negative sign | Cross-product orientation |
| 1/2 | Azimuthal integration and normalization |
| d | Separation of sources |
| First rho | E × B |
| Second rho | r × g |
| Third rho | Cylindrical Jacobian |
| r_m^3, r_q^3 | Magnetic and electric fields |

### Singularities

Near the monopole, $r_m\to0$, $r_q\to d$ and $\rho=r_m\sin\theta$. Therefore

$$f\to-\frac{\sin^3\theta}{2d^2}.$$

The limit depends on the path, but is bounded. At theta=0 it is zero; at 30 degrees it is $-1/(16d^2)$; at 90 degrees it is $-1/(2d^2)$. An analogous result holds near the electric charge. The midpoint grid avoids evaluating the exact singular points without artificial softening.

### Single-point test

For rho=1, z=0.5, d=1, both distances are $\sqrt{1.25}$, giving $f=-0.256$.

```python
print("Integrand:", integrand(rho=1, z=0.5, d=1))
RHO, Z, drho, dz = create_grid(R=4, N=4)
F = integrand(RHO, Z, d=1)
print(F)
print("Shape:", F.shape)
```

NumPy evaluates each grid point elementwise. The output is a matrix of integrand values, not the total angular momentum.

### Notebook-ready notes

The integrand function evaluates the normalized axial field angular momentum integrand at each midpoint of the cylindrical integration grid. The distances to the magnetic monopole and electric charge are calculated independently, since their fields originate at different spatial positions.

The cylindrical Jacobian and azimuthal integration are already incorporated into the analytical expression. Although the original electromagnetic fields diverge at the particle positions, the reduced integrand remains bounded for nonzero separation, with direction-dependent limits.

### Conceptual questions

1. Why does the denominator contain r_m cubed instead of r_m squared?
2. Where does each of the three powers of rho originate?
3. Why is the integrand negative everywhere off the axis for d>0?
4. Does a singular electromagnetic field necessarily imply a divergent angular momentum integral?
5. Why must we not multiply the integrand by another rho?

---

## 6. User

> siguiente

## Assistant — Function 3: `compute_Lz()`

We combine the previous two functions to compute the normalized total axial angular momentum. The updated grid function no longer takes d.

```python
def compute_Lz(d, R, N):
    """Compute Lz/L0 using the two-dimensional composite midpoint rule."""
    RHO, Z, drho, dz = create_grid(R, N)
    F = integrand(RHO, Z, d)
    dA = drho * dz
    Lz_normalized = np.sum(F) * dA
    return Lz_normalized
```

### Mathematical objective

$$\frac{L_z(R)}{L_0}=\int_{-R}^R\int_0^R f(\rho,z;d)\,d\rho\,dz.$$

$$\frac{L_z(R,N)}{L_0}\approx\sum_{i=0}^{N-1}\sum_{j=0}^{N-1}f(\rho_i,z_j;d)\Delta\rho\Delta z.$$

The separation d defines the physical configuration, whereas R and N are numerical parameters. For R=4 and N=4 there are 16 cells, each with area 2. Each F element represents a value of the integrand; it must be multiplied by the cell area to obtain an approximate cell contribution.

For example, if F is `[[-0.10,-0.20],[-0.05,-0.15]]`, its sum is -0.50. With cell dimensions 0.5 and 1, the integral approximation is -0.25.

For a uniform grid the area can be factored outside the sum. For a nonuniform grid the area weights must remain inside the sum.

The equivalent explicit-loop implementation is:

```python
Lz = 0.0
for i in range(N):
    for j in range(N):
        contribution = F[i, j] * drho * dz
        Lz += contribution
```

NumPy vectorization performs this operation more efficiently.

### Why no additional 2 pi rho?

Each rectangular cell in the meridional plane represents an annular volume when rotated about the symmetry axis:

$$\Delta V\approx2\pi\rho_i\Delta\rho\Delta z.$$

The Jacobian and azimuthal integration have already been included in `integrand()`. Multiplying again by $2\pi\rho$ would double-count them.

### First numerical experiment

```python
d = 1.0
R = 20.0
N = 500
Lz_numerical = compute_Lz(d, R, N)
print("Numerical angular momentum:", Lz_numerical)
print("Analytical angular momentum:", L_exact)
absolute_error = abs(Lz_numerical - L_exact)
relative_error = absolute_error / abs(L_exact)
percentage_error = 100 * relative_error
print(f"Absolute error: {absolute_error:.8e}")
print(f"Percentage error: {percentage_error:.6f}%")
```

The target is -1. Because its magnitude is 1, absolute and relative errors coincide numerically.

### Sources of error

$$L_{R,N}-L_\infty=(L_{R,N}-L_R)+(L_R-L_\infty).$$

The first term is discretization error; the second is truncation error. They may have opposite signs and partly cancel. A single result close to -1 does not establish accuracy. Independent convergence studies are necessary.

This function returns an axial scalar, not the full vector. It does not yet demonstrate that the transverse components vanish or that the result is independent of d.

### Notebook-ready notes

The function `compute_Lz()` combines the integration grid and the analytical expression of the reduced integrand to calculate the normalized axial field angular momentum.

The integration is performed using a two-dimensional composite midpoint rule. Since the grid is uniform, the area element is constant and can be factored outside the summation. The cylindrical Jacobian and azimuthal integration are already included in the integrand.

The numerical result contains both discretization and truncation errors, whose contributions must be investigated separately through convergence studies.

### Conceptual questions

1. What is the difference between F_ij and F_ij times the cell area?
2. Why can we factor the area element outside the summation?
3. Why would multiplying by an additional 2 pi rho be incorrect?
4. If N tends to infinity while R remains constant, does the numerical result necessarily approach -1?
5. Does obtaining Lz approximately -1 prove that the entire angular momentum vector points along the z-axis?

---

## 7. User

> siguiente

## Assistant — Function 4: `compute_L_vector()`

The professor requires a numerical demonstration that only the axial component survives. The local angular momentum density, however, is not exclusively axial:

$$\boldsymbol\ell=\frac{\mu_0qq_m}{16\pi^2}\frac{dz\rho}{r_q^3r_m^3}\hat{\boldsymbol\rho}-\frac{\mu_0qq_m}{16\pi^2}\frac{d\rho^2}{r_q^3r_m^3}\hat{\mathbf z}.$$

Radial contributions cancel only after integration over the full azimuth. The axial contributions accumulate.

### Cylindrical to Cartesian coordinates

$$\hat{\boldsymbol\rho}=\cos\phi\,\hat{\mathbf x}+\sin\phi\,\hat{\mathbf y}.$$

$$\ell_x=\frac{\mu_0qq_m}{16\pi^2}\frac{dz\rho\cos\phi}{r_q^3r_m^3},\qquad \ell_y=\frac{\mu_0qq_m}{16\pi^2}\frac{dz\rho\sin\phi}{r_q^3r_m^3},$$

$$\ell_z=-\frac{\mu_0qq_m}{16\pi^2}\frac{d\rho^2}{r_q^3r_m^3}.$$

Include the Jacobian and divide by L0, but do not yet integrate over phi:

$$f_x=\frac{dz\rho^2\cos\phi}{4\pi r_q^3r_m^3},\qquad f_y=\frac{dz\rho^2\sin\phi}{4\pi r_q^3r_m^3},\qquad f_z=-\frac{d\rho^3}{4\pi r_q^3r_m^3}.$$

The coefficient is now 1/(4 pi), rather than 1/2, because the angular integration is still outstanding.

### Azimuthal grid

`Nphi=360` is a convenient choice corresponding to a one-degree interval, not a physical requirement.

```python
dphi = 2 * np.pi / Nphi
phi = (np.arange(Nphi) + 0.5) * dphi
```

For Nphi=4, the midpoint angles are 45, 135, 225, and 315 degrees. The radial unit vectors change direction with phi, and diametrically opposite vectors cancel.

### Separation of the integral

Define

$$A(\rho,z)=\frac{dz\rho^2}{4\pi r_q^3r_m^3},\qquad B(\rho,z)=-\frac{d\rho^3}{4\pi r_q^3r_m^3}.$$

Then $f_x=A\cos\phi$, $f_y=A\sin\phi$, and $f_z=B$. The variables separate, so

$$\frac{L_x}{L_0}=\left(\iint A\,d\rho\,dz\right)\left(\int_0^{2\pi}\cos\phi\,d\phi\right),$$

$$\frac{L_y}{L_0}=\left(\iint A\,d\rho\,dz\right)\left(\int_0^{2\pi}\sin\phi\,d\phi\right),$$

$$\frac{L_z}{L_0}=\left(\iint B\,d\rho\,dz\right)\left(\int_0^{2\pi}d\phi\right).$$

A full grid with 500 × 500 × 360 points would require 90 million points, or approximately 720 MB for a single float64 matrix. The separated grids require 250,000 spatial points and 360 angular points.

### Numerical angular integration

```python
I_cos = np.sum(np.cos(phi)) * dphi
I_sin = np.sum(np.sin(phi)) * dphi
I_phi = np.sum(np.ones_like(phi)) * dphi
```

These are midpoint Riemann sums for the cosine, sine and constant functions. Their exact integrals over a complete revolution are 0, 0 and 2 pi respectively. `np.ones_like(phi)` constructs an array of ones with the shape of phi. The residuals in the cosine and sine sums should be close to floating-point precision.

```python
Nphi = 360
dphi = 2 * np.pi / Nphi
phi = (np.arange(Nphi) + 0.5) * dphi
I_cos = np.sum(np.cos(phi)) * dphi
I_sin = np.sum(np.sin(phi)) * dphi
I_phi = np.sum(np.ones_like(phi)) * dphi
print("Cosine integral:", I_cos)
print("Sine integral:", I_sin)
print("Constant integral:", I_phi)
```

### Spatial contributions

`F_perp` represents A and `F_z` represents B. The transverse integrand changes sign with z, while the axial integrand is negative for d>0 and rho>0. The angular integral, not an assumed cancellation over z, is the fundamental reason for vanishing transverse components.

### Revised full function

```python
def compute_L_vector(d, R, N, Nphi=360):
    """
    Compute the three Cartesian components of normalized field angular momentum.
    Spatial and azimuthal integrations are performed separately.
    """
    # Construct the spatial grid
    RHO, Z, drho, dz = create_grid(R, N)

    # Distances from the field sources
    r_m = np.sqrt(RHO**2 + Z**2)
    r_q = np.sqrt(RHO**2 + (Z - d)**2)
    denominator = r_m**3 * r_q**3

    # Construct the azimuthal midpoint grid
    dphi = 2 * np.pi / Nphi
    phi = (np.arange(Nphi) + 0.5) * dphi

    # Angular integrals
    I_cos = np.sum(np.cos(phi)) * dphi
    I_sin = np.sum(np.sin(phi)) * dphi
    I_phi = np.sum(np.ones_like(phi)) * dphi

    # Spatial integrands
    F_perp = d * Z * RHO**2 / (4 * np.pi * denominator)
    F_z = -d * RHO**3 / (4 * np.pi * denominator)

    # Spatial integration
    dA = drho * dz
    I_perp = np.sum(F_perp) * dA
    I_z = np.sum(F_z) * dA

    # Cartesian components
    Lx = I_perp * I_cos
    Ly = I_perp * I_sin
    Lz = I_z * I_phi

    return np.array([Lx, Ly, Lz])
```

The optimization evaluates the common transverse spatial integral only once. The axial angular integral restores the factor $-2\pi/(4\pi)=-1/2$, consistent with `integrand()`.

### Numerical validation

```python
d = 1.0
R = 20.0
N = 500
Nphi = 360
L_vector = compute_L_vector(d, R, N, Nphi)
print(f"Lx/L0 = {L_vector[0]:.8e}")
print(f"Ly/L0 = {L_vector[1]:.8e}")
print(f"Lz/L0 = {L_vector[2]:.8f}")
print(f"|L|/|L0| = {np.linalg.norm(L_vector):.8f}")

Lz_scalar = compute_Lz(d, R, N)
difference = abs(L_vector[2] - Lz_scalar)
print("Scalar integration:", Lz_scalar)
print("Vector integration:", L_vector[2])
print(f"Difference: {difference:.8e}")

L_perp = np.hypot(L_vector[0], L_vector[1])
L_magnitude = np.linalg.norm(L_vector)
transverse_ratio = L_perp / L_magnitude
print(f"Transverse ratio: {transverse_ratio:.8e}")
```

Expected vector: $(0,0,-1)$ approximately. The norm is the Euclidean magnitude, and the transverse ratio is

$$\eta_\perp=\frac{\sqrt{L_x^2+L_y^2}}{|\mathbf L|}.$$

The scalar and vector axial results should agree to floating-point precision, because they implement mathematically equivalent expressions.

### Subtle limitation

The azimuthal grid cancels opposite contributions by construction, and the analytical symmetry was used to separate variables. Therefore, this constitutes a numerical consistency check rather than an entirely independent validation. An additional approach would evaluate the actual vectors E and B and use `np.cross()` on a three-dimensional grid to calculate $\mathbf g=\epsilon_0(\mathbf E\times\mathbf B)$ and $\boldsymbol\ell=\mathbf r\times\mathbf g$.

### Notebook-ready notes

The Cartesian components of the field angular momentum are obtained by expressing the cylindrical radial unit vector in terms of its Cartesian components.

Since the azimuthal dependence is separable from the radial and vertical coordinates, the spatial and angular integrations can be performed independently. This considerably reduces the computational cost.

Although the local angular momentum density contains transverse components, their contributions cancel when integrated over a complete azimuthal revolution. The axial contributions, on the other hand, accumulate. The residual transverse components are expected to be consistent with floating-point precision.

### Conceptual questions

1. Why is the local angular momentum density not necessarily parallel to the z-axis?
2. Why does F_perp contain rho squared, while F_z contains rho cubed?
3. What mathematical property allows us to separate the spatial and angular integrations?
4. Why does the cancellation of Lx and Ly not require a particularly fine angular grid?
5. Why is comparing `compute_Lz()` and `compute_L_vector()` a consistency check rather than a completely independent validation?

### Next topic identified in the conversation

Independence of separation d. In particular, question the use of `R_test = 50 * d_test`, since scaling the domain and separation simultaneously may reproduce independence of d by mathematical construction.

---

## Export notes

- All seven user prompts are reproduced above, and all seven assistant responses are represented in chronological order, with code, derivations, validation methods and conceptual questions.
- This is a consolidated, adapted Markdown record, not a word-for-word transcript. The original conversational prose in Spanish has in places been condensed or rendered in English, and interactive diagrams, sliders and checklists have been replaced with static descriptions.
- The original code first used `create_grid(d, R, N)`; later discussion removed d. When using the revised functions, also change the visualization cell to `create_grid(R_plot, N_plot)`. Do not mix the two signatures.
- No new numerical results are claimed in this export. For the assignment's `AI_LOG.md` requirement, obtain the actual conversation share link through the ChatGPT sharing interface and include it alongside this record.
