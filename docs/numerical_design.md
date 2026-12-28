# Sayram numerical design

**Related:** [`sayram.md`](sayram.md) (governing equations)

This document describes the computational grid, the division of work between
Sayram and Sayram2D, the radial direction, and the coupling of the operators.

## 1. What is being solved

The 2+1D equation of `sayram.md`:

* $\mathcal L_{\text{2D}}$ — local wave–particle diffusion in two coordinates,
  retaining the full 2×2 tensor including the mixed term;
* $\mathcal L_{\text{1D}}$ — radial diffusion in the third coordinate;
* two loss channels: the **loss-cone loss** (local, carried by the 2D
  operator) and the **magnetopause-shadowing loss** (radial, carried by the
  1D operator).

Both operators act on the same $f$ in the **same coordinate system**, with the
same measure $G$, so no interpolation between coordinate representations is
needed.

The work is divided as follows:

| Part | Owner |
|---|---|
| Local 2D diffusion (PPFV) | existing Sayram2D library, linked as a static library |
| Radial 1D diffusion | new Sayram code |
| 3D grid, storage, time splitting, I/O | new Sayram code |

The local coordinates are the reference-shell adiabatic-invariant coordinates
$q_1=\alpha_{0,\rm ref}$, $q_2=\log_{10}(E_{\rm ref}/1\,{\rm MeV})$, and
$q_3=L$.

## 2. Computational grid: unknowns live at cell centers

The only unknowns are cell-center values $f_{i,j,k}$ located at

$$
(q_{1i},\; q_{2j},\; q_{3k}),\qquad i=1\ldots n_1,\; j=1\ldots n_2,\; k=1\ldots n_3 .
$$

The grid is the **tensor product of three 1D point sets**, not a collection of
3D cells:

* $q_{1i}, q_{2j}$ are the cell centers of the 2D PPFV mesh. The 2D mesh owns
  the $(q_1,q_2)$ edges and cells, and those cells exist **inside a plane of
  constant $q_3$**; they are what Sayram2D solves on. The same 2D mesh is
  shared by every $q_3$ plane.
* $q_{3k}$ are the radial solve points, used **directly as given**. No radial
  cells are constructed: the operator is built from the $q_3$ centers and the
  distances between them (Appendix A gives the exact stencil). The first and
  last centers are the radial boundaries; there are no auxiliary points.

So the 3D "mesh" is the lattice of solve points $(q_{1i},q_{2j},q_{3k})$. No 3D
vertices, hexahedra, or face geometries are ever constructed. A $q_3$ plane is
solved by the 2D code on its $(q_1,q_2)$ cell centers; a radial column uses the
same $(q_1,q_2)$ center and its $q_3$ centers as the 1D grid.

Equivalently, the radial solve for column $(i,j)$ **holds
$q_1=q_{1i}$ and $q_2=q_{2j}$ fixed** and varies $q_3$: it runs exactly through
the $(q_1,q_2)$ cell center of each plane, never through a vertex, edge, or
face.

![The 3D grid of solve points.](figures/grid3d.png)

*Figure 1. (a) The lattice of solve points $(q_{1i},q_{2j},q_{3k})$. Every
$q_3$ plane carries its own 2D cell grid (gray; orange for plane $k$), and the
blue dots are the **centers of those cells**, not their vertices. The red line
is one radial column through the cell centers; no radial cells are built. (b)
One $q_3$ plane: the 2D PPFV cells and the $(q_1,q_2)$ cell centers solved by
Sayram2D. (c) One radial column: the unknown values live at the $q_3$ centers,
and the radial operator sees the distances between them.*

Consequences:

* Every field ($f$, $G$, $D^{\text{local}}_{ab}$, $D_{33}$, and the two loss
  rates) is stored on the 3D lattice of shape $(n_1,n_2,n_3)$: q1 and q2
  are cell-centred and q3 values are nodal.
* The 2D operator uses the cell areas from the 2D mesh and $G$ on that plane.
* The radial operator uses $G$ and $D_{33}$ at the centers and the center-to-
  center spacing in $q_3$.
* All planes share the same $(q_1,q_2)$ mesh; all columns share the same $q_3$
  points. Only coefficient values vary from plane to plane and column to column.

## 3. Storage and views

All fields are stored in one owning `Array3D<T>`, modeled on Sayram2D's
`Array2D`: contiguous, column-major, with

$$
\text{index}(i,j,k)=i+j\,n_1+k\,n_1n_2 .
$$

`Array3D` provides the same interface style as `Array2D` (construction,
`operator()(i,j,k)`, extents, `fill()`, iteration, const-correct views), plus
two accessors that hide the layout:

* `plane(k)` returns a `sayram::ArrayView2D<T>` for plane $k$; the const
  overload returns `ArrayView2D<const T>`. The offset $k\,n_1n_2$ and strides
  $(1,n_1)$ are computed inside `plane()`, so `make_view2d` does not appear at
  call sites;
* `column(i,j)` returns a small strided 1D view (or the radial solver takes
  `Array3D&` plus $(i,j)$), starting at $i+j\,n_1$ with stride $n_1n_2$.

This makes each $q_3$ plane a contiguous slab and each radial column a strided
vector, which is exactly what the two solvers need. A separate `ArrayView3D` is not required; `plane()` and `column()` provide the
non-owning views used by the solvers.

| Array | Shape | Meaning |
|---|---|---|
| `f` | $(n_1,n_2,n_3)$ | phase-space density |
| `G` | same | phase-space measure |
| `D11`, `D12`, `D22` | same | local 2D diffusion tensor |
| `D33` | same | radial diffusion coefficient |
| `inv_tau_local` | same | loss-cone loss rate, used by the 2D step |
| `inv_tau_L` | same | magnetopause-shadowing loss rate, used by the radial step |

Passing a plane or a column to a solver is a pointer offset plus strides — no
copying.

### 3.1 Phase-space measure `G` from the invariant Jacobian

`G` is the phase-space measure. Equivalently, it is the
Jacobian of the map from the adiabatic invariants to the solver coordinates.
Let

$$
J=(\mu,J,\Phi),
$$

where $\mu$ is the first adiabatic invariant, $J$ the second invariant, and
$\Phi$ the magnetic flux enclosed by the drift orbit. Use the drift-shell
coordinate $L^\ast$, defined from $\Phi$; for a static axisymmetric dipole,
$L^\ast=L$. The solver coordinates are

$$
q=(q_1,q_2,q_3),\qquad q_3=L^\ast .
$$

Introduce an intermediate physical basis, for example

$$
x=(\alpha_0,p,L^\ast)
\quad\text{or}\quad
x=(\alpha_0,\log_{10}E,L^\ast).
$$

The invariant-to-solver Jacobian is

$$
G_q=\left|\det\frac{\partial J}{\partial q}\right|.
$$

The invariant-to-source Jacobian is

$$
G_{\rm source}=\left|\det\frac{\partial J}{\partial x}\right|.
$$

Because $q=q(x)$,

$$
\frac{\partial J}{\partial q}
=
\frac{\partial J}{\partial x}
\frac{\partial x}{\partial q}.
$$

The determinant is multiplicative:

$$
\det\frac{\partial J}{\partial q}
=
\det\frac{\partial J}{\partial x}
\,
\det\frac{\partial x}{\partial q}.
$$

Taking absolute values gives the chain rule for the measure:

$$
\boxed{
G_q
=
G_{\rm source}
\left|\det\frac{\partial x}{\partial q}\right|.
}
$$

Define the fixed-shell coordinate Jacobian

$$
A=\frac{\partial(q_1,q_2)}{\partial(\alpha_0,\log_{10}E)}
=
\begin{pmatrix}
a_{11} & 0\\
a_{21} & a_{22}
\end{pmatrix}.
$$

Here $a_{12}=0$ because $q_1=\alpha_{0,\rm ref}$ is independent of energy or
momentum. Since $q_3=L^\ast$ is unchanged by the fixed-shell map,

$$
\frac{\partial x}{\partial q}
=
\begin{pmatrix}
a_{11} & 0 & 0\\
a_{21} & a_{22} & 0\\
0 & 0 & 1
\end{pmatrix}^{-1},
$$

so

$$
\left|\det\frac{\partial x}{\partial q}\right|
=
\frac{1}{|\det A|}
=
\frac{1}{|a_{11}a_{22}|}.
$$

Therefore

$$
\boxed{
G_q=\frac{G_{\rm source}}{|a_{11}a_{22}|}
}
$$

which is the `G` transformation implemented by `coordinates::transform_G`:

```cpp
coefficients.G = sayram::coordinates::transform_G(G_source, A);
```

For an intermediate momentum basis $x=(\alpha_0,p,L^\ast)$, the source
measure is the full invariant Jacobian per $d\alpha_0\,dp\,dL^\ast$. Converting
to $\log_{10}E$ multiplies it by $dp/d\log_{10}E$:

$$
G_{\alpha\log_{10}E}
=
G_{\alpha p}\frac{dp}{d\log_{10}E},
\qquad
\log_{10}E.
$$

The $L^\ast$ block is not trivial in a general field: the third invariant is
$\Phi$, so the full source measure contains the flux factor

$$
\left|\frac{d\Phi}{dL^\ast}\right|.
$$

In a dipole, $L^\ast=L$ and this factor is what the model's $L^2$ terms encode;
the current `q3=L` implementation is therefore the dipole realization. For a
non-dipole field, use $L^\ast$ (or $\Phi$) and include the flux derivative in
`G_source`; do not merely relabel $L$.

Any constant normalization of $G$ cancels in the diffusion operator
$(1/G)\nabla\cdot(GD\nabla f)$, so only relative coordinate dependence and
factors such as $|d\Phi/dL^\ast|$ affect the evolution.

## 4. Local 2D operator: delegated to Sayram2D

Each $q_3$ plane is advanced by one call to the existing library:

```cpp
// One solver and boundary object per worker, reused across planes.
bc.set_dirichlet(sayram::Side2D::Q2Min, q2min);
sayram::solver2d::Equation eq(
    G_plane, D11_plane, D12_plane, D22_plane, bc);
solver.solve(eq, f_plane, f_plane, dt);
```

The bundled solver defaults to Picard mode with the default `PicardOptions`
(`max_iterations=1000`, `relative_tolerance=1e-6`, `relaxation=1.0`), so this
call performs a nonlinear backward-Euler step. Select `SolveMode::linearized`
for the original single frozen-coefficient solve.

* one `sayram::solver2d::Solver` and one `BoundaryConditions` per concurrent
  worker (or per concurrently executed plane); both are reused sequentially
  across planes;
* boundary values are updated in place between planes because they may depend
  on $q_3$;
* in-place updates are supported by the library.

Sayram2D already provides the PPFV discretization with mixed terms, implicit
time stepping, positivity preservation, and no step-size stability limit. Sayram does not reimplement or wrap the 2D stencil; it supplies coefficients,
boundary data, and views.

Link a 3D consumer against the combined archive `<prefix>/lib/libsayram.a` and
Eigen, using the installed headers under `<prefix>/include`. A source-tree
build uses `include/` and `libraries/include/`; the public headers are included
in the combined archive's install. The library and the calling code must be
built with the same toolchain and Eigen version.

The library requires $G>0$ and a **strictly positive-definite** local tensor in
every plane cell. If a coefficient model can produce a degenerate or vanishing
local tensor, a regularization policy is needed (small positive floor, or
relaxing the library check).

## 5. Radial 1D operator: own solver, not finite volume

Radial diffusion is handled directly on the $q_3$ centers of each column:

* unknowns at $q_{3k}$; coefficients $G$ and $D_{33}$ at the same centers;
* the stencil uses the center-to-center distances and the local spacing of the
  central difference (Appendix A); no cell or face geometry is defined;
* time integration is **implicit**, giving a tridiagonal system per column.

The resulting matrix has positive diagonal, nonpositive off-diagonals and is
strictly diagonally dominant, i.e. an M-matrix. Therefore:

* the step is **positivity-preserving**;
* it is **unconditionally stable** — any $\Delta t>0$ can be used, and the
  time step is chosen for accuracy, not stability.

Each $(i,j)$ column is an independent tridiagonal solve of size $n_3$; the
radial step costs $O(n_1n_2n_3)$ and is negligible compared with the 2D sparse
factorizations. Both radial ends default to Dirichlet;
pass `sayram::BCType::ZeroFlux` at construction to select a zero-flux end.

The scheme is a finite-difference discretization at the $q_3$ nodes
(finite difference, not finite volume) with backward-Euler time integration.
The complete construction — face coefficient, tridiagonal matrix, positivity
proof, unconditional boundedness, boundary treatment, and cost — is in
[Appendix A](#appendix-a-radial-1d-solver-positivity-preserving-finite-difference).
The face coefficient is obtained by linear interpolation.

## 6. Coupling: Strang splitting

The shipped drivers use one symmetric Strang step per time step:

1. radial half step, $\Delta t/2$;
2. one local 2D step over all planes, $\Delta t$;
3. radial half step, $\Delta t/2$.

```text
for each step:
    radial half step (dt/2)
    local 2D step on every interior plane (dt)
    radial half step (dt/2)
```

The local and radial steps use the same configured `dt`; there is no inner
subcycling in the current drivers. The local step is applied independently on
each interior q3 plane, and the radial step is applied to every column.

Properties:

* **Positivity.** Both subsolvers preserve nonnegative data for nonnegative
  Dirichlet values, so the composition does too.
* **Stability.** Both subsolvers are implicit, so the step size is chosen for
  accuracy rather than by a CFL limit.
* **Accuracy.** The symmetric ordering is second-order in the splitting error;
  each backward-Euler substep is first-order in time.
* **Loss.** The local loss is applied in the 2D step through
  `Equation::set_loss()`. The radial/L loss is available through the optional
  `inv_tau_L` argument to `RadialSolver::solve()`. Both loss rates are
  inverse timescales and must be finite and nonnegative.

The application owns the time loop, coefficient updates, boundary values, and
the order in which the two solvers are called.

## 7. Input, output, and configuration

The bundled drivers write one HDF5 file per saved frame. Each file contains:

```text
q1_edges
q2_edges
q3_nodes
f
t
dt
```

The arrays are packed row-major at the HDF5 boundary; `f` has shape
$(n_3,n_2,n_1)$ in the file. The driver controls the output interval. The
`basic3d` example is hard-coded. Configuration and HDF5 I/O are application
support, not part of the numerical library. No checkpoint/restart format is
implemented.

## 8. Requirements and constraints

* $f\ge 0$; nonnegativity is guaranteed by the two solvers and checked strictly.
* $G>0$ and finite everywhere; the local 2D tensor must be positive definite.
* Supported boundary conditions: Dirichlet (nonnegative) and zero flux. A
  nonzero Neumann flux is not supported.
* The application checks positivity after each substep. Any negative or
  nonfinite value is an error; it is not clamped or repaired.
* Same compiler/Eigen as the bundled Sayram2D sources.

## Appendix A. Radial 1D solver: positivity-preserving finite difference

The radial operator is solved at the $q_3$ centers of each column; the first
and last centers are the domain boundaries. This is a finite-difference
discretization — no cells, faces, or extra points are built. Columns are
independent, so the column index is dropped.

### A.1 Stencil

Nodes $z_1<\dots<z_n$, spacings $d_k=z_{k+1}-z_k$, and
$\kappa_k=G_kD_{33,k}\ge0$. Fluxes are evaluated at the midpoints between
nodes:
$$
g_{k+1/2}=\kappa_{k+1/2}\frac{f_{k+1}-f_k}{d_k}.
\tag{A.1}
$$
The face coefficient is the linear interpolation
$$
\kappa_{k+1/2}=\frac{\kappa_k+\kappa_{k+1}}{2}\ \ge0,
\qquad
T_{k+1/2}=\frac{\kappa_{k+1/2}}{d_k}.
\tag{A.2}
$$
For smooth coefficients this is second-order, and the positivity argument below
only needs $T\ge0$. If $D_{33}$ can jump or vanish, floor it to a small
positive value (or use a harmonic average at that face) so that the face
coefficient stays positive.

At an interior node the flux difference uses the central spacing
$\alpha_k=\tfrac12(d_{k-1}+d_k)$:
$$
G_k\alpha_k\frac{df_k}{dt}
=g_{k+1/2}-g_{k-1/2}
-\frac{G_k\alpha_k}{\tau_k}f_k .
\tag{A.3}
$$
At the first and last nodes the outside flux is the boundary condition. For
zero flux it is zero, so the flux difference at the node uses
$\alpha_1=d_1/2$ and $\alpha_n=d_{n-1}/2$. A Dirichlet end prescribes
$f_1=f_D$ (or $f_n=f_D$) and that node carries no equation; its value enters
the neighboring equation through the face flux.

### A.2 Backward Euler

Implicit Euler applied to (A.3) gives the tridiagonal system
$a_kf_{k-1}^{n+1}+b_kf_k^{n+1}+c_kf_{k+1}^{n+1}=r_k$ with
$$
b_k=\frac{G_k\alpha_k}{\Delta t}+T_{k-1/2}+T_{k+1/2}
+\frac{G_k\alpha_k}{\tau_k},\qquad
a_k=-T_{k-1/2},\qquad
c_k=-T_{k+1/2},
\tag{A.4}
$$
$$
r_k=\frac{G_k\alpha_k}{\Delta t}f_k^{n}.
\tag{A.5}
$$
At a zero-flux end the corresponding $T$ is absent. At a Dirichlet end the node
row is removed and $T f_D$ is added to the neighboring right-hand side; the
neighbor's diagonal is unchanged.

### A.3 Positivity for any time step

The matrix has a positive diagonal, nonpositive off-diagonals, and
$$
b_k-|a_k|-|c_k|
=\frac{G_k\alpha_k}{\Delta t}+\frac{G_k\alpha_k}{\tau_k}
+\big[\text{eliminated Dirichlet }T\big]>0 .
$$
It is therefore a nonsingular M-matrix, $M^{-1}\ge0$. The right-hand side is
nonnegative whenever $f^n\ge0$ and $f_D\ge0$, so
$$
f^{n+1}=M^{-1}r\ \ge\ 0
\qquad\text{for every }\Delta t>0 .
$$
The time term appears only on the diagonal; a larger $\Delta t$ does not
threaten positivity, so there is no CFL-type restriction.

### A.4 Unconditional stability

Let $D=\operatorname{diag}(G_k\alpha_k)$ and $B=M^{-1}D/\Delta t\ge0$. With
zero flux, no loss, and no Dirichlet data,
$M\mathbf{1}=(D/\Delta t)\mathbf{1}$, so $B\mathbf{1}=\mathbf{1}$: each new
value is a convex combination of the old ones. Hence
$$
\min_k f_k^{n}\le f_k^{n+1}\le\max_k f_k^{n},
\qquad
\sum_k G_k\alpha_k f_k^{n+1}=\sum_k G_k\alpha_k f_k^{n}.
\tag{A.6}
$$
A loss makes $B\mathbf{1}\le\mathbf{1}$ and damps monotonically; Dirichlet data
bound the solution by the old values and $f_D$. The solution cannot grow for
any $\Delta t>0$; backward Euler is also A-stable for the linear problem. In
the pure-loss limit the step is $f^{n+1}=f^n/(1+\Delta t/\tau_k)\le f^n$.

The weights in (A.6) are $G_k\alpha_k$, with $\alpha=\tfrac12d$ at the two
end nodes and $\alpha=\tfrac12(d_{k-1}+d_k)$ inside. This is the trapezoidal
discretization of $\int Gf\,dz$.

### A.5 Loss and cost

Loss ($\tau_k>0$) is implicit through $G_k\alpha_k/\tau_k$ on the diagonal and
can never make $f$ negative. In the coupled driver this is the
magnetopause-shadowing loss; the loss-cone loss belongs to the 2D operator and
is not included here. If several loss channels act along the radial direction,
combine them by summing their inverse timescales,
$1/\tau_k=\sum_i 1/\tau_{k,i}$.

Each column is solved by the Thomas algorithm: $O(n_3)$ work per column,
$O(n_1n_2n_3)$ overall, no pivoting (the matrix is strictly diagonally
dominant), and $n_1n_2$ independent columns that parallelize trivially.

### A.6 Accuracy

The interior flux differences are second-order in space for smooth
coefficients; the zero-flux end treatment is one-sided and locally
first-order. In 1D this does not reduce the global convergence rate of the
solution — the boundary residual sits at one node and scales out through the
discrete Green's function. It does make the boundary flux itself only
first-order. Time
integration is first-order. "Any $\Delta t$" refers to stability and
positivity, not accuracy: $\Delta t$ must still resolve the loss time and the
radial diffusion time for a transient. Crank–Nicolson is not used because it
can undershoot below zero and destroys the M-matrix structure.
