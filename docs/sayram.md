# Sayram: Governing Radiation-Belt Diffusion Equations

<div align="center">
Author: Xin Tao 

Date: November 17, 2026
</div>

## Objective

Sayram evolves radiation-belt phase-space density under local wave–particle diffusion, radial diffusion, and two loss processes. The model uses a **2+1D diffusion equation**: two-dimensional local diffusion and one-dimensional radial diffusion, acting on the same three-dimensional distribution.

**Both diffusion operators are expressed in a common set of adiabatic-invariant coordinates.** This is a central design choice: it avoids interpolation between separate coordinate systems for the 2D and 1D equations.

This document describes the governing equations only, not the numerical or implementation plan.

## General 3D diffusion equation

The general diffusion equation with a loss term is

$$
\frac{\partial f}{\partial t}
=\frac{1}{G}\frac{\partial}{\partial Q_i}
\left(G D_{Q_iQ_j}\frac{\partial f}{\partial Q_j}\right)
-\frac{f}{\tau},
$$

where $f$ is phase-space density, $Q_i$ are the three phase-space coordinates, $G$ is the corresponding phase-space measure, $D_{Q_iQ_j}$ is the diffusion tensor, and $\tau$ is a loss timescale. Repeated indices are summed.

## The 2+1D diffusion equation

Rather than retaining an unrestricted 3D diffusion tensor, Sayram separates the evolution into two diffusion processes:

$$
\boxed{\frac{\partial f}{\partial t}
=\mathcal L_{\text{2D}}f+\mathcal L_{\text{1D}}f
-\frac{f}{\tau_{\text{local}}}
-\frac{f}{\tau_L}.}
$$

Here:

- $\mathcal L_{\text{2D}}$ describes **local wave–particle diffusion** in two dimensions. It retains the full 2D diffusion tensor, including **mixed (cross) diffusion terms**.
- $\mathcal L_{\text{1D}}$ describes **radial diffusion** in one dimension.
- Both operators act on the same $f$ and use the **same adiabatic-invariant coordinate system**, so no interpolation between 2D and 1D coordinate representations is needed.
- Both loss channels are optional.

For a common coordinate set $(Q_1,Q_2,Q_3)$, the intended structure can be expressed schematically as

$$
\mathcal L_{\text{2D}}f
=\frac{1}{G}\sum_{a,b=1}^{2}\frac{\partial}{\partial Q_a}
\left(G D_{ab}^{\text{local}}\frac{\partial f}{\partial Q_b}\right),
$$

$$
\mathcal L_{\text{1D}}f
=\frac{1}{G}\frac{\partial}{\partial Q_3}
\left(G D_{33}^{\text{radial}}\frac{\partial f}{\partial Q_3}\right).
$$

The 2D diffusion tensor has the form

$$
\boldsymbol D_{\text{local}}=
\begin{pmatrix}
D_{11}&D_{12}\\
D_{21}&D_{22}
\end{pmatrix},\qquad D_{12}=D_{21}.
$$

The solver coordinates are

$$
q_1=\alpha_{0,\rm ref},\qquad
q_2=\log_{10}\!\left(\frac{E_{\rm ref}}{1\,{\rm MeV}}\right),
\qquad q_3=L,\qquad L_{\rm ref}=4.5.
$$

The phase-space measure is $G$, and the local and radial coefficients are
stored in these solver coordinates.

## Loss terms

The two loss channels have different physical and numerical roles:

- **Local loss**, with inverse timescale $1/\tau_{\text{local}}$:
  applied inside the 2D operator through
  `Equation::set_loss(inv_tau_local)`. This is used for loss-cone and other
  local wave–particle losses.
- **Radial/L loss**, with inverse timescale $1/\tau_L$:
  applied inside the radial operator through the optional `inv_tau_L` argument
  of `RadialSolver::solve()`. This is used for magnetopause-shadowing loss.

The local loss is part of the 2D plane solve. The radial loss is part of the
radial tridiagonal solve. Both are implicit and preserve positivity for
nonnegative $1/\tau$.

## Scope

The model includes local 2D diffusion with mixed terms, 1D radial diffusion,
and the two optional loss channels. It does not introduce independent mixed
diffusion coefficients between the local and radial directions. Numerical
discretization, boundary conditions, coefficient models, and implementation
details are outside the scope of this document.
