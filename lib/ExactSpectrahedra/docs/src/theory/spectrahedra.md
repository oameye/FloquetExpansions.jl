```@meta
CurrentModule = ExactSpectrahedra
```

# [Spectrahedra and facial reduction](@id exact-spectrahedra-theory)

A Hermitian spectrahedron is the feasible set of a linear matrix inequality over real
coordinates ``x \in \mathbb{R}^d``:

```math
\mathcal{S} = \left\{ x \in \mathbb{R}^d \;:\; C(x) = P + \sum_{k=1}^{d} x_k F_k \succeq 0 \right\},
```

where ``P = P^\dagger`` and ``F_k = F_k^\dagger`` are ``n \times n`` Hermitian matrices
over an exact ordered field ``\mathbb{F}`` or its complexification ``\mathbb{K} = \mathbb{F}(i)``
(such as ``\mathbb{Q}`` or ``\mathbb{Q}(i)``).

## Exact positivity certificates

A Hermitian matrix ``A`` is positive semidefinite if and only if it admits a rational
rate-weighted factorization

```math
A = M \operatorname{Diag}(w) M^\dagger, \qquad w_j > 0,
```

with ``M \in \mathbb{K}^{n \times r}`` of full column rank ``r = \operatorname{rank}(A)``.
Because the weights ``w_j \in \mathbb{F}`` stay inside the base field without taking square
roots, every positive semidefinite point of ``\mathcal{S}`` is verified by exact arithmetic
alone. Conversely, if ``A`` is indefinite, Gaussian elimination produces an exact vector
``v`` with ``v^\dagger A v < 0``.

## Farkas duality

When ``\mathcal{S}`` is empty and strong duality holds, strict infeasibility is certified
by a Hermitian dual matrix ``W \succeq 0`` satisfying

```math
\operatorname{tr}(W F_k) = 0 \quad (k = 1, \dots, d), \qquad \operatorname{tr}(W P) < 0.
```

Indeed, for any ``x \in \mathbb{R}^d``,
``\operatorname{tr}(W C(x)) = \operatorname{tr}(W P) < 0``, which contradicts
``C(x) \succeq 0`` because the trace inner product of two positive semidefinite matrices is
nonnegative.

Some infeasible spectrahedra are weakly infeasible: no strict separating ``W`` exists, yet
every feasible point would have to lie in a face exposed by a nonzero ``W \succeq 0`` with
``\operatorname{tr}(W F_k) = 0`` and ``\operatorname{tr}(W P) = 0``. Enforcing the
resulting kernel equations ``C(x) U = 0`` (where ``U`` spans ``\operatorname{range}(W)``)
then yields an inconsistent linear system, certifying infeasibility through facial
reduction.

## Facial reduction

Floating-point interior-point methods assume Slater's condition: the existence of a point
``x`` with ``C(x) \succ 0``. When every feasible matrix is singular, ``\mathcal{S}`` lies
inside a proper boundary face of the positive semidefinite cone. Exact facial reduction
(Borwein and Wolkowicz, 1981) identifies an exposing dual matrix ``W \succeq 0`` with
``\operatorname{tr}(W F_k) = 0`` and ``\operatorname{tr}(W P) = 0``, enforces the exact
linear equations ``C(x) U = 0`` on the range ``U`` of ``W``, and projects the pencil onto
``U^\perp``. Repeating this reduction finitely many times either restores strict
feasibility on a lower-dimensional face or terminates with a strict Farkas or exposing-face
infeasibility certificate.

For constructing spectrahedra and reading certificates in code, see
[Spectrahedra](@ref exact-spectrahedra-manual).
