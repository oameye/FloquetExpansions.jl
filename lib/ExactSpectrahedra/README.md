# ExactSpectrahedra.jl

[![docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://oameye.github.io/FloquetExpansions.jl/ExactSpectrahedra/dev/)

Exact rational and symbolic Hermitian spectrahedron feasibility, certified $LDL^\dagger$
factorizations, Farkas infeasibility certificates, and exact Hermitian Lyapunov equations
backed by Nemo/FLINT.

## What it solves

A `Spectrahedron(P, F)` represents the exact Hermitian affine cone slice

```math
\mathcal{S} = \left\{ x \in \mathbb{R}^d \;:\; P + \sum_{k=1}^{d} x_k F_k \succeq 0 \right\}
```

over $\mathbb{Q}$ or $\mathbb{Q}(i)$ (or any custom exact ordered field extending the scalar hooks).
Calling `solve(S)` returns a non-throwing `SpectrahedronResult`:

- when `isfeasible(res)` is `true`, `coordinates(res)` gives exact `x`, `matrix(res)` gives
  `S(x)`, and `factorization(res)` returns an `ExactLDL` satisfying
  `Matrix(factorization(res)) == matrix(res)` with strictly positive exact weights;
- when `isfeasible(res)` is `false`, `certificate(res)` returns a `FarkasCertificate` with
  $W \succeq 0$, $\operatorname{tr}(W F_k) = 0$, and $\operatorname{tr}(W P) < 0$ (or
  $\operatorname{tr}(W P) = 0$ for an exposing-face certificate whose induced kernel
  equations have no solution).

Degenerate boundary spectrahedra without a strictly positive definite interior point are
handled via exact facial reduction and Borwein–Wolkowicz exposing-face projection.

## Quick start

```julia
using ExactSpectrahedra

Q = Complex{Rational{BigInt}}

# Feasible spectrahedron
S = Spectrahedron(Q[0 1; 1 0], [Q[1 0; 0 1]])
res = solve(S)
@assert isfeasible(res)
@assert ispsd(matrix(res))
@assert Matrix(factorization(res)) == matrix(res)

# Maximum-rank interior point aligned with a target matrix
S2 = Spectrahedron(Q[1 0; 0 0], [Q[0 0; 0 1]])
res2 = solve(S2, MaxRank(; target=Q[0 0; 0 1]))
@assert ispd(matrix(res2))

# Infeasible spectrahedron with exact Farkas certificate (no try/catch needed)
bad = solve(Spectrahedron(Q[-1 0; 0 -1], [Q[1 0; 0 -1]]))
@assert !isfeasible(bad)
@assert ispsd(certificate(bad).witness)

# Exact Hermitian Lyapunov equation L*X + X*L' == U
L = Q[2 1; 1 3]
U = Q[1 1im; -1im 2]
X = lyapunov(L, U)
@assert L * X + X * L' == U
```

## Public API

- **Spectrahedra:** `Spectrahedron`, `FeasibilityStrategy`, `MinNorm`, `MaxRank`, `solve`,
  `SpectrahedronResult`, `isfeasible`, `coordinates`, `matrix`, `factorization`,
  `certificate`, `FarkasCertificate`
- **Hermitian matrices:** `ExactLDL`, `ispsd`, `ispd`, `exact_ldl`, `lyapunov`,
  `hermitian_part`
- **Qualified backend & scalar hooks (`public`):** `ExactSpectrahedra.exact_solve`,
  `exact_rref_solve`, `exact_particular_solve`, `exact_nullspace`, `exact_row_basis`,
  `exact_mul`, `exact_ldl_or_witness`, `exact_sign`, `exact_bit_height`,
  `exact_scalar_majorant`, `is_sign_error`, `flint_use_linear`, `flint_solve`,
  `flint_rref_solve`, `flint_nullspace`, `flint_row_basis`

See `docs/src/manual/custom_scalars.md` for how to extend `ExactSpectrahedra` to a custom
exact ordered field.
