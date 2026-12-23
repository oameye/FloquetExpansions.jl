```@meta
CurrentModule = ExactSpectrahedra
```

# [Hermitian matrices](@id exact-spectrahedra-hermitian-manual)

Single-matrix operations verify positivity exactly, factor positive semidefinite matrices
without square roots, and solve exact Hermitian Lyapunov equations.

## Positivity predicates and factorization

Use [`ispsd`](@ref) or [`ispd`](@ref) when a Boolean decision suffices, and
[`exact_ldl`](@ref) when you need the explicit [`ExactLDL`](@ref) factors and weights. Use
[`hermitian_part`](@ref) to project an exact matrix onto its Hermitian component before
testing or factoring.

```@example hermitian
using ExactSpectrahedra
using LinearAlgebra: rank

Q = Complex{Rational{BigInt}}
P = Q[2 1im; -1im 1]
F = exact_ldl(P)
rank(F), Matrix(F) == P
```

```@docs
ispsd
ispd
exact_ldl
ExactLDL
hermitian_part
```

## Hermitian Lyapunov equations

Solve ``L X + X L^\dagger = U`` exactly for Hermitian ``X`` with [`lyapunov`](@ref).

```@example hermitian
L = Q[2 1; 1 3]
U = Q[1 1im; -1im 2]
X = lyapunov(L, U)
L * X + X * L' == U
```

```@docs
lyapunov
```
