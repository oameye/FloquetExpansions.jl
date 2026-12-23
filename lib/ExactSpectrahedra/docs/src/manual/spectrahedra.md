```@meta
CurrentModule = ExactSpectrahedra
```

# [Spectrahedra](@id exact-spectrahedra-manual)

Exact feasibility over an affine family of Hermitian matrices separates into three steps:
constructing the pencil, choosing a selection strategy on the feasible set, and reading
either the certified feasible point or its dual infeasibility proof. The underlying
definitions and duality relations are summarized in
[Spectrahedra and facial reduction](@ref exact-spectrahedra-theory).

## Defining a spectrahedron

Package the base Hermitian matrix ``P`` and the real-linear direction matrices ``F_k`` into
a [`Spectrahedron`](@ref) object. Calling the object evaluates the pencil exactly at any
coordinate vector.

```@example spectrahedra
using ExactSpectrahedra

Q = Complex{Rational{BigInt}}
S = Spectrahedron(Q[0 1; 1 0], [Q[1 0; 0 1]])
S(Rational{BigInt}[2])
```

```@docs
Spectrahedron
```

## Choosing a feasibility strategy

When a spectrahedron has multiple feasible points, the strategy passed to [`solve`](@ref)
decides which face or point to prefer. Choose [`MinNorm`](@ref) (the default) when small
rational coordinates or minimal rank are desirable, and [`MaxRank`](@ref) when you need an
interior point whose range covers a target Hermitian matrix.

```@example spectrahedra
res_min = solve(S)
S_deg = Spectrahedron(Q[1 0; 0 0], [Q[0 0; 0 1]])
res_max = solve(S_deg, MaxRank(; target=Q[0 0; 0 1]))
ispd(matrix(res_max))
```

```@docs
solve
FeasibilityStrategy
MinNorm
MaxRank
```

## Reading feasible points and dual certificates

Every call to [`solve`](@ref) returns a [`SpectrahedronResult`](@ref) without throwing on
infeasibility. Branch on [`isfeasible`](@ref) to read [`coordinates`](@ref),
[`matrix`](@ref), and [`factorization`](@ref) on the feasible branch, or
[`certificate`](@ref) for a [`FarkasCertificate`](@ref) on the infeasible branch.

```@example spectrahedra
bad = solve(Spectrahedron(Q[-1 0; 0 -1], [Q[1 0; 0 -1]]))
isfeasible(bad), certificate(bad) isa FarkasCertificate
```

```@docs
SpectrahedronResult
isfeasible
coordinates
matrix
factorization
certificate
FarkasCertificate
```
