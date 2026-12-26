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

A feasible spectrahedron can contain both low-rank boundary faces and full-rank interior
points. Pass [`MinNorm`](@ref) (the default) to favor small rational coordinates and minimal
rank, or [`MaxRank`](@ref) to push into the relative interior and align the range with a
Hermitian target.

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

Because infeasibility is a routine outcome in exact feasibility queries, [`solve`](@ref)
returns a [`SpectrahedronResult`](@ref) instead of throwing. Check [`isfeasible`](@ref)
first: on the feasible branch read the point, evaluated matrix, and exact factorization; on
the infeasible branch inspect the dual witness returned by [`certificate`](@ref).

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
