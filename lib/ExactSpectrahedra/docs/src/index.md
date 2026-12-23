```@meta
CurrentModule = ExactSpectrahedra
```

# [ExactSpectrahedra.jl](@id exact-spectrahedra-home)

`ExactSpectrahedra.jl` decides exact Hermitian spectrahedron feasibility and computes
certified ``LDL^\dagger`` factorizations, Farkas infeasibility certificates, and exact
Hermitian Lyapunov solutions over ``\mathbb{Q}``, ``\mathbb{Q}(i)``, and custom exact
ordered fields.

Start with [Spectrahedra](@ref exact-spectrahedra-manual) to define an affine Hermitian
pencil and inspect feasible points or dual infeasibility witnesses. Use
[Hermitian matrices](@ref exact-spectrahedra-hermitian-manual) for single-matrix positivity
checks, factorizations, and Lyapunov equations, and
[Custom scalar fields](@ref exact-spectrahedra-custom-scalars) to plug in a symbolic
ordered field. For the mathematical definitions and facial-reduction mechanism, see
[Spectrahedra and facial reduction](@ref exact-spectrahedra-theory).
