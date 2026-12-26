```@meta
CurrentModule = ExactSpectrahedra
```

# [Custom scalar fields](@id exact-spectrahedra-custom-scalars)

Out of the box, `ExactSpectrahedra.jl` operates on `Rational{I}` and
`Complex{Rational{I}}`. Extending the package to another exact ordered field `R <: Real`
(such as rational functions over a positive sign cone) requires implementing two small
groups of qualified `public` hooks on `R` and `Complex{R}`.

## Ordering and sign-decision hooks

Every exact pivot test and magnitude bound flows through four scalar hooks. Implement
[`ExactSpectrahedra.exact_sign`](@ref) first; add
[`ExactSpectrahedra.is_sign_error`](@ref) if some expressions have undecidable sign on the
chosen domain, [`ExactSpectrahedra.exact_bit_height`](@ref) to guide pivot tie-breaking,
and [`ExactSpectrahedra.exact_scalar_majorant`](@ref) to supply exact magnitude upper
bounds.

```@docs
ExactSpectrahedra.exact_sign
ExactSpectrahedra.is_sign_error
ExactSpectrahedra.exact_bit_height
ExactSpectrahedra.exact_scalar_majorant
```

## Exact linear-algebra backend

All linear solves inside the package fall back to generic Julia RREF unless
[`ExactSpectrahedra.flint_use_linear`](@ref) opts into a custom backend. When it returns
`true`, calls to the qualified `public` routines below dispatch to the corresponding
`flint_*` methods.

```@docs
ExactSpectrahedra.flint_use_linear
ExactSpectrahedra.flint_solve
ExactSpectrahedra.flint_rref_solve
ExactSpectrahedra.flint_nullspace
ExactSpectrahedra.flint_row_basis
ExactSpectrahedra.exact_solve
ExactSpectrahedra.exact_rref_solve
ExactSpectrahedra.exact_particular_solve
ExactSpectrahedra.exact_nullspace
ExactSpectrahedra.exact_row_basis
ExactSpectrahedra.exact_mul
ExactSpectrahedra.exact_ldl_or_witness
```
