```@meta
CurrentModule = FloquetExpansions
```

# [GKSL normal form](@id gksl-normal-form-manual)

For a periodically driven Lindblad generator, the package provides three open-system routes:

- [`GKSLNormalForm`](@ref) chooses a static similarity inside the expansion so that every
  truncation of the effective generator is of GKSL form while keeping the van Vleck spectrum
  through the retained order.
- [`positive_completion`](@ref) keeps every retained van Vleck coefficient fixed and modifies
  only higher omitted orders; see [Positive completion](@ref positive-completion-manual).
- [`period_map`](@ref) expands the one-period completely positive map directly when no GKSL
  effective generator exists; see [Period map](@ref period-map-manual).

The mathematical construction behind the normal form is summarized in
[GKSL normal form](@ref gksl-normal-form-theory).

## Choosing the gauge

Pass [`GKSLNormalForm`](@ref) inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref) (for
example `HoriDeprit(GKSLNormalForm())` or `BlochFeshbach(GKSLNormalForm())`), or pass bare
`GKSLNormalForm()` directly to [`floquet_expansion`](@ref) as shorthand for
`HoriDeprit(GKSLNormalForm())`. Both algorithms produce the same effective coefficients.

```@docs
GKSLNormalForm
```

For a driven Kerr oscillator with single-photon loss, the drive induces a second exact jump
channel at fourth order while keeping the effective generator a `Lindbladian` at every
truncation:

```@example gksl-manual
using FloquetExpansions
using Symbolics: @variables

h = FockSpace(:gksl_manual_kerr)
a = Destroy(h, :a)
@variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real

H = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t)
L = hamiltonian_action(H) + κ * dissipator(a)
normal = floquet_expansion(L, ω, t, GKSLNormalForm(), 5)
channels(normal)
```

## Declaring parameter sign regimes

Symbolic parameters default to positive. When a model involves negative parameters or linear
inequalities between rates or detunings, declare the physical regime with `negative` and
`assumptions` so every sign decision holds over that cone:

```@example gksl-manual
@variables γ::Real
L_net = hamiltonian_action(H) + (κ - γ) * dissipator(a)
gauge = GKSLNormalForm(; assumptions=(κ - γ,))
normal_net = floquet_expansion(L_net, ω, t, gauge, 5)
positivity_conditions(normal_net), regularity_conditions(normal_net)
```

## Reading the result

A `GKSLNormalForm` expansion returns a [`FloquetExpansion`](@ref) whose finite GKSL generator
is read with the same accessors documented in [Positive completion](@ref positive-completion-manual):
[`effective_generator`](@ref), `Lindbladian(expansion)`, [`hamiltonian`](@ref),
[`channels`](@ref), [`kossakowski`](@ref), [`positivity_conditions`](@ref), and
[`regularity_conditions`](@ref). Its static similarity is absorbed into [`micromotion`](@ref).

Because the result is already in GKSL form, calling [`positive_completion`](@ref) on it throws
an `ArgumentError`. When a model admits no positive static gauge at the requested order, lower
`order` or switch to [Positive completion](@ref positive-completion-manual) or
[Period map](@ref period-map-manual).
