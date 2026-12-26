```@raw html
---
layout: home

hero:
  name: FloquetExpansions.jl
  text: High-frequency expansions for periodically driven quantum systems
  tagline: Derive effective generators and micromotion symbolically in Julia.
  actions:
    - theme: brand
      text: Manual
      link: manual/system.md
    - theme: alt
      text: Literature
      link: literature/
    - theme: alt
      text: View on GitHub
      link: https://github.com/oameye/FloquetExpansions.jl

features:
  - icon: 〰️
    title: High frequency expansion
    details: Compute a time-independent effective generator together with its periodic micromotion.
  - icon: ✓
    title: CP-preserving completion
    details: Continue truncated Floquet-Lindblad generators to finite completely positive models without changing retained Floquet data.
  - icon: ∑
    title: Symbolic operator algebra
    details: Build drives from SecondQuantizedAlgebra.jl expressions and retain exact symbolic coefficients throughout the expansion.
  - icon: 🌀
    title: Unified Floquet gauges
    details: Choose VanVleck, FloquetMagnus, BrillouinWigner, DesCloizeaux, Cayley, ObservableGauge, BirkhoffNormalForm, BlockDiagonal, CompositeGauge, or GKSLNormalForm.
  - icon:
      src: https://sciml.ai/assets/favicon.png
      alt: SciML logo
      wrap: true
    title: Native Julia workflow
    details: Compose the package with Julia's scientific-computing ecosystem including QuantumToolbox.jl, QuantumCumulants.jl and DifferentialEquations.jl.
---
```

```@meta
CurrentModule = FloquetExpansions
```

`FloquetExpansions.jl` computes high-frequency expansions for periodically driven quantum systems. Given a periodic generator ``\mathcal{G}(t)`` (Hermitian Hamiltonian, non-Hermitian Hamiltonian, or Liouvillian), it derives a static effective generator ``\mathcal{G}_\mathrm{eff}`` and the generator ``\mathcal{K}(t)`` of a periodic micromotion superoperator ``\mathcal{M}(t)=e^{\mathcal{K}(t)}`` such that

```math
\mathcal{V}(t,0) = \mathcal{M}(t) e^{t\mathcal{G}_\mathrm{eff}} \mathcal{M}(0)^{-1}.
```

The package implements both [`HoriDeprit`](@ref) and [`BlochFeshbach`](@ref) expansions across
free-algebra ``(L, f)`` gauges ([`VanVleck`](@ref) [Eckardt2015](@cite),
[`FloquetMagnus`](@ref), [`BrillouinWigner`](@ref), [`DesCloizeaux`](@ref), [`Cayley`](@ref)),
the observable-aligned [`ObservableGauge`](@ref) [Rahav2003](@cite), structural normal-form
gauges ([`BirkhoffNormalForm`](@ref), [`BlockDiagonal`](@ref), [`CompositeGauge`](@ref)), the
completely positive [`GKSLNormalForm`](@ref) gauge for open systems, post-hoc positive
completion, and a Floquet–Kraus one-period map expansion.

## Get Started

Install the package in Julia's package manager:

```julia-repl
pkg> add FloquetExpansions
```

Construct a driven qubit and expand it to the desired order in the inverse drive frequency:

```julia
using FloquetExpansions
using Symbolics: @variables

space = PauliSpace(:qubit)
σz = Pauli(space, :σ, 3)
σx = Pauli(space, :σ, 1)

@variables ω::Real t::Real Δ::Real A::Real γ::Real
H = (Δ / 2) * σz + A * cos(ω * t) * σx

L = hamiltonian_action(H) + γ * dissipator(σx)
expansion = floquet_expansion(L, ω, t, HoriDeprit(VanVleck()), 2)
L_eff = effective_generator(expansion)
K = micromotion(expansion)(t)
```

See the [Manual](manual/system.md) for the conceptual interface and API documentation.

## Main Features

### High-frequency expansion and gauges

[`floquet_expansion`](@ref) accepts a periodic generator, a symbolic time-dependent Hamiltonian
(Hermitian or non-Hermitian), or a SecondQuantizedAlgebra `Lindbladian` or `SuperOperator`. Its
result exposes [`effective_generator`](@ref) and [`micromotion`](@ref) without materializing a
Floquet–Sambe matrix. See [Gauges](@ref gauges-manual) and
[Floquet gauges](@ref floquet-gauges-theory) for choosing among free-algebra, observable-aligned,
normal-form, block-diagonal, and composite gauges.

### GKSL normal form

[`GKSLNormalForm`](@ref) chooses a static similarity inside the Floquet recurrence so that
every truncation of the effective Liouvillian is of GKSL form while keeping the van Vleck
spectrum and exact micromotion. It supports exact rational and symbolic parameters with linear
sign-cone assumptions. See [GKSL normal form](@ref gksl-normal-form-manual).

### CP-preserving open-system completion

A finite-order Floquet-Lindblad expansion can leave the GKSL cone even when the microscopic
dynamics is completely positive. [`positive_completion`](@ref) constructs a finite positive
continuation while preserving the retained effective coefficients and micromotion. See
[Positive completion](@ref positive-completion-manual) for the Gram and spectral/HCM workflows.

### Floquet–Kraus period map

When a driven open system admits no time-independent GKSL logarithm, [`period_map`](@ref)
expands the one-period evolution directly as a completely positive map in continuous Kraus
form. See [Period map](@ref period-map-manual).
