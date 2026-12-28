```@meta
CurrentModule = FloquetExpansions
```

# Floquet expansion

Starting from a periodic generator ``\mathcal{G}(t)``, a high-frequency expansion separates
slow evolution from periodic micromotion. If ``\mathcal{V}(t,0)`` denotes the evolution over
time ``t``, the Floquet decomposition is the standard Floquet form
[Shirley1965, Sambe1973](@cite)

```math
\mathcal{V}(t,0) = \mathcal{M}(t)
e^{t\mathcal{G}_\mathrm{eff}}
\mathcal{M}(0)^{-1},
\qquad
\mathcal{M}(t)=e^{\mathcal{K}(t)}.
```

Here ``\mathcal{G}_\mathrm{eff}`` is time independent and ``\mathcal{K}(t)`` is the periodic
generator of the micromotion map. The package provides the [`VanVleck`](@ref) gauge
[VanVleck1929, Eckardt2015](@cite), the stroboscopic [`FloquetMagnus`](@ref) gauge
[Casas2001, Blanes2009, Bukov2015](@cite), the wave-operator [`BrillouinWigner`](@ref),
[`DesCloizeaux`](@ref), and [`Cayley`](@ref) gauges
[Bloch1958, DesCloizeaux1960, Mikami2016Brillouin](@cite), the observable-aligned
[`ObservableGauge`](@ref) [Rahav2003](@cite), the structural normal-form gauges
[`BirkhoffNormalForm`](@ref), [`BlockDiagonal`](@ref), and [`CompositeGauge`](@ref), and, for
open systems, the [`GKSLNormalForm`](@ref) gauge.
Hamiltonian and Liouvillian inputs use the same expansion algorithms once they have been
expressed as [`PeriodicGenerator`](@ref) values; the corresponding extension to periodic
Lindblad generators is discussed in [Ikeda2021, Schnell2021](@cite).

## Choosing a gauge

The effective generator and micromotion are a gauge-dependent split of the same evolution. The
[`VanVleck`](@ref) gauge fixes the constant part of the micromotion generator by requiring

```math
\langle \mathcal{K}\rangle = 0.
```

This convention makes the effective generator independent of the initial phase used to describe
the drive [Eckardt2015, Bukov2015, Goldman2014](@cite). The [`FloquetMagnus`](@ref) gauge
instead anchors the micromotion at a reference time ``t_0`` by requiring
``\mathcal{K}(t_0) = 0``, so ``\mathcal{M}(t_0) = I`` and the effective generator describes the
stroboscopic one-period evolution starting at ``t_0``; its retained coefficients generally
depend on ``t_0`` [Bukov2015](@cite). [`Gauge`](@ref) is the extension point for additional
choices.

```@docs
Gauge
```

```@docs
VanVleck
FloquetMagnus
BrillouinWigner
DesCloizeaux
Cayley
ObservableGauge
BirkhoffNormalForm
BlockDiagonal
CompositeGauge
```

A truncated van Vleck Liouvillian need not be completely positive. [`GKSLNormalForm`](@ref) is
the gauge whose effective Liouvillian is of GKSL form at every order. Unlike
[`positive_completion`](@ref), which keeps every retained coefficient, it changes them relative
to [`VanVleck`](@ref) wherever a static gauge is needed; see
[GKSL normal form](@ref gksl-normal-form-manual).

## Computing an expansion

Prepare the time dependence as a [`PeriodicGenerator`](@ref), or pass a symbolic Hamiltonian
(Hermitian or non-Hermitian), `Lindbladian`, or `SuperOperator` together with its drive frequency
and time variable. Pass an [`ExpansionAlgorithm`](@ref) wrapping a [`Gauge`](@ref) (such as
`HoriDeprit(VanVleck())`, `BlochFeshbach(VanVleck())`, or `HoriDeprit()` / `BlochFeshbach()`
which default to [`VanVleck`](@ref)), or pass a bare [`Gauge`](@ref) as shorthand for
`HoriDeprit(gauge)`. The expansion returns a [`FloquetExpansion`](@ref) containing the
effective-generator and micromotion coefficients.

```@docs
FloquetExpansion
order(::FloquetExpansion)
```

```@docs
floquet_expansion(::PeriodicGenerator, ::ExpansionAlgorithm, ::Int)
```

## Reading the result

For an expansion with `order = N`, the retained effective generator and micromotion have the
inverse-frequency structure

```math
\mathcal{G}_\mathrm{eff}^{[N]} =
\sum_{n=0}^{N-1}\omega_d^{-n}\mathcal{G}_\mathrm{eff}^{(n)},
\qquad
\mathcal{K}^{[N]} =
\sum_{n=1}^{N-1}\omega_d^{-n}\mathcal{K}^{(n)}.
```

The distinction between the finite effective generator and its retained perturbative components
becomes important after positive completion; see [Positive completion](@ref positive-completion-manual).

```@docs
effective_generator
effective_component
micromotion
```

### Coherent and dissipative components

For a Hamiltonian expansion, [`hamiltonian`](@ref) returns the finite effective Hamiltonian and
[`hamiltonian_component`](@ref) returns one retained inverse-frequency contribution. For a
Liouvillian expansion, the same accessors return its coherent Hamiltonian sector, defined modulo an
additive multiple of the identity.

A raw Liouvillian Floquet expansion does not carry a preferred dissipative representation.
Kossakowski coordinates therefore require an explicit `JumpBasis`. The
[`kossakowski_component`](@ref) docstring gives the complete raw-expansion workflow, including the
finite Kossakowski form and an individual retained component.

The jump basis and the Liouvillian-level Kossakowski representation are described in
[System](@ref).

```@docs
hamiltonian
kossakowski
hamiltonian_component
kossakowski_component
```
