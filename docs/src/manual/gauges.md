```@meta
CurrentModule = FloquetExpansions
```

# [Gauges](@id gauges-manual)

Every Floquet expansion splits the driven evolution into a time-independent effective generator
and periodic micromotion. Different [`Gauge`](@ref) choices select different representatives of
the same slow dynamics, related by a static similarity transformation. Pass a gauge inside
[`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref), or directly to [`floquet_expansion`](@ref) as
shorthand for `HoriDeprit(gauge)`. The mathematical classification behind these choices is
developed in [Floquet gauges](@ref floquet-gauges-theory).

```@docs
Gauge
```

## Choosing a gauge

| Gauge | Condition / target | Closed H | Open L | Best suited for |
| --- | --- | --- | --- | --- |
| [`VanVleck`](@ref) | ``\langle \mathcal{K} \rangle = 0`` | Hermitian, Lie series | TP and HP, Lie series | Phase-independent effective dynamics |
| [`FloquetMagnus`](@ref) | ``\mathcal{K}(t_0) = 0`` | Hermitian, Lie series | TP and HP, Lie series | Stroboscopic evolution anchored at ``t_0`` |
| [`BrillouinWigner`](@ref) | ``\langle e^{\mathcal{K}} \rangle = 1`` | Non-Hermitian from ``\omega_d^{-2}`` | TP and HP; zero mode is ``\langle \rho_{\mathrm{NESS}} \rangle`` | Wave-operator form and period-averaged steady states |
| [`DesCloizeaux`](@ref) | ``\langle \sinh \mathcal{K} \rangle = 0`` | Hermitian (polar) | TP and HP (biorthogonal) | Hermitianized wave-operator representative |
| [`Cayley`](@ref) | ``\langle 2 \tanh(\mathcal{K}/2) \rangle = 0`` | Hermitian | TP and HP | Odd Cayley-transform wave-operator representative |
| [`ObservableGauge`](@ref) | Align ``\langle \mathcal{D}(O) \rangle`` with ``O`` | ``[O, \langle \mathcal{D}(O) \rangle] = 0`` (exact for ``x, p``) | Exact ``\langle \mathcal{D}^\dagger(O) \rangle = O`` | Reading out a chosen observable without dressing bias |
| [`BirkhoffNormalForm`](@ref) | ``[Q, \mathcal{G}_{\mathrm{eff}}] = 0`` | Hermitian | Secular (coherent ``\mathcal{L}_0``) | Conserving a semisimple grading ``Q`` |
| [`BlockDiagonal`](@ref) | Decouple ``P`` and ``I - P`` | Hermitian (Schrieffer–Wolff) | TP and HP (adiabatic elimination) | Isolating a slow or target subspace ``P`` |
| [`CompositeGauge`](@ref) | ``W = W_{\mathrm{outer}} W_{\mathrm{inner}}`` | Composes outer static gauge | Composes outer static gauge | Combining two gauge conditions sequentially |
| [`GKSLNormalForm`](@ref) | GKSL form at every order | Reduces to `VanVleck` | Completely positive GKSL | Open systems needing CP effective Lindbladians |

## Free-algebra ``(L, f)`` gauges

These gauges depend only on the harmonic support and apply verbatim to Hermitian Hamiltonians,
non-Hermitian Hamiltonians, and Liouvillians. Start with [`VanVleck`](@ref) for
phase-independent effective generators or [`FloquetMagnus`](@ref) when initial-time
stroboscopic alignment matters; use [`BrillouinWigner`](@ref), [`DesCloizeaux`](@ref), or
[`Cayley`](@ref) when comparing against wave-operator formulations.

```@docs
VanVleck
FloquetMagnus
BrillouinWigner
DesCloizeaux
Cayley
```

## Observable-aligned gauge

Choose [`ObservableGauge`](@ref) when an experiment or calculation tracks a specific Hermitian
observable ``O`` and you want the static frame rotated (or, in open systems, similarity-shifted)
to align the time-averaged dressed observable with ``O``.

```@docs
ObservableGauge
```

## Structural normal-form and composite gauges

Choose [`BirkhoffNormalForm`](@ref) to remove non-resonant terms that change a conserved grading
``Q``, [`BlockDiagonal`](@ref) to decouple a projector subspace ``P`` from its complement (in
both closed Schrieffer–Wolff and open adiabatic-elimination settings), and
[`CompositeGauge`](@ref) to chain an outer static gauge on top of any inner gauge.

```@docs
BirkhoffNormalForm
BlockDiagonal
CompositeGauge
```

## Open-system positivity gauge

When a truncated open-system expansion must remain of completely positive GKSL form at every
order, use [`GKSLNormalForm`](@ref); see [GKSL normal form](@ref gksl-normal-form-manual).
