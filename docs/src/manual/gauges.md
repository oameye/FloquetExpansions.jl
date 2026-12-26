```@meta
CurrentModule = FloquetExpansions
```

# [Gauges](@id gauges-manual)

Every Floquet expansion fixes the static frame ``W = e^{\mathcal{S}}`` separating slow
evolution from periodic micromotion while leaving the quasienergy spectrum invariant. Pass any
[`Gauge`](@ref) inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref), or directly to
[`floquet_expansion`](@ref) as shorthand for `HoriDeprit(gauge)`. See [Floquet gauges](@ref floquet-gauges-theory) for the defining equations, and the worked
examples [Choosing a Floquet gauge on a driven qubit](@ref floquet-gauges-examples),
[Reducing a driven three-level Λ system](@ref normal-forms-subspaces-examples), and
[Driven oscillators: Birkhoff normal forms and the Rahav gauge](@ref driven-oscillator-gauges-examples).

```@docs
Gauge
```

## Choosing a gauge

| Goal | Gauge | Preserves | Requires / watch out for |
| --- | --- | --- | --- |
| Phase-independent effective model | [`VanVleck`](@ref) | Hermitian (``H``), TP/HP (``\mathcal{L}``), Lie additivity | Dress by ``e^{\pm iK(t_0)}`` for stroboscopic readout [Bukov2015](@cite) |
| Stroboscopic evolution at ``t_0`` | [`FloquetMagnus`](@ref) | Hermitian (``H``), TP/HP (``\mathcal{L}``), Lie additivity | ``t_0``-dependent from ``\omega_d^{-1}`` [^fm-sym] |
| Period-averaged NESS or BW series | [`BrillouinWigner`](@ref) | TP/HP (``\mathcal{L}``); zero mode is ``\langle\rho_{\mathrm{NESS}}\rangle`` | Non-Hermitian, non-GKSL, non-additive from ``\omega_d^{-2}`` [^bw-ext] |
| Polar / biorthogonal wave operator | [`DesCloizeaux`](@ref) | Hermitian (``H``), TP/HP (``\mathcal{L}``) | Non-additive at ``\mathcal{O}(\mathcal{K}^3)``; singular at EPs [Sternheim1972](@cite) |
| Rational Cayley-transform map | [`Cayley`](@ref) | Hermitian (``H``), TP/HP (``\mathcal{L}``) | Non-additive at ``\mathcal{O}(\mathcal{K}^3)``; poles at ``\|\mathcal{K}\| = \pi`` [Iserles2001](@cite) |
| Bare readout of observable ``O`` | [`ObservableGauge`](@ref) | ``[O,\langle\mathcal{D}(O)\rangle]=0`` (``H``); ``\langle\mathcal{D}^\dagger(O)\rangle=O`` (``\mathcal{L}``) | Exact on canonical ``x, p`` [^rahav-gr]; open lift can leave GKSL [Schnell2021](@cite) |
| Conserve semisimple grading ``Q`` | [`BirkhoffNormalForm`](@ref) | Hermitian (``H``), ``[Q, H_{\mathrm{eff}}]=0`` | Non-resonant ``H_0`` spectrum; coherent ``\mathcal{L}_0`` for open systems [Shillito2022](@cite) |
| Decouple projector subspace ``P`` | [`BlockDiagonal`](@ref) | Hermitian (``H``), TP/HP (``\mathcal{L}``) | Invariant ``P`` and spectral gap; open AE can violate CP at high order [^tokieda] |
| Strictly GKSL open generator | [`GKSLNormalForm`](@ref) | Completely positive GKSL at every order | Exact coefficients and embeddable Floquet cone [Schnell2020, Mizuta2021](@cite) |
| Combine two static conditions | [`CompositeGauge`](@ref) | Enforces `outer` strictly | Non-commutative [^comp-order] |

[^fm-sym]: Finite-order truncations of `FloquetMagnus(t0)` introduce spurious ``t_0``-dependence in approximate quasienergies one order beyond truncation and can break symmetries preserved by `VanVleck()` [Eckardt2015](@cite); a time-reversal-symmetric ``t_0`` cancels all odd orders [Haeberlen1968, Blanes2009](@cite).

[^bw-ext]: From ``\omega_d^{-2}``, `BrillouinWigner()` generates spurious two-body cross-terms on noninteracting subsystems and responds to pure scalar shifts ``\mu\cos(\omega_d t)I`` [Mikami2016Brillouin](@cite).

[^rahav-gr]: Simultaneous alignment of both ``x`` and ``p`` is overdetermined at ``\omega_d^{-4}`` whenever ``\partial^2 V \neq 0`` [Grozdanov1988](@cite); aligning ``x`` removes the ``\omega_d^{-3}`` momentum-linear term while leaving an irreducible ``\omega_d^{-4}`` kinetic term ``p^2 g(x)`` [Rahav2003, Rahav2003PRL](@cite).

[^tokieda]: Higher-order open adiabatic elimination can violate complete positivity regardless of slow-manifold gauge [Tokieda2024](@cite), so treat `BlockDiagonal(P)` as a spectral/subspace reduction rather than a CP-enforcing gauge.

[^comp-order]: `CompositeGauge(outer, inner)` applies `outer` after `inner` (``W = W_{\mathrm{outer}} W_{\mathrm{inner}}``). The `inner` invariant survives when its defining operator commutes with `outer` (for example ``[Q, P] = 0`` or ``[O, P] = 0``); wrapping an open non-unitary `ObservableGauge` outside `GKSLNormalForm()` can leave the GKSL cone.

## Free-algebra ``(L, f)`` gauges

These five gauges depend only on harmonic support and apply verbatim to Hermitian Hamiltonians,
non-Hermitian Hamiltonians, and Liouvillians; all ``t_0 = 0`` members yield the identical
[`period_map`](@ref). Start with [`VanVleck`](@ref) for phase-independent effective models
[Goldman2014, Eckardt2015, Bukov2015](@cite), or switch to [`FloquetMagnus`](@ref) for
stroboscopic protocols anchored at ``t_0`` [Haeberlen1968, Kuwahara2016](@cite); see
[Choosing a Floquet gauge on a driven qubit](@ref floquet-gauges-examples).

```@docs
VanVleck
FloquetMagnus
BrillouinWigner
DesCloizeaux
Cayley
```

## Observable-aligned gauge

Use [`ObservableGauge`](@ref) when comparing bare effective-frame expectation values directly
against period-averaged measurements of a Hermitian observable ``O`` without applying
micromotion dressing [Rahav2003, Ikeda2021](@cite).

```@docs
ObservableGauge
```

## Structural normal-form and composite gauges

Use [`BirkhoffNormalForm`](@ref) to strip non-resonant ``Q``-changing terms [Venkatraman2022,
Xiao2025](@cite), [`BlockDiagonal`](@ref) to combine Floquet averaging with closed
Schrieffer–Wolff decoupling [Bukov2016, Wang2024Floquet](@cite) or open adiabatic elimination
[Kessler2012, Reiter2012, Macieszczak2016](@cite), and [`CompositeGauge`](@ref) to chain an
outer static gauge on top of any inner gauge; see
[Reducing a driven three-level Λ system](@ref normal-forms-subspaces-examples) and
[Driven oscillators: Birkhoff normal forms and the Rahav gauge](@ref driven-oscillator-gauges-examples).

```@docs
BirkhoffNormalForm
BlockDiagonal
CompositeGauge
```

## Open-system positivity gauge

When a truncated open-system generator must remain completely positive at every order, use
[`GKSLNormalForm`](@ref); see [GKSL normal form](@ref gksl-normal-form-manual) for choosing
between `GKSLNormalForm()`, [`positive_completion`](@ref), and [`period_map`](@ref)
[Haddadfarshi2015, Schnell2021, Mori2023](@cite).
