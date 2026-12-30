"""
    Gauge

Supertype of gauges that fix the free integration constant in [`antiderivative`](@ref) and the
static frame of a Floquet expansion.

Pass a gauge inside an [`ExpansionAlgorithm`](@ref) such as `HoriDeprit(VanVleck())` or
`BlochFeshbach(GKSLNormalForm())`, or pass a bare `Gauge` directly to [`floquet_expansion`](@ref)
as shorthand for `HoriDeprit(gauge)`.
"""
abstract type Gauge end

"""
    ExpansionAlgorithm

Abstract selector for the algorithm that computes a Floquet expansion in a chosen [`Gauge`](@ref).

The gauge fixes which effective generator and micromotion [`floquet_expansion`](@ref) returns;
the algorithm fixes only how they are computed, so algorithms for the same gauge return the same
retained coefficients while differing in cost. Each algorithm wraps a [`Gauge`](@ref) and
defaults to [`VanVleck`](@ref): for example `HoriDeprit()`, `BlochFeshbach()`, or
`BlochFeshbach(GKSLNormalForm())`.
"""
abstract type ExpansionAlgorithm end

"""
    VanVleck()

Select the van Vleck gauge ``\\langle \\mathcal{K} \\rangle = 0``, the unique phase-independent
Lie-series gauge.

It gives the micromotion generator zero period average while preserving Hermiticity (closed),
trace annihilation and Hermiticity preservation (open), drive symmetries, and linked-cluster
additivity [VanVleck1929, Goldman2014, Eckardt2015, Bukov2015](@cite). It is the default gauge
of [`HoriDeprit`](@ref) and [`BlochFeshbach`](@ref); passing `VanVleck()` directly to
[`floquet_expansion`](@ref) is shorthand for `HoriDeprit(VanVleck())`. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real g::Real;

julia> H = harmonics(a' * a + g * cos(ω * t) * (a + a'), ω, t);

julia> vv = floquet_expansion(H, VanVleck(), 3)
FloquetExpansion{HoriDeprit{VanVleck}} of order 3

julia> iszero(simplify(time_average(micromotion(vv))))
true
```

See also [`FloquetMagnus`](@ref), [`BrillouinWigner`](@ref), [`DesCloizeaux`](@ref),
[`Cayley`](@ref).
"""
struct VanVleck <: Gauge end

"""
    FloquetMagnus(t0=0)

Select the Floquet–Magnus gauge anchored at initial time `t0`, fixing
``\\mathcal{K}(t_0) = 0``.

The effective generator is the stroboscopic generator of the one-period evolution starting at
`t0` [Haeberlen1968, Casas2001, Blanes2009, Bukov2015, Kuwahara2016](@cite). Unlike
[`VanVleck`](@ref), retained coefficients depend on `t0` from order ``\\omega_d^{-1}`` onward
and finite truncations introduce spurious ``t_0``-dependence one order beyond truncation. `t0`
may be a real number or symbolic `Symbolics.Num` and defaults to `0`. Both [`HoriDeprit`](@ref)
and [`BlochFeshbach`](@ref) return the same retained coefficients. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real g::Real;

julia> H = harmonics(a' * a + g * cos(ω * t) * (a + a'), ω, t);

julia> fm = floquet_expansion(H, FloquetMagnus(), 3)
FloquetExpansion{HoriDeprit{FloquetMagnus{Int64}}} of order 3

julia> iszero(simplify(micromotion(fm)(0)))
true
```

See also [`VanVleck`](@ref), [`HoriDeprit`](@ref), [`BlochFeshbach`](@ref).
"""
struct FloquetMagnus{T<:Union{Real,Symbolics.Num}} <: Gauge
  t0::T
end

FloquetMagnus() = FloquetMagnus(0)

"""
    BrillouinWigner()

Select the energy-independent Brillouin–Wigner (Bloch) gauge
``\\langle e^{\\mathcal{K}} \\rangle = 1``, fixing intermediate normalization
``\\langle \\Omega \\rangle = 1`` for the wave operator ``\\Omega = e^{\\mathcal{K}}``.

The effective generator is the Bloch generator ``\\mathcal{B}`` [Bloch1958,
Mikami2016Brillouin](@cite). For open systems it is trace-annihilating and
Hermiticity-preserving at every order and its zero eigenmode is directly the period-averaged
steady state ``\\langle \\rho_{\\mathrm{NESS}} \\rangle``. Because it is an associative series
rather than a Lie series, it breaks linked-cluster additivity, Hermiticity (for Hamiltonians),
and GKSL form (even for unitary Liouvillians) starting at order ``\\omega_d^{-2}``. Both
[`BlochFeshbach`](@ref) and [`HoriDeprit`](@ref) return the same retained coefficients. See
[Bloch/Feshbach projection](@ref bloch-feshbach-theory) and
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real g::Real;

julia> H = harmonics(a' * a + g * cos(ω * t) * (a + a'), ω, t);

julia> bw_bf = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), 3)
FloquetExpansion{BlochFeshbach{BrillouinWigner}} of order 3

julia> bw_hd = floquet_expansion(H, HoriDeprit(BrillouinWigner()), 3);

julia> iszero(simplify(effective_generator(bw_bf) - effective_generator(bw_hd)))
true
```

See also [`DesCloizeaux`](@ref), [`Cayley`](@ref), [`VanVleck`](@ref), [`BlochFeshbach`](@ref).
"""
struct BrillouinWigner <: Gauge end

"""
    DesCloizeaux()

Select the des Cloizeaux gauge ``\\langle \\sinh \\mathcal{K} \\rangle = 0``, the polar
Hermitianization of [`BrillouinWigner`](@ref) and its biorthogonal open-system generalization.

In terms of the Bloch wave operator ``\\Omega``, this selects
``S_{\\mathrm{bi}} = \\langle \\Omega^{-1} \\rangle^{-1}`` and
``\\mathcal{G}_{\\mathrm{dC}} = S_{\\mathrm{bi}}^{1/2} \\mathcal{B} S_{\\mathrm{bi}}^{-1/2}``
[DesCloizeaux1960, Kvaal2008, Bravyi2011, Sternheim1972](@cite). It preserves Hermiticity
(closed) and trace annihilation plus Hermiticity preservation (open), matches
[`VanVleck`](@ref) through ``\\omega_d^{-2}``, and first splits at ``\\omega_d^{-3}``
(``\\omega_d^{-5}`` for monochromatic drives) with cubic coefficient ``+1/6``, breaking
linked-cluster additivity and (for open systems) GKSL form from that order onward. Both
[`BlochFeshbach`](@ref) and [`HoriDeprit`](@ref) return the same retained coefficients. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real g::Real;

julia> H = harmonics(a' * a + g * cos(ω * t) * (a + a'), ω, t);

julia> dc_bf = floquet_expansion(H, BlochFeshbach(DesCloizeaux()), 4)
FloquetExpansion{BlochFeshbach{DesCloizeaux}} of order 4

julia> dc_hd = floquet_expansion(H, HoriDeprit(DesCloizeaux()), 4);

julia> iszero(simplify(effective_generator(dc_bf) - effective_generator(dc_hd)))
true
```

See also [`Cayley`](@ref), [`BrillouinWigner`](@ref), [`VanVleck`](@ref).
"""
struct DesCloizeaux <: Gauge end

"""
    Cayley()

Select the Cayley gauge ``\\langle 2 \\tanh(\\mathcal{K}/2) \\rangle = 0``, defining a rational
Cayley-transform micromotion ``\\mathcal{M} = (1 + \\mathcal{C}/2)(1 - \\mathcal{C}/2)^{-1}``
with ``\\langle \\mathcal{C} \\rangle = 0``.

Because ``2\\tanh(x/2)`` is real and odd, `Cayley()` preserves Hermiticity (closed) and trace
annihilation plus Hermiticity preservation (open), matches [`VanVleck`](@ref) through
``\\omega_d^{-2}``, and first splits at ``\\omega_d^{-3}`` (``\\omega_d^{-5}`` for
monochromatic drives) with cubic coefficient ``-1/12`` [Iserles2000, Iserles2001](@cite). Like
[`DesCloizeaux`](@ref), it breaks linked-cluster additivity and (for open systems) GKSL form
from that order onward. Both [`BlochFeshbach`](@ref) and [`HoriDeprit`](@ref) return the same
retained coefficients. See [Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real g::Real;

julia> H = harmonics(a' * a + g * cos(ω * t) * (a + a'), ω, t);

julia> cy_bf = floquet_expansion(H, BlochFeshbach(Cayley()), 4)
FloquetExpansion{BlochFeshbach{Cayley}} of order 4

julia> cy_hd = floquet_expansion(H, HoriDeprit(Cayley()), 4);

julia> iszero(simplify(effective_generator(cy_bf) - effective_generator(cy_hd)))
true
```

See also [`DesCloizeaux`](@ref), [`VanVleck`](@ref), [`BrillouinWigner`](@ref).
"""
struct Cayley <: Gauge end

"""
    ObservableGauge(observable) <: Gauge

Select the observable-aligned (generalized Rahav) gauge for a nonzero, non-scalar Hermitian
`observable`.

Applying a static similarity order by order from [`VanVleck`](@ref) enforces exact
``\\langle \\mathcal{D}(O) \\rangle = O`` on canonical `PhaseSpace` coordinates ``x`` or ``p``
[Grozdanov1988, Rahav2003](@cite), minimal-distortion eigenbasis alignment
``[O, \\langle \\mathcal{D}(O) \\rangle] = 0`` for bounded or discrete closed observables
(involutory operators and semisimple gradings) while keeping ``H_{\\mathrm{eff}}`` Hermitian,
and exact Heisenberg alignment ``\\langle \\mathcal{D}^\\dagger(O) \\rangle = O`` via a
non-unitary TP/HP similarity on single-site open systems (which can leave the GKSL cone). Both
[`HoriDeprit`](@ref) and [`BlochFeshbach`](@ref) return the same retained coefficients. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = PauliSpace(:q); σx = Pauli(h, :σ, 1); σz = Pauli(h, :σ, 3);

julia> @variables ω::Real t::Real;

julia> H = (1 // 2) * σz + (1 // 3) * σx + cos(ω * t) * (σx + σz);

julia> ex = floquet_expansion(H, ω, t, ObservableGauge(σz), 3);

julia> ex isa FloquetExpansion{<:HoriDeprit{<:ObservableGauge}}
true
```

See also [`VanVleck`](@ref), [`CompositeGauge`](@ref).
"""
struct ObservableGauge{Q<:SQA.QAdd} <: Gauge
  observable::Q
  function ObservableGauge(observable::SQA.QAdd)
    op = SQA.simplify(observable)
    iszero(op) &&
      throw(ArgumentError("ObservableGauge requires a nonzero Hermitian observable"))
    iszero(SQA.simplify(op - adjoint(op))) ||
      throw(ArgumentError("ObservableGauge requires a Hermitian observable"))
    length(op) == 1 &&
      isempty(first(op)[1].ops) &&
      throw(ArgumentError("ObservableGauge requires a non-scalar Hermitian observable"))
    return new{typeof(op)}(op)
  end
end

ObservableGauge(observable::OperatorExpression) = ObservableGauge(qadd(observable))

"""
    BirkhoffNormalForm() <: Gauge
    BirkhoffNormalForm(grading) <: Gauge

Select the Birkhoff–Gustavson normal-form gauge for a semisimple `grading` operator (defaulting
to the period-averaged Hamiltonian ``H_0``).

Starting from [`VanVleck`](@ref), a static similarity removes all non-resonant terms in
``\\operatorname{im}(\\operatorname{ad}_{\\text{grading}})`` cutoff-free, yielding
``[Q, H_{\\mathrm{eff}}] = 0`` (and ``[\\operatorname{ad}_{-iQ}, \\mathcal{L}_{\\mathrm{eff}}] = 0``
for open systems with purely coherent ``\\mathcal{L}_0``) [Gustavson1966, Murdock2003,
Venkatraman2022, Xiao2025](@cite). Supported gradings are linear combinations of bosonic number
operators, spin or Pauli axis operators, and diagonal `NLevelSpace` operators, including tensor
products; vanishing ``H_0`` denominators throw an `ArgumentError` [Shillito2022](@cite). See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:bnf); a = Destroy(h, :a); n = a' * a;

julia> @variables ω::Real t::Real;

julia> H = (1 // 2) * n + cos(ω * t) * (a + a') + cos(2 * ω * t) * (a * a + a' * a');

julia> ex = floquet_expansion(H, ω, t, BirkhoffNormalForm(n), 3);

julia> iszero(simplify(commutator(n, effective_generator(ex))))
true
```

See also [`BlockDiagonal`](@ref), [`CompositeGauge`](@ref), [`VanVleck`](@ref).
"""
struct BirkhoffNormalForm{G<:Union{Nothing,SQA.QAdd}} <: Gauge
  grading::G
  BirkhoffNormalForm(::Nothing) = new{Nothing}(nothing)
  function BirkhoffNormalForm(grading::SQA.QAdd)
    op = SQA.simplify(grading)
    iszero(op) && throw(
      ArgumentError("BirkhoffNormalForm requires a nonzero Hermitian grading operator")
    )
    iszero(SQA.simplify(op - adjoint(op))) ||
      throw(ArgumentError("BirkhoffNormalForm requires a Hermitian grading operator"))
    length(op) == 1 &&
      isempty(first(op)[1].ops) &&
      throw(ArgumentError("BirkhoffNormalForm requires a non-scalar grading operator"))
    return new{typeof(op)}(op)
  end
end

BirkhoffNormalForm() = BirkhoffNormalForm(nothing)
BirkhoffNormalForm(grading::SQA.QSym) = BirkhoffNormalForm(qadd(grading))

"""
    BlockDiagonal(projector) <: Gauge

Select the block-diagonalizing Floquet gauge for a nontrivial Hermitian projector `P`
(``P^2 = P``, ``P^\\dagger = P``).

For closed Hamiltonians with block-diagonal ``H_0`` and disjoint block spectra, it removes all
``P``–``Q`` couplings (``Q = I - P``) while preserving Hermiticity via Floquet
Schrieffer–Wolff decoupling [SchriefferWolff1966, Bravyi2011, Bukov2016, Wang2024Floquet,
ArayaDay2025](@cite). For finite-level open systems where ``P \\rho P`` is invariant under
``\\mathcal{L}_0`` and spectrally separated from its complement, it decouples the slow manifold
via exact Sylvester equations while preserving TP/HP through Floquet adiabatic elimination
[Kessler2012, Reiter2012, Macieszczak2016, Azouit2017](@cite); higher-order open adiabatic
elimination can leave the GKSL cone regardless of slow-manifold gauge [Tokieda2024](@cite).
See [Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = NLevelSpace(:blk, 3); E(i, j) = Transition(h, :E, i, j);

julia> P = E(1, 1) + E(2, 2); Q = one(P) - P;

julia> @variables ω::Real t::Real;

julia> H = E(1, 1) + 2 * E(2, 2) + 5 * E(3, 3) + cos(ω * t) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2));

julia> ex = floquet_expansion(H, ω, t, BlockDiagonal(P), 3);

julia> iszero(simplify(P * effective_generator(ex) * Q))
true
```

See also [`BirkhoffNormalForm`](@ref), [`CompositeGauge`](@ref), [`GKSLNormalForm`](@ref).
"""
struct BlockDiagonal{Q<:SQA.QAdd} <: Gauge
  projector::Q
  function BlockDiagonal(projector::SQA.QAdd)
    P = SQA.simplify(projector)
    iszero(P) &&
      throw(ArgumentError("BlockDiagonal requires a nontrivial Hermitian projector"))
    iszero(SQA.simplify(P - one(P))) &&
      throw(ArgumentError("BlockDiagonal requires a nontrivial Hermitian projector"))
    iszero(SQA.simplify(P - adjoint(P))) ||
      throw(ArgumentError("BlockDiagonal requires a Hermitian projector"))
    iszero(SQA.simplify(P * P - P)) ||
      throw(ArgumentError("BlockDiagonal requires an idempotent projector (P^2 = P)"))
    return new{typeof(P)}(P)
  end
end

BlockDiagonal(projector::OperatorExpression) = BlockDiagonal(qadd(projector))

"""
    CompositeGauge(outer::Gauge, inner::Gauge) <: Gauge

Compose two gauges by expanding in `inner` first and then applying the static similarity of
`outer` (total static factor ``W = W_{\\mathrm{outer}} W_{\\mathrm{inner}}``).

Supported outer gauges are static-similarity gauges such as [`ObservableGauge`](@ref),
[`BirkhoffNormalForm`](@ref), [`BlockDiagonal`](@ref), and nested `CompositeGauge` values.
Composition is non-commutative: `outer` holds strictly on the returned generator, while
`inner`'s condition survives when their defining operators commute. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = NLevelSpace(:comp, 3); E(i, j) = Transition(h, :E, i, j);

julia> P = E(1, 1) + E(2, 2); O = E(1, 1) - E(2, 2);

julia> @variables ω::Real t::Real;

julia> H = E(1, 1) + 2 * E(2, 2) + 5 * E(3, 3) + cos(ω * t) * (E(1, 3) + E(3, 1) + E(1, 2) + E(2, 1));

julia> ex = floquet_expansion(H, ω, t, CompositeGauge(ObservableGauge(O), BlockDiagonal(P)), 3);

julia> ex isa FloquetExpansion{<:HoriDeprit{<:CompositeGauge{<:ObservableGauge,<:BlockDiagonal}}}
true
```

See also [`BlockDiagonal`](@ref), [`BirkhoffNormalForm`](@ref), [`ObservableGauge`](@ref).
"""
struct CompositeGauge{O<:Gauge,I<:Gauge} <: Gauge
  outer::O
  inner::I
end

abstract type GaugeSeriesKind end
struct LieSeriesGauge <: GaugeSeriesKind end
struct AssociativeSeriesGauge <: GaugeSeriesKind end
struct StaticSimilarityGauge <: GaugeSeriesKind end
struct NonSeriesGauge <: GaugeSeriesKind end

abstract type GaugeFunctionKind end
struct LinearGaugeFunction <: GaugeFunctionKind end
struct NonlinearGaugeFunction <: GaugeFunctionKind end

gauge_series_kind(::Gauge) = NonSeriesGauge()
gauge_function_kind(::Gauge) = LinearGaugeFunction()
gauge_time_origin(::Gauge) = 0
gauge_harmonic_weight(::Gauge, m::Int) = m == 0 ? 1 // 1 : 0 // 1
gauge_f_coeff(::Gauge, p::Int) = p == 1 ? 1 // 1 : 0 // 1
gauge_g_coeff(::Gauge, p::Int) = (-1)^(p - 1) // p

gauge_series_kind(::VanVleck) = LieSeriesGauge()

gauge_series_kind(::FloquetMagnus) = LieSeriesGauge()
gauge_time_origin(gauge::FloquetMagnus) = gauge.t0
gauge_harmonic_weight(::FloquetMagnus, ::Int) = 1 // 1
gauge_g_coeff(::FloquetMagnus, p::Int) = p == 1 ? 1 // 1 : 0 // 1

gauge_series_kind(::BrillouinWigner) = AssociativeSeriesGauge()
gauge_function_kind(::BrillouinWigner) = NonlinearGaugeFunction()
gauge_f_coeff(::BrillouinWigner, p::Int) = 1 // factorial(p)
gauge_g_coeff(::BrillouinWigner, p::Int) = p == 1 ? 1 // 1 : 0 // 1

gauge_series_kind(::DesCloizeaux) = AssociativeSeriesGauge()
gauge_function_kind(::DesCloizeaux) = NonlinearGaugeFunction()
gauge_f_coeff(::DesCloizeaux, p::Int) = isodd(p) ? 1 // factorial(p) : 0 // 1
gauge_g_coeff(::DesCloizeaux, p::Int) = p == 1 ? 1 // 1 : (-1)^(p - 1) // 2

function cayley_f_coeff(p::Int)
  p == 1 && return 1 // 1
  iseven(p) && return 0 // 1
  coeffs = Vector{Rational{Int}}(undef, p)
  coeffs[1] = 1 // 1
  for m in 2:p
    if iseven(m)
      coeffs[m] = 0 // 1
    else
      acc = 1 // factorial(m)
      for k in 1:(m - 1)
        acc -= (1 // (2 * factorial(k))) * coeffs[m - k]
      end
      coeffs[m] = acc
    end
  end
  return coeffs[p]
end

gauge_series_kind(::Cayley) = AssociativeSeriesGauge()
gauge_function_kind(::Cayley) = NonlinearGaugeFunction()
gauge_f_coeff(::Cayley, p::Int) = cayley_f_coeff(p)
gauge_g_coeff(::Cayley, p::Int) = (-1 // 2)^(p - 1)

function gauge_series_kind(::Union{ObservableGauge,BirkhoffNormalForm,BlockDiagonal})
  return StaticSimilarityGauge()
end

"""
    GKSLNormalForm(; negative=(), assumptions=())

Select the GKSL normal-form gauge for Liouvillian expansions. It adds a static similarity to the
van Vleck micromotion, chosen order by order so that every truncation of the effective generator
is of GKSL form and therefore completely positive. The effective generator keeps the van Vleck
spectrum through the retained order, but its retained coefficients differ from those of
[`VanVleck`](@ref) wherever the static gauge is nonzero. Without dissipation the two coincide.

Pass `GKSLNormalForm()` inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref) to choose the
expansion algorithm, or pass it directly to [`floquet_expansion`](@ref) as shorthand for
`HoriDeprit(GKSLNormalForm())`. Both algorithms produce the same effective coefficients.

For a Liouvillian the result is read with [`effective_generator`](@ref), [`Lindbladian`](@ref),
[`hamiltonian`](@ref), [`channels`](@ref) and [`kossakowski`](@ref), as after
[`positive_completion`](@ref). For a
Hamiltonian it holds the van Vleck coefficients and no completed model, so `channels` and
`kossakowski` are not defined on it. The construction is described in
[GKSL normal form](@ref gksl-normal-form-theory).

# Symbolic parameters

Coefficients may be polynomials in at most eight symbolic parameters with exact rational
coefficients. The expansion is then computed exactly over the field of rational functions in
those parameters, and the channel rates are rational functions. A complex parameter `α` enters
as the two real parameters `real(α)` and `imag(α)`. The drive frequency may not appear in a
coefficient. Every parameter and the drive frequency are taken positive, except those listed in
`negative`, which are taken negative.

Additional strict linear homogeneous positivity assumptions may be passed through `assumptions`,
for example `assumptions=(κ - γ,)` to restrict to the simplicial cone where `κ > γ > 0`.
[`positivity_conditions`](@ref) lists the defining positive linear forms of the active sign cone
together with the drive frequency.

Every sign the construction decides must follow from the declared sign cone, so the result holds
throughout that region. A sign that does not, such as that of `κ - γ` without an assumption,
throws an `ArgumentError`. The result holds wherever every [`regularity_conditions`](@ref) entry
is nonzero: these are the irreducible denominators of the returned coefficients, and where they
are nonzero the GKSL form and the van Vleck spectrum extend from generic parameters by
continuity.

# Restrictions

- Supported subsystems are bosonic modes, position and momentum, `NLevelSpace` and `PauliSpace`
  levels, and spins of any size. Bosonic modes are not truncated.
- Every coefficient must be exact: a floating-point coefficient throws an `ArgumentError`, so
  write `4 // 5` rather than `0.8`. A symbolic coefficient must be a polynomial with integer
  powers of its parameters.
- `order` must be at least `1`.
- An order that admits no positive static gauge with the available gauge engines throws an
  `ArgumentError`; lower the requested order.
- [`positive_completion`](@ref) throws on the result, which is already of GKSL form.

# References

The truncation problem that this gauge removes is discussed in [Schnell2021](@cite) and
[Ikeda2021](@cite).

# Examples

A driven Kerr oscillator with loss. The drive induces a second channel at order four:

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real;

julia> H = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t);

julia> L = hamiltonian_action(H) + (4 // 5) * dissipator(a);

julia> x = floquet_expansion(L, ω, t, GKSLNormalForm(), 5);

julia> length(channels(x))
2

julia> channels(x)[2]
𝒟[a * a - 2 * a' * a] => (72//3125) / (ω^4)
```

The same model with symbolic parameters gives the rate of that channel exactly:

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real;

julia> H = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t);

julia> x = floquet_expansion(hamiltonian_action(H) + κ * dissipator(a), ω, t, GKSLNormalForm(), 5);

julia> channels(x)[2]
𝒟[a * a - 2 * a' * a] => (2(F^2)*κ*(χ^2)) / (ω^4)
```
"""
struct GKSLNormalForm{N<:Tuple{Vararg{Symbolics.Num}},C<:Tuple{Vararg{Symbolics.Num}}} <:
       Gauge
  negative::N
  assumptions::C
end

function GKSLNormalForm(; negative=(), assumptions=())
  return GKSLNormalForm(
    Tuple(Symbolics.Num(p) for p in negative), Tuple(Symbolics.Num(a) for a in assumptions)
  )
end

"""
    HoriDeprit(gauge::Gauge=VanVleck()) <: ExpansionAlgorithm

Select the Hori–Deprit Lie-transform algorithm, which solves for the micromotion generator order by
order through nested commutators of the drive harmonics in `gauge`.

`HoriDeprit()` defaults to [`VanVleck`](@ref), so `HoriDeprit()`, `HoriDeprit(VanVleck())`, and
passing `VanVleck()` directly to [`floquet_expansion`](@ref) all run the same expansion. The
construction is described in [High-frequency expansion](@ref high-frequency-expansion-theory).

See also [`BlochFeshbach`](@ref).
"""
struct HoriDeprit{G<:Gauge} <: ExpansionAlgorithm
  gauge::G
end

HoriDeprit() = HoriDeprit(VanVleck())

"""
    BlochFeshbach(gauge::Gauge=VanVleck()) <: ExpansionAlgorithm

Select the Bloch/Feshbach wave-operator algorithm. It solves Bloch's equation for the wave operator
order by order and normalizes the result to `gauge` (defaulting to [`VanVleck`](@ref)).

For the same generator, gauge, and `order`, the retained [`effective_component`](@ref) and
[`micromotion`](@ref) coefficients equal those of [`HoriDeprit`](@ref). The construction is
described in [Bloch/Feshbach projection](@ref bloch-feshbach-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real Δ::Real g::Real;

julia> H = harmonics(Δ * (a' * a) + g * cos(ω * t) * (a' * a' + a * a), ω, t);

julia> bf = floquet_expansion(H, BlochFeshbach(), 3);

julia> hd = floquet_expansion(H, HoriDeprit(), 3);

julia> iszero(simplify(effective_generator(bf) - effective_generator(hd)))
true
```
"""
struct BlochFeshbach{G<:Gauge} <: ExpansionAlgorithm
  gauge::G
end

BlochFeshbach() = BlochFeshbach(VanVleck())

with_gauge(::HoriDeprit, gauge::Gauge) = HoriDeprit(gauge)
with_gauge(::BlochFeshbach, gauge::Gauge) = BlochFeshbach(gauge)

function apply_gauge_functional(G::PeriodicGenerator{T}, gauge::Gauge) where {T}
  t0 = gauge_time_origin(gauge)
  total = zero(T)
  for (harmonic, component) in G.components
    weight = gauge_harmonic_weight(gauge, harmonic)
    iszero(weight) && continue
    total = total + (weight * harmonic_phase(G.wd, harmonic, t0)) * component
  end
  return total
end

"""
    antiderivative(X::PeriodicGenerator, gauge::Gauge) -> PeriodicGenerator

Integrate `X` with respect to dimensionless drive time, with `gauge` fixing the free
integration constant:

```math
(\\partial_t^{-1} X)_l = \\frac{i}{l} X_l \\quad (l \\neq 0)
```

`X` must have vanishing time average; pass `X - time_average(X)` if that is not already
true.

# Notes

Weights remain exact rationals, so an `OverflowError` from `Rational{Int}` is possible at
high order rather than a silent loss of precision.

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real;

julia> X = harmonics(a * expim(2ω * t), ω, t);

julia> derivative(antiderivative(X, VanVleck())) == X
true
```
"""
function antiderivative(G::PeriodicGenerator{T}, ::VanVleck) where {T}
  haskey(G.components, 0) && throw(ArgumentError("antiderivative requires zero average"))
  return periodic_generator(
    Dict{Int,T}(
      harmonic => (im // harmonic) * component for (harmonic, component) in G.components
    ),
    G.wd,
  )
end

function antiderivative(G::PeriodicGenerator{T}, gauge::Gauge) where {T}
  return antiderivative_impl(gauge_function_kind(gauge), G, gauge)
end

function antiderivative_impl(
  ::LinearGaugeFunction, G::PeriodicGenerator{T}, gauge::Gauge
) where {T}
  oscillatory = antiderivative(G, VanVleck())
  constant = apply_gauge_functional(oscillatory, gauge)
  return iszero(constant) ? oscillatory : oscillatory - constant
end

function antiderivative_impl(::NonlinearGaugeFunction, ::PeriodicGenerator, gauge::Gauge)
  return throw(
    ArgumentError(
      "$(typeof(gauge)) fixes its integration constant nonlinearly across orders rather than through a single-order antiderivative",
    ),
  )
end
