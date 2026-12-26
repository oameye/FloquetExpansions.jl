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

Select the van Vleck gauge, ``\\langle \\mathcal{K} \\rangle = 0``. This gives the micromotion
generator zero period average and makes the effective generator independent of the drive's
initial phase. The condition fixes every retained effective and micromotion coefficient uniquely.

`VanVleck()` is the default gauge of [`HoriDeprit`](@ref) and [`BlochFeshbach`](@ref). Passing
`VanVleck()` directly to [`floquet_expansion`](@ref) is shorthand for `HoriDeprit(VanVleck())`.

# References

The van Vleck construction follows [VanVleck1929](@cite), and its Floquet-space formulation
follows [Rahav2003](@cite), [Eckardt2015](@cite), and [Bukov2015](@cite).
"""
struct VanVleck <: Gauge end

"""
    FloquetMagnus(t0=0)

Select the Floquet–Magnus gauge anchored at initial time `t0`, fixing the micromotion
generator by ``\\mathcal{K}(t_0) = 0``. The effective generator is the stroboscopic generator
of the one-period evolution starting at `t0`, related to [`VanVleck`](@ref) by the static
similarity ``\\mathcal{G}_{\\mathrm{FM}}(t_0) = e^{\\mathcal{K}_{\\mathrm{VV}}(t_0)}
\\mathcal{G}_{\\mathrm{VV}} e^{-\\mathcal{K}_{\\mathrm{VV}}(t_0)}``.

Unlike [`VanVleck`](@ref), the retained effective-generator coefficients generally depend on
`t0` (and therefore on the initial phase of the drive) from order ``\\omega_d^{-1}`` onward.
`t0` may be a real number or a symbolic `Symbolics.Num` expression, and defaults to `0`.

Pass `FloquetMagnus(t0)` inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref) to choose the
expansion algorithm, or pass it directly to [`floquet_expansion`](@ref) as shorthand for
`HoriDeprit(FloquetMagnus(t0))`. Both algorithms produce the same retained coefficients.

# References

The Floquet–Magnus expansion follows [Casas2001](@cite), [Blanes2009](@cite),
[Bukov2015](@cite), and [Mikami2016Brillouin](@cite).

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
"""
struct FloquetMagnus{T<:Union{Real,Symbolics.Num}} <: Gauge
  t0::T
end

FloquetMagnus() = FloquetMagnus(0)

"""
    BrillouinWigner()

Select the energy-independent Brillouin–Wigner (Bloch) gauge, defined by Bloch's intermediate
normalization ``\\langle \\Omega \\rangle = 1`` for the wave operator
``\\Omega(t) = e^{\\mathcal{K}(t)}``, equivalently ``\\langle e^{\\mathcal{K}} \\rangle = 1``.

The effective generator is the Bloch effective generator ``\\mathcal{B}`` and the micromotion
generator is ``\\mathcal{K}_{\\mathrm{BW}} = \\log \\Omega``. Both are independent of the
drive's initial phase and share the quasienergy spectrum of [`VanVleck`](@ref) through the
similarity ``\\mathcal{B} = N \\mathcal{G}_{\\mathrm{VV}} N^{-1}`` with
``N = \\langle e^{\\mathcal{K}_{\\mathrm{VV}}} \\rangle``.

Pass `BrillouinWigner()` inside [`BlochFeshbach`](@ref) or [`HoriDeprit`](@ref), or directly
to [`floquet_expansion`](@ref) as shorthand for `HoriDeprit(BrillouinWigner())`. Both
algorithms return the same retained coefficients. The construction is described in
[Bloch/Feshbach projection](@ref bloch-feshbach-theory).

# Caveats

- Because ``\\mathcal{B}`` and ``\\log \\Omega`` are associative series rather than Lie series,
  they do not preserve linked-cluster additivity.
- For a Hamiltonian, the effective Hamiltonian ``H_{\\mathrm{BW}} = i\\mathcal{B}`` is
  generally non-Hermitian starting at order ``\\omega_d^{-2}`` (it is ``S``-pseudo-Hermitian
  with metric ``S = \\langle \\Omega^\\dagger \\Omega \\rangle``).
- For a Liouvillian, ``\\mathcal{L}_{\\mathrm{BW}}`` is trace-annihilating and
  Hermiticity-preserving at every order, and its zero eigenmode is directly the period-averaged
  steady state, but it generally breaks GKSL form from order ``\\omega_d^{-2}`` even for a
  purely unitary drive and differs from `hamiltonian_action(H_BW)`.

# References

The wave-operator formulation follows [Bloch1958](@cite) and its Floquet high-frequency
expansion follows [Mikami2016Brillouin](@cite).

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
"""
struct BrillouinWigner <: Gauge end

"""
    DesCloizeaux()

Select the des Cloizeaux gauge, defined by ``\\langle \\sinh \\mathcal{K} \\rangle = 0``,
equivalently ``\\langle e^{\\mathcal{K}} \\rangle = \\langle e^{-\\mathcal{K}} \\rangle``.
In terms of the Bloch wave operator ``\\Omega``, this selects the static factor
``N = \\langle \\Omega^{-1} \\rangle^{1/2}``, giving micromotion
``e^{\\mathcal{K}_{\\mathrm{dC}}} = \\Omega S_{\\mathrm{bi}}^{-1/2}`` and effective generator
``\\mathcal{G}_{\\mathrm{dC}} = S_{\\mathrm{bi}}^{1/2} \\mathcal{B} S_{\\mathrm{bi}}^{-1/2}``
with ``S_{\\mathrm{bi}} = \\langle \\Omega^{-1} \\rangle^{-1}``.

For a Hamiltonian, ``S_{\\mathrm{bi}} = \\langle \\Omega^\\dagger \\Omega \\rangle`` is the
overlap metric of the projected Floquet states, so `DesCloizeaux()` is des Cloizeaux's
Hermitianization of [`BrillouinWigner`](@ref) (the polar orthonormalization that minimizes the
chordal micromotion distance ``\\langle \\| e^{-i K(t)} - I \\|_{\\mathrm{HS}}^2 \\rangle``).
For a Liouvillian, it is the trace-annihilating, Hermiticity-preserving biorthogonal
generalization.

`DesCloizeaux()` agrees identically with [`VanVleck`](@ref) through order ``\\omega_d^{-2}``
and first differs at order ``\\omega_d^{-3}`` by
``\\frac{1}{6}[\\langle (\\mathcal{K}_{\\mathrm{VV}}^{(1)})^3 \\rangle, \\mathcal{G}_0]``
(or order ``\\omega_d^{-5}`` for purely monochromatic drives). Pass `DesCloizeaux()` inside
[`BlochFeshbach`](@ref) or [`HoriDeprit`](@ref), or directly to [`floquet_expansion`](@ref)
as shorthand for `HoriDeprit(DesCloizeaux())`. Both algorithms return the same retained
coefficients.

# Caveats

- Because ``\\sinh \\mathcal{K}`` is nonlinear, `DesCloizeaux()` is an associative series
  rather than a Lie series and breaks linked-cluster additivity starting at order
  ``\\omega_d^{-3}``.
- For a Liouvillian, it preserves trace annihilation and Hermiticity preservation at every
  order, but can break GKSL form from order ``\\omega_d^{-3}`` onward even for a purely
  unitary drive.

# References

The Hermitianized wave-operator construction follows [DesCloizeaux1960](@cite),
[Kvaal2008](@cite), and [Bravyi2011](@cite). See also
[Bloch/Feshbach projection](@ref bloch-feshbach-theory).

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
"""
struct DesCloizeaux <: Gauge end

"""
    Cayley()

Select the Cayley gauge, defined by ``\\langle 2 \\tanh(\\mathcal{K}/2) \\rangle = 0``.
Writing ``\\mathcal{C}(t) = 2 \\tanh(\\mathcal{K}(t)/2) = 2(\\mathcal{M}(t) - 1)(\\mathcal{M}(t) + 1)^{-1}``,
the micromotion map is the Cayley transform
``\\mathcal{M}(t) = (1 + \\mathcal{C}(t)/2)(1 - \\mathcal{C}(t)/2)^{-1}`` with zero period
average ``\\langle \\mathcal{C} \\rangle = 0``.

Because ``2 \\tanh(x/2)`` is real and odd, `Cayley()` preserves Hermiticity for Hamiltonians
and trace annihilation plus Hermiticity preservation for Liouvillians at every order. It
agrees identically with [`VanVleck`](@ref) through order ``\\omega_d^{-2}`` and first differs
at order ``\\omega_d^{-3}`` by
``-\\frac{1}{12}[\\langle (\\mathcal{K}_{\\mathrm{VV}}^{(1)})^3 \\rangle, \\mathcal{G}_0]``
(or order ``\\omega_d^{-5}`` for purely monochromatic drives).

Pass `Cayley()` inside [`BlochFeshbach`](@ref) or [`HoriDeprit`](@ref), or directly to
[`floquet_expansion`](@ref) as shorthand for `HoriDeprit(Cayley())`. Both algorithms return
the same retained coefficients.

# Caveats

- Because ``2 \\tanh(\\mathcal{K}/2)`` is nonlinear, `Cayley()` is an associative series
  rather than a Lie series and breaks linked-cluster additivity starting at order
  ``\\omega_d^{-3}``.
- For a Liouvillian, it preserves trace annihilation and Hermiticity preservation at every
  order, but can break GKSL form from order ``\\omega_d^{-3}`` onward even for a purely
  unitary drive.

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
"""
struct Cayley <: Gauge end

"""
    ObservableGauge(observable) <: Gauge

Select the observable-aligned Floquet gauge (generalized Rahav gauge) for a Hermitian
`observable`. Starting from the [`VanVleck`](@ref) expansion, it applies a static similarity
``\\mathcal{W} = e^{\\mathcal{S}}`` chosen order by order to eliminate the
``\\operatorname{im}(\\operatorname{ad}_O)`` component of the time-averaged dressed observable
``\\langle \\mathcal{D}(O) \\rangle - O`` in closed systems, or the full Heisenberg-picture
defect ``\\langle \\mathcal{D}^\\dagger(O) \\rangle - O`` in open systems.

- For bounded or discrete closed-system observables (involutory operators such as Pauli
  matrices, diagonal `NLevelSpace` operators, `SpinSpace` axis operators, `FockSpace` number
  operators, and tensor-product combinations), the gauge enforces
  ``[O, \\langle \\mathcal{D}(O) \\rangle] = 0`` cutoff-free to every retained order, removing
  all eigenbasis tilt while keeping ``H_{\\mathrm{eff}}`` Hermitian.
- For canonical `PhaseSpace` coordinates ``x`` or ``p``, ``\\operatorname{ad}_O`` is
  surjective on polynomials, so the same principle enforces the exact Rahav condition
  ``\\langle \\mathcal{D}(O) \\rangle = O`` to every retained order.
- For open systems (`SuperOperator` or `Lindbladian`), a trace-preserving,
  Hermiticity-preserving static superoperator ``\\mathcal{S}`` lifts finite-dimensional
  shrinkage and enforces ``\\langle \\mathcal{D}^\\dagger(O) \\rangle = O`` directly on single-site
  `PauliSpace`, `NLevelSpace`, `FockSpace` number, and `PhaseSpace` quadrature observables.

Pass `ObservableGauge(O)` inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref), or directly
to [`floquet_expansion`](@ref) as shorthand for `HoriDeprit(ObservableGauge(O))`. See
[Floquet gauges](@ref floquet-gauges-theory).

# References

The canonical-coordinate formulation is introduced in [Rahav2003](@cite).

# Examples

```jldoctest
julia> h = PauliSpace(:q); σx = Pauli(h, :σ, 1); σz = Pauli(h, :σ, 3);

julia> @variables ω::Real t::Real;

julia> H = (1 // 2) * σz + (1 // 3) * σx + cos(ω * t) * (σx + σz);

julia> ex = floquet_expansion(H, ω, t, ObservableGauge(σz), 3);

julia> ex isa FloquetExpansion{HoriDeprit{ObservableGauge}}
true
```
"""
struct ObservableGauge <: Gauge
  observable::SQA.QAdd
  function ObservableGauge(observable::SQA.QAdd)
    op = SQA.simplify(observable)
    iszero(op) &&
      throw(ArgumentError("ObservableGauge requires a nonzero Hermitian observable"))
    iszero(SQA.simplify(op - adjoint(op))) ||
      throw(ArgumentError("ObservableGauge requires a Hermitian observable"))
    length(op) == 1 &&
      isempty(first(op)[1].ops) &&
      throw(ArgumentError("ObservableGauge requires a non-scalar Hermitian observable"))
    return new(op)
  end
end

ObservableGauge(observable::OperatorExpression) = ObservableGauge(qadd(observable))

"""
    BirkhoffNormalForm() <: Gauge
    BirkhoffNormalForm(grading) <: Gauge

Select the Birkhoff–Gustavson normal-form gauge for a semisimple grading operator `grading`
(defaulting to the unperturbed period-averaged Hamiltonian ``H_0``). Starting from the
[`VanVleck`](@ref) expansion, it applies a static similarity order by order to eliminate all
non-resonant terms in ``\\operatorname{im}(\\operatorname{ad}_{\\text{grading}})``, yielding an
effective generator that commutes with `grading` to every retained order.

Supported gradings are linear combinations of bosonic number operators (`FockSpace`), axis
operators (`SpinSpace`, `PauliSpace`), and diagonal `NLevelSpace` operators, including tensor
products. Resonant terms with vanishing ``H_0`` eigenvalue throw an `ArgumentError`.

Pass `BirkhoffNormalForm(...)` inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref), or
directly to [`floquet_expansion`](@ref) as shorthand for
`HoriDeprit(BirkhoffNormalForm(...))`. See [Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = FockSpace(:bnf); a = Destroy(h, :a); n = a' * a;

julia> @variables ω::Real t::Real;

julia> H = (1 // 2) * n + cos(ω * t) * (a + a') + cos(2 * ω * t) * (a * a + a' * a');

julia> ex = floquet_expansion(H, ω, t, BirkhoffNormalForm(n), 3);

julia> iszero(simplify(commutator(n, effective_generator(ex))))
true
```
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
    return new{SQA.QAdd}(op)
  end
end

BirkhoffNormalForm() = BirkhoffNormalForm(nothing)
BirkhoffNormalForm(grading::SQA.QSym) = BirkhoffNormalForm(qadd(grading))

"""
    BlockDiagonal(projector) <: Gauge

Select the block-diagonalizing static Floquet gauge for a nontrivial Hermitian projector `P`
(``P^2 = P``, ``P^\\dagger = P``).

- For closed Hamiltonian drives with block-diagonal ``H_0`` and spectrally separated blocks
  ``P H_0 P`` and ``Q H_0 Q`` (``Q = I - P``), it eliminates all ``P``–``Q`` couplings in the
  effective Hamiltonian to every retained order (Floquet Schrieffer–Wolff block
  diagonalization).
- For open Lindblad / `SuperOperator` drives on finite-level spaces where ``P \\rho P`` is
  invariant under ``\\mathcal{L}_0`` and spectrally separated from its fast complement
  (such as spontaneous decay from ``Q`` into ``P``), it eliminates slow–fast couplings via the
  exact Sylvester equation while preserving trace annihilation and Hermiticity (Floquet
  adiabatic elimination).

Pass `BlockDiagonal(P)` inside [`HoriDeprit`](@ref) or [`BlochFeshbach`](@ref), or directly to
[`floquet_expansion`](@ref) as shorthand for `HoriDeprit(BlockDiagonal(P))`. See
[Floquet gauges](@ref floquet-gauges-theory).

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
"""
struct BlockDiagonal <: Gauge
  projector::SQA.QAdd
  function BlockDiagonal(projector::SQA.QAdd)
    P = SQA.simplify(projector)
    iszero(P) &&
      throw(ArgumentError("BlockDiagonal requires a nontrivial Hermitian projector"))
    iszero(SQA.simplify(P - one(SQA.QAdd))) &&
      throw(ArgumentError("BlockDiagonal requires a nontrivial Hermitian projector"))
    iszero(SQA.simplify(P - adjoint(P))) ||
      throw(ArgumentError("BlockDiagonal requires a Hermitian projector"))
    iszero(SQA.simplify(P * P - P)) ||
      throw(ArgumentError("BlockDiagonal requires an idempotent projector (P^2 = P)"))
    return new(P)
  end
end

BlockDiagonal(projector::OperatorExpression) = BlockDiagonal(qadd(projector))

"""
    CompositeGauge(outer::Gauge, inner::Gauge) <: Gauge

Compose two gauges by computing the expansion in `inner` first and then applying the static
transformation of `outer` (total static factor ``W = W_{\\mathrm{outer}} W_{\\mathrm{inner}}``).

Supported outer gauges are static-similarity gauges such as [`ObservableGauge`](@ref),
[`BirkhoffNormalForm`](@ref), [`BlockDiagonal`](@ref), and nested `CompositeGauge` values. See
[Floquet gauges](@ref floquet-gauges-theory).

# Examples

```jldoctest
julia> h = NLevelSpace(:comp, 3); E(i, j) = Transition(h, :E, i, j);

julia> P = E(1, 1) + E(2, 2); O = E(1, 1) - E(2, 2);

julia> @variables ω::Real t::Real;

julia> H = E(1, 1) + 2 * E(2, 2) + 5 * E(3, 3) + cos(ω * t) * (E(1, 3) + E(3, 1) + E(1, 2) + E(2, 1));

julia> ex = floquet_expansion(H, ω, t, CompositeGauge(ObservableGauge(O), BlockDiagonal(P)), 3);

julia> ex isa FloquetExpansion{HoriDeprit{CompositeGauge{ObservableGauge,BlockDiagonal}}}
true
```
"""
struct CompositeGauge{O<:Gauge,I<:Gauge} <: Gauge
  outer::O
  inner::I
end

abstract type GaugeSeriesKind end
struct LieSeriesGauge <: GaugeSeriesKind end
struct AssociativeSeriesGauge <: GaugeSeriesKind end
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
