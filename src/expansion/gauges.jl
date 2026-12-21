"""
    Gauge

Supertype of gauges that fix the free integration constant in [`antiderivative`](@ref).
"""
abstract type Gauge end

"""
    ExpansionAlgorithm

Abstract selector for the algorithm that computes a Floquet expansion within a [`Gauge`](@ref).

The gauge fixes which effective generator and micromotion [`floquet_expansion`](@ref) returns;
the algorithm fixes only how they are computed, so algorithms for the same gauge return the same
retained coefficients. They do differ in cost. Pass one through the gauge constructor, as in
`VanVleck(; algorithm=BlochFeshbach())`. The implemented algorithms are [`HoriDeprit`](@ref) and
[`BlochFeshbach`](@ref).
"""
abstract type ExpansionAlgorithm end

"""
    HoriDeprit <: ExpansionAlgorithm

Select the Hori–Deprit Lie-transform algorithm, which solves for the micromotion generator order by
order through nested commutators of the drive harmonics.

`HoriDeprit()` is the default algorithm of [`VanVleck`](@ref), so `VanVleck()` and
`VanVleck(; algorithm=HoriDeprit())` select the same gauge. The construction is described in
[High-frequency expansion](@ref high-frequency-expansion-theory).

See also [`BlochFeshbach`](@ref).
"""
struct HoriDeprit <: ExpansionAlgorithm end

"""
    BlochFeshbach <: ExpansionAlgorithm

Select the Bloch/Feshbach wave-operator algorithm. It solves Bloch's equation for the wave operator
order by order and normalizes the result to the van Vleck micromotion and effective generator.

For the same generator and `order`, the retained [`effective_component`](@ref) and
[`micromotion`](@ref) coefficients equal those of [`HoriDeprit`](@ref). The construction is
described in [Bloch/Feshbach projection](@ref bloch-feshbach-theory).

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real Δ::Real g::Real;

julia> H = harmonics(Δ * (a' * a) + g * cos(ω * t) * (a' * a' + a * a), ω, t);

julia> bf = floquet_expansion(H, VanVleck(; algorithm=BlochFeshbach()), 3);

julia> hd = floquet_expansion(H, VanVleck(), 3);

julia> iszero(simplify(effective_generator(bf) - effective_generator(hd)))
true
```
"""
struct BlochFeshbach <: ExpansionAlgorithm end

"""
    VanVleck(; algorithm=HoriDeprit())

Select the van Vleck gauge, ``\\langle \\mathcal{K} \\rangle = 0``. This gives the micromotion
generator zero period average and makes the effective generator independent of the drive's
initial phase. The condition fixes every retained effective and micromotion coefficient uniquely.

`algorithm` selects the [`ExpansionAlgorithm`](@ref) that computes these coefficients without
changing them: [`HoriDeprit`](@ref), the default, or [`BlochFeshbach`](@ref).

# References

The van Vleck construction follows [VanVleck1929](@cite), and its Floquet-space formulation
follows [Rahav2003](@cite), [Eckardt2015](@cite), and [Bukov2015](@cite).
"""
struct VanVleck{A<:ExpansionAlgorithm} <: Gauge
  algorithm::A
end

VanVleck(; algorithm::ExpansionAlgorithm=HoriDeprit()) = VanVleck(algorithm)

"""
    NativeArithmetic

Abstract selector for the arithmetic backend used by [`GKSLNormalForm`](@ref).

The implemented backends are [`ExactArithmetic`](@ref) (the default) and
[`CertifiedFloat`](@ref).
"""
abstract type NativeArithmetic end

"""
    ExactArithmetic <: NativeArithmetic

Use exact rational (`Rational{Int128}` / `Rational{BigInt}`) or exact symbolic rational-function
arithmetic in [`GKSLNormalForm`](@ref). This is the default arithmetic backend.
"""
struct ExactArithmetic <: NativeArithmetic end

"""
    CertifiedFloat(; rtol=1e-10) <: NativeArithmetic

Opt-in floating-point Schur / Bartels–Stewart backend for finite-level (`NLevelSpace` /
`PauliSpace`) models in [`GKSLNormalForm`](@ref). It runs the expansion in `ComplexF64`
matrix arithmetic and certifies every retained order a posteriori against the Sylvester
commutator, GKSL reconstruction, and Kossakowski eigenvalue tolerances bounded by `rtol`.
"""
struct CertifiedFloat <: NativeArithmetic
  rtol::Float64
  function CertifiedFloat(rtol::Real)
    r = Float64(rtol)
    (isfinite(r) && r > 0.0) || throw(ArgumentError("rtol must be a finite positive real"))
    return new(r)
  end
end

CertifiedFloat(; rtol::Real=1.0e-10) = CertifiedFloat(rtol)

"""
    GKSLNormalForm(; algorithm=HoriDeprit(), negative=(), assumptions=(), catalyst=nothing, arithmetic=ExactArithmetic())

Select the GKSL normal-form gauge for Liouvillian expansions. It adds a static similarity to the
van Vleck micromotion, chosen order by order so that every truncation of the effective generator
is of GKSL form and therefore completely positive. The effective generator keeps the van Vleck
spectrum through the retained order, but its retained coefficients differ from those of
[`VanVleck`](@ref) wherever the static gauge is nonzero. Without dissipation the two coincide.

`algorithm` selects the [`ExpansionAlgorithm`](@ref) that computes these coefficients without
changing them: [`HoriDeprit`](@ref), the default, or [`BlochFeshbach`](@ref).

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
`negative`, which are taken negative; [`positivity_conditions`](@ref) lists these signs.

Every sign the construction decides must follow from these signs and any linear inequalities
declared in `assumptions` (for example `assumptions=(κ_down - κ_up, Δ - χ)`), so the result
holds throughout the declared simplicial cone. A sign that does not, such as that of `κ - γ`
without an assumption, throws an `ArgumentError`. The result holds wherever every
[`regularity_conditions`](@ref) entry is nonzero: these are the irreducible denominators of the
returned coefficients, and where they are nonzero the GKSL form and the van Vleck spectrum extend
from generic parameters by continuity.

`arithmetic` selects the [`NativeArithmetic`](@ref) backend: [`ExactArithmetic`](@ref) (the
default) or [`CertifiedFloat`](@ref) for opt-in certified `ComplexF64` Schur expansions of
finite-level numeric models. Every `GKSLNormalForm` expansion attaches a [`GKSLCertificate`](@ref)
readable with [`certificate`](@ref) and a certified CP threshold readable with
[`certified_cp_threshold`](@ref).

# Restrictions

- Supported subsystems are bosonic modes, position and momentum, `NLevelSpace` and `PauliSpace`
  levels, and spins of any size. Bosonic modes are not truncated.
- Operators on one Hilbert space must share one name; `Position(h, :x)` and `Momentum(h, :p)`
  together throw an `ArgumentError`.
- Every coefficient must be exact: a floating-point coefficient throws an `ArgumentError`, so
  write `4 // 5` rather than `0.8`. A symbolic coefficient must be a polynomial with integer
  powers of its parameters.
- `order` must be at least `1`.
- An order with no static gauge of polynomial degree at most three is solved at the last
  retained order by a formal terminal isospectral gauge whenever the averaged generator is
  a globally non-resonant single-mode bosonic ladder with positive one-photon loss (and
  optional multi-photon or thermal loss), a factorized multi-mode bosonic ladder, or a
  dispersive cavity-qubit ladder. In that case the effective generator, channels, and
  spectrum through `order - 1` remain exact and of GKSL form, while `micromotion` is
  available only for orders `1:(order - 2)` because the terminal static gauge has no finite
  polynomial representation. Passing a positive rational `catalyst` (for example
  `catalyst=1 // 100`) instead injects an active-catalyzed birth direction at order
  `n - 2` and uses active-anchored higher-degree polynomial gauges to stay polynomial
  (preserving `micromotion` and continuing past the first non-polynomial order) at the cost
  of a gauge-dependent channel rate proportional to `catalyst`. Any other obstruction
  throws an `ArgumentError`; lower the requested order.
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
struct GKSLNormalForm{
  A<:ExpansionAlgorithm,
  N<:Tuple{Vararg{Symbolics.Num}},
  S<:Tuple{Vararg{Any}},
  C<:Union{Nothing,Rational{BigInt}},
  M<:NativeArithmetic,
} <: Gauge
  algorithm::A
  negative::N
  assumptions::S
  catalyst::C
  arithmetic::M
end

function GKSLNormalForm(
  algorithm::A, negative::N
) where {A<:ExpansionAlgorithm,N<:Tuple{Vararg{Symbolics.Num}}}
  return GKSLNormalForm(algorithm, negative, (), nothing, ExactArithmetic())
end

function GKSLNormalForm(
  algorithm::A, negative::N, catalyst::C
) where {
  A<:ExpansionAlgorithm,N<:Tuple{Vararg{Symbolics.Num}},C<:Union{Nothing,Rational{BigInt}}
}
  return GKSLNormalForm(algorithm, negative, (), catalyst, ExactArithmetic())
end

function GKSLNormalForm(;
  algorithm::ExpansionAlgorithm=HoriDeprit(),
  negative=(),
  assumptions=(),
  catalyst::Union{Nothing,Rational}=nothing,
  arithmetic::NativeArithmetic=ExactArithmetic(),
)
  cat = if isnothing(catalyst)
    nothing
  else
    catalyst > 0 || throw(ArgumentError("catalyst must be a strictly positive rational"))
    Rational{BigInt}(catalyst)
  end
  return GKSLNormalForm(
    algorithm,
    Tuple(Symbolics.Num(p) for p in negative),
    Tuple(assumptions),
    cat,
    arithmetic,
  )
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
