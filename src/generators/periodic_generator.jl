const OperatorExpression = Union{SQA.QSym,SQA.QAdd}
const BuiltinQAdd = SQA.QAdd{SQA.BuiltinAlgebras}
const BuiltinSuperOperator = SQA.SuperOperator{SQA.BuiltinAlgebras}

algebra_type(::Type{SQA.QAdd{A}}) where {A} = A
algebra_type(::Type{SQA.SuperOperator{A}}) where {A} = A
algebra_type(::Type{SQA.JumpBasis{A}}) where {A} = A
algebra_type(::Type{SQA.Lindbladian{SQA.QAdd{A}}}) where {A} = A
algebra_type(x) = algebra_type(typeof(x))

function validate_component_type(::Type{T}) where {T}
  isconcretetype(T) ||
    throw(ArgumentError("generator components must have a concrete element type"))
  return nothing
end

qadd(x::SQA.QAdd) = x
qadd(x::SQA.QSym) = 1 * x
function qadd(x::SQA.QExpr)
  return throw(
    ArgumentError(
      "a periodic generator needs polynomial operator components, found the operator " *
      "function $x",
    ),
  )
end

"""
    PeriodicGenerator(components::AbstractDict{Int,T}, ωd)

Represent a periodic generator by its Fourier harmonics, with drive frequency `ωd`,

```math
G(t) = \\sum_l G_l \\, e^{-i l \\omega_d t}.
```

Index `l` selects a harmonic. A missing harmonic and a zero harmonic are the same thing:
both are absent from the stored components, so `G[l]` returns zero for any `l` and `keys(G)`
lists only the nonzero ones. The frequency is part of `G`, so generators can only be
combined when they use the same Fourier basis.

# Arguments

- `components`: Map integer harmonic labels to their nonzero components.
- `ωd`: Symbolic angular frequency defining the Fourier basis.

The component type `T` determines the algebra used by addition, commutators,
differentiation, and simplification.

`G` is Hermitian exactly when `G[-l] == G[l]'` for every `l`, which is what `ishermitian`
checks for Hamiltonian components and what `adjoint` produces.

# Examples

```jldoctest
julia> using LinearAlgebra: ishermitian

julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real;

julia> G = harmonics(a * expim(ω * t) + a' * expim(-ω * t), ω, t)
PeriodicGenerator with harmonics -1:1
  l = -1  =>  a
  l = 1  =>  a'

julia> G[1]
a'

julia> ishermitian(G)
true
```

See also [`time_average`](@ref), [`derivative`](@ref), [`antiderivative`](@ref).
"""
struct PeriodicGenerator{T}
  components::Dict{Int,T}
  wd::Symbolics.Num

  function PeriodicGenerator{T}(components::Dict{Int,T}, wd::Symbolics.Num) where {T}
    validate_component_type(T)
    kept = Dict{Int,T}()
    sizehint!(kept, length(components))
    for (harmonic, component) in components
      iszero(component) || (kept[harmonic] = component)
    end
    return new{T}(kept, wd)
  end
end

@inline component_pairs(G::PeriodicGenerator) = pairs(G.components)

const PeriodicScalar = Union{Real,Complex,Symbolics.Num,SQA.CNum}

function periodic_generator(components::AbstractDict{Int,T}, wd::Symbolics.Num) where {T}
  return PeriodicGenerator{T}(Dict{Int,T}(components), wd)
end

function PeriodicGenerator(components::AbstractDict{Int,T}, wd::Symbolics.Num) where {T}
  return periodic_generator(components, wd)
end

function PeriodicGenerator(
  components::AbstractDict{Int,T}, wd::Symbolics.Num
) where {T<:SQA.QField}
  T === Union{} && return periodic_generator(components, wd)
  isconcretetype(T) && T <: SQA.QAdd && return periodic_generator(components, wd)
  isempty(components) && return periodic_generator(Dict{Int,BuiltinQAdd}(), wd)
  first_value = qadd(first(values(components)))
  normalized = Dict{Int,typeof(first_value)}()
  sizehint!(normalized, length(components))
  for (harmonic, component) in components
    normalized[harmonic] = qadd(component)
  end
  return periodic_generator(normalized, wd)
end

"""
    harmonics(H::QAdd, ω::Symbolics.Num, t::Symbolics.Num) -> PeriodicGenerator

Decompose a time-dependent operator into Fourier harmonics using the convention

```math
H(t) = \\sum_m H_m \\, e^{-i m ω t}
```

`ω` is the drive frequency and `t` the time variable, both symbolic. Trigonometric time
dependence is normalized to phases first. Thus `cos`, `sin`, and `expim` are all accepted,
as is a constant phase offset such as `cos(ω*t + φ)`. The decomposition is SecondQuantizedAlgebra's
exact `harmonics`, with the harmonic label negated to match the convention above. A phase that is
not a whole multiple of `ω*t` plus a time-independent offset throws an `ArgumentError`.

Calling the returned generator at `t`, as in `harmonics(H, ω, t)(t)`, reconstructs `H`.

# Examples

```jldoctest
julia> using LinearAlgebra: ishermitian

julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real;

julia> H = harmonics(cos(ω * t) * (a + a'), ω, t)
PeriodicGenerator with harmonics -1:1
  l = -1  =>  1//2 * a + 1//2 * a'
  l = 1  =>  1//2 * a + 1//2 * a'

julia> ishermitian(H)
true

julia> iszero(time_average(H))
true

julia> support(H)
-1:1
```

See also [`PeriodicGenerator`](@ref).
"""
function harmonics(H::SQA.QAdd{A}, w::Symbolics.Num, t::Symbolics.Num) where {A}
  return PeriodicGenerator(
    Dict{Int,SQA.QAdd{A}}(-n => Hn for (n, Hn) in ExactScalars.harmonics(H, w, t)), w
  )
end

harmonics(H::SQA.QSym, w::Symbolics.Num, t::Symbolics.Num) = harmonics(qadd(H), w, t)

function Base.getindex(G::PeriodicGenerator{T}, harmonic::Int) where {T}
  return get(G.components, harmonic, zero(T))
end
Base.keys(G::PeriodicGenerator) = keys(G.components)
Base.length(G::PeriodicGenerator) = length(G.components)
Base.iszero(G::PeriodicGenerator) = isempty(G.components)
Base.isempty(G::PeriodicGenerator) = isempty(G.components)

function Base.:(==)(L::PeriodicGenerator, R::PeriodicGenerator)
  return isequal(L.wd, R.wd) && (L.components == R.components) === true
end

function Base.isequal(L::PeriodicGenerator, R::PeriodicGenerator)
  return isequal(L.wd, R.wd) && isequal(L.components, R.components)
end

function Base.hash(G::PeriodicGenerator, h::UInt)
  return hash(:PeriodicGenerator, hash(G.wd, hash(G.components, h)))
end

"""
    support(G::PeriodicGenerator) -> UnitRange{Int}

Return the smallest range of harmonic indices containing every nonzero harmonic of `G`, or
`0:-1` if `G` is zero.
"""
function support(G::PeriodicGenerator)
  isempty(G) && return 0:-1
  harmonics = keys(G.components)
  return minimum(harmonics):maximum(harmonics)
end

function Base.show(io::IO, ::MIME"text/plain", G::PeriodicGenerator)
  if isempty(G)
    print(io, "PeriodicGenerator (zero)")
    return nothing
  end
  harmonics = sort!(collect(keys(G.components)))
  print(io, "PeriodicGenerator with harmonics ", first(harmonics), ":", last(harmonics))
  for harmonic in harmonics
    print(io, "\n  l = ", harmonic, "  =>  ", G.components[harmonic])
  end
  return nothing
end

Base.show(io::IO, G::PeriodicGenerator) = show(io, MIME"text/plain"(), G)

function check_frequency(L::PeriodicGenerator, R::PeriodicGenerator)
  isequal(L.wd, R.wd) ||
    throw(ArgumentError("periodic generators use different drive frequencies"))
  return nothing
end

function Base.:+(L::PeriodicGenerator{T}, R::PeriodicGenerator{T}) where {T}
  check_frequency(L, R)
  harmonics = Dict{Int,T}(L.components)
  for (harmonic, component) in R.components
    harmonics[harmonic] =
      haskey(harmonics, harmonic) ? harmonics[harmonic] + component : component
  end
  return periodic_generator(harmonics, L.wd)
end

Base.:-(L::PeriodicGenerator) = -1 * L
Base.:-(L::PeriodicGenerator{T}, R::PeriodicGenerator{T}) where {T} = L + (-R)

function Base.:+(L::PeriodicGenerator{T}, component::T) where {T}
  return L + PeriodicGenerator(Dict(0 => component), L.wd)
end
Base.:+(component::T, L::PeriodicGenerator{T}) where {T} = L + component
Base.:-(L::PeriodicGenerator{T}, component::T) where {T} = L + (-component)
function Base.:-(component::T, L::PeriodicGenerator{T}) where {T}
  return PeriodicGenerator(Dict(0 => component), L.wd) - L
end

function Base.zero(G::PeriodicGenerator{T}) where {T}
  return periodic_generator(Dict{Int,T}(), G.wd)
end

function Base.:*(coefficient::PeriodicScalar, L::PeriodicGenerator{T}) where {T}
  return periodic_generator(
    Dict{Int,T}(
      harmonic => coefficient * component for (harmonic, component) in L.components
    ),
    L.wd,
  )
end
Base.:*(L::PeriodicGenerator, coefficient::PeriodicScalar) = coefficient * L

"""
    commutator(K::PeriodicGenerator{T}, X::PeriodicGenerator{T}) where {T}

Compute the commutator of two periodic generators by harmonic convolution

```math
[K, X]_l = \\sum_p [K_p,\\, X_{l-p}]
```

The two generators must use the same drive frequency.

# Examples

```jldoctest
julia> h = FockSpace(:cavity); a = Destroy(h, :a);

julia> @variables ω::Real t::Real;

julia> K = harmonics(a * expim(-ω * t), ω, t); X = harmonics(a' * expim(-ω * t), ω, t);

julia> commutator(K, X)[2]
1
```
"""
function SQA.commutator(L::PeriodicGenerator{T}, R::PeriodicGenerator{T}) where {T}
  check_frequency(L, R)
  out = Dict{Int,T}()
  for (left_harmonic, left) in L.components, (right_harmonic, right) in R.components
    harmonic = left_harmonic + right_harmonic
    term = component_commutator(left, right)
    out[harmonic] = haskey(out, harmonic) ? out[harmonic] + term : term
  end
  return periodic_generator(out, L.wd)
end

function periodic_product(L::PeriodicGenerator{T}, R::PeriodicGenerator{T}) where {T}
  check_frequency(L, R)
  out = Dict{Int,T}()
  for (left_harmonic, left) in L.components, (right_harmonic, right) in R.components
    harmonic = left_harmonic + right_harmonic
    term = component_product(left, right)
    out[harmonic] = haskey(out, harmonic) ? out[harmonic] + term : term
  end
  return periodic_generator(out, L.wd)
end

"""
    time_average(G::PeriodicGenerator) -> T

Return the average of `G` over one period, which is its zeroth harmonic `G[0]`.
"""
time_average(G::PeriodicGenerator{T}) where {T} = G[0]

function remove_average(G::PeriodicGenerator{T}) where {T}
  return periodic_generator(
    Dict{Int,T}(
      harmonic => component for (harmonic, component) in G.components if harmonic != 0
    ),
    G.wd,
  )
end

"""
    derivative(G::PeriodicGenerator) -> PeriodicGenerator

Return the time derivative divided by the drive frequency, ``\\omega_d^{-1} dG/dt``:

```math
(\\partial_t G)_l = -i l \\, G_l.
```
"""
function derivative(G::PeriodicGenerator{T}) where {T}
  return periodic_generator(
    Dict{Int,T}(
      harmonic => (-im * harmonic) * component for (harmonic, component) in G.components
    ),
    G.wd,
  )
end

"""
    simplify(G::PeriodicGenerator{T}) where {T} -> PeriodicGenerator{T}

Simplify each component of `G` symbolically.
"""
function SQA.simplify(G::PeriodicGenerator{T}) where {T}
  return periodic_generator(
    Dict{Int,T}(
      harmonic => SQA.simplify(component) for (harmonic, component) in G.components
    ),
    G.wd,
  )
end

"""
    adjoint(G::PeriodicGenerator) -> PeriodicGenerator

Return the Hermitian adjoint of `G`, reversing the harmonic label:
`adjoint(G)[l] == adjoint(G[-l])`.
"""
function Base.adjoint(G::PeriodicGenerator{Q}) where {Q<:SQA.QAdd}
  return PeriodicGenerator(
    Dict{Int,Q}(-harmonic => adjoint(component) for (harmonic, component) in G.components),
    G.wd,
  )
end

"""
    ishermitian(G::PeriodicGenerator) -> Bool

Return `true` when `G[-l] == adjoint(G[l])` for every harmonic, i.e. when the time-dependent
generator is Hermitian at every time for Hamiltonian components.
"""
function LinearAlgebra.ishermitian(G::PeriodicGenerator{<:SQA.QAdd})
  for (harmonic, component) in G.components
    iszero(SQA.simplify(adjoint(component) - G[-harmonic])) || return false
  end
  return true
end

function harmonic_phase(wd::Symbolics.Num, harmonic::Int, t::Union{Real,Symbolics.Num})
  (iszero(harmonic) || iszero(t)) && return 1
  return ExactScalars.expim(-harmonic * wd * t)
end

"""
    (G::PeriodicGenerator)(t::Union{Real,Symbolics.Num}) -> T

Evaluate `G` at numeric or symbolic time `t` by reconstructing it from its Fourier components.
The return value has the component type of `G`.
"""
function (G::PeriodicGenerator{T})(t::Union{Real,Symbolics.Num}) where {T}
  return sum(
    harmonic_phase(G.wd, harmonic, t) * component for (harmonic, component) in G.components;
    init=zero(T),
  )
end

@inline function inverse_drive_power(wd::Symbolics.Num, grade::Int)
  power = Symbolics.Num(1)
  for _ in 1:grade
    power *= wd
  end
  return iszero(grade) ? power : inv(power)
end
