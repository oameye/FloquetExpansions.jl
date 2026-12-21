const MAXIMUM_PARAMETERS = 8
const PARAMETER_NAMES = [Symbol(:p, i) for i in 1:MAXIMUM_PARAMETERS]
const ParameterFraction = Nemo.Generic.FracFieldElem{Nemo.QQMPolyRingElem}

struct ParameterScalar <: Real
  value::ParameterFraction
  ParameterScalar(value::ParameterFraction) = new(value)
end

parameter_ring() = Nemo.AbstractAlgebra.poly_ring(Nemo.QQ, PARAMETER_NAMES; cached=true)

parameter_field() = Nemo.fraction_field(parameter_ring(); cached=true)

function parameter_variable(i::Int)
  return ParameterScalar(parameter_field()(Nemo.gen(parameter_ring(), i)))
end

ParameterScalar(x::Integer) = ParameterScalar(parameter_field()(Nemo.QQ(x)))
function ParameterScalar(x::Rational)
  return ParameterScalar(parameter_field()(Nemo.QQ(numerator(x), denominator(x))))
end

Base.promote_rule(::Type{ParameterScalar}, ::Type{<:Integer}) = ParameterScalar
Base.promote_rule(::Type{ParameterScalar}, ::Type{<:Rational}) = ParameterScalar

Base.zero(::Type{ParameterScalar}) = ParameterScalar(0)
Base.one(::Type{ParameterScalar}) = ParameterScalar(1)

function Base.:+(a::ParameterScalar, b::ParameterScalar)
  iszero(a) && return b
  iszero(b) && return a
  return ParameterScalar(a.value + b.value)
end

function Base.:-(a::ParameterScalar, b::ParameterScalar)
  iszero(b) && return a
  iszero(a) && return -b
  return ParameterScalar(a.value - b.value)
end

function Base.:*(a::ParameterScalar, b::ParameterScalar)
  iszero(a) && return a
  iszero(b) && return b
  isone(a) && return b
  isone(b) && return a
  return ParameterScalar(a.value * b.value)
end

function Base.:/(a::ParameterScalar, b::ParameterScalar)
  (iszero(a) || isone(b)) && return a
  return ParameterScalar(a.value // b.value)
end

Base.:-(a::ParameterScalar) = ParameterScalar(-a.value)
Base.inv(a::ParameterScalar) = ParameterScalar(inv(a.value))
Base.:^(a::ParameterScalar, n::Integer) = ParameterScalar(a.value^Int(n))

Base.iszero(a::ParameterScalar) = iszero(a.value)
Base.isone(a::ParameterScalar) = isone(a.value)
Base.:(==)(a::ParameterScalar, b::ParameterScalar) = a.value == b.value
function Base.hash(a::ParameterScalar, h::UInt)
  is_constant_fraction(a) || return hash(a.value, h)
  return hash(
    Rational{BigInt}(Nemo.constant_coefficient(numerator(a.value))) //
    Rational{BigInt}(Nemo.constant_coefficient(denominator(a.value))),
    h,
  )
end

function is_constant_fraction(a::ParameterScalar)
  return Nemo.is_constant(numerator(a.value)) && Nemo.is_constant(denominator(a.value))
end

function all_same_sign(p::Nemo.QQMPolyRingElem)
  iszero(p) && return 0
  s = Nemo.sign(Int, Nemo.leading_coefficient(p))
  for c in Nemo.coefficients(p)
    Nemo.sign(Int, c) == s || return 0
  end
  return s
end

function polya_sign(p::Nemo.QQMPolyRingElem)
  s = all_same_sign(p)
  s != 0 && return s
  ring = parameter_ring()
  h_simplex = zero(ring)
  has_var = false
  for i in 1:MAXIMUM_PARAMETERS
    if Nemo.degree(p, i) > 0
      h_simplex += Nemo.gen(ring, i)
      has_var = true
    end
  end
  has_var || return 0
  multipliers =
    iszero(Nemo.constant_coefficient(p)) ? (h_simplex,) : (one(ring) + h_simplex, h_simplex)
  for mult in multipliers
    q = p
    for _ in 1:3
      q = q * mult
      s = all_same_sign(q)
      s != 0 && return s
    end
  end
  return 0
end

function definite_sign(p::Nemo.QQMPolyRingElem, a::ParameterScalar)
  s = all_same_sign(p)
  s != 0 && return s
  ps = polya_sign(p)
  ps != 0 && return ps
  fac = Nemo.factor(p)
  overall = Nemo.sign(Int, Nemo.constant_coefficient(Nemo.unit(fac)))
  for (f, e) in fac
    sf = polya_sign(f)
    sf == 0 && throw(ParameterSignError(a))
    isodd(e) && (overall *= sf)
  end
  return overall
end

function parameter_sign(a::ParameterScalar)
  iszero(a) && return 0
  return definite_sign(numerator(a.value), a) * definite_sign(denominator(a.value), a)
end

function exact_scalar_majorant(a::ParameterScalar)
  iszero(a) && return zero(ParameterScalar)
  num = numerator(a.value)
  den = denominator(a.value)
  s = try
    definite_sign(den, a)
  catch error
    error isa ParameterSignError || rethrow()
    return one(ParameterScalar)
  end
  ring = parameter_ring()
  builder = Nemo.MPolyBuildCtx(ring)
  for (c, exps) in zip(Nemo.coefficients(num), Nemo.exponent_vectors(num))
    Nemo.push_term!(builder, abs(c), exps)
  end
  abs_num = Nemo.finish(builder)
  return ParameterScalar(parameter_field()(abs_num) // parameter_field()(s * den))
end

function certify_kerr_ratio_nonresonant(c1::ParameterScalar, c2::ParameterScalar)
  exact_definitely_nonnegative(c1 / c2) && return true
  return throw(
    TerminalGaugeUnsupported(
      "global non-resonance cannot be certified across the sign region because the linear " *
      "and Kerr terms do not have the same sign",
    ),
  )
end

Base.:<(a::ParameterScalar, b::ParameterScalar) = parameter_sign(b - a) > 0

function Base.inv(z::Complex{ParameterScalar})
  iszero(imag(z)) && return Complex(inv(real(z)), imag(z))
  n = abs2(z)
  return Complex(real(z) / n, -imag(z) / n)
end

function Base.:/(a::Complex{ParameterScalar}, b::Complex{ParameterScalar})
  iszero(imag(b)) && return Complex(real(a) / real(b), imag(a) / real(b))
  return a * inv(b)
end
function Base.:^(z::Complex{ParameterScalar}, n::Int)
  n >= 0 && return Base.power_by_squaring(z, n)
  return inv(Base.power_by_squaring(z, -n))
end

struct ParameterCoefficients
  parameters::Vector{Symbolics.Num}
  signs::Vector{Int}
end

function collect_parameters!(found::Vector{Symbolics.Num}, c::SQA.CNum)
  for term in native_coefficient_terms(c), (symbol, exponent) in term.powers
    isinteger(exponent) || throw(
      ArgumentError(
        "the native expansion supports integer powers of a parameter only, found " *
        "$symbol^($exponent)",
      ),
    )
    any(p -> isequal(p, symbol), found) || push!(found, symbol)
  end
  return found
end

function native_parameters(generator::PeriodicGenerator{SQA.SuperOperator})
  found = Symbolics.Num[]
  for (_, L) in generator.components, (_, _, c) in sandwiches(L)
    collect_parameters!(found, c)
  end
  return sort!(found; by=string)
end

function checked_native_parameters(
  generator::PeriodicGenerator{SQA.SuperOperator}, limit::Int, method::String
)
  parameters = native_parameters(generator)
  any(p -> isequal(p, generator.wd), parameters) && throw(
    ArgumentError(
      "the drive frequency $(generator.wd) appears in a coefficient; the expansion is in " *
      "powers of 1/$(generator.wd), so write every coefficient without it",
    ),
  )
  length(parameters) <= limit || throw(
    ArgumentError(
      "$method supports at most $limit symbolic parameters, found " *
      "$(length(parameters)); substitute exact values for some of them",
    ),
  )
  return parameters
end

function native_coefficients(
  generator::PeriodicGenerator{SQA.SuperOperator}, negative::Tuple{Vararg{Symbolics.Num}}
)
  parameters = checked_native_parameters(
    generator, MAXIMUM_PARAMETERS, "the GKSL normal form"
  )
  for p in negative
    isequal(p, generator.wd) && throw(
      ArgumentError("the drive frequency is positive and cannot be declared negative")
    )
    any(q -> isequal(q, p), parameters) || throw(
      ArgumentError("the parameter $p declared negative does not occur in the generator")
    )
  end
  isempty(parameters) && return ExactCoefficients()
  signs = [any(q -> isequal(q, p), negative) ? -1 : 1 for p in parameters]
  return ParameterCoefficients(parameters, signs)
end

function native_expansion_data(
  ::ExactCoefficients,
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
  catalyst::Union{Nothing,Rational{BigInt}}=nothing,
)
  return native_expansion_data(algorithm, generator, N, gauge_degree, catalyst)
end

function native_expansion_data(
  coefficients::ParameterCoefficients,
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
  catalyst::Union{Nothing,Rational{BigInt}}=nothing,
)
  T = Complex{ParameterScalar}
  values = T[s * parameter_variable(i) for (i, s) in pairs(coefficients.signs)]
  lowering = SQALowering{T}(generator, coefficients.parameters, values)
  try
    return native_expansion_data(lowering, algorithm, generator, N, gauge_degree, catalyst)
  catch error
    error isa ParameterSignError || rethrow()
    value = parameter_coefficient(coefficients, error.value)
    throw(
      ArgumentError(
        "the sign of $value is not fixed by the declared parameter signs; pass `negative` " *
        "to GKSLNormalForm or substitute exact values for some parameters",
      ),
    )
  end
end

function parameter_term(coefficients::ParameterCoefficients, i::Int)
  return convert(SQA.CNum, coefficients.signs[i] * coefficients.parameters[i])
end

function parameter_polynomial(coefficients::ParameterCoefficients, p::Nemo.QQMPolyRingElem)
  result = zero(SQA.CNum)
  for (q, exponents) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    term = convert(SQA.CNum, Rational{BigInt}(q))
    for (i, e) in pairs(exponents)
      iszero(e) || (term *= parameter_term(coefficients, i)^e)
    end
    result += term
  end
  return result
end

function parameter_coefficient(coefficients::ParameterCoefficients, x::ParameterScalar)
  top = parameter_polynomial(coefficients, numerator(x.value))
  bottom = denominator(x.value)
  Nemo.is_constant(bottom) || return top / parameter_polynomial(coefficients, bottom)
  scale = inv(Rational{BigInt}(Nemo.constant_coefficient(bottom)))
  return top * convert(SQA.CNum, scale)
end

function lift_coefficient(coefficients::ParameterCoefficients, c::Complex{ParameterScalar})
  real_part = parameter_coefficient(coefficients, real(c))
  iszero(imag(c)) && return real_part
  imaginary_part = parameter_coefficient(coefficients, imag(c))
  return real_part + convert(SQA.CNum, im) * imaginary_part
end

native_positivity_conditions(::ExactCoefficients, ::Symbolics.Num) = SQA.CNum[]

function native_positivity_conditions(
  coefficients::ParameterCoefficients, wd::Symbolics.Num
)
  return SQA.CNum[
    (parameter_term(coefficients, i) for i in eachindex(coefficients.parameters))...,
    convert(SQA.CNum, wd),
  ]
end

native_regularity_conditions(::ExactCoefficients, ::Any, ::Any) = SQA.CNum[]

function native_regularity_conditions(
  coefficients::ParameterCoefficients, data, micromotion
)
  factors = Nemo.QQMPolyRingElem[]
  for E in data.recurrence.E
    collect_denominators!(factors, values(E.terms))
  end
  for H in data.recurrence.H
    collect_denominators!(factors, values(H.terms))
  end
  for harmonics in micromotion, X in values(harmonics)
    collect_denominators!(factors, values(X.terms))
  end
  for channel in data.recurrence.channels
    collect_denominators!(factors, (channel.weight,))
    for amplitudes in channel.coefficients
      collect_denominators!(factors, amplitudes)
    end
  end
  return SQA.CNum[parameter_polynomial(coefficients, f) for f in factors]
end

function collect_denominators!(factors::Vector{Nemo.QQMPolyRingElem}, values)
  for z in values, x in (real(z), imag(z))
    d = denominator(x.value)
    Nemo.is_constant(d) && continue
    for (f, _) in Nemo.factor(d)
      Nemo.is_constant(f) && continue
      g = f * inv(Nemo.leading_coefficient(f))
      any(==(g), factors) || push!(factors, g)
    end
  end
  return factors
end
