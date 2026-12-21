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

function mpoly_eval_positive(p::Nemo.QQMPolyRingElem, point::Vector{Nemo.QQFieldElem})
  acc = zero(Nemo.QQ)
  for (c, exps) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    term = c
    for (i, e) in pairs(exps)
      iszero(e) || (term *= point[i]^e)
    end
    acc += term
  end
  return acc
end

function sample_refutes_definite_sign(p::Nemo.QQMPolyRingElem)
  active_vars = Int[i for i in 1:MAXIMUM_PARAMETERS if Nemo.degree(p, i) > 0]
  isempty(active_vars) && return false
  pt = fill(one(Nemo.QQ), MAXIMUM_PARAMETERS)
  s0 = Nemo.sign(Int, mpoly_eval_positive(p, pt))
  s0 == 0 && return true
  for k in 1:4
    for (idx, v) in pairs(active_vars)
      pt[v] = Nemo.QQ(k + idx, 2 * k + 1)
    end
    sk = Nemo.sign(Int, mpoly_eval_positive(p, pt))
    sk != s0 && return true
    for (idx, v) in pairs(active_vars)
      pt[v] = Nemo.QQ(3 * k + idx, 1)
    end
    sk2 = Nemo.sign(Int, mpoly_eval_positive(p, pt))
    sk2 != s0 && return true
  end
  return false
end

function sturm_sign_variations(signs::Vector{Int})
  count_v = 0
  prev = 0
  for s in signs
    s == 0 && continue
    if prev != 0 && s != prev
      count_v += 1
    end
    prev = s
  end
  return count_v
end

function univariate_sturm_sign_positive_ray(p::Nemo.QQMPolyRingElem, var_idx::Int)
  U, x = Nemo.polynomial_ring(Nemo.QQ, :x)
  f = zero(U)
  for (c, exps) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    f += c * x^exps[var_idx]
  end
  iszero(f) && return 0, false
  Nemo.degree(f) == 0 && return Nemo.sign(Int, Nemo.leading_coefficient(f)), true
  df = Nemo.derivative(f)
  g = gcd(f, df)
  f0 = Nemo.divexact(f, g)
  chain = Nemo.QQPolyRingElem[f0, Nemo.derivative(f0)]
  while Nemo.degree(chain[end]) > 0
    r = rem(chain[end - 1], chain[end])
    iszero(r) && break
    push!(chain, -r)
  end
  signs_zero = Int[]
  signs_inf = Int[]
  for poly in chain
    iszero(poly) && continue
    push!(signs_inf, Nemo.sign(Int, Nemo.leading_coefficient(poly)))
    d_poly = Nemo.degree(poly)
    low_s = 0
    for k in 0:d_poly
      ck = Nemo.coeff(poly, k)
      if !iszero(ck)
        low_s = Nemo.sign(Int, ck)
        break
      end
    end
    push!(signs_zero, low_s)
  end
  n_roots = sturm_sign_variations(signs_zero) - sturm_sign_variations(signs_inf)
  n_roots == 0 || return 0, true
  return Nemo.sign(Int, Nemo.leading_coefficient(f)), true
end

function quadratic_sos_sign(p::Nemo.QQMPolyRingElem)
  active_vars = Int[i for i in 1:MAXIMUM_PARAMETERS if Nemo.degree(p, i) > 0]
  isempty(active_vars) && return 0
  for exps in Nemo.exponent_vectors(p)
    sum(exps) <= 2 || return 0
  end
  k = length(active_vars)
  pos_of = Dict{Int,Int}(v => i for (i, v) in pairs(active_vars))
  R = Rational{BigInt}
  Q = exact_zeros(R, k + 1, k + 1)
  for (c, exps) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    r = flint_from_qq(R, c)
    nz = Tuple{Int,Int}[]
    for (i, e) in pairs(exps)
      iszero(e) || push!(nz, (pos_of[i], e))
    end
    if isempty(nz)
      Q[1, 1] += r
    elseif length(nz) == 1
      idx, e = nz[1]
      if e == 1
        Q[1, idx + 1] += r / 2
        Q[idx + 1, 1] += r / 2
      else
        Q[idx + 1, idx + 1] += r
      end
    else
      i1, _ = nz[1]
      i2, _ = nz[2]
      Q[i1 + 1, i2 + 1] += r / 2
      Q[i2 + 1, i1 + 1] += r / 2
    end
  end
  Q_c = Complex{R}[Complex{R}(Q[i, j], zero(R)) for i in 1:(k + 1), j in 1:(k + 1)]
  if exact_is_positive_definite(Q_c, R)
    return 1
  end
  if exact_is_positive_definite(-Q_c, R)
    return -1
  end
  if iszero(Q[1, 1]) && all(iszero, Q[1, :])
    Qh = Complex{R}[Complex{R}(Q[i + 1, j + 1], zero(R)) for i in 1:k, j in 1:k]
    exact_is_positive_definite(Qh, R) && return 1
    exact_is_positive_definite(-Qh, R) && return -1
  end
  return 0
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

function factor_definite_sign(f::Nemo.QQMPolyRingElem)
  s = all_same_sign(f)
  s != 0 && return s
  active = Int[i for i in 1:MAXIMUM_PARAMETERS if Nemo.degree(f, i) > 0]
  if length(active) == 1
    su, decided = univariate_sturm_sign_positive_ray(f, active[1])
    decided && return su
  end
  ps = polya_sign(f)
  ps != 0 && return ps
  qs = quadratic_sos_sign(f)
  qs != 0 && return qs
  return 0
end

function definite_sign(p::Nemo.QQMPolyRingElem, a::ParameterScalar)
  s = all_same_sign(p)
  s != 0 && return s
  sample_refutes_definite_sign(p) && throw(ParameterSignError(a))
  active = Int[i for i in 1:MAXIMUM_PARAMETERS if Nemo.degree(p, i) > 0]
  if length(active) == 1
    su, decided = univariate_sturm_sign_positive_ray(p, active[1])
    if decided
      su == 0 && throw(ParameterSignError(a))
      return su
    end
  end
  ps = polya_sign(p)
  ps != 0 && return ps
  qs = quadratic_sos_sign(p)
  qs != 0 && return qs
  fac = Nemo.factor(p)
  overall = Nemo.sign(Int, Nemo.constant_coefficient(Nemo.unit(fac)))
  for (f, e) in fac
    sf = factor_definite_sign(f)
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
  exact_definitely_positive((c1 + c2) / c2) && return true
  return throw(
    TerminalGaugeUnsupported(
      "global non-resonance cannot be certified across the sign region because " *
      "(c1 + c2) / c2 is not strictly positive",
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
  cone_forward::Matrix{Rational{BigInt}}
  cone_inverse::Matrix{Rational{BigInt}}
  assumptions::Vector{SQA.CNum}
end

function ParameterCoefficients(parameters::Vector{Symbolics.Num}, signs::Vector{Int})
  v = length(parameters)
  H = exact_zeros(Rational{BigInt}, v, v)
  for i in 1:v
    H[i, i] = Rational{BigInt}(signs[i])
  end
  return ParameterCoefficients(parameters, signs, H, copy(H), SQA.CNum[])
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

function parse_linear_assumption(expr, parameters::Vector{Symbolics.Num}, wd::Symbolics.Num)
  v = length(parameters)
  row = exact_zeros(Rational{BigInt}, v)
  cnum = convert(SQA.CNum, expr)
  terms = native_coefficient_terms(cnum)
  isempty(terms) &&
    throw(ArgumentError("linear assumption $expr cannot be identically zero"))
  for term in terms
    coeff = exact_scalar(Complex{Rational{BigInt}}, term.scalar)
    iszero(imag(coeff)) ||
      throw(ArgumentError("linear assumption $expr must have real rational coefficients"))
    length(term.powers) == 1 || throw(
      ArgumentError(
        "assumptions must be homogeneous linear combinations of parameters: $expr"
      ),
    )
    sym, exp = only(term.powers)
    isequal(sym, wd) &&
      throw(ArgumentError("the drive frequency cannot appear in linear assumptions"))
    exp == 1 || throw(
      ArgumentError("assumptions must be linear in the parameters, found $sym^($exp)")
    )
    idx = findfirst(p -> isequal(p, sym), parameters)
    isnothing(idx) && throw(
      ArgumentError("parameter $sym in assumption $expr does not occur in the generator")
    )
    row[idx] += real(coeff)
  end
  all(iszero, row) &&
    throw(ArgumentError("linear assumption $expr cannot be identically zero"))
  return row, cnum
end

function cone_subsets(n::Int, k::Int)
  out = Vector{Int}[]
  cur = Int[]
  function rec(start::Int)
    if length(cur) == k
      push!(out, copy(cur))
      return nothing
    end
    for i in start:(n - (k - length(cur)) + 1)
      push!(cur, i)
      rec(i + 1)
      pop!(cur)
    end
    return nothing
  end
  rec(1)
  return out
end

function build_simplicial_cone(
  signs::Vector{Int}, user_rows::Vector{Vector{Rational{BigInt}}}
)
  v = length(signs)
  m = length(user_rows)
  m <= v || throw(
    ArgumentError(
      "at most $v independent linear assumptions are supported for $v parameters"
    ),
  )
  R_all = exact_zeros(Rational{BigInt}, v + m, v)
  for i in 1:v
    R_all[i, i] = Rational{BigInt}(signs[i])
  end
  for (k, row) in pairs(user_rows)
    R_all[v + k, :] = row
  end
  for chosen_base in cone_subsets(v, v - m)
    H = exact_zeros(Rational{BigInt}, v, v)
    for k in 1:m
      H[k, :] = user_rows[k]
    end
    for (idx, b) in pairs(chosen_base)
      H[m + idx, b] = Rational{BigInt}(signs[b])
    end
    M = try
      exact_solve(H, Matrix{Rational{BigInt}}(LinearAlgebra.I, v, v))
    catch error
      error isa ArgumentError && continue
      rethrow()
    end
    RM = exact_mul(R_all, M)
    if all(x -> x >= 0, RM)
      return H, M
    end
  end
  return throw(
    ArgumentError(
      "the declared linear assumptions and parameter signs do not form a simplicial " *
      "positive cone; provide at most $v independent facet inequalities",
    ),
  )
end

function native_coefficients(
  generator::PeriodicGenerator{SQA.SuperOperator},
  negative::Tuple{Vararg{Symbolics.Num}},
  assumptions::Tuple=(),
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
  if isempty(parameters)
    isempty(assumptions) || throw(
      ArgumentError(
        "assumptions were provided, but the generator has no symbolic parameters"
      ),
    )
    return ExactCoefficients()
  end
  signs = [any(q -> isequal(q, p), negative) ? -1 : 1 for p in parameters]
  isempty(assumptions) && return ParameterCoefficients(parameters, signs)
  user_rows = Vector{Rational{BigInt}}[]
  user_exprs = SQA.CNum[]
  for expr in assumptions
    row, cnum = parse_linear_assumption(expr, parameters, generator.wd)
    push!(user_rows, row)
    push!(user_exprs, cnum)
  end
  H, M = build_simplicial_cone(signs, user_rows)
  return ParameterCoefficients(parameters, signs, H, M, user_exprs)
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
  v = length(coefficients.parameters)
  M = coefficients.cone_inverse
  values = Vector{T}(undef, v)
  for i in 1:v
    acc = zero(ParameterScalar)
    for l in 1:v
      c = M[i, l]
      iszero(c) || (acc += ParameterScalar(c) * parameter_variable(l))
    end
    values[i] = T(acc)
  end
  lowering = SQALowering{T}(generator, coefficients.parameters, values)
  try
    return native_expansion_data(lowering, algorithm, generator, N, gauge_degree, catalyst)
  catch error
    error isa ParameterSignError || rethrow()
    value = parameter_coefficient(coefficients, error.value)
    throw(
      ArgumentError(
        "the sign of $value is not fixed by the declared parameter signs or assumptions; " *
        "pass `negative` or `assumptions` to GKSLNormalForm or substitute exact values",
      ),
    )
  end
end

function parameter_term(coefficients::ParameterCoefficients, i::Int)
  H = coefficients.cone_forward
  acc = zero(SQA.CNum)
  for j in eachindex(coefficients.parameters)
    c = H[i, j]
    iszero(c) && continue
    acc += convert(SQA.CNum, c) * convert(SQA.CNum, coefficients.parameters[j])
  end
  return acc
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
