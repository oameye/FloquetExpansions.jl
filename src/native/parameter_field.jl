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

function exact_bit_height(a::ParameterScalar)
  return length(numerator(a.value)) + length(denominator(a.value))
end

function poly_abs_majorant(p::Nemo.QQMPolyRingElem)
  R_ring = Nemo.parent(p)
  ctx = Nemo.MPolyBuildCtx(R_ring)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    Nemo.push_term!(ctx, abs(c), e)
  end
  return Nemo.finish(ctx)
end

function exact_scalar_majorant(a::ParameterScalar)
  iszero(a) && return zero(ParameterScalar)
  num = poly_abs_majorant(numerator(a.value))
  den = denominator(a.value)
  s = definite_sign(den, a)
  den_pos = s < 0 ? -den : den
  return ParameterScalar(num // den_pos)
end

function poly_active_vars(p::Nemo.QQMPolyRingElem)
  vars = Int[]
  for i in 1:MAXIMUM_PARAMETERS
    Nemo.degree(p, i) > 0 && push!(vars, i)
  end
  return vars
end

function poly_eval_float(p::Nemo.QQMPolyRingElem, pt::Vector{Float64})
  acc = 0.0
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    term = Float64(Rational{BigInt}(c))
    for i in eachindex(e)
      ei = e[i]
      ei == 0 || (term *= pt[i]^ei)
    end
    acc += term
  end
  return acc
end

function sample_positive_sign_hint(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  seen_pos = false
  seen_neg = false
  pt = ones(Float64, MAXIMUM_PARAMETERS)
  v0 = poly_eval_float(p, pt)
  v0 > 1.0e-12 && (seen_pos = true)
  v0 < -1.0e-12 && (seen_neg = true)
  for v in vars
    for val in (8.0, 0.125, 3.0, 1.0 / 3.0, 27.0, 1.0 / 27.0)
      pt[v] = val
      s = poly_eval_float(p, pt)
      s > 1.0e-12 && (seen_pos = true)
      s < -1.0e-12 && (seen_neg = true)
      seen_pos && seen_neg && return 0
    end
    pt[v] = 1.0
  end
  for (idx, v) in pairs(vars)
    pt[v] = 1.0 + 0.37 * idx
  end
  s = poly_eval_float(p, pt)
  s > 1.0e-12 && (seen_pos = true)
  s < -1.0e-12 && (seen_neg = true)
  seen_pos && seen_neg && return 0
  seen_pos && return 1
  seen_neg && return -1
  return 0
end

function count_sign_variations(signs::Vector{Int})
  variations = 0
  prev = 0
  for s in signs
    s == 0 && continue
    if prev != 0 && s != prev
      variations += 1
    end
    prev = s
  end
  return variations
end

function univariate_sturm_sign_positive_ray(p::Nemo.QQMPolyRingElem, var::Int)
  deg = Nemo.degree(p, var)
  deg == 0 && return Nemo.sign(Int, Nemo.constant_coefficient(p))
  R_uni, t = Nemo.polynomial_ring(Nemo.QQ, :t; cached=true)
  coeffs = fill(Nemo.QQ(0), deg + 1)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    coeffs[e[var] + 1] += c
  end
  g = R_uni(coeffs)
  iszero(g) && return 0
  val_at_one = Nemo.evaluate(g, Nemo.QQ(1))
  iszero(val_at_one) && return 0
  s_ref = Nemo.sign(Int, val_at_one)
  gp = Nemo.derivative(g)
  g_sf = Nemo.divexact(g, gcd(g, gp))
  Nemo.degree(g_sf) == 0 && return s_ref
  seq = typeof(g_sf)[g_sf, Nemo.derivative(g_sf)]
  while Nemo.degree(seq[end]) > 0
    r = -rem(seq[end - 1], seq[end])
    iszero(r) && break
    push!(seq, r)
  end
  signs_zero = Int[]
  signs_inf = Int[]
  for f in seq
    d = Nemo.degree(f)
    low = 0
    for k in 0:d
      ck = Nemo.coeff(f, k)
      if !iszero(ck)
        low = Nemo.sign(Int, ck)
        break
      end
    end
    push!(signs_zero, low)
    push!(signs_inf, Nemo.sign(Int, Nemo.leading_coefficient(f)))
  end
  roots = count_sign_variations(signs_zero) - count_sign_variations(signs_inf)
  return roots == 0 ? s_ref : 0
end

function quadratic_pd_positive_orthant(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  nv = length(vars)
  nv <= 1 && return false
  total_deg = Nemo.total_degree(p)
  total_deg == 2 || return false
  pos = Dict{Int,Int}(v => i for (i, v) in pairs(vars))
  R_rat = Rational{BigInt}
  T_rat = Complex{R_rat}
  M = exact_zeros(T_rat, nv + 1, nv + 1)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    q = Rational{BigInt}(c)
    nz = Int[v for v in vars if e[v] > 0]
    if isempty(nz)
      M[1, 1] += T_rat(q)
    elseif length(nz) == 1
      i = pos[nz[1]] + 1
      if e[nz[1]] == 1
        h = T_rat(q // 2)
        M[1, i] += h
        M[i, 1] += h
      else
        M[i, i] += T_rat(q)
      end
    else
      i = pos[nz[1]] + 1
      j = pos[nz[2]] + 1
      h = T_rat(q // 2)
      M[i, j] += h
      M[j, i] += h
    end
  end
  is_homog = all(i -> iszero(M[1, i]), 1:(nv + 1))
  if is_homog
    M_sub = Matrix{T_rat}(M[2:(nv + 1), 2:(nv + 1)])
    return exact_is_positive_definite(M_sub, R_rat)
  end
  return exact_is_positive_definite(M, R_rat)
end

function is_homogeneous_poly(p::Nemo.QQMPolyRingElem)
  d0 = -1
  for e in Nemo.exponent_vectors(p)
    s = sum(e)
    if d0 < 0
      d0 = s
    elseif s != d0
      return false
    end
  end
  return d0 >= 0
end

function polya_positive_orthant(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  (length(vars) <= 5 && Nemo.total_degree(p) <= 4 && is_homogeneous_poly(p)) || return false
  R_ring = Nemo.parent(p)
  lin = zero(R_ring)
  for v in vars
    lin += Nemo.gen(R_ring, v)
  end
  max_k = length(vars) <= 3 ? 10 : (length(vars) <= 4 ? 5 : 3)
  cur = p
  for _ in 1:max_k
    cur = cur * lin
    if all(c -> Nemo.sign(Int, c) >= 0, Nemo.coefficients(cur))
      return any(c -> Nemo.sign(Int, c) > 0, Nemo.coefficients(cur))
    end
  end
  return false
end

function definite_factor_sign(p::Nemo.QQMPolyRingElem)
  iszero(p) && return 0
  s0 = Nemo.sign(Int, Nemo.leading_coefficient(p))
  all(c -> Nemo.sign(Int, c) == s0, Nemo.coefficients(p)) && return s0
  vars = poly_active_vars(p)
  isempty(vars) && return s0
  if length(vars) == 1
    return univariate_sturm_sign_positive_ray(p, vars[1])
  end
  hint = sample_positive_sign_hint(p, vars)
  hint == 0 && return 0
  q = hint < 0 ? -p : p
  if quadratic_pd_positive_orthant(q, vars) || polya_positive_orthant(q, vars)
    return hint
  end
  return 0
end

function definite_sign(p::Nemo.QQMPolyRingElem, a::ParameterScalar)
  s0 = Nemo.sign(Int, Nemo.leading_coefficient(p))
  all(c -> Nemo.sign(Int, c) == s0, Nemo.coefficients(p)) && return s0
  vars = poly_active_vars(p)
  isempty(vars) && return s0
  if length(vars) == 1
    s_uni = univariate_sturm_sign_positive_ray(p, vars[1])
    s_uni != 0 && return s_uni
    throw(ParameterSignError(a))
  end
  hint = sample_positive_sign_hint(p, vars)
  hint == 0 && throw(ParameterSignError(a))
  q = hint < 0 ? -p : p
  if quadratic_pd_positive_orthant(q, vars) || polya_positive_orthant(q, vars)
    return hint
  end
  fac = Nemo.factor(p)
  s_tot = Nemo.sign(Int, Nemo.constant_coefficient(Nemo.unit(fac)))
  for (f, mult) in fac
    sf = definite_factor_sign(f)
    sf == 0 && throw(ParameterSignError(a))
    if isodd(mult)
      s_tot *= sf
    end
  end
  return s_tot
end

function parameter_sign(a::ParameterScalar)
  iszero(a) && return 0
  return definite_sign(numerator(a.value), a) * definite_sign(denominator(a.value), a)
end

exact_sign(a::ParameterScalar) = -parameter_sign(-a)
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
  cone_matrix::Matrix{Rational{BigInt}}
  cone_inverse::Matrix{Rational{BigInt}}
  has_assumptions::Bool
end

function ParameterCoefficients(parameters::Vector{Symbolics.Num}, signs::Vector{Int})
  n = length(parameters)
  M = exact_zeros(Rational{BigInt}, n, n)
  for i in 1:n
    M[i, i] = Rational{BigInt}(signs[i])
  end
  return ParameterCoefficients(parameters, signs, M, copy(M), false)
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

function parse_linear_assumption(
  expr::Symbolics.Num, parameters::Vector{Symbolics.Num}, wd::Symbolics.Num
)
  n = length(parameters)
  row = exact_zeros(Rational{BigInt}, n)
  terms = native_coefficient_terms(convert(SQA.CNum, expr))
  isempty(terms) &&
    throw(ArgumentError("positivity assumption $expr must be a nonzero linear expression"))
  for term in terms
    c_val = exact_scalar(Complex{Rational{BigInt}}, term.scalar)
    iszero(imag(c_val)) || throw(
      ArgumentError("positivity assumption $expr must have real rational coefficients")
    )
    length(term.powers) == 1 || throw(
      ArgumentError(
        "positivity assumption $expr must be a homogeneous linear combination of parameters",
      ),
    )
    sym, exp_val = only(term.powers)
    isequal(sym, wd) && throw(
      ArgumentError("positivity assumption $expr cannot reference the drive frequency $wd"),
    )
    (isinteger(exp_val) && Int(exp_val) == 1) || throw(
      ArgumentError(
        "positivity assumption $expr must be linear in the parameters, found $sym^($exp_val)",
      ),
    )
    idx = findfirst(p -> isequal(p, sym), parameters)
    isnothing(idx) && throw(
      ArgumentError(
        "positivity assumption $expr references parameter $sym which does not occur in the generator",
      ),
    )
    row[idx] += real(c_val)
  end
  all(iszero, row) &&
    throw(ArgumentError("positivity assumption $expr must be a nonzero linear expression"))
  return row
end

function subsets_of_size(n::Int, k::Int)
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
  parameters::Vector{Symbolics.Num},
  signs::Vector{Int},
  assumptions::Tuple{Vararg{Symbolics.Num}},
  wd::Symbolics.Num,
)
  n = length(parameters)
  m = length(assumptions)
  m == 0 && return ParameterCoefficients(parameters, signs)
  m <= n || throw(
    ArgumentError(
      "at most $n linearly independent positivity assumptions are supported for $n parameters",
    ),
  )
  A = exact_zeros(Rational{BigInt}, m, n)
  for (i, expr) in pairs(assumptions)
    A[i, :] = parse_linear_assumption(expr, parameters, wd)
  end
  length(exact_nullspace(Matrix(transpose(A)))) == 0 ||
    throw(ArgumentError("positivity assumptions must be linearly independent"))
  I_n = Matrix{Rational{BigInt}}(LinearAlgebra.I, n, n)
  for kept in subsets_of_size(n, n - m)
    M = exact_zeros(Rational{BigInt}, n, n)
    for i in 1:m
      M[i, :] = A[i, :]
    end
    for (r, j) in pairs(kept)
      M[m + r, j] = Rational{BigInt}(signs[j])
    end
    ok_inv = isempty(exact_nullspace(M))
    ok_inv || continue
    Minv = exact_solve(M, I_n)
    valid = true
    for r in 1:n, c in 1:n
      if signs[r] * Minv[r, c] < 0
        valid = false
        break
      end
    end
    if valid
      return ParameterCoefficients(parameters, signs, M, Minv, true)
    end
  end
  return throw(
    ArgumentError(
      "positivity assumptions do not define a valid simplicial subcone of the parameter sign region",
    ),
  )
end

function native_coefficients(
  generator::PeriodicGenerator{SQA.SuperOperator},
  negative::Tuple{Vararg{Symbolics.Num}},
  assumptions::Tuple{Vararg{Symbolics.Num}}=(),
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
      ArgumentError("positivity assumptions require symbolic parameters in the generator")
    )
    return ExactCoefficients()
  end
  signs = [any(q -> isequal(q, p), negative) ? -1 : 1 for p in parameters]
  return build_simplicial_cone(parameters, signs, assumptions, generator.wd)
end

function native_expansion_data(
  ::ExactCoefficients,
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
)
  return native_expansion_data(algorithm, generator, N, gauge_degree)
end

function native_expansion_data(
  coefficients::ParameterCoefficients,
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
)
  T = Complex{ParameterScalar}
  n = length(coefficients.parameters)
  ys = ParameterScalar[parameter_variable(i) for i in 1:n]
  values = T[]
  for r in 1:n
    acc = zero(ParameterScalar)
    for c in 1:n
      q = coefficients.cone_inverse[r, c]
      iszero(q) || (acc += ParameterScalar(q) * ys[c])
    end
    push!(values, T(acc))
  end
  lowering = SQALowering{T}(generator, coefficients.parameters, values)
  try
    return native_expansion_data(lowering, algorithm, generator, N, gauge_degree)
  catch error
    error isa ParameterSignError || rethrow()
    value = parameter_coefficient(coefficients, error.value)
    throw(
      ArgumentError(
        "the sign of $value is not fixed by the declared parameter signs; pass `negative` " *
        "or `assumptions` to GKSLNormalForm, or substitute exact values for some parameters",
      ),
    )
  end
end

function parameter_term(coefficients::ParameterCoefficients, i::Int)
  if !coefficients.has_assumptions
    return convert(SQA.CNum, coefficients.signs[i] * coefficients.parameters[i])
  end
  acc = zero(SQA.CNum)
  for (j, p) in pairs(coefficients.parameters)
    q = coefficients.cone_matrix[i, j]
    iszero(q) || (acc += convert(SQA.CNum, q) * convert(SQA.CNum, p))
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
  seen_raw = Set{Nemo.QQMPolyRingElem}()
  factors = Nemo.QQMPolyRingElem[]
  for E in data.recurrence.E
    collect_denominators!(factors, seen_raw, values(E.terms))
  end
  for H in data.recurrence.H
    collect_denominators!(factors, seen_raw, values(H.terms))
  end
  for harmonics in micromotion, X in values(harmonics)
    collect_denominators!(factors, seen_raw, values(X.terms))
  end
  for channel in data.recurrence.channels
    collect_denominators!(factors, seen_raw, (channel.weight,))
    for amplitudes in channel.coefficients
      collect_denominators!(factors, seen_raw, amplitudes)
    end
  end
  return SQA.CNum[parameter_polynomial(coefficients, f) for f in factors]
end

function collect_denominators!(
  factors::Vector{Nemo.QQMPolyRingElem}, seen_raw::Set{Nemo.QQMPolyRingElem}, values
)
  for z in values, x in (real(z), imag(z))
    d = denominator(x.value)
    Nemo.is_constant(d) && continue
    d in seen_raw && continue
    push!(seen_raw, d)
    for (f, _) in Nemo.factor(d)
      Nemo.is_constant(f) && continue
      g = f * inv(Nemo.leading_coefficient(f))
      any(==(g), factors) || push!(factors, g)
    end
  end
  return factors
end
