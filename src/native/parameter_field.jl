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
  iszero(b) && throw(DivideError())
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

function sample_positive_sign_hint(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  seen_pos = false
  seen_neg = false
  pt = fill(Nemo.QQ(1), MAXIMUM_PARAMETERS)
  v0 = Nemo.evaluate(p, pt)
  s0 = Nemo.sign(Int, v0)
  s0 > 0 && (seen_pos = true)
  s0 < 0 && (seen_neg = true)
  for v in vars
    for val in
        (Nemo.QQ(8), Nemo.QQ(1, 8), Nemo.QQ(3), Nemo.QQ(1, 3), Nemo.QQ(27), Nemo.QQ(1, 27))
      pt[v] = val
      s = Nemo.sign(Int, Nemo.evaluate(p, pt))
      s > 0 && (seen_pos = true)
      s < 0 && (seen_neg = true)
      seen_pos && seen_neg && return 0
    end
    pt[v] = Nemo.QQ(1)
  end
  for (idx, v) in pairs(vars)
    pt[v] = Nemo.QQ(100 + 37 * idx, 100)
  end
  s = Nemo.sign(Int, Nemo.evaluate(p, pt))
  s > 0 && (seen_pos = true)
  s < 0 && (seen_neg = true)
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
  M_sub = Matrix{T_rat}(M[2:(nv + 1), 2:(nv + 1)])
  if is_homog
    return exact_is_positive_definite(M_sub, R_rat)
  end
  exact_is_positive_definite(M, R_rat) && return true
  if real(M[1, 1]) >= 0 && all(i -> real(M[1, i]) >= 0, 2:(nv + 1))
    exact_is_positive_definite(M_sub, R_rat) && return true
    if exact_is_psd(M_sub, R_rat) &&
      (real(M[1, 1]) > 0 || any(i -> real(M[1, i]) > 0, 2:(nv + 1)))
      return true
    end
  end
  return false
end

function homogeneous_slices(p::Nemo.QQMPolyRingElem)
  R_ring = Nemo.parent(p)
  by_deg = Dict{Int,Nemo.MPolyBuildCtx{Nemo.QQMPolyRingElem}}()
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    d = sum(e)
    ctx = get!(by_deg, d) do
      return Nemo.MPolyBuildCtx(R_ring)
    end
    Nemo.push_term!(ctx, c, e)
  end
  return Nemo.QQMPolyRingElem[
    Nemo.finish(ctx) for (_, ctx) in sort!(collect(by_deg); by=first)
  ]
end

function positive_by_slices(q::Nemo.QQMPolyRingElem)
  slices = homogeneous_slices(q)
  length(slices) <= 1 && return false
  any_pos = false
  for s in slices
    iszero(s) && continue
    all_nn = all(c -> Nemo.sign(Int, c) >= 0, Nemo.coefficients(s))
    if all_nn
      any(c -> Nemo.sign(Int, c) > 0, Nemo.coefficients(s)) && (any_pos = true)
      continue
    end
    svars = poly_active_vars(s)
    ok = if length(svars) == 1
      univariate_sturm_sign_positive_ray(s, svars[1]) > 0
    else
      quadratic_pd_positive_orthant(s, svars) || polya_positive_orthant(s, svars)
    end
    ok || return false
    any_pos = true
  end
  return any_pos
end

function tight_zz_ring(nvars::Int)
  names = [Symbol(:t, i) for i in 1:nvars]
  R_zz, _ = Nemo.polynomial_ring(Nemo.ZZ, names; cached=true)
  return R_zz
end

function qqpoly_to_tight_zz(p::Nemo.QQMPolyRingElem, vars::Vector{Int}, R_zz)
  den_lcm = one(Nemo.ZZ)
  for c in Nemo.coefficients(p)
    d = denominator(c)
    isone(d) || (den_lcm = lcm(den_lcm, d))
  end
  nv = length(vars)
  ctx = Nemo.MPolyBuildCtx(R_zz)
  e_small = Vector{Int}(undef, nv)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    num = numerator(c)
    den = denominator(c)
    z = isone(den) ? num * den_lcm : num * Nemo.divexact(den_lcm, den)
    for (k, v) in pairs(vars)
      e_small[k] = e[v]
    end
    Nemo.push_term!(ctx, z, copy(e_small))
  end
  return Nemo.finish(ctx), den_lcm
end

function tight_zz_to_qqpoly(p_zz::Nemo.ZZMPolyRingElem, vars::Vector{Int})
  R_qq = parameter_ring()
  ctx = Nemo.MPolyBuildCtx(R_qq)
  for (c, e) in zip(Nemo.coefficients(p_zz), Nemo.exponent_vectors(p_zz))
    e_full = zeros(Int, MAXIMUM_PARAMETERS)
    for (k, v) in pairs(vars)
      e_full[v] = e[k]
    end
    Nemo.push_term!(ctx, Nemo.QQ(c), e_full)
  end
  return Nemo.finish(ctx)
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
  if quadratic_pd_positive_orthant(q, vars) ||
    polya_positive_orthant(q, vars) ||
    positive_by_slices(q)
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
  if quadratic_pd_positive_orthant(q, vars) ||
    polya_positive_orthant(q, vars) ||
    positive_by_slices(q)
    return hint
  end
  R_zz = tight_zz_ring(length(vars))
  p_zz, _ = qqpoly_to_tight_zz(p, vars, R_zz)
  fac = Nemo.factor(p_zz)
  s_tot = Nemo.sign(Int, Nemo.constant_coefficient(Nemo.unit(fac)))
  for (f_zz, mult) in fac
    sf = definite_factor_sign(tight_zz_to_qqpoly(f_zz, vars))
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
    vars = poly_active_vars(d)
    isempty(vars) && continue
    R_zz = tight_zz_ring(length(vars))
    d_zz, _ = qqpoly_to_tight_zz(d, vars, R_zz)
    for (f_zz, _) in Nemo.factor(d_zz)
      f = tight_zz_to_qqpoly(f_zz, vars)
      Nemo.is_constant(f) && continue
      g = f * inv(Nemo.leading_coefficient(f))
      any(==(g), factors) || push!(factors, g)
    end
  end
  return factors
end

flint_use_linear(::Type{ParameterScalar}, m::Int, n::Int) = m >= 2 && n >= 2
flint_use_linear(::Type{Complex{ParameterScalar}}, m::Int, n::Int) = m >= 2 && n >= 2

function param_collect_vars!(seen::BitVector, x::ParameterScalar)
  iszero(x) && return seen
  p = numerator(x.value)
  q = denominator(x.value)
  for i in 1:MAXIMUM_PARAMETERS
    seen[i] && continue
    if Nemo.degree(p, i) > 0 || Nemo.degree(q, i) > 0
      seen[i] = true
    end
  end
  return seen
end

function param_collect_vars!(seen::BitVector, z::Complex{ParameterScalar})
  param_collect_vars!(seen, real(z))
  param_collect_vars!(seen, imag(z))
  return seen
end

function param_active_vars(arrays...)
  seen = falses(MAXIMUM_PARAMETERS)
  for arr in arrays, x in arr
    param_collect_vars!(seen, x)
  end
  return Int[i for i in 1:MAXIMUM_PARAMETERS if seen[i]]
end

function param_to_rat(x::ParameterScalar)
  return Rational{BigInt}(Nemo.constant_coefficient(numerator(x.value))) //
         Rational{BigInt}(Nemo.constant_coefficient(denominator(x.value)))
end

function param_to_rat_matrix(A::AbstractMatrix{ParameterScalar})
  return Rational{BigInt}[param_to_rat(A[i, j]) for i in axes(A, 1), j in axes(A, 2)]
end

function param_to_rat_matrix(A::AbstractMatrix{Complex{ParameterScalar}})
  return Complex{Rational{BigInt}}[
    Complex{Rational{BigInt}}(param_to_rat(real(A[i, j])), param_to_rat(imag(A[i, j]))) for
    i in axes(A, 1), j in axes(A, 2)
  ]
end

function param_to_tight_zz_pair(x::ParameterScalar, vars::Vector{Int}, R_zz)
  iszero(x) && return zero(R_zz), one(R_zz)
  p_zz, d_p = qqpoly_to_tight_zz(numerator(x.value), vars, R_zz)
  q_zz, d_q = qqpoly_to_tight_zz(denominator(x.value), vars, R_zz)
  g = gcd(d_p, d_q)
  if !isone(g)
    d_p = Nemo.divexact(d_p, g)
    d_q = Nemo.divexact(d_q, g)
  end
  num = isone(d_q) ? p_zz : d_q * p_zz
  den = isone(d_p) ? q_zz : d_p * q_zz
  return num, den
end

function tight_zz_ratio_to_param(
  num::Nemo.ZZMPolyRingElem, den::Nemo.ZZMPolyRingElem, vars::Vector{Int}
)
  iszero(num) && return zero(ParameterScalar)
  num == den && return one(ParameterScalar)
  num == -den && return -one(ParameterScalar)
  g = gcd(num, den)
  if !isone(g)
    num = Nemo.divexact(num, g)
    den = Nemo.divexact(den, g)
  end
  p_qq = tight_zz_to_qqpoly(num, vars)
  q_qq = tight_zz_to_qqpoly(den, vars)
  return ParameterScalar(p_qq // q_qq)
end

function param_clear_rows_real(
  A::AbstractMatrix{ParameterScalar},
  B::Union{Nothing,AbstractVecOrMat{ParameterScalar}},
  vars::Vector{Int},
  R_zz,
)
  m, n = size(A)
  nb = isnothing(B) ? 0 : (B isa AbstractVector ? 1 : size(B, 2))
  E = typeof(zero(R_zz))
  M = fill(zero(R_zz), m, n + nb)
  nums = Vector{E}(undef, n + nb)
  dens = Vector{E}(undef, n + nb)
  for i in 1:m
    row_lcm = one(R_zz)
    for j in 1:n
      v = A[i, j]
      if iszero(v)
        nums[j] = zero(R_zz)
        dens[j] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(v, vars, R_zz)
        nums[j] = num
        dens[j] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
    end
    for j in 1:nb
      v = B isa AbstractVector ? B[i] : B[i, j]
      col = n + j
      if iszero(v)
        nums[col] = zero(R_zz)
        dens[col] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(v, vars, R_zz)
        nums[col] = num
        dens[col] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
    end
    for j in 1:(n + nb)
      iszero(nums[j]) && continue
      M[i, j] = dens[j] == row_lcm ? nums[j] : nums[j] * Nemo.divexact(row_lcm, dens[j])
    end
  end
  return M
end

function param_clear_rows_complex(
  A::AbstractMatrix{Complex{ParameterScalar}},
  B::Union{Nothing,AbstractVecOrMat{Complex{ParameterScalar}}},
  vars::Vector{Int},
  R_zz,
)
  m, n = size(A)
  nb = isnothing(B) ? 0 : (B isa AbstractVector ? 1 : size(B, 2))
  E = typeof(zero(R_zz))
  M = fill(zero(R_zz), 2 * m, 2 * n + nb)
  re_nums = Vector{E}(undef, n + nb)
  re_dens = Vector{E}(undef, n + nb)
  im_nums = Vector{E}(undef, n + nb)
  im_dens = Vector{E}(undef, n + nb)
  for i in 1:m
    row_lcm = one(R_zz)
    for j in 1:n
      v = A[i, j]
      r, iv = real(v), imag(v)
      if iszero(r)
        re_nums[j] = zero(R_zz)
        re_dens[j] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(r, vars, R_zz)
        re_nums[j] = num
        re_dens[j] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
      if iszero(iv)
        im_nums[j] = zero(R_zz)
        im_dens[j] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(iv, vars, R_zz)
        im_nums[j] = num
        im_dens[j] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
    end
    for j in 1:nb
      v = B isa AbstractVector ? B[i] : B[i, j]
      col = n + j
      r, iv = real(v), imag(v)
      if iszero(r)
        re_nums[col] = zero(R_zz)
        re_dens[col] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(r, vars, R_zz)
        re_nums[col] = num
        re_dens[col] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
      if iszero(iv)
        im_nums[col] = zero(R_zz)
        im_dens[col] = one(R_zz)
      else
        num, den = param_to_tight_zz_pair(iv, vars, R_zz)
        im_nums[col] = num
        im_dens[col] = den
        isone(den) || (row_lcm = lcm(row_lcm, den))
      end
    end
    for j in 1:n
      if !iszero(re_nums[j])
        zre = if re_dens[j] == row_lcm
          re_nums[j]
        else
          re_nums[j] * Nemo.divexact(row_lcm, re_dens[j])
        end
        M[2 * i - 1, 2 * j - 1] = zre
        M[2 * i, 2 * j] = zre
      end
      if !iszero(im_nums[j])
        zim = if im_dens[j] == row_lcm
          im_nums[j]
        else
          im_nums[j] * Nemo.divexact(row_lcm, im_dens[j])
        end
        M[2 * i - 1, 2 * j] = -zim
        M[2 * i, 2 * j - 1] = zim
      end
    end
    for j in 1:nb
      col = n + j
      if !iszero(re_nums[col])
        M[2 * i - 1, 2 * n + j] = if re_dens[col] == row_lcm
          re_nums[col]
        else
          re_nums[col] * Nemo.divexact(row_lcm, re_dens[col])
        end
      end
      if !iszero(im_nums[col])
        M[2 * i, 2 * n + j] = if im_dens[col] == row_lcm
          im_nums[col]
        else
          im_nums[col] * Nemo.divexact(row_lcm, im_dens[col])
        end
      end
    end
  end
  return M
end

function zzmpoly_bareiss_rref!(M::Matrix{E}, ncols::Int) where {E}
  m, total = size(M)
  R_zz = Nemo.parent(M[1, 1])
  pivots = Int[]
  row = 1
  prev_piv = one(R_zz)
  for col in 1:ncols
    row > m && break
    best_r = 0
    best_len = typemax(Int)
    best_deg = typemax(Int)
    for r in row:m
      v = M[r, col]
      iszero(v) && continue
      lv = length(v)
      dv = Nemo.total_degree(v)
      if lv < best_len || (lv == best_len && dv < best_deg)
        best_r = r
        best_len = lv
        best_deg = dv
      end
    end
    best_r == 0 && continue
    if best_r != row
      for j in 1:total
        M[row, j], M[best_r, j] = M[best_r, j], M[row, j]
      end
    end
    piv = M[row, col]
    for i in 1:m
      i == row && continue
      fac = M[i, col]
      if iszero(fac)
        if piv != prev_piv
          for j in 1:total
            v = M[i, j]
            iszero(v) && continue
            M[i, j] = isone(prev_piv) ? piv * v : Nemo.divexact(piv * v, prev_piv)
          end
        end
      else
        M[i, col] = zero(R_zz)
        for j in 1:total
          j == col && continue
          v = M[i, j]
          rv = M[row, j]
          (iszero(v) && iszero(rv)) && continue
          num = iszero(v) ? -(fac * rv) : (iszero(rv) ? piv * v : piv * v - fac * rv)
          M[i, j] = if iszero(num)
            zero(R_zz)
          else
            isone(prev_piv) ? num : Nemo.divexact(num, prev_piv)
          end
        end
      end
    end
    push!(pivots, col)
    prev_piv = piv
    row += 1
  end
  return pivots, prev_piv
end

function param_complex_null_from_real(raw::Vector{Vector{ParameterScalar}}, n::Int)
  T = Complex{ParameterScalar}
  target = length(raw) ÷ 2
  target == 0 && return Vector{T}[]
  selected = Vector{T}[]
  pivots = Int[]
  basis_rows = Vector{Vector{T}}()
  for vec_r in raw
    length(selected) == target && break
    v = T[T(vec_r[2 * i - 1], vec_r[2 * i]) for i in 1:n]
    w = copy(v)
    for (p, brow) in zip(pivots, basis_rows)
      f = w[p]
      iszero(f) && continue
      for i in eachindex(w)
        w[i] -= f * brow[i]
      end
    end
    p = findfirst(!iszero, w)
    isnothing(p) && continue
    inv_p = inv(w[p])
    for i in eachindex(w)
      w[i] *= inv_p
    end
    push!(pivots, p)
    push!(basis_rows, w)
    push!(selected, v)
  end
  return selected
end

function flint_solve(
  A::AbstractMatrix{ParameterScalar}, B::AbstractVecOrMat{ParameterScalar}
)
  vars = param_active_vars(A, B)
  if isempty(vars)
    A_r = param_to_rat_matrix(A)
    if B isa AbstractVector
      b_r = Rational{BigInt}[param_to_rat(v) for v in B]
      return ParameterScalar[ParameterScalar(v) for v in flint_solve(A_r, b_r)]
    end
    B_r = param_to_rat_matrix(B)
    sol_r = flint_solve(A_r, B_r)
    return ParameterScalar[
      ParameterScalar(sol_r[i, j]) for i in axes(sol_r, 1), j in axes(sol_r, 2)
    ]
  end
  n = size(A, 1)
  ncols = B isa AbstractVector ? 1 : size(B, 2)
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_real(A, B, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, n)
  length(pivots) == n || throw(ArgumentError("exact linear system is singular"))
  if B isa AbstractVector
    return ParameterScalar[tight_zz_ratio_to_param(M[i, n + 1], det_piv, vars) for i in 1:n]
  end
  out = Matrix{ParameterScalar}(undef, n, ncols)
  for j in 1:ncols, i in 1:n
    out[i, j] = tight_zz_ratio_to_param(M[i, n + j], det_piv, vars)
  end
  return out
end

function flint_solve(
  A::AbstractMatrix{Complex{ParameterScalar}}, B::AbstractVecOrMat{Complex{ParameterScalar}}
)
  T = Complex{ParameterScalar}
  vars = param_active_vars(A, B)
  if isempty(vars)
    A_r = param_to_rat_matrix(A)
    if B isa AbstractVector
      b_r = Complex{Rational{BigInt}}[
        Complex{Rational{BigInt}}(param_to_rat(real(v)), param_to_rat(imag(v))) for v in B
      ]
      sol_r = flint_solve(A_r, b_r)
      return T[T(ParameterScalar(real(v)), ParameterScalar(imag(v))) for v in sol_r]
    end
    B_r = param_to_rat_matrix(B)
    sol_r = flint_solve(A_r, B_r)
    return T[
      T(ParameterScalar(real(sol_r[i, j])), ParameterScalar(imag(sol_r[i, j]))) for
      i in axes(sol_r, 1), j in axes(sol_r, 2)
    ]
  end
  n = size(A, 1)
  ncols = B isa AbstractVector ? 1 : size(B, 2)
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_complex(A, B, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, 2 * n)
  length(pivots) == 2 * n || throw(ArgumentError("exact linear system is singular"))
  if B isa AbstractVector
    return T[
      T(
        tight_zz_ratio_to_param(M[2 * i - 1, 2 * n + 1], det_piv, vars),
        tight_zz_ratio_to_param(M[2 * i, 2 * n + 1], det_piv, vars),
      ) for i in 1:n
    ]
  end
  out = Matrix{T}(undef, n, ncols)
  for j in 1:ncols, i in 1:n
    out[i, j] = T(
      tight_zz_ratio_to_param(M[2 * i - 1, 2 * n + j], det_piv, vars),
      tight_zz_ratio_to_param(M[2 * i, 2 * n + j], det_piv, vars),
    )
  end
  return out
end

function flint_rref_solve(
  A::AbstractMatrix{ParameterScalar},
  b::AbstractVector{ParameterScalar};
  need_nullspace::Bool=true,
)
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :)) || !iszero(b[i])]
  if isempty(nz_rows)
    Z_full = if need_nullspace
      Matrix{ParameterScalar}(LinearAlgebra.I, n, n)
    else
      exact_zeros(ParameterScalar, n, 0)
    end
    return true, exact_zeros(ParameterScalar, n), Z_full
  end
  Anz = A[nz_rows, :]
  bnz = b[nz_rows]
  vars = param_active_vars(Anz, bnz)
  if isempty(vars)
    ok, x_r, Z_r = flint_rref_solve(
      param_to_rat_matrix(Anz),
      Rational{BigInt}[param_to_rat(v) for v in bnz];
      need_nullspace=need_nullspace,
    )
    ok || return false, exact_zeros(ParameterScalar, n), exact_zeros(ParameterScalar, n, 0)
    x = ParameterScalar[ParameterScalar(v) for v in x_r]
    Z = ParameterScalar[ParameterScalar(Z_r[i, j]) for i in axes(Z_r, 1), j in axes(Z_r, 2)]
    return true, x, Z
  end
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_real(Anz, bnz, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, n)
  rows = length(nz_rows)
  for i in (length(pivots) + 1):rows
    iszero(M[i, n + 1]) ||
      return false, exact_zeros(ParameterScalar, n), exact_zeros(ParameterScalar, n, 0)
  end
  x = exact_zeros(ParameterScalar, n)
  for (row, col) in pairs(pivots)
    x[col] = tight_zz_ratio_to_param(M[row, n + 1], det_piv, vars)
  end
  need_nullspace || return true, x, exact_zeros(ParameterScalar, n, 0)
  is_pivot = falses(n)
  for col in pivots
    is_pivot[col] = true
  end
  free_cols = Int[col for col in 1:n if !is_pivot[col]]
  Z = exact_zeros(ParameterScalar, n, length(free_cols))
  for (k, free_col) in pairs(free_cols)
    Z[free_col, k] = one(ParameterScalar)
    for (row, pcol) in pairs(pivots)
      v = M[row, free_col]
      iszero(v) || (Z[pcol, k] = tight_zz_ratio_to_param(-v, det_piv, vars))
    end
  end
  return true, x, Z
end

function flint_rref_solve(
  A::AbstractMatrix{Complex{ParameterScalar}},
  b::AbstractVector{Complex{ParameterScalar}};
  need_nullspace::Bool=true,
)
  T = Complex{ParameterScalar}
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :)) || !iszero(b[i])]
  if isempty(nz_rows)
    Z_full = need_nullspace ? Matrix{T}(LinearAlgebra.I, n, n) : exact_zeros(T, n, 0)
    return true, exact_zeros(T, n), Z_full
  end
  Anz = A[nz_rows, :]
  bnz = b[nz_rows]
  vars = param_active_vars(Anz, bnz)
  if isempty(vars)
    b_r = Complex{Rational{BigInt}}[
      Complex{Rational{BigInt}}(param_to_rat(real(v)), param_to_rat(imag(v))) for v in bnz
    ]
    ok, x_r, Z_r = flint_rref_solve(
      param_to_rat_matrix(Anz), b_r; need_nullspace=need_nullspace
    )
    ok || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
    x = T[T(ParameterScalar(real(v)), ParameterScalar(imag(v))) for v in x_r]
    Z = T[
      T(ParameterScalar(real(Z_r[i, j])), ParameterScalar(imag(Z_r[i, j]))) for
      i in axes(Z_r, 1), j in axes(Z_r, 2)
    ]
    return true, x, Z
  end
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_complex(Anz, bnz, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, 2 * n)
  rows = 2 * length(nz_rows)
  for i in (length(pivots) + 1):rows
    iszero(M[i, 2 * n + 1]) || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
  end
  x_real = exact_zeros(ParameterScalar, 2 * n)
  for (row, col) in pairs(pivots)
    x_real[col] = tight_zz_ratio_to_param(M[row, 2 * n + 1], det_piv, vars)
  end
  x = T[T(x_real[2 * i - 1], x_real[2 * i]) for i in 1:n]
  need_nullspace || return true, x, exact_zeros(T, n, 0)
  is_pivot = falses(2 * n)
  for col in pivots
    is_pivot[col] = true
  end
  raw = Vector{ParameterScalar}[]
  for free_col in 1:(2 * n)
    is_pivot[free_col] && continue
    vec_r = exact_zeros(ParameterScalar, 2 * n)
    vec_r[free_col] = one(ParameterScalar)
    for (row, pcol) in pairs(pivots)
      v = M[row, free_col]
      iszero(v) || (vec_r[pcol] = tight_zz_ratio_to_param(-v, det_piv, vars))
    end
    push!(raw, vec_r)
  end
  cols = param_complex_null_from_real(raw, n)
  Z = exact_zeros(T, n, length(cols))
  for (j, col) in pairs(cols)
    Z[:, j] = col
  end
  return true, x, Z
end

function flint_nullspace(A::AbstractMatrix{ParameterScalar})
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :))]
  if isempty(nz_rows)
    return [
      Vector{ParameterScalar}(Matrix{ParameterScalar}(LinearAlgebra.I, n, n)[:, j]) for
      j in 1:n
    ]
  end
  Anz = A[nz_rows, :]
  vars = param_active_vars(Anz)
  if isempty(vars)
    ker_r = flint_nullspace(param_to_rat_matrix(Anz))
    return Vector{ParameterScalar}[
      ParameterScalar[ParameterScalar(v) for v in col] for col in ker_r
    ]
  end
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_real(Anz, nothing, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, n)
  is_pivot = falses(n)
  for col in pivots
    is_pivot[col] = true
  end
  kernel = Vector{ParameterScalar}[]
  for free_col in 1:n
    is_pivot[free_col] && continue
    v = exact_zeros(ParameterScalar, n)
    v[free_col] = one(ParameterScalar)
    for (row, pcol) in pairs(pivots)
      val = M[row, free_col]
      iszero(val) || (v[pcol] = tight_zz_ratio_to_param(-val, det_piv, vars))
    end
    push!(kernel, v)
  end
  return kernel
end

function flint_nullspace(A::AbstractMatrix{Complex{ParameterScalar}})
  T = Complex{ParameterScalar}
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :))]
  if isempty(nz_rows)
    return [Vector{T}(Matrix{T}(LinearAlgebra.I, n, n)[:, j]) for j in 1:n]
  end
  Anz = A[nz_rows, :]
  vars = param_active_vars(Anz)
  if isempty(vars)
    ker_r = flint_nullspace(param_to_rat_matrix(Anz))
    return Vector{T}[
      T[T(ParameterScalar(real(v)), ParameterScalar(imag(v))) for v in col] for col in ker_r
    ]
  end
  R_zz = tight_zz_ring(length(vars))
  M = param_clear_rows_complex(Anz, nothing, vars, R_zz)
  pivots, det_piv = zzmpoly_bareiss_rref!(M, 2 * n)
  is_pivot = falses(2 * n)
  for col in pivots
    is_pivot[col] = true
  end
  raw = Vector{ParameterScalar}[]
  for free_col in 1:(2 * n)
    is_pivot[free_col] && continue
    vec_r = exact_zeros(ParameterScalar, 2 * n)
    vec_r[free_col] = one(ParameterScalar)
    for (row, pcol) in pairs(pivots)
      val = M[row, free_col]
      iszero(val) || (vec_r[pcol] = tight_zz_ratio_to_param(-val, det_piv, vars))
    end
    push!(raw, vec_r)
  end
  return param_complex_null_from_real(raw, n)
end

function flint_row_basis(A::AbstractMatrix{ParameterScalar})
  vars = param_active_vars(A)
  if isempty(vars)
    return flint_row_basis(param_to_rat_matrix(A))
  end
  R_zz = tight_zz_ring(length(vars))
  Mt = param_clear_rows_real(Matrix{ParameterScalar}(transpose(A)), nothing, vars, R_zz)
  pivots, _ = zzmpoly_bareiss_rref!(Mt, size(A, 1))
  return pivots
end

function flint_row_basis(A::AbstractMatrix{Complex{ParameterScalar}})
  vars = param_active_vars(A)
  if isempty(vars)
    return flint_row_basis(param_to_rat_matrix(A))
  end
  R_zz = tight_zz_ring(length(vars))
  Mt = param_clear_rows_complex(
    Matrix{Complex{ParameterScalar}}(transpose(A)), nothing, vars, R_zz
  )
  pivots, _ = zzmpoly_bareiss_rref!(Mt, 2 * size(A, 1))
  rows = Int[]
  for col in pivots
    idx = (col + 1) ÷ 2
    (isempty(rows) || rows[end] != idx) && push!(rows, idx)
  end
  return rows
end

function param_eval_at_point(x::ParameterScalar, pt::Vector{Nemo.QQFieldElem})
  den = Nemo.evaluate(denominator(x.value), pt)
  iszero(den) && return nothing
  num = Nemo.evaluate(numerator(x.value), pt)
  return Rational{BigInt}(num) // Rational{BigInt}(den)
end

function param_eval_matrix_at_point(
  M::AbstractMatrix{Complex{ParameterScalar}}, pt::Vector{Nemo.QQFieldElem}
)
  m, n = size(M)
  out = exact_zeros(Complex{Rational{BigInt}}, m, n)
  for j in 1:n, i in 1:m
    v = M[i, j]
    re = param_eval_at_point(real(v), pt)
    imv = param_eval_at_point(imag(v), pt)
    (isnothing(re) || isnothing(imv)) && return nothing
    out[i, j] = Complex{Rational{BigInt}}(re, imv)
  end
  return out
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{Complex{ParameterScalar}},
  Fa::Vector{Matrix{Complex{ParameterScalar}}},
  ::Type{ParameterScalar};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{Complex{ParameterScalar}}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
)
  d = length(Fa)
  d == 0 && return nothing, nothing
  pts = (
    fill(Nemo.QQ(1), MAXIMUM_PARAMETERS),
    Nemo.QQFieldElem[Nemo.QQ(2 * k + 1, k + 2) for k in 1:MAXIMUM_PARAMETERS],
  )
  pb_maj = exact_matrix_majorant(Pb, ParameterScalar)
  fa_majs = ParameterScalar[exact_matrix_majorant(Fk, ParameterScalar) for Fk in Fa]
  for pt in pts
    Pb_r = param_eval_matrix_at_point(Pb, pt)
    isnothing(Pb_r) && continue
    Fa_r = Matrix{Complex{Rational{BigInt}}}[]
    ok_all = true
    for Fk in Fa
      Fk_r = param_eval_matrix_at_point(Fk, pt)
      if isnothing(Fk_r)
        ok_all = false
        break
      end
      push!(Fa_r, Fk_r)
    end
    ok_all || continue
    W_r = if isnothing(cover_target)
      nothing
    else
      param_eval_matrix_at_point(cover_target, pt)
    end
    u_r, _ = exact_numeric_psd_search(
      Pb_r, Fa_r, Rational{BigInt}; mode=mode, cover_target=W_r
    )
    isnothing(u_r) && continue
    u_const = ParameterScalar[ParameterScalar(v) for v in u_r]
    if exact_is_psd_safe(exact_eval_pencil(Pb, Fa, u_const), ParameterScalar)
      return u_const, nothing
    end
    if !iszero(pb_maj)
      u_scaled = ParameterScalar[]
      for k in 1:d
        if iszero(u_r[k]) || iszero(fa_majs[k])
          push!(u_scaled, ParameterScalar(u_r[k]))
        else
          s_pt = param_eval_at_point(pb_maj / fa_majs[k], pt)
          if !isnothing(s_pt) && !iszero(s_pt)
            push!(u_scaled, ParameterScalar(u_r[k] / s_pt) * (pb_maj / fa_majs[k]))
          else
            push!(u_scaled, ParameterScalar(u_r[k]))
          end
        end
      end
      if exact_is_psd_safe(exact_eval_pencil(Pb, Fa, u_scaled), ParameterScalar)
        return u_scaled, nothing
      end
    end
  end
  return nothing, nothing
end
