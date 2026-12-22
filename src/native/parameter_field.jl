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
  return hash(param_to_rat(a), h)
end

function is_constant_fraction(a::ParameterScalar)
  return Nemo.is_constant(numerator(a.value)) && Nemo.is_constant(denominator(a.value))
end

function exact_bit_height(a::ParameterScalar)
  return length(numerator(a.value)) + length(denominator(a.value))
end

function poly_abs_majorant(p::Nemo.QQMPolyRingElem)
  ctx = Nemo.MPolyBuildCtx(Nemo.parent(p))
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    Nemo.push_term!(ctx, abs(c), e)
  end
  return Nemo.finish(ctx)
end

function exact_scalar_majorant(a::ParameterScalar)
  iszero(a) && return zero(ParameterScalar)
  num = poly_abs_majorant(numerator(a.value))
  den = denominator(a.value)
  den_pos = definite_sign(den, a) < 0 ? -den : den
  return ParameterScalar(num // den_pos)
end

function poly_active_vars(p::Nemo.QQMPolyRingElem)
  return Int[i for i in 1:MAXIMUM_PARAMETERS if Nemo.degree(p, i) > 0]
end

function sample_positive_sign_hint(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  hint = 0
  pt = fill(Nemo.QQ(1), MAXIMUM_PARAMETERS)
  function probe!()
    s = Nemo.sign(Int, Nemo.evaluate(p, pt))
    s == 0 && return false
    hint == 0 && (hint=s; return false)
    return s != hint
  end
  probe!() && return 0
  for v in vars
    for val in
        (Nemo.QQ(8), Nemo.QQ(1, 8), Nemo.QQ(3), Nemo.QQ(1, 3), Nemo.QQ(27), Nemo.QQ(1, 27))
      pt[v] = val
      probe!() && return 0
    end
    pt[v] = Nemo.QQ(1)
  end
  for (idx, v) in pairs(vars)
    pt[v] = Nemo.QQ(100 + 37 * idx, 100)
  end
  probe!() && return 0
  return hint
end

function univariate_sign_positive_ray(p::Nemo.QQMPolyRingElem, var::Int)
  deg = Nemo.degree(p, var)
  deg == 0 && return Nemo.sign(Int, Nemo.constant_coefficient(p))
  R_uni, _ = Nemo.polynomial_ring(Nemo.QQ, :t; cached=true)
  coeffs = fill(Nemo.QQ(0), deg + 1)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    coeffs[e[var] + 1] += c
  end
  g = R_uni(coeffs)
  iszero(g) && return 0
  val = Nemo.evaluate(g, Nemo.QQ(1))
  iszero(val) && return 0
  any(r -> Nemo.is_real(r) && r > 0, Nemo.roots(Nemo.QQBarField(), g)) && return 0
  return Nemo.sign(Int, val)
end

function quadratic_pd_positive_orthant(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  nv = length(vars)
  (nv > 1 && Nemo.total_degree(p) == 2) || return false
  pos = Dict{Int,Int}(v => i for (i, v) in pairs(vars))
  R_rat = Rational{BigInt}
  M = exact_zeros(R_rat, nv + 1, nv + 1)
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    q = R_rat(c)
    nz = Int[v for v in vars if e[v] > 0]
    if isempty(nz)
      M[1, 1] += q
    elseif length(nz) == 1
      i = pos[nz[1]] + 1
      if e[nz[1]] == 1
        h = q // 2
        M[1, i] += h
        M[i, 1] += h
      else
        M[i, i] += q
      end
    else
      i, j = pos[nz[1]] + 1, pos[nz[2]] + 1
      h = q // 2
      M[i, j] += h
      M[j, i] += h
    end
  end
  M_sub = Matrix{R_rat}(M[2:(nv + 1), 2:(nv + 1)])
  all(i -> iszero(M[1, i]), 1:(nv + 1)) && return exact_is_positive_definite(M_sub, R_rat)
  exact_is_positive_definite(M, R_rat) && return true
  if all(i -> M[1, i] >= 0, 1:(nv + 1))
    exact_is_positive_definite(M_sub, R_rat) && return true
    exact_is_psd(M_sub, R_rat) && any(i -> M[1, i] > 0, 1:(nv + 1)) && return true
  end
  return false
end

function polya_positive_orthant(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  (
    length(vars) <= 5 && Nemo.total_degree(p) <= 4 && !iszero(p) && Nemo.is_homogeneous(p)
  ) || return false
  R_ring = Nemo.parent(p)
  lin = sum(v -> Nemo.gen(R_ring, v), vars)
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

function homogeneous_slices(p::Nemo.QQMPolyRingElem)
  R_ring = Nemo.parent(p)
  by_deg = Dict{Int,Nemo.MPolyBuildCtx{Nemo.QQMPolyRingElem}}()
  for (c, e) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    ctx = get!(() -> Nemo.MPolyBuildCtx(R_ring), by_deg, sum(e))
    Nemo.push_term!(ctx, c, e)
  end
  return Nemo.QQMPolyRingElem[
    Nemo.finish(ctx) for (_, ctx) in sort!(collect(by_deg); by=first)
  ]
end

function is_positive_homogeneous_orthant(q::Nemo.QQMPolyRingElem, vars::Vector{Int})
  return quadratic_pd_positive_orthant(q, vars) || polya_positive_orthant(q, vars)
end

function positive_by_slices(q::Nemo.QQMPolyRingElem)
  slices = homogeneous_slices(q)
  length(slices) <= 1 && return false
  any_pos = false
  for s in slices
    iszero(s) && continue
    if all(c -> Nemo.sign(Int, c) >= 0, Nemo.coefficients(s))
      any(c -> Nemo.sign(Int, c) > 0, Nemo.coefficients(s)) && (any_pos = true)
      continue
    end
    is_positive_homogeneous_orthant(s, poly_active_vars(s)) || return false
    any_pos = true
  end
  return any_pos
end

function direct_definite_sign(p::Nemo.QQMPolyRingElem, vars::Vector{Int})
  iszero(p) && return 0, true
  s0 = Nemo.sign(Int, Nemo.leading_coefficient(p))
  all(c -> Nemo.sign(Int, c) == s0, Nemo.coefficients(p)) && return s0, false
  isempty(vars) && return s0, false
  if length(vars) == 1
    s_uni = univariate_sign_positive_ray(p, vars[1])
    return s_uni, s_uni == 0
  end
  hint = sample_positive_sign_hint(p, vars)
  hint == 0 && return 0, true
  q = hint < 0 ? -p : p
  if is_positive_homogeneous_orthant(q, vars) || positive_by_slices(q)
    return hint, false
  end
  return 0, false
end

function definite_sign(p::Nemo.QQMPolyRingElem, a::ParameterScalar)
  s, falsified = direct_definite_sign(p, poly_active_vars(p))
  s != 0 && return s
  falsified && throw(ParameterSignError(a))
  fac = Nemo.factor(p)
  s_tot = Nemo.sign(Int, Nemo.constant_coefficient(Nemo.unit(fac)))
  for (f, mult) in fac
    sf, _ = direct_definite_sign(f, poly_active_vars(f))
    sf == 0 && throw(ParameterSignError(a))
    isodd(mult) && (s_tot *= sf)
  end
  return s_tot
end

function parameter_sign(a::ParameterScalar)
  iszero(a) && return 0
  return definite_sign(numerator(a.value), a) * definite_sign(denominator(a.value), a)
end

exact_sign(a::ParameterScalar) = parameter_sign(a)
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
  cone_matrix::Matrix{Rational{BigInt}}
  cone_inverse::Matrix{Rational{BigInt}}
end

function ParameterCoefficients(parameters::Vector{Symbolics.Num}, signs::Vector{Int})
  n = length(parameters)
  M = exact_zeros(Rational{BigInt}, n, n)
  for i in 1:n
    M[i, i] = Rational{BigInt}(signs[i])
  end
  return ParameterCoefficients(parameters, M, copy(M))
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

function subsets_of_size!(
  out::Vector{Vector{Int}}, cur::Vector{Int}, n::Int, k::Int, start::Int
)
  if length(cur) == k
    push!(out, copy(cur))
    return out
  end
  for i in start:(n - (k - length(cur)) + 1)
    push!(cur, i)
    subsets_of_size!(out, cur, n, k, i + 1)
    pop!(cur)
  end
  return out
end

function subsets_of_size(n::Int, k::Int)
  return subsets_of_size!(Vector{Int}[], Int[], n, k, 1)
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
  isempty(exact_nullspace(Matrix(transpose(A)))) ||
    throw(ArgumentError("positivity assumptions must be linearly independent"))
  I_n = Matrix{Rational{BigInt}}(LinearAlgebra.I, n, n)
  for kept in subsets_of_size(n, n - m)
    M = exact_zeros(Rational{BigInt}, n, n)
    M[1:m, :] = A
    for (r, j) in pairs(kept)
      M[m + r, j] = Rational{BigInt}(signs[j])
    end
    isempty(exact_nullspace(M)) || continue
    Minv = exact_solve(M, I_n)
    if all(r -> all(c -> signs[r] * Minv[r, c] >= 0, 1:n), 1:n)
      return ParameterCoefficients(parameters, M, Minv)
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
  values = T[
    T(sum(c -> if iszero(coefficients.cone_inverse[r, c])
      zero(ParameterScalar)
    else
      ParameterScalar(coefficients.cone_inverse[r, c]) * ys[c]
    end, 1:n)) for r in 1:n
  ]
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
  acc = zero(SQA.CNum)
  for (j, p) in pairs(coefficients.parameters)
    q = coefficients.cone_matrix[i, j]
    iszero(q) || (acc += convert(SQA.CNum, q) * convert(SQA.CNum, p))
  end
  return acc
end

function parameter_polynomial(coefficients::ParameterCoefficients, p::Nemo.QQMPolyRingElem)
  terms = SQA.CNum[
    parameter_term(coefficients, i) for i in eachindex(coefficients.parameters)
  ]
  result = zero(SQA.CNum)
  for (q, exponents) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
    term = convert(SQA.CNum, Rational{BigInt}(q))
    for (i, e) in pairs(exponents)
      iszero(e) || (term *= terms[i]^e)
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
    (Nemo.is_constant(d) || d in seen_raw) && continue
    push!(seen_raw, d)
    for (f, _) in Nemo.factor(d)
      Nemo.is_constant(f) && continue
      g = f * inv(Nemo.leading_coefficient(f))
      any(==(g), factors) || push!(factors, g)
    end
  end
  return factors
end

function flint_use_linear(
  ::Type{<:Union{ParameterScalar,Complex{ParameterScalar}}}, m::Int, n::Int
)
  return m >= 2 && n >= 2
end

function param_is_constant(A::AbstractArray{ParameterScalar})
  return all(is_constant_fraction, A)
end

function param_is_constant(A::AbstractArray{Complex{ParameterScalar}})
  return all(z -> is_constant_fraction(real(z)) && is_constant_fraction(imag(z)), A)
end

function param_to_rat(x::ParameterScalar)
  return Rational{BigInt}(Nemo.constant_coefficient(numerator(x.value))) //
         Rational{BigInt}(Nemo.constant_coefficient(denominator(x.value)))
end

function param_to_rat(z::Complex{ParameterScalar})
  return Complex{Rational{BigInt}}(param_to_rat(real(z)), param_to_rat(imag(z)))
end

rat_to_param(x::Rational{BigInt}) = ParameterScalar(x)
function rat_to_param(z::Complex{Rational{BigInt}})
  return Complex{ParameterScalar}(ParameterScalar(real(z)), ParameterScalar(imag(z)))
end

param_to_rat_array(A::AbstractArray) = map(param_to_rat, A)
rat_to_param_array(A::AbstractArray) = map(rat_to_param, A)

function param_to_nemo(A::AbstractVecOrMat{ParameterScalar})
  m, n = size(A, 1), size(A, 2)
  M = Nemo.zero_matrix(parameter_field(), m, n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    iszero(v) || (M[i, j] = v.value)
  end
  return M
end

function flint_solve(
  A::AbstractMatrix{ParameterScalar}, B::AbstractVecOrMat{ParameterScalar}
)
  if param_is_constant(A) && param_is_constant(B)
    return rat_to_param_array(flint_solve(param_to_rat_array(A), param_to_rat_array(B)))
  end
  ok, X = Nemo.can_solve_with_solution(param_to_nemo(A), param_to_nemo(B); side=:right)
  ok || throw(ArgumentError("exact linear system is singular"))
  out = similar(B, ParameterScalar)
  for j in axes(B, 2), i in axes(B, 1)
    out[i, j] = ParameterScalar(X[i, j])
  end
  return out
end

function flint_solve(
  A::AbstractMatrix{Complex{ParameterScalar}}, B::AbstractVecOrMat{Complex{ParameterScalar}}
)
  return unrealify_rhs(flint_solve(realify_matrix(A), realify_rhs(B)))
end

function flint_rref_solve(
  A::AbstractMatrix{ParameterScalar},
  b::AbstractVector{ParameterScalar},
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
  Anz, bnz = A[nz_rows, :], b[nz_rows]
  if param_is_constant(Anz) && param_is_constant(bnz)
    ok, x_r, Z_r = flint_rref_solve(
      param_to_rat_array(Anz), param_to_rat_array(bnz), need_nullspace
    )
    ok || return false, exact_zeros(ParameterScalar, n), exact_zeros(ParameterScalar, n, 0)
    return true, rat_to_param_array(x_r), rat_to_param_array(Z_r)
  end
  if need_nullspace
    ok, x_mat, K_mat = Nemo.can_solve_with_solution_and_kernel(
      param_to_nemo(Anz), param_to_nemo(bnz); side=:right
    )
    ok || return false, exact_zeros(ParameterScalar, n), exact_zeros(ParameterScalar, n, 0)
    x = ParameterScalar[ParameterScalar(x_mat[i, 1]) for i in 1:n]
    Z = ParameterScalar[ParameterScalar(K_mat[i, j]) for i in 1:n, j in 1:Nemo.ncols(K_mat)]
    return true, x, Z
  end
  ok, x_mat = Nemo.can_solve_with_solution(
    param_to_nemo(Anz), param_to_nemo(bnz); side=:right
  )
  ok || return false, exact_zeros(ParameterScalar, n), exact_zeros(ParameterScalar, n, 0)
  return true,
  ParameterScalar[ParameterScalar(x_mat[i, 1]) for i in 1:n],
  exact_zeros(ParameterScalar, n, 0)
end

function flint_rref_solve(
  A::AbstractMatrix{Complex{ParameterScalar}},
  b::AbstractVector{Complex{ParameterScalar}},
  need_nullspace::Bool=true,
)
  T = Complex{ParameterScalar}
  n = size(A, 2)
  ok, xr, Zr = flint_rref_solve(realify_matrix(A), realify_rhs(b), need_nullspace)
  ok || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
  x = unrealify_rhs(xr)
  need_nullspace || return true, x, exact_zeros(T, n, 0)
  real_cols = Vector{ParameterScalar}[Zr[:, j] for j in axes(Zr, 2)]
  return true, x, exact_columns(T, n, complex_null_from_real(real_cols))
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
  if param_is_constant(Anz)
    return Vector{ParameterScalar}[
      rat_to_param_array(col) for col in flint_nullspace(param_to_rat_array(Anz))
    ]
  end
  r, N = Nemo.nullspace(param_to_nemo(Anz))
  return Vector{ParameterScalar}[
    ParameterScalar[ParameterScalar(N[i, j]) for i in 1:n] for j in 1:r
  ]
end

function flint_nullspace(A::AbstractMatrix{Complex{ParameterScalar}})
  return complex_null_from_real(flint_nullspace(realify_matrix(A)))
end

function flint_row_basis(A::AbstractMatrix{ParameterScalar})
  param_is_constant(A) && return flint_row_basis(param_to_rat_array(A))
  rk, Rmat = Nemo.rref(transpose(param_to_nemo(A)))
  rows = Int[]
  m = size(A, 1)
  col = 1
  for i in 1:rk
    while col <= m && iszero(Rmat[i, col])
      col += 1
    end
    col <= m && push!(rows, col)
    col += 1
  end
  return rows
end

function flint_row_basis(A::AbstractMatrix{Complex{ParameterScalar}})
  return unique!(Int[(c + 1) ÷ 2 for c in flint_row_basis(realify_matrix(A))])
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

function try_matrix_majorants(
  Pb::AbstractMatrix{Complex{ParameterScalar}}, Fa::Vector{Matrix{Complex{ParameterScalar}}}
)
  try
    return (
      exact_matrix_majorant(Pb, ParameterScalar),
      ParameterScalar[exact_matrix_majorant(Fk, ParameterScalar) for Fk in Fa],
    )
  catch error
    error isa ParameterSignError && return nothing
    rethrow()
  end
end

function scale_numeric_candidate(
  u_r::Vector{Rational{BigInt}},
  pb_maj::ParameterScalar,
  fa_majs::Vector{ParameterScalar},
  pt::Vector{Nemo.QQFieldElem},
)
  pb_pt = param_eval_at_point(pb_maj, pt)
  u_scaled = Vector{ParameterScalar}(undef, length(u_r))
  for k in eachindex(u_r)
    if iszero(u_r[k]) || iszero(fa_majs[k]) || isnothing(pb_pt) || iszero(pb_pt)
      u_scaled[k] = ParameterScalar(u_r[k])
    else
      fa_pt = param_eval_at_point(fa_majs[k], pt)
      if !isnothing(fa_pt) && !iszero(fa_pt)
        u_scaled[k] = ParameterScalar(u_r[k] * fa_pt / pb_pt) * (pb_maj / fa_majs[k])
      else
        u_scaled[k] = ParameterScalar(u_r[k])
      end
    end
  end
  return u_scaled
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{Complex{ParameterScalar}},
  Fa::Vector{Matrix{Complex{ParameterScalar}}},
  ::Type{ParameterScalar},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{Complex{ParameterScalar}}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
)
  isempty(Fa) && return nothing, nothing
  pts = (
    fill(Nemo.QQ(1), MAXIMUM_PARAMETERS),
    Nemo.QQFieldElem[Nemo.QQ(2 * k + 1, k + 2) for k in 1:MAXIMUM_PARAMETERS],
  )
  maj_cache::Union{Nothing,Tuple{ParameterScalar,Vector{ParameterScalar}}} = nothing
  maj_tried = false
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
    W_r = isnothing(cover_target) ? nothing : param_eval_matrix_at_point(cover_target, pt)
    u_r, _ = exact_numeric_psd_search(Pb_r, Fa_r, Rational{BigInt}, mode, W_r, gauge_Q)
    isnothing(u_r) && continue
    u_const = ParameterScalar[ParameterScalar(v) for v in u_r]
    if exact_is_psd_safe(exact_eval_pencil(Pb, Fa, u_const), ParameterScalar)
      return u_const, nothing
    end
    if !maj_tried
      maj_tried = true
      maj_cache = try_matrix_majorants(Pb, Fa)
    end
    if !isnothing(maj_cache)
      pb_maj, fa_majs = maj_cache
      if !iszero(pb_maj)
        u_scaled = scale_numeric_candidate(u_r, pb_maj, fa_majs, pt)
        if exact_is_psd_safe(exact_eval_pencil(Pb, Fa, u_scaled), ParameterScalar)
          return u_scaled, nothing
        end
      end
    end
  end
  return nothing, nothing
end
