"""
    GKSLCertificate

Structured provenance and verification record attached to a [`GKSLNormalForm`](@ref)
expansion, returned by [`certificate`](@ref).

Fields:
- `arithmetic::Symbol`: `:exact_rational`, `:exact_symbolic`, or `:certified_float`.
- `order_methods::Vector{Symbol}`: solver engine that closed each retained order `1:N`.
- `micromotion_orders::UnitRange{Int}`: orders for which polynomial `micromotion` is available.
- `formal_terminal::Bool`: whether the last retained order used a formal terminal gauge.
- `residual_bound::Float64`: certified relative residual bound (`0.0` for exact arithmetic).
- `catalyst::Union{Nothing,Rational{BigInt}}`: active-catalyst weight if enabled.
- `assumptions::Vector{SQA.CNum}`: declared linear parameter-cone inequalities.
"""
struct GKSLCertificate
  arithmetic::Symbol
  order_methods::Vector{Symbol}
  micromotion_orders::UnitRange{Int}
  formal_terminal::Bool
  residual_bound::Float64
  catalyst::Union{Nothing,Rational{BigInt}}
  assumptions::Vector{SQA.CNum}
end

function strip_zero_roots(f::Nemo.QQPolyRingElem)
  iszero(f) && return f
  U = Nemo.parent(f)
  x = Nemo.gen(U)
  d = Nemo.degree(f)
  k0 = 0
  while k0 <= d && iszero(Nemo.coeff(f, k0))
    k0 += 1
  end
  k0 == 0 && return f
  out = zero(U)
  for k in k0:d
    ck = Nemo.coeff(f, k)
    iszero(ck) || (out += ck * x^(k - k0))
  end
  return out
end

function sturm_smallest_positive_root_lower_bound(
  f::Nemo.QQPolyRingElem, tol::Rational{BigInt}=Rational{BigInt}(1, 1024)
)
  iszero(f) && return nothing
  f_nz = strip_zero_roots(f)
  Nemo.degree(f_nz) == 0 && return :no_positive_root
  g = gcd(f_nz, Nemo.derivative(f_nz))
  f0 = Nemo.divexact(f_nz, g)
  deg = Nemo.degree(f0)
  deg == 0 && return :no_positive_root
  chain = Nemo.QQPolyRingElem[f0, Nemo.derivative(f0)]
  while Nemo.degree(chain[end]) > 0
    r = rem(chain[end - 1], chain[end])
    iszero(r) && break
    push!(chain, -r)
  end
  function variations_at(x_rat::Rational{BigInt})
    qx = Nemo.QQ(x_rat)
    s = Int[]
    for poly in chain
      v = Nemo.evaluate(poly, qx)
      push!(s, iszero(v) ? 0 : Nemo.sign(Int, v))
    end
    return sturm_sign_variations(s)
  end
  v_inf = sturm_sign_variations(
    Int[Nemo.sign(Int, Nemo.leading_coefficient(p)) for p in chain]
  )
  v_zero = variations_at(zero(Rational{BigInt}))
  n_pos = v_zero - v_inf
  n_pos == 0 && return :no_positive_root
  lc = abs(flint_from_qq(Rational{BigInt}, Nemo.leading_coefficient(f0)))
  upper = one(Rational{BigInt})
  for k in 0:(deg - 1)
    ck = abs(flint_from_qq(Rational{BigInt}, Nemo.coeff(f0, k)))
    ratio = one(Rational{BigInt}) + ck / lc
    ratio > upper && (upper = ratio)
  end
  lo = zero(Rational{BigInt})
  hi = upper
  while hi - lo > tol || iszero(lo)
    mid = (lo + hi) / 2
    vm = variations_at(mid)
    if v_zero - vm > 0 || iszero(Nemo.evaluate(f0, Nemo.QQ(mid)))
      hi = mid
    else
      lo = mid
    end
    hi < 1 // (big(10)^18) && return nothing
  end
  return lo
end

function polynomial_matrix_psd_threshold(
  C_series::Vector{Matrix{Complex{R}}}; tol::Rational{BigInt}=Rational{BigInt}(1, 1024)
) where {R<:Rational}
  isempty(C_series) && return zero(Rational{BigInt})
  m = size(C_series[1], 1)
  m == 0 && return zero(Rational{BigInt})
  N = length(C_series) - 1
  U, ε = Nemo.polynomial_ring(Nemo.QQ, :ε)
  F = Nemo.fraction_field(U)
  function eval_at(eps_val::Rational{BigInt})
    M = exact_zeros(Complex{Rational{BigInt}}, m, m)
    pow = one(Rational{BigInt})
    for k in 0:N
      Ck = C_series[k + 1]
      for j in 1:m, i in 1:m
        M[i, j] += Complex{Rational{BigInt}}(Ck[i, j]) * pow
      end
      pow *= eps_val
    end
    return M
  end
  exact_is_psd(eval_at(zero(Rational{BigInt})), Rational{BigInt}) || return nothing
  work_re = [zero(F) for _ in 1:m, _ in 1:m]
  work_im = [zero(F) for _ in 1:m, _ in 1:m]
  for k in 0:N
    Ck = C_series[k + 1]
    ep = F(ε^k)
    for j in 1:m, i in 1:m
      v = Ck[i, j]
      iszero(v) && continue
      work_re[i, j] += F(Nemo.QQ(real(v))) * ep
      work_im[i, j] += F(Nemo.QQ(imag(v))) * ep
    end
  end
  eps_star = nothing
  for k in 1:m
    piv_idx = 0
    for idx in k:m
      if !iszero(work_re[idx, idx])
        piv_idx = idx
        break
      end
    end
    if piv_idx == 0
      for j in k:m, i in k:m
        (!iszero(work_re[i, j]) || !iszero(work_im[i, j])) && return nothing
      end
      break
    end
    if piv_idx != k
      for j in 1:m
        work_re[k, j], work_re[piv_idx, j] = work_re[piv_idx, j], work_re[k, j]
        work_im[k, j], work_im[piv_idx, j] = work_im[piv_idx, j], work_im[k, j]
      end
      for i in 1:m
        work_re[i, k], work_re[i, piv_idx] = work_re[i, piv_idx], work_re[i, k]
        work_im[i, k], work_im[i, piv_idx] = work_im[i, piv_idx], work_im[i, k]
      end
    end
    piv = work_re[k, k]
    for poly in (numerator(piv), denominator(piv))
      Nemo.degree(poly) == 0 && continue
      b = sturm_smallest_positive_root_lower_bound(poly, tol)
      isnothing(b) && return nothing
      if b isa Rational{BigInt}
        eps_star = isnothing(eps_star) ? b : min(eps_star, b)
      end
    end
    for j in (k + 1):m, i in (k + 1):m
      a_re, a_im = work_re[i, k], work_im[i, k]
      b_re, b_im = work_re[k, j], work_im[k, j]
      prod_re = a_re * b_re - a_im * b_im
      prod_im = a_re * b_im + a_im * b_re
      work_re[i, j] -= prod_re / piv
      work_im[i, j] -= prod_im / piv
    end
  end
  if isnothing(eps_star)
    exact_is_psd(eval_at(one(Rational{BigInt})), Rational{BigInt}) || return nothing
    return zero(Rational{BigInt})
  end
  exact_is_psd(eval_at(eps_star / 2), Rational{BigInt}) || return nothing
  return inv(eps_star)
end
