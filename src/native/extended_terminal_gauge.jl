struct ExactThermalLadder{T,R}
  Δ::R
  χ::R
  κ_down::R
  κ_up::R
  γ_phi::R
  Δ_q::Vector{T}
  β_q::Vector{T}
end

struct QuadUniPoly{T}
  a::Vector{T}
  b::Vector{T}
end

function unipoly_trim!(p::Vector{T}) where {T}
  while !isempty(p) && iszero(p[end])
    pop!(p)
  end
  return p
end

function unipoly_add(p::Vector{T}, q::Vector{T}) where {T}
  n = max(length(p), length(q))
  out = exact_zeros(T, n)
  for i in eachindex(p)
    out[i] += p[i]
  end
  for i in eachindex(q)
    out[i] += q[i]
  end
  return unipoly_trim!(out)
end

function unipoly_scale(c::T, p::Vector{T}) where {T}
  (iszero(c) || isempty(p)) && return T[]
  return unipoly_trim!(T[c * x for x in p])
end

function unipoly_mul(p::Vector{T}, q::Vector{T}) where {T}
  (isempty(p) || isempty(q)) && return T[]
  out = exact_zeros(T, length(p) + length(q) - 1)
  for (i, a) in pairs(p)
    iszero(a) && continue
    for (j, b) in pairs(q)
      iszero(b) && continue
      out[i + j - 1] += a * b
    end
  end
  return unipoly_trim!(out)
end

function quad_uni_const(::Type{T}, c::T) where {T}
  return QuadUniPoly{T}(iszero(c) ? T[] : T[c], T[])
end

function quad_uni_add(x::QuadUniPoly{T}, y::QuadUniPoly{T}) where {T}
  return QuadUniPoly{T}(unipoly_add(x.a, y.a), unipoly_add(x.b, y.b))
end

function quad_uni_scale(c::T, x::QuadUniPoly{T}) where {T}
  return QuadUniPoly{T}(unipoly_scale(c, x.a), unipoly_scale(c, x.b))
end

function quad_uni_mul(x::QuadUniPoly{T}, y::QuadUniPoly{T}, Δq::Vector{T}) where {T}
  a = unipoly_add(unipoly_mul(x.a, y.a), unipoly_mul(unipoly_mul(x.b, y.b), Δq))
  b = unipoly_add(unipoly_mul(x.a, y.b), unipoly_mul(x.b, y.a))
  return QuadUniPoly{T}(a, b)
end

function quad_uni_pow(x::QuadUniPoly{T}, n::Int, Δq::Vector{T}) where {T}
  res = quad_uni_const(T, one(T))
  n == 0 && return res
  base = x
  k = n
  while k > 0
    isodd(k) && (res = quad_uni_mul(res, base, Δq))
    k >>= 1
    k > 0 && (base = quad_uni_mul(base, base, Δq))
  end
  return res
end

function mq_falling_right(::Type{T}, r::Int) where {T}
  res = bipoly_const(one(T))
  for a in 0:(r - 1)
    fac = BiPoly{T}((1, 0) => one(T), (0, 1) => -one(T))
    a == 0 || (fac[(0, 0)] = T(-a))
    res = bipoly_mul(res, fac)
  end
  return res
end

function mq_rising_right(::Type{T}, r::Int) where {T}
  res = bipoly_const(one(T))
  for a in 1:r
    fac = BiPoly{T}((1, 0) => one(T), (0, 1) => -one(T), (0, 0) => T(a))
    res = bipoly_mul(res, fac)
  end
  return res
end

function bipoly_mul_q!(acc::BiPoly{T}, fock::BiPoly{T}, qpoly::Vector{T}) where {T}
  (isempty(fock) || isempty(qpoly)) && return acc
  for ((em, eq), fv) in fock
    iszero(fv) && continue
    for (idx, qv) in pairs(qpoly)
      iszero(qv) && continue
      key = (em, eq + idx - 1)
      nv = get(acc, key, zero(T)) + fv * qv
      iszero(nv) ? delete!(acc, key) : (acc[key] = nv)
    end
  end
  return acc
end

function q_bipoly(::Type{T}) where {T}
  return BiPoly{T}((1, 0) => one(T), (0, 1) => -one(T))
end

function extract_thermal_ladder(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  sites = representation.algebra.sites
  length(sites) == 1 && sites[1].kind == BOSON_SITE ||
    throw(TerminalGaugeUnsupported("thermal Kerr gauge needs a single bosonic site"))
  H0 = native_hamiltonian(representation, L0)
  C0 = native_kossakowski(representation, L0)
  n = length(representation.frame)
  idx_a = get(representation.index, Monomial([0, 1]), 0)
  idx_ad = get(representation.index, Monomial([1, 0]), 0)
  idx_n = get(representation.index, Monomial([1, 1]), 0)
  (idx_a > 0 && idx_ad > 0) ||
    throw(TerminalGaugeUnsupported("thermal Kerr gauge requires a and a† in the frame"))
  for j in 1:n, i in 1:n
    iszero(C0[i, j]) && continue
    (i == j && (i == idx_a || i == idx_ad || (idx_n > 0 && i == idx_n))) || throw(
      TerminalGaugeUnsupported(
        "thermal Kerr gauge requires one-photon loss, thermal pumping, and optional pure dephasing only",
      ),
    )
  end
  κ_down_c = C0[idx_a, idx_a]
  κ_up_c = C0[idx_ad, idx_ad]
  γ_phi_c = idx_n > 0 ? C0[idx_n, idx_n] : zero(T)
  (iszero(imag(κ_down_c)) && iszero(imag(κ_up_c)) && iszero(imag(γ_phi_c))) ||
    throw(TerminalGaugeUnsupported("thermal bath rates must be real"))
  κ_down = real(κ_down_c)
  κ_up = real(κ_up_c)
  γ_phi = real(γ_phi_c)
  exact_definitely_nonnegative(γ_phi) ||
    throw(TerminalGaugeUnsupported("thermal Kerr pure dephasing rate must be nonnegative"))
  (exact_definitely_positive(κ_up) && exact_definitely_positive(κ_down - κ_up)) || throw(
    TerminalGaugeUnsupported(
      "thermal Kerr gauge requires strictly positive rates with κ_down > κ_up > 0"
    ),
  )
  c1 = zero(R)
  c2 = zero(R)
  for (mon, c) in H0.terms
    iszero(c) && continue
    iszero(imag(c)) ||
      throw(TerminalGaugeUnsupported("Hamiltonian coefficients must be real"))
    if mon == Monomial([1, 1])
      c1 += real(c)
    elseif mon == Monomial([2, 2])
      c2 += real(c)
    else
      throw(
        TerminalGaugeUnsupported(
          "thermal Kerr gauge requires a quadratic number-diagonal Hamiltonian Δ n + χ n^2"
        ),
      )
    end
  end
  Δ = c1 - c2
  χ = c2
  β_q = unipoly_trim!(T[T(κ_down + κ_up), T(zero(R), 2 * χ)])
  Δ_q = unipoly_trim!(
    T[T((κ_down - κ_up)^2), T(zero(R), 4 * χ * (κ_down + κ_up)), T(-4 * χ^2)]
  )
  return ExactThermalLadder{T,R}(Δ, χ, κ_down, κ_up, γ_phi, Δ_q, β_q)
end

function thermal_term_invariants(
  ladder::ExactThermalLadder{T,R},
  k::Int,
  l::Int,
  k2::Int,
  l2::Int,
  max_deg::Int,
  max_2kd::Int,
) where {T,R}
  Δq = ladder.Δ_q
  βq = ladder.β_q
  kd = T(ladder.κ_down)
  c1 = QuadUniPoly{T}(T[], T[one(T)])
  c2 = quad_uni_const(T, kd)
  d1 = QuadUniPoly{T}(unipoly_scale(kd, βq), T[kd])
  d2 = QuadUniPoly{T}(unipoly_scale(-one(T), Δq), copy(βq))
  e1 = c1
  e2 = c2
  f1 = d1
  f2 = d2

  c1p = [quad_uni_pow(c1, j, Δq) for j in 0:k]
  c2p = [quad_uni_pow(c2, j, Δq) for j in 0:k]
  d1p = [quad_uni_pow(d1, j, Δq) for j in 0:l]
  d2p = [quad_uni_pow(d2, j, Δq) for j in 0:l]
  e1p = [quad_uni_pow(e1, j, Δq) for j in 0:l2]
  e2p = [quad_uni_pow(e2, j, Δq) for j in 0:l2]
  f1p = [quad_uni_pow(f1, j, Δq) for j in 0:k2]
  f2p = [quad_uni_pow(f2, j, Δq) for j in 0:k2]

  pad_2kd = max_2kd - (l + k2)
  pad_δ = max_deg - (k + l + k2 + l2)
  pad_q = quad_uni_const(T, pad_2kd > 0 ? (T(2) * kd)^pad_2kd : one(T))
  if pad_δ > 0
    pad_q = quad_uni_mul(pad_q, quad_uni_pow(c1, pad_δ, Δq), Δq)
  end

  acc_a = BiPoly{T}()
  acc_b = BiPoly{T}()
  for j1 in 0:k, j4 in 0:k2
    target = j1 + j4
    j2_lo = max(0, target - l2)
    j2_hi = min(l, target)
    j2_lo <= j2_hi || continue
    r1 = k - j1
    r4 = k2 - j4
    b14 = T(binomial(big(k), j1) * binomial(big(k2), j4))
    q14 = quad_uni_mul(
      quad_uni_mul(c1p[j1 + 1], c2p[k - j1 + 1], Δq),
      quad_uni_mul(f2p[j4 + 1], f1p[k2 - j4 + 1], Δq),
      Δq,
    )
    sum_23 = QuadUniPoly{T}(T[], T[])
    for j2 in j2_lo:j2_hi
      j3 = target - j2
      b23 = T(binomial(big(l), j2) * binomial(big(l2), j3))
      q23 = quad_uni_mul(
        quad_uni_mul(d1p[j2 + 1], d2p[l - j2 + 1], Δq),
        quad_uni_mul(e2p[j3 + 1], e1p[l2 - j3 + 1], Δq),
        Δq,
      )
      sum_23 = quad_uni_add(sum_23, quad_uni_scale(b23, q23))
    end
    coeff_q = quad_uni_scale(b14, quad_uni_mul(quad_uni_mul(q14, sum_23, Δq), pad_q, Δq))
    (isempty(coeff_q.a) && isempty(coeff_q.b)) && continue
    left_poly = bipoly_mul(bipoly_falling(T, 1, 0, j1), bipoly_rising(T, 1, j4))
    right_poly = bipoly_mul(mq_falling_right(T, r4), mq_rising_right(T, r1))
    fock_poly = bipoly_mul(left_poly, right_poly)
    bipoly_mul_q!(acc_a, fock_poly, coeff_q.a)
    bipoly_mul_q!(acc_b, fock_poly, coeff_q.b)
  end
  return acc_a, acc_b
end

function thermal_invariant_polys(
  ladder::ExactThermalLadder{T,R}, Y_terms::Vector
) where {T,R}
  max_deg = 0
  max_2kd = 0
  for terms in Y_terms, (((k, l), (k2, l2)), c) in terms
    iszero(c) && continue
    k - l == l2 - k2 || continue
    d = k + l + k2 + l2
    d > max_deg && (max_deg = d)
    lk = l + k2
    lk > max_2kd && (max_2kd = lk)
  end
  is_harmonic = iszero(ladder.χ)
  δ_const = T(ladder.κ_down - ladder.κ_up)
  cache = Dict{NTuple{4,Int},Tuple{BiPoly{T},BiPoly{T}}}()
  out = Vector{Tuple{BiPoly{T},BiPoly{T}}}(undef, length(Y_terms))
  for (idx, terms) in pairs(Y_terms)
    acc_a = BiPoly{T}()
    acc_b = BiPoly{T}()
    for (((k, l), (k2, l2)), c) in terms
      iszero(c) && continue
      k - l == l2 - k2 || continue
      key = (k, l, k2, l2)
      pa, pb = get!(cache, key) do
        return thermal_term_invariants(ladder, k, l, k2, l2, max_deg, max_2kd)
      end
      tc = T(c)
      acc_a = bipoly_add(acc_a, bipoly_scale(tc, pa))
      acc_b = bipoly_add(acc_b, bipoly_scale(tc, pb))
    end
    if is_harmonic
      collapsed = bipoly_add(acc_a, bipoly_scale(δ_const, acc_b))
      out[idx] = (collapsed, BiPoly{T}())
    else
      out[idx] = (acc_a, acc_b)
    end
  end
  return out
end

function thermal_invariant_matrix(
  pairs_polys::Vector{Tuple{BiPoly{T},BiPoly{T}}}, ::Type{R}
) where {T,R}
  mon_a = sort!(collect(union(Set{Tuple{Int,Int}}(), (keys(p[1]) for p in pairs_polys)...)))
  mon_b = sort!(collect(union(Set{Tuple{Int,Int}}(), (keys(p[2]) for p in pairs_polys)...)))
  na = length(mon_a)
  nb = length(mon_b)
  M = exact_zeros(R, 2 * (na + nb), length(pairs_polys))
  for (j, (pa, pb)) in pairs(pairs_polys)
    for (i, mon) in pairs(mon_a)
      v = get(pa, mon, zero(T))
      iszero(v) && continue
      M[2 * i - 1, j] = real(v)
      M[2 * i, j] = imag(v)
    end
    off = 2 * na
    for (i, mon) in pairs(mon_b)
      v = get(pb, mon, zero(T))
      iszero(v) && continue
      M[off + 2 * i - 1, j] = real(v)
      M[off + 2 * i, j] = imag(v)
    end
  end
  return M
end

function thermal_invariant_vanishes(
  ladder::ExactThermalLadder{T,R}, Y::AlgebraSuperoperator{T,R}
) where {T,R}
  pa, pb = only(thermal_invariant_polys(ladder, [Y.terms]))
  return isempty(pa) && isempty(pb)
end

function thermal_exact_resonance_at(
  Δ::R, χ::R, a::R, b::R, q::Int, qp::Int, S::Int, Sp::Int
) where {R<:Rational}
  (S >= abs(q) && Sp >= abs(qp) && iseven(S - q) && iseven(Sp - qp)) || return false
  C = Complex{R}
  Δq = C(a^2 - 4 * χ^2 * q^2, 4 * χ * q * b)
  Δqp = C(a^2 - 4 * χ^2 * qp^2, 4 * χ * qp * b)
  c_rhs = C(zero(R), -2 * (Δ - χ) * (q - qp))
  lhs_sq = C(R(S + 1)^2) * Δq
  rhs_sq = C(R(Sp + 1)^2) * Δqp
  diff = rhs_sq - lhs_sq - c_rhs^2
  return diff^2 == C(4) * c_rhs^2 * lhs_sq
end

function certify_thermal_inter_sector_numeric(
  ladder::ExactThermalLadder{T,R}, charges::Set{Int}
) where {T,R<:Rational}
  isempty(charges) && return true
  iszero(ladder.γ_phi) || throw(
    TerminalGaugeUnsupported(
      "thermal Kerr with pure dephasing requires charge-preserving terminal defects"
    ),
  )
  if iszero(ladder.χ)
    iszero(ladder.Δ) && throw(
      TerminalGaugeUnsupported(
        "harmonic thermal bath with Δ = 0 is resonant across charge sectors"
      ),
    )
    return true
  end
  if exact_definitely_nonnegative((ladder.Δ - ladder.χ) / ladder.χ)
    return true
  end
  a = ladder.κ_down - ladder.κ_up
  b = ladder.κ_down + ladder.κ_up
  Δ_f = Float64(ladder.Δ)
  χ_f = Float64(ladder.χ)
  a_f = Float64(a)
  b_f = Float64(b)
  q_bound = ceil(Int, abs((Δ_f - χ_f) / χ_f) * (b_f / a_f)^2) + 2
  q_bound <= 10_000 || throw(
    TerminalGaugeUnsupported(
      "thermal Kerr inter-sector certification bound $q_bound is too large"
    ),
  )
  signed_charges = union(charges, Set(-dq for dq in charges))
  for dq in signed_charges, qp in (-q_bound):q_bound
    q = qp - dq
    δq = sqrt(ComplexF64(a_f^2 - 4 * χ_f^2 * q^2, 4 * χ_f * q * b_f))
    δqp = sqrt(ComplexF64(a_f^2 - 4 * χ_f^2 * qp^2, 4 * χ_f * qp * b_f))
    real(δq) < 0 && (δq = -δq)
    real(δqp) < 0 && (δqp = -δqp)
    det = real(δq) * imag(δqp) - imag(δq) * real(δqp)
    abs(det) <= 1.0e-12 && continue
    rhs_im = -2.0 * (Δ_f - χ_f) * (q - qp)
    Sp_f = (real(δq) * rhs_im) / (-det) - 1.0
    S_f = (real(δqp) * rhs_im) / (-det) - 1.0
    (isfinite(S_f) && isfinite(Sp_f) && S_f >= -0.5 && Sp_f >= -0.5) || continue
    S_int = round(Int, S_f)
    Sp_int = round(Int, Sp_f)
    for dS in -1:1, dSp in -1:1
      Sc = S_int + dS
      Spc = Sp_int + dSp
      abs((Sc + 1) * δq - (Spc + 1) * δqp - ComplexF64(0.0, rhs_im)) < 1.0e-4 || continue
      if thermal_exact_resonance_at(ladder.Δ, ladder.χ, a, b, q, qp, Sc, Spc)
        throw(
          TerminalGaugeUnsupported(
            "the thermal Kerr generator is resonant on the Fock lattice at " *
            "(S, q) = ($((Sc, q))) and (S', q') = ($((Spc, qp)))",
          ),
        )
      end
    end
  end
  return true
end

function certify_thermal_inter_sector_numeric(ladder::ExactThermalLadder, charges::Set{Int})
  isempty(charges) && return true
  iszero(ladder.γ_phi) || throw(
    TerminalGaugeUnsupported(
      "thermal Kerr with pure dephasing requires charge-preserving terminal defects"
    ),
  )
  if iszero(ladder.χ)
    iszero(ladder.Δ) && throw(
      TerminalGaugeUnsupported(
        "harmonic thermal bath with Δ = 0 is resonant across charge sectors"
      ),
    )
    return true
  end
  exact_definitely_nonnegative((ladder.Δ - ladder.χ) / ladder.χ) && return true
  return throw(
    TerminalGaugeUnsupported(
      "global inter-sector non-resonance for symbolic thermal Kerr requires Δ / χ >= 1"
    ),
  )
end

function solve_thermal_on_frame(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  ladder::ExactThermalLadder{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  small::Vector{Int},
  allow_offdiag::Bool,
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  n = length(frame)
  m = length(small)
  max_d = maximum(μ -> sum(frame[μ]), small; init=0)
  cand_H, cand_C, Y_terms = terminal_candidates(representation, small, max_d)
  polys = thermal_invariant_polys(ladder, Y_terms)
  null = exact_nullspace(thermal_invariant_matrix(polys, R))

  images = unpack_dual_images(null, cand_C, m, T)

  if allow_offdiag
    active_charges = sort!(
      unique(
        boson_charge(frame[μ]) for j in axes(active, 2) for
        μ in 1:n if !iszero(active[μ, j])
      ),
    )
    for i in 1:m, j in 1:m
      ci = boson_charge(frame[small[i]])
      cj = boson_charge(frame[small[j]])
      (ci < cj && ci in active_charges && cj in active_charges) || continue
      ru = exact_zeros(T, m, m)
      ru[i, j] = one(T)
      ru[j, i] = one(T)
      iu = exact_zeros(T, m, m)
      iu[i, j] = im
      iu[j, i] = -im
      push!(images, ru, iu)
    end
  end

  target_sub = T[
    if !allow_offdiag || boson_charge(frame[small[i]]) == boson_charge(frame[small[j]])
      CV[small[i], small[j]]
    else
      known[small[i], small[j]]
    end for i in 1:m, j in 1:m
  ]
  known_sub = Matrix{T}(known[small, small])
  active_sub = Matrix{T}(active[small, :])
  metric_sub = Matrix{T}(representation.metric[small, small])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    metric_sub,
    Matrix{R}(LinearAlgebra.I, p, p),
  )

  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, null), k in eachindex(cand_H)
    deg = cand_H[k]
    (deg == 0 || iszero(x[k])) && continue
    H_defect += scale_operator(
      T(coordinate * x[k]), algebra_operator(algebra, [([deg, deg], one(T))])
    )
  end

  full_coefficient = embed_submatrix(T, n, small, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  thermal_invariant_vanishes(ladder, defect) || throw(
    TerminalGaugeUnsupported(
      "the exact thermal Kerr algebraic invariant of the terminal defect does not vanish"
    ),
  )
  certify_thermal_inter_sector_numeric(ladder, nonzero_superoperator_charges(defect))

  return finish_dual_step(
    representation,
    L0,
    residual,
    small,
    sub_solution,
    full_coefficient,
    zero(L0),
    defect,
    true,
    "terminal static step",
  )
end

function solve_thermal_terminal_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  ladder = extract_thermal_ladder(representation, L0)
  n = length(representation.frame)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  for allow_offdiag in (true, false)
    try
      return solve_thermal_on_frame(
        representation,
        ladder,
        L0,
        residual,
        CV,
        known,
        active,
        weights,
        small,
        allow_offdiag,
      )
    catch error
      if error isa NativePositivityError
        enlarged = active_tangent_enlargement(representation, small, active)
        if length(enlarged) > length(small)
          try
            return solve_thermal_on_frame(
              representation,
              ladder,
              L0,
              residual,
              CV,
              known,
              active,
              weights,
              enlarged,
              allow_offdiag,
            )
          catch err2
            err2 isa Union{NativePositivityError,TerminalGaugeUnsupported} || rethrow()
            allow_offdiag || rethrow()
          end
        else
          allow_offdiag || rethrow()
        end
      elseif error isa TerminalGaugeUnsupported
        allow_offdiag || rethrow()
      else
        rethrow()
      end
    end
  end
  return throw(TerminalGaugeUnsupported("thermal Kerr terminal step failed"))
end

const MultiPoly{T} = Dict{Vector{Int},T}

function multipoly_add(A::MultiPoly{T}, B::MultiPoly{T}) where {T}
  out = copy(A)
  for (k, v) in B
    nv = get(out, k, zero(T)) + v
    iszero(nv) ? delete!(out, k) : (out[k] = nv)
  end
  return out
end

function multipoly_scale(c::T, A::MultiPoly{T}) where {T}
  iszero(c) && return MultiPoly{T}()
  out = MultiPoly{T}()
  for (k, v) in A
    nv = c * v
    iszero(nv) || (out[k] = nv)
  end
  return out
end

function multipoly_mul(A::MultiPoly{T}, B::MultiPoly{T}) where {T}
  (isempty(A) || isempty(B)) && return MultiPoly{T}()
  out = MultiPoly{T}()
  for (ka, va) in A, (kb, vb) in B
    k = ka .+ kb
    nv = get(out, k, zero(T)) + va * vb
    iszero(nv) ? delete!(out, k) : (out[k] = nv)
  end
  return out
end

function multipoly_const(::Type{T}, nvars::Int, c::T) where {T}
  iszero(c) && return MultiPoly{T}()
  return MultiPoly{T}(zeros(Int, nvars) => c)
end

function multipoly_from_bipoly(p::BiPoly{T}, nvars::Int, mode::Int) where {T}
  out = MultiPoly{T}()
  i1 = 2 * mode - 1
  i2 = 2 * mode
  for ((e1, e2), v) in p
    iszero(v) && continue
    key = zeros(Int, nvars)
    key[i1] = e1
    key[i2] = e2
    out[key] = v
  end
  return out
end

struct ExactMultiModeLadder{T,R}
  nmodes::Int
  c1::Vector{R}
  χ::Matrix{R}
  κ::Vector{R}
end

function extract_multimode_ladder(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  sites = representation.algebra.sites
  M = length(sites)
  (M >= 2 && all(s -> s.kind == BOSON_SITE, sites)) ||
    throw(TerminalGaugeUnsupported("multi-mode ladder needs at least two bosonic sites"))
  H0 = native_hamiltonian(representation, L0)
  C0 = native_kossakowski(representation, L0)
  n = length(representation.frame)
  loss_idx = Int[]
  for r in 1:M
    mon = zeros(Int, 2 * M)
    mon[2 * r] = 1
    idx = get(representation.index, mon, 0)
    idx > 0 || throw(
      TerminalGaugeUnsupported("multi-mode ladder requires single-photon loss operators")
    )
    push!(loss_idx, idx)
  end
  loss_set = Set(loss_idx)
  for j in 1:n, i in 1:n
    iszero(C0[i, j]) && continue
    (i == j && i in loss_set) || throw(
      TerminalGaugeUnsupported(
        "multi-mode ladder requires pure single-photon loss on each mode"
      ),
    )
  end
  κ = exact_zeros(R, M)
  for r in 1:M
    v = C0[loss_idx[r], loss_idx[r]]
    (iszero(imag(v)) && exact_definitely_positive(real(v))) || throw(
      TerminalGaugeUnsupported(
        "multi-mode ladder requires strictly positive real one-photon loss on every mode"
      ),
    )
    κ[r] = real(v)
  end
  c1 = exact_zeros(R, M)
  χ = exact_zeros(R, M, M)
  for (mon, c) in H0.terms
    iszero(c) && continue
    iszero(imag(c)) ||
      throw(TerminalGaugeUnsupported("Hamiltonian coefficients must be real"))
    rc = real(c)
    active_modes = Int[]
    for r in 1:M
      a_r, b_r = mon[2 * r - 1], mon[2 * r]
      a_r == b_r || throw(
        TerminalGaugeUnsupported(
          "multi-mode ladder requires a number-diagonal quadratic Hamiltonian"
        ),
      )
      a_r > 0 && push!(active_modes, r)
    end
    total = sum(mon[2 * r - 1] for r in 1:M)
    if total == 1
      r = only(active_modes)
      c1[r] += rc
    elseif total == 2
      if length(active_modes) == 1
        r = only(active_modes)
        c1[r] -= rc
        χ[r, r] += rc
      else
        r, s = active_modes[1], active_modes[2]
        χ[r, s] += rc
        χ[s, r] += rc
      end
    else
      throw(
        TerminalGaugeUnsupported(
          "multi-mode ladder requires a quadratic self- and cross-Kerr Hamiltonian"
        ),
      )
    end
  end
  return ExactMultiModeLadder{T,R}(M, c1, χ, κ)
end

function multimode_charge(mon::Monomial, M::Int)
  return Int[mon[2 * r - 1] - mon[2 * r] for r in 1:M]
end

function multimode_gap_poly(ladder::ExactMultiModeLadder{T,R}, r::Int) where {T,R}
  M = ladder.nmodes
  nvars = 2 * M
  g = multipoly_const(T, nvars, T(-ladder.κ[r]))
  for s in 1:M
    coeff = s == r ? 2 * ladder.χ[r, r] : ladder.χ[r, s]
    iszero(coeff) && continue
    q_s = multipoly_from_bipoly(q_bipoly(T), nvars, s)
    g = multipoly_add(g, multipoly_scale(T(zero(R), -coeff), q_s))
  end
  return g
end

function multimode_invariant_polys(
  ladder::ExactMultiModeLadder{T,R}, Y_terms::Vector
) where {T,R}
  M = ladder.nmodes
  nvars = 2 * M
  smax = zeros(Int, M)
  neutrals = Vector{Vector{Tuple{Vector{Int},Vector{Int},Vector{Int},T}}}()
  for terms in Y_terms
    ts = Tuple{Vector{Int},Vector{Int},Vector{Int},T}[]
    for ((X, Ym), c) in terms
      iszero(c) && continue
      ok = true
      sv = Vector{Int}(undef, M)
      lv = Vector{Int}(undef, M)
      k2v = Vector{Int}(undef, M)
      for r in 1:M
        kr, lr = X[2 * r - 1], X[2 * r]
        k2r, l2r = Ym[2 * r - 1], Ym[2 * r]
        sr = kr - lr
        if sr != l2r - k2r || sr < 0
          ok = false
          break
        end
        sv[r] = sr
        lv[r] = lr
        k2v[r] = k2r
      end
      ok || continue
      for r in 1:M
        sv[r] > smax[r] && (smax[r] = sv[r])
      end
      push!(ts, (sv, lv, k2v, T(c)))
    end
    push!(neutrals, ts)
  end
  g_pows = Vector{Vector{MultiPoly{T}}}(undef, M)
  for r in 1:M
    gr = multimode_gap_poly(ladder, r)
    pows = Vector{MultiPoly{T}}(undef, smax[r] + 1)
    pows[1] = multipoly_const(T, nvars, one(T))
    for k in 1:smax[r]
      pows[k + 1] = multipoly_mul(pows[k], gr)
    end
    g_pows[r] = pows
  end
  out = Vector{MultiPoly{T}}(undef, length(Y_terms))
  for (idx, ts) in pairs(neutrals)
    acc = MultiPoly{T}()
    for (sv, lv, k2v, c) in ts
      prod_poly = multipoly_const(T, nvars, c)
      for r in 1:M
        sr = sv[r]
        lr = lv[r]
        k2r = k2v[r]
        mode_bp = BiPoly{T}()
        κr = T(ladder.κ[r])
        κ_pow = κr^sr
        for j in 0:sr
          i = sr - j
          coeff =
            (isodd(i) ? -one(T) : one(T)) * κ_pow / T(factorial(big(j)) * factorial(big(i)))
          bp = bipoly_mul(bipoly_falling(T, 1, 0, j + lr), bipoly_falling(T, 2, 0, j + k2r))
          bp = bipoly_mul(bp, bipoly_rising(T, 1, i))
          bp = bipoly_mul(bp, bipoly_rising(T, 2, i))
          mode_bp = bipoly_add(mode_bp, bipoly_scale(coeff, bp))
        end
        mode_mp = multipoly_mul(
          multipoly_from_bipoly(mode_bp, nvars, r), g_pows[r][smax[r] - sr + 1]
        )
        prod_poly = multipoly_mul(prod_poly, mode_mp)
      end
      acc = multipoly_add(acc, prod_poly)
    end
    out[idx] = acc
  end
  return out
end

function multipoly_invariant_matrix(polys::Vector{MultiPoly{T}}, ::Type{R}) where {T,R}
  monomials = sort!(collect(union(Set{Vector{Int}}(), (keys(p) for p in polys)...)))
  M = exact_zeros(R, 2 * length(monomials), length(polys))
  for (j, p) in pairs(polys)
    for (i, mon) in pairs(monomials)
      v = get(p, mon, zero(T))
      iszero(v) && continue
      M[2 * i - 1, j] = real(v)
      M[2 * i, j] = imag(v)
    end
  end
  return M
end

function multimode_invariant_vanishes(
  ladder::ExactMultiModeLadder{T,R}, Y::AlgebraSuperoperator{T,R}
) where {T,R}
  return isempty(only(multimode_invariant_polys(ladder, [Y.terms])))
end

function nonzero_multimode_charges(Y::AlgebraSuperoperator, M::Int)
  charges = Set{Vector{Int}}()
  for ((X, Ym), c) in Y.terms
    iszero(c) && continue
    q = Int[(X[2 * r - 1] - X[2 * r]) - (Ym[2 * r] - Ym[2 * r - 1]) for r in 1:M]
    any(!iszero, q) && push!(charges, q)
  end
  return charges
end

function certify_multimode_inter_sector(
  ladder::ExactMultiModeLadder{T,R}, charges::Set{Vector{Int}}
) where {T,R}
  isempty(charges) && return true
  if iszero(ladder.χ)
    for dq in charges
      shift = zero(R)
      for r in 1:ladder.nmodes
        shift += ladder.c1[r] * dq[r]
      end
      iszero(shift) && throw(
        TerminalGaugeUnsupported(
          "multi-mode harmonic generator is resonant for charge difference $dq"
        ),
      )
    end
    return true
  end
  return throw(
    TerminalGaugeUnsupported(
      "multi-mode anharmonic inter-sector non-resonance is only certified for charge-zero " *
      "terminal defects",
    ),
  )
end

function multimode_terminal_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R}, small::Vector{Int}, M::Int
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  m = length(small)
  cand_H = Monomial[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_terms = Vector{Dict{Tuple{Monomial,Monomial},T}}()
  for μ in small
    mon = frame[μ]
    all(r -> mon[2 * r - 1] == mon[2 * r], 1:M) || continue
    push!(cand_H, mon)
    push!(cand_C, (0, 0, false))
    Hc = algebra_operator(algebra, [(mon, one(T))])
    push!(Y_terms, (-im * (left_action(Hc) - right_action(Hc))).terms)
  end
  for i in 1:m, j in i:m
    μ, ν = small[i], small[j]
    multimode_charge(frame[μ], M) == multimode_charge(frame[ν], M) || continue
    F = frame_operator(representation, μ)
    Gd = adjoint(frame_operator(representation, ν))
    norm1 = Gd * F
    D1 = sandwich(F, Gd) - (1 // 2) * left_action(norm1) - (1 // 2) * right_action(norm1)
    if i == j
      push!(cand_H, Monomial())
      push!(cand_C, (i, i, false))
      push!(Y_terms, D1.terms)
    else
      G = frame_operator(representation, ν)
      Fd = adjoint(frame_operator(representation, μ))
      norm2 = Fd * G
      D2 = sandwich(G, Fd) - (1 // 2) * left_action(norm2) - (1 // 2) * right_action(norm2)
      push!(cand_H, Monomial())
      push!(cand_C, (i, j, false))
      push!(Y_terms, (D1 + D2).terms)
      push!(cand_H, Monomial())
      push!(cand_C, (i, j, true))
      push!(Y_terms, (im * D1 - im * D2).terms)
    end
  end
  return cand_H, cand_C, Y_terms
end

function solve_multimode_on_frame(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  ladder::ExactMultiModeLadder{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  small::Vector{Int},
  allow_offdiag::Bool,
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  n = length(frame)
  m = length(small)
  M = ladder.nmodes
  cand_H, cand_C, Y_terms = multimode_terminal_candidates(representation, small, M)
  polys = multimode_invariant_polys(ladder, Y_terms)
  null = exact_nullspace(multipoly_invariant_matrix(polys, R))

  images = unpack_dual_images(null, cand_C, m, T)

  if allow_offdiag
    active_charges = unique(
      multimode_charge(frame[μ], M) for j in axes(active, 2) for
      μ in 1:n if !iszero(active[μ, j])
    )
    active_set = Set(active_charges)
    for i in 1:m, j in 1:m
      ci = multimode_charge(frame[small[i]], M)
      cj = multimode_charge(frame[small[j]], M)
      (ci < cj && ci in active_set && cj in active_set) || continue
      ru = exact_zeros(T, m, m)
      ru[i, j] = one(T)
      ru[j, i] = one(T)
      iu = exact_zeros(T, m, m)
      iu[i, j] = im
      iu[j, i] = -im
      push!(images, ru, iu)
    end
  end

  target_sub = T[
    if !allow_offdiag ||
      multimode_charge(frame[small[i]], M) == multimode_charge(frame[small[j]], M)
      CV[small[i], small[j]]
    else
      known[small[i], small[j]]
    end for i in 1:m, j in 1:m
  ]
  known_sub = Matrix{T}(known[small, small])
  active_sub = Matrix{T}(active[small, :])
  metric_sub = Matrix{T}(representation.metric[small, small])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    metric_sub,
    Matrix{R}(LinearAlgebra.I, p, p),
  )

  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, null), k in eachindex(cand_H)
    mon = cand_H[k]
    (isempty(mon) || iszero(x[k])) && continue
    H_defect += scale_operator(
      T(coordinate * x[k]), algebra_operator(algebra, [(mon, one(T))])
    )
  end

  full_coefficient = embed_submatrix(T, n, small, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  multimode_invariant_vanishes(ladder, defect) || throw(
    TerminalGaugeUnsupported(
      "the exact multi-mode algebraic invariant of the terminal defect does not vanish"
    ),
  )
  certify_multimode_inter_sector(ladder, nonzero_multimode_charges(defect, M))

  return finish_dual_step(
    representation,
    L0,
    residual,
    small,
    sub_solution,
    full_coefficient,
    zero(L0),
    defect,
    true,
    "terminal static step",
  )
end

function solve_multimode_terminal_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  ladder = extract_multimode_ladder(representation, L0)
  n = length(representation.frame)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  modes = iszero(ladder.χ) ? (true, false) : (false,)
  for (idx, allow_offdiag) in pairs(modes)
    try
      return solve_multimode_on_frame(
        representation,
        ladder,
        L0,
        residual,
        CV,
        known,
        active,
        weights,
        small,
        allow_offdiag,
      )
    catch error
      error isa Union{NativePositivityError,TerminalGaugeUnsupported} || rethrow()
      idx == length(modes) && rethrow()
    end
  end
  return throw(TerminalGaugeUnsupported("multi-mode terminal step failed"))
end

struct ExactDispersiveLadder{T,R}
  boson_site::Int
  level_site::Int
  levels::Int
  diag_polys::Matrix{BiPoly{T}}
  boson_losses::Dict{Int,T}
  level_jumps::Matrix{R}
  topo_order::Vector{Int}
  cyclic::Bool
  B_const::Matrix{T}
  B_q::Matrix{T}
end

function extract_cyclic_dispersive_blocks(
  diag_polys::Matrix{BiPoly{T}}, level_jumps::Matrix{R}, d::Int
) where {T,R}
  B_const = exact_zeros(T, d, d)
  B_q = exact_zeros(T, d, d)
  ref_poly = BiPoly{T}()
  for α in 1:d
    p = diag_polys[α, α]
    c0 = get(p, (0, 0), zero(T))
    c10 = get(p, (1, 0), zero(T))
    c01 = get(p, (0, 1), zero(T))
    q_coeff = (c10 - c01) / 2
    sym_coeff = (c10 + c01) / 2
    rem = copy(p)
    delete!(rem, (0, 0))
    iszero(sym_coeff) ? delete!(rem, (1, 0)) : (rem[(1, 0)] = sym_coeff)
    iszero(sym_coeff) ? delete!(rem, (0, 1)) : (rem[(0, 1)] = sym_coeff)
    if α == 1
      ref_poly = rem
    elseif rem != ref_poly
      return nothing
    end
    B_const[α, α] = c0
    B_q[α, α] = q_coeff
  end
  for dest in 1:d, src in 1:d
    dest == src && continue
    γ = level_jumps[dest, src]
    iszero(γ) || (B_const[dest, src] += T(γ))
  end
  return B_const, B_q
end

function level_slot_matrix(d::Int, slot::Tuple{Int,Int}, ::Type{T}) where {T}
  M = exact_zeros(T, d, d)
  if slot == (0, 0)
    for i in 1:d
      M[i, i] = one(T)
    end
  else
    M[slot[1], slot[2]] = one(T)
  end
  return M
end

function level_topological_order(jumps::Matrix{R}) where {R}
  d = size(jumps, 1)
  indeg = zeros(Int, d)
  for dest in 1:d, src in 1:d
    iszero(jumps[dest, src]) || (indeg[src] += 1)
  end
  order = Int[]
  used = falses(d)
  for _ in 1:d
    found = 0
    for i in 1:d
      if !used[i] && indeg[i] == 0
        found = i
        break
      end
    end
    found == 0 && return nothing
    used[found] = true
    push!(order, found)
    for src in 1:d
      iszero(jumps[found, src]) || (indeg[src] -= 1)
    end
  end
  return order
end

function extract_dispersive_ladder(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
  sites = algebra.sites
  length(sites) == 2 || throw(
    TerminalGaugeUnsupported("dispersive gauge needs one boson site and one level site")
  )
  b_site = findfirst(s -> s.kind == BOSON_SITE, sites)
  l_site = findfirst(s -> s.kind == LEVEL_SITE, sites)
  (isnothing(b_site) || isnothing(l_site)) && throw(
    TerminalGaugeUnsupported("dispersive gauge needs one boson site and one level site")
  )
  d = sites[l_site].levels
  b_off = algebra.offsets[b_site]
  l_off = algebra.offsets[l_site]
  diag_polys = Matrix{BiPoly{T}}(undef, d, d)
  for β in 1:d, α in 1:d
    diag_polys[α, β] = BiPoly{T}()
  end
  boson_losses = Dict{Int,T}()
  level_jumps = exact_zeros(R, d, d)
  for ((X, M), c) in L0.terms
    iszero(c) && continue
    bk1, bl1 = X[b_off + 1], X[b_off + 2]
    bk2, bl2 = M[b_off + 1], M[b_off + 2]
    EX = level_slot_matrix(d, (X[l_off + 1], X[l_off + 2]), T)
    EM = level_slot_matrix(d, (M[l_off + 1], M[l_off + 2]), T)
    if bk1 == 0 && bl2 == 0 && bl1 == bk2 && bl1 >= 1
      (EX == Matrix{T}(LinearAlgebra.I, d, d) && EM == Matrix{T}(LinearAlgebra.I, d, d)) ||
        throw(
          TerminalGaugeUnsupported(
            "dispersive bosonic loss must act as the identity on the level site"
          ),
        )
      boson_losses[bl1] = get(boson_losses, bl1, zero(T)) + c
    elseif bk1 == bl1 && bk2 == bl2
      is_diag_level = all(
        iszero(EX[i, j]) && iszero(EM[i, j]) for i in 1:d, j in 1:d if i != j
      )
      if is_diag_level
        bf = bipoly_mul(bipoly_falling(T, 1, 0, bk1), bipoly_falling(T, 2, 0, bk2))
        for β in 1:d, α in 1:d
          w = EX[α, α] * EM[β, β]
          iszero(w) && continue
          diag_polys[α, β] = bipoly_add(diag_polys[α, β], bipoly_scale(c * w, bf))
        end
      elseif bk1 == 0 && bk2 == 0
        for dest in 1:d, src in 1:d
          dest == src && continue
          w = EX[dest, src] * EM[src, dest]
          iszero(w) && continue
          (iszero(imag(c * w)) && exact_definitely_positive(real(c * w))) || throw(
            TerminalGaugeUnsupported("dispersive level jump rates must be positive real")
          )
          level_jumps[dest, src] += real(c * w)
        end
        for α2 in 1:d, β2 in 1:d, α1 in 1:d, β1 in 1:d
          w = EX[α2, α1] * EM[β1, β2]
          iszero(w) && continue
          (α1 == β1 && α2 == β2 && α1 != α2) && continue
          (α1 == α2 && β1 == β2) && continue
          throw(
            TerminalGaugeUnsupported("dispersive generator has non-diagonal level coupling")
          )
        end
      else
        throw(
          TerminalGaugeUnsupported(
            "dispersive generator cannot mix bosonic number factors with level jumps"
          ),
        )
      end
    else
      throw(
        TerminalGaugeUnsupported(
          "dispersive generator needs number-diagonal bosonic terms plus multi-photon loss"
        ),
      )
    end
  end
  for (p, v) in collect(boson_losses)
    iszero(v) && delete!(boson_losses, p)
  end
  haskey(boson_losses, 1) ||
    throw(TerminalGaugeUnsupported("dispersive gauge requires positive one-photon loss"))
  for (_, kp) in boson_losses
    (iszero(imag(kp)) && exact_definitely_positive(real(kp))) ||
      throw(TerminalGaugeUnsupported("dispersive bosonic loss rates must be positive real"))
  end
  topo = level_topological_order(level_jumps)
  cyclic = isnothing(topo)
  B_const = exact_zeros(T, d, d)
  B_q = exact_zeros(T, d, d)
  if cyclic
    blocks = extract_cyclic_dispersive_blocks(diag_polys, level_jumps, d)
    isnothing(blocks) && throw(
      TerminalGaugeUnsupported(
        "cyclic dispersive level jumps require uniform bosonic decay and linear-in-n dispersive shifts",
      ),
    )
    B_const, B_q = blocks
    topo = collect(1:d)
  end
  for β in 1:d, α in 1:d
    step_gap = bipoly_sub(diag_polys[α, β], bipoly_shift(diag_polys[α, β], 1, 1))
    exact_definitely_positive(real(get(step_gap, (0, 0), zero(T)))) || throw(
      TerminalGaugeUnsupported(
        "dispersive generator is resonant along constant-charge bosonic ladders"
      ),
    )
    for (_, v) in step_gap
      exact_definitely_nonnegative(real(v)) || throw(
        TerminalGaugeUnsupported(
          "dispersive generator cannot be certified non-resonant along bosonic ladders"
        ),
      )
    end
  end
  return ExactDispersiveLadder{T,R}(
    b_site, l_site, d, diag_polys, boson_losses, level_jumps, topo, cyclic, B_const, B_q
  )
end

function bipoly_shift(p::BiPoly{T}, dm::Int, dm2::Int) where {T}
  out = BiPoly{T}()
  for ((a, b), c) in p
    pa = bipoly_const(one(T))
    x1 = BiPoly{T}((1, 0) => one(T), (0, 0) => T(dm))
    for _ in 1:a
      pa = bipoly_mul(pa, x1)
    end
    pb = bipoly_const(one(T))
    x2 = BiPoly{T}((0, 1) => one(T), (0, 0) => T(dm2))
    for _ in 1:b
      pb = bipoly_mul(pb, x2)
    end
    out = bipoly_add(out, bipoly_scale(c, bipoly_mul(pa, pb)))
  end
  return out
end

function dispersive_sector_polys(
  ladder::ExactDispersiveLadder{T,R}, Y_terms::Vector, algebra::OperatorAlgebra{T,R}
) where {T,R}
  d = ladder.levels
  b_off = algebra.offsets[ladder.boson_site]
  l_off = algebra.offsets[ladder.level_site]
  smax = 0
  parsed = Vector{Vector{Tuple{Int,Int,Int,Matrix{T},Matrix{T},T}}}(undef, length(Y_terms))
  for (idx, terms) in pairs(Y_terms)
    ts = Tuple{Int,Int,Int,Matrix{T},Matrix{T},T}[]
    for ((X, M), c) in terms
      iszero(c) && continue
      bk1, bl1 = X[b_off + 1], X[b_off + 2]
      bk2, bl2 = M[b_off + 1], M[b_off + 2]
      s = bk1 - bl1
      (s == bl2 - bk2 && s >= 0) || continue
      s > smax && (smax = s)
      EX = level_slot_matrix(d, (X[l_off + 1], X[l_off + 2]), T)
      EM = level_slot_matrix(d, (M[l_off + 1], M[l_off + 2]), T)
      push!(ts, (s, bl1, bk2, EX, EM, T(c)))
    end
    parsed[idx] = ts
  end
  n_terms = length(Y_terms)
  out = [BiPoly{T}[] for _ in 1:n_terms]
  topo = ladder.topo_order
  pos_in_topo = Dict{Int,Int}(lvl => p for (p, lvl) in pairs(topo))
  if ladder.cyclic
    lam0 = ladder.diag_polys[1, 1]
    gap_m = [bipoly_sub(lam0, bipoly_shift(lam0, -s, -s)) for s in 1:smax]
    gap_p = [bipoly_sub(lam0, bipoly_shift(lam0, u, u)) for u in 1:smax]
    R_num = [BiPoly{T}() for _ in 1:(smax + 1)]
    L_num = [BiPoly{T}() for _ in 1:(smax + 1)]
    R_num[1] = bipoly_const(one(T))
    L_num[1] = bipoly_const(one(T))
    for j in 1:smax
      racc = BiPoly{T}()
      lacc = BiPoly{T}()
      for (p, kp) in ladder.boson_losses
        p <= j || continue
        rf = bipoly_const(kp)
        lf = bipoly_const(kp)
        for q in (j - p + 1):(j - 1)
          rf = bipoly_mul(rf, gap_m[q])
          lf = bipoly_mul(lf, gap_p[q])
        end
        racc = bipoly_add(racc, bipoly_mul(rf, R_num[j - p + 1]))
        lacc = bipoly_add(lacc, bipoly_mul(lf, L_num[j - p + 1]))
      end
      R_num[j + 1] = racc
      L_num[j + 1] = lacc
    end
    rem_m = [bipoly_const(one(T)) for _ in 1:(smax + 1)]
    rem_p = [bipoly_const(one(T)) for _ in 1:(smax + 1)]
    for k in (smax - 1):-1:0
      rem_m[k + 1] = bipoly_mul(rem_m[k + 2], gap_m[k + 1])
      rem_p[k + 1] = bipoly_mul(rem_p[k + 2], gap_p[k + 1])
    end
    q_poly = BiPoly{T}((1, 0) => one(T), (0, 1) => -one(T))
    B_poly = Matrix{BiPoly{T}}(undef, d, d)
    for ν in 1:d, μ in 1:d
      entry = bipoly_const(ladder.B_const[μ, ν])
      iszero(ladder.B_q[μ, ν]) ||
        (entry = bipoly_add(entry, bipoly_scale(ladder.B_q[μ, ν], q_poly)))
      B_poly[μ, ν] = entry
    end
    B_pows = Vector{Matrix{BiPoly{T}}}(undef, d)
    B_pows[1] = Matrix{BiPoly{T}}(undef, d, d)
    for ν in 1:d, μ in 1:d
      B_pows[1][μ, ν] = μ == ν ? bipoly_const(one(T)) : BiPoly{T}()
    end
    for k in 2:d
      prev = B_pows[k - 1]
      nxt = Matrix{BiPoly{T}}(undef, d, d)
      for ν in 1:d, μ in 1:d
        acc = BiPoly{T}()
        for l in 1:d
          (isempty(prev[μ, l]) || isempty(B_poly[l, ν])) && continue
          acc = bipoly_add(acc, bipoly_mul(prev[μ, l], B_poly[l, ν]))
        end
        nxt[μ, ν] = acc
      end
      B_pows[k] = nxt
    end
    for (idx, ts) in pairs(parsed)
      I_mat = [BiPoly{T}() for _ in 1:d, _ in 1:d]
      for (s, l1, k2, EX, EM, c) in ts
        b_poly = BiPoly{T}()
        for j in 0:s
          i = s - j
          (isempty(R_num[j + 1]) || isempty(L_num[i + 1])) && continue
          p = bipoly_mul(R_num[j + 1], L_num[i + 1])
          p = bipoly_mul(p, rem_m[j + 1])
          p = bipoly_mul(p, rem_p[i + 1])
          p = bipoly_mul(p, bipoly_falling(T, 1, 0, j + l1))
          p = bipoly_mul(p, bipoly_falling(T, 2, 0, j + k2))
          p = bipoly_mul(p, bipoly_rising(T, 1, i))
          p = bipoly_mul(p, bipoly_rising(T, 2, i))
          b_poly = bipoly_add(b_poly, p)
        end
        isempty(b_poly) && continue
        for ν in 1:d, μ in 1:d
          w = EX[μ, ν] * EM[ν, μ]
          iszero(w) && continue
          I_mat[μ, ν] = bipoly_add(I_mat[μ, ν], bipoly_scale(c * w, b_poly))
        end
      end
      for k in 1:d
        tr_acc = BiPoly{T}()
        Bk = B_pows[k]
        for ν in 1:d, μ in 1:d
          (isempty(Bk[μ, ν]) || isempty(I_mat[ν, μ])) && continue
          tr_acc = bipoly_add(tr_acc, bipoly_mul(Bk[μ, ν], I_mat[ν, μ]))
        end
        push!(out[idx], tr_acc)
      end
    end
  end
  for β in 1:d, α in 1:d
    lam0 = ladder.diag_polys[α, β]
    if α != β
      gap_m = [bipoly_sub(lam0, bipoly_shift(lam0, -s, -s)) for s in 1:smax]
      gap_p = [bipoly_sub(lam0, bipoly_shift(lam0, u, u)) for u in 1:smax]
      R_num = [BiPoly{T}() for _ in 1:(smax + 1)]
      L_num = [BiPoly{T}() for _ in 1:(smax + 1)]
      R_num[1] = bipoly_const(one(T))
      L_num[1] = bipoly_const(one(T))
      for j in 1:smax
        racc = BiPoly{T}()
        lacc = BiPoly{T}()
        for (p, kp) in ladder.boson_losses
          p <= j || continue
          rf = bipoly_const(kp)
          lf = bipoly_const(kp)
          for q in (j - p + 1):(j - 1)
            rf = bipoly_mul(rf, gap_m[q])
            lf = bipoly_mul(lf, gap_p[q])
          end
          racc = bipoly_add(racc, bipoly_mul(rf, R_num[j - p + 1]))
          lacc = bipoly_add(lacc, bipoly_mul(lf, L_num[j - p + 1]))
        end
        R_num[j + 1] = racc
        L_num[j + 1] = lacc
      end
      rem_m = [bipoly_const(one(T)) for _ in 1:(smax + 1)]
      rem_p = [bipoly_const(one(T)) for _ in 1:(smax + 1)]
      for k in (smax - 1):-1:0
        rem_m[k + 1] = bipoly_mul(rem_m[k + 2], gap_m[k + 1])
        rem_p[k + 1] = bipoly_mul(rem_p[k + 2], gap_p[k + 1])
      end
      for (idx, ts) in pairs(parsed)
        acc = BiPoly{T}()
        for (s, l1, k2, EX, EM, c) in ts
          w = EX[α, α] * EM[β, β]
          iszero(w) && continue
          for j in 0:s
            i = s - j
            (isempty(R_num[j + 1]) || isempty(L_num[i + 1])) && continue
            p = bipoly_mul(R_num[j + 1], L_num[i + 1])
            p = bipoly_mul(p, rem_m[j + 1])
            p = bipoly_mul(p, rem_p[i + 1])
            p = bipoly_mul(p, bipoly_falling(T, 1, 0, j + l1))
            p = bipoly_mul(p, bipoly_falling(T, 2, 0, j + k2))
            p = bipoly_mul(p, bipoly_rising(T, 1, i))
            p = bipoly_mul(p, bipoly_rising(T, 2, i))
            acc = bipoly_add(acc, bipoly_scale(c * w, p))
          end
        end
        push!(out[idx], acc)
      end
    elseif !ladder.cyclic
      p_α = pos_in_topo[α]
      R_rat = Matrix{Tuple{BiPoly{T},BiPoly{T}}}(undef, smax + 1, d)
      L_rat = Matrix{Tuple{BiPoly{T},BiPoly{T}}}(undef, smax + 1, d)
      for ν in 1:d, j in 0:smax
        R_rat[j + 1, ν] = (BiPoly{T}(), bipoly_const(one(T)))
        L_rat[j + 1, ν] = (BiPoly{T}(), bipoly_const(one(T)))
      end
      R_rat[1, α] = (bipoly_const(one(T)), bipoly_const(one(T)))
      L_rat[1, α] = (bipoly_const(one(T)), bipoly_const(one(T)))
      for j in 0:smax, pos in p_α:-1:1
        ν = topo[pos]
        (j == 0 && ν == α) && continue
        gap = bipoly_sub(lam0, bipoly_shift(ladder.diag_polys[ν, ν], -j, -j))
        isempty(gap) && throw(
          TerminalGaugeUnsupported(
            "dispersive level-ladder resonance at level $ν and step $j"
          ),
        )
        num = BiPoly{T}()
        den = bipoly_const(one(T))
        for (p, kp) in ladder.boson_losses
          p <= j || continue
          rn, rd = R_rat[j - p + 1, ν]
          isempty(rn) && continue
          num, den = bipoly_rat_add(num, den, bipoly_scale(kp, rn), rd)
        end
        for pos_prev in (pos + 1):p_α
          μ = topo[pos_prev]
          γ = ladder.level_jumps[ν, μ]
          iszero(γ) && continue
          rn, rd = R_rat[j + 1, μ]
          isempty(rn) && continue
          num, den = bipoly_rat_add(num, den, bipoly_scale(T(γ), rn), rd)
        end
        R_rat[j + 1, ν] =
          isempty(num) ? (BiPoly{T}(), bipoly_const(one(T))) : (num, bipoly_mul(den, gap))
      end
      for i in 0:smax, pos in p_α:d
        μ = topo[pos]
        (i == 0 && μ == α) && continue
        gap = bipoly_sub(lam0, bipoly_shift(ladder.diag_polys[μ, μ], i, i))
        isempty(gap) && throw(
          TerminalGaugeUnsupported(
            "dispersive level-ladder resonance at level $μ and step $i"
          ),
        )
        num = BiPoly{T}()
        den = bipoly_const(one(T))
        for (p, kp) in ladder.boson_losses
          p <= i || continue
          ln, ld = L_rat[i - p + 1, μ]
          isempty(ln) && continue
          num, den = bipoly_rat_add(num, den, bipoly_scale(kp, ln), ld)
        end
        for pos_prev in p_α:(pos - 1)
          ν = topo[pos_prev]
          γ = ladder.level_jumps[ν, μ]
          iszero(γ) && continue
          ln, ld = L_rat[i + 1, ν]
          isempty(ln) && continue
          num, den = bipoly_rat_add(num, den, bipoly_scale(T(γ), ln), ld)
        end
        L_rat[i + 1, μ] =
          isempty(num) ? (BiPoly{T}(), bipoly_const(one(T))) : (num, bipoly_mul(den, gap))
      end
      all_dens = BiPoly{T}[]
      for j in 0:smax, ν in 1:d
        isempty(R_rat[j + 1, ν][1]) || push!(all_dens, R_rat[j + 1, ν][2])
        isempty(L_rat[j + 1, ν][1]) || push!(all_dens, L_rat[j + 1, ν][2])
      end
      common_R = Matrix{BiPoly{T}}(undef, smax + 1, d)
      common_L = Matrix{BiPoly{T}}(undef, smax + 1, d)
      total_R_den = bipoly_const(one(T))
      total_L_den = bipoly_const(one(T))
      uniq_R = BiPoly{T}[]
      uniq_L = BiPoly{T}[]
      for j in 0:smax, ν in 1:d
        rn, rd = R_rat[j + 1, ν]
        if !isempty(rn) && !any(==(rd), uniq_R)
          push!(uniq_R, rd)
          total_R_den = bipoly_mul(total_R_den, rd)
        end
        ln, ld = L_rat[j + 1, ν]
        if !isempty(ln) && !any(==(ld), uniq_L)
          push!(uniq_L, ld)
          total_L_den = bipoly_mul(total_L_den, ld)
        end
      end
      for j in 0:smax, ν in 1:d
        rn, rd = R_rat[j + 1, ν]
        if isempty(rn)
          common_R[j + 1, ν] = BiPoly{T}()
        else
          cof = bipoly_const(one(T))
          skipped = false
          for u in uniq_R
            if !skipped && u == rd
              skipped = true
              continue
            end
            cof = bipoly_mul(cof, u)
          end
          common_R[j + 1, ν] = bipoly_mul(rn, cof)
        end
        ln, ld = L_rat[j + 1, ν]
        if isempty(ln)
          common_L[j + 1, ν] = BiPoly{T}()
        else
          cof = bipoly_const(one(T))
          skipped = false
          for u in uniq_L
            if !skipped && u == ld
              skipped = true
              continue
            end
            cof = bipoly_mul(cof, u)
          end
          common_L[j + 1, ν] = bipoly_mul(ln, cof)
        end
      end
      for (idx, ts) in pairs(parsed)
        acc = BiPoly{T}()
        for (s, l1, k2, EX, EM, c) in ts
          for ν in 1:d, μ in 1:d
            w = EX[μ, ν] * EM[ν, μ]
            iszero(w) && continue
            for j in 0:s
              i = s - j
              (isempty(common_R[j + 1, ν]) || isempty(common_L[i + 1, μ])) && continue
              p = bipoly_mul(common_R[j + 1, ν], common_L[i + 1, μ])
              p = bipoly_mul(p, bipoly_falling(T, 1, 0, j + l1))
              p = bipoly_mul(p, bipoly_falling(T, 2, 0, j + k2))
              p = bipoly_mul(p, bipoly_rising(T, 1, i))
              p = bipoly_mul(p, bipoly_rising(T, 2, i))
              acc = bipoly_add(acc, bipoly_scale(c * w, p))
            end
          end
        end
        push!(out[idx], acc)
      end
    end
  end
  return out
end

function bipoly_rat_add(
  n1::BiPoly{T}, d1::BiPoly{T}, n2::BiPoly{T}, d2::BiPoly{T}
) where {T}
  isempty(n1) && return n2, d2
  isempty(n2) && return n1, d1
  d1 == d2 && return bipoly_add(n1, n2), d1
  return bipoly_add(bipoly_mul(n1, d2), bipoly_mul(n2, d1)), bipoly_mul(d1, d2)
end

function dispersive_invariant_matrix(
  sector_polys::Vector{Vector{BiPoly{T}}}, ::Type{R}
) where {T,R}
  isempty(sector_polys) && return exact_zeros(R, 0, 0)
  n_sectors = length(sector_polys[1])
  n_cols = length(sector_polys)
  sector_mons = [
    sort!(collect(union(Set{Tuple{Int,Int}}(), (keys(sp[s]) for sp in sector_polys)...)))
    for s in 1:n_sectors
  ]
  total_rows = 2 * sum(length, sector_mons; init=0)
  M = exact_zeros(R, total_rows, n_cols)
  row_off = 0
  for s in 1:n_sectors
    mons = sector_mons[s]
    for (j, sp) in pairs(sector_polys)
      p = sp[s]
      for (i, mon) in pairs(mons)
        v = get(p, mon, zero(T))
        iszero(v) && continue
        M[row_off + 2 * i - 1, j] = real(v)
        M[row_off + 2 * i, j] = imag(v)
      end
    end
    row_off += 2 * length(mons)
  end
  return M
end

function dispersive_invariant_vanishes(
  ladder::ExactDispersiveLadder{T,R},
  Y::AlgebraSuperoperator{T,R},
  algebra::OperatorAlgebra{T,R},
) where {T,R}
  return all(isempty, only(dispersive_sector_polys(ladder, [Y.terms], algebra)))
end

function dispersive_boson_charge(mon::Monomial, b_off::Int)
  return mon[b_off + 1] - mon[b_off + 2]
end

function dispersive_level_neutral(
  Y::AlgebraSuperoperator{T,R}, ladder::ExactDispersiveLadder{T,R}, algebra::OperatorAlgebra
) where {T,R}
  b_off = algebra.offsets[ladder.boson_site]
  l_off = algebra.offsets[ladder.level_site]
  d = ladder.levels
  for ((X, M), c) in Y.terms
    iszero(c) && continue
    q_b = (X[b_off + 1] - X[b_off + 2]) - (M[b_off + 2] - M[b_off + 1])
    iszero(q_b) || return false
    EX = level_slot_matrix(d, (X[l_off + 1], X[l_off + 2]), T)
    EM = level_slot_matrix(d, (M[l_off + 1], M[l_off + 2]), T)
    for β2 in 1:d, α2 in 1:d, β1 in 1:d, α1 in 1:d
      iszero(EX[α2, α1] * EM[β1, β2]) && continue
      (α1 == α2 && β1 == β2) && continue
      (α1 == β1 && α2 == β2) && continue
      return false
    end
  end
  return true
end

function dispersive_terminal_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  small::Vector{Int},
  ladder::ExactDispersiveLadder{T,R},
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  b_off = algebra.offsets[ladder.boson_site]
  l_off = algebra.offsets[ladder.level_site]
  m = length(small)
  cand_H = Monomial[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_terms = Vector{Dict{Tuple{Monomial,Monomial},T}}()
  for μ in small
    mon = frame[μ]
    (mon[b_off + 1] == mon[b_off + 2] && mon[l_off + 1] == mon[l_off + 2]) || continue
    push!(cand_H, mon)
    push!(cand_C, (0, 0, false))
    Hc = algebra_operator(algebra, [(mon, one(T))])
    push!(Y_terms, (-im * (left_action(Hc) - right_action(Hc))).terms)
  end
  for i in 1:m, j in i:m
    μ, ν = small[i], small[j]
    dispersive_boson_charge(frame[μ], b_off) == dispersive_boson_charge(frame[ν], b_off) ||
      continue
    F = frame_operator(representation, μ)
    Gd = adjoint(frame_operator(representation, ν))
    norm1 = Gd * F
    D1 = sandwich(F, Gd) - (1 // 2) * left_action(norm1) - (1 // 2) * right_action(norm1)
    if i == j
      push!(cand_H, Monomial())
      push!(cand_C, (i, i, false))
      push!(Y_terms, D1.terms)
    else
      G = frame_operator(representation, ν)
      Fd = adjoint(frame_operator(representation, μ))
      norm2 = Fd * G
      D2 = sandwich(G, Fd) - (1 // 2) * left_action(norm2) - (1 // 2) * right_action(norm2)
      push!(cand_H, Monomial())
      push!(cand_C, (i, j, false))
      push!(Y_terms, (D1 + D2).terms)
      push!(cand_H, Monomial())
      push!(cand_C, (i, j, true))
      push!(Y_terms, (im * D1 - im * D2).terms)
    end
  end
  return cand_H, cand_C, Y_terms
end

function solve_dispersive_terminal_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  ladder = extract_dispersive_ladder(representation, L0)
  algebra = representation.algebra
  frame = representation.frame
  n = length(frame)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  m = length(small)
  cand_H, cand_C, Y_terms = dispersive_terminal_candidates(representation, small, ladder)
  polys = dispersive_sector_polys(ladder, Y_terms, algebra)
  null = exact_nullspace(dispersive_invariant_matrix(polys, R))

  images = unpack_dual_images(null, cand_C, m, T)

  target_sub = Matrix{T}(CV[small, small])
  known_sub = Matrix{T}(known[small, small])
  active_sub = Matrix{T}(active[small, :])
  metric_sub = Matrix{T}(representation.metric[small, small])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    metric_sub,
    Matrix{R}(LinearAlgebra.I, p, p),
  )

  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, null), k in eachindex(cand_H)
    mon = cand_H[k]
    (isempty(mon) || iszero(x[k])) && continue
    H_defect += scale_operator(
      T(coordinate * x[k]), algebra_operator(algebra, [(mon, one(T))])
    )
  end

  full_coefficient = embed_submatrix(T, n, small, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  dispersive_invariant_vanishes(ladder, defect, algebra) || throw(
    TerminalGaugeUnsupported(
      "the exact dispersive algebraic invariant of the terminal defect does not vanish"
    ),
  )
  dispersive_level_neutral(defect, ladder, algebra) || throw(
    TerminalGaugeUnsupported(
      "dispersive terminal defect introduces uncertified inter-sector coupling"
    ),
  )

  return finish_dual_step(
    representation,
    L0,
    residual,
    small,
    sub_solution,
    full_coefficient,
    zero(L0),
    defect,
    true,
    "terminal static step",
  )
end
