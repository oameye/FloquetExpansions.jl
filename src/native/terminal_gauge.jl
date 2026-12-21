struct TerminalGaugeUnsupported <: Exception
  message::String
end

Base.showerror(io::IO, error::TerminalGaugeUnsupported) = print(io, error.message)

const BiPoly{T} = Dict{Tuple{Int,Int},T}

bipoly_const(c::T) where {T} = iszero(c) ? BiPoly{T}() : BiPoly{T}((0, 0) => c)
bipoly_m(::Type{T}) where {T} = BiPoly{T}((1, 0) => one(T))
bipoly_m2(::Type{T}) where {T} = BiPoly{T}((0, 1) => one(T))

function bipoly_add(a::BiPoly{T}, b::BiPoly{T}) where {T}
  out = copy(a)
  for (k, v) in b
    nv = get(out, k, zero(T)) + v
    iszero(nv) ? delete!(out, k) : (out[k] = nv)
  end
  return out
end

function bipoly_sub(a::BiPoly{T}, b::BiPoly{T}) where {T}
  out = copy(a)
  for (k, v) in b
    nv = get(out, k, zero(T)) - v
    iszero(nv) ? delete!(out, k) : (out[k] = nv)
  end
  return out
end

function bipoly_scale(c::T, a::BiPoly{T}) where {T}
  iszero(c) && return BiPoly{T}()
  out = BiPoly{T}()
  for (k, v) in a
    nv = c * v
    iszero(nv) || (out[k] = nv)
  end
  return out
end

function bipoly_mul(a::BiPoly{T}, b::BiPoly{T}) where {T}
  (isempty(a) || isempty(b)) && return BiPoly{T}()
  out = BiPoly{T}()
  for ((i1, j1), v1) in a, ((i2, j2), v2) in b
    k = (i1 + i2, j1 + j2)
    nv = get(out, k, zero(T)) + v1 * v2
    iszero(nv) ? delete!(out, k) : (out[k] = nv)
  end
  return out
end

function bipoly_falling(::Type{T}, which::Int, shift::Int, k::Int) where {T}
  p = bipoly_const(one(T))
  var = which == 1 ? bipoly_m(T) : bipoly_m2(T)
  for s in 0:(k - 1)
    p = bipoly_mul(p, bipoly_sub(var, bipoly_const(T(shift + s))))
  end
  return p
end

function bipoly_rising(::Type{T}, which::Int, k::Int) where {T}
  p = bipoly_const(one(T))
  var = which == 1 ? bipoly_m(T) : bipoly_m2(T)
  for s in 1:k
    p = bipoly_mul(p, bipoly_add(var, bipoly_const(T(s))))
  end
  return p
end

function bipoly_proportional(a::BiPoly{T}, b::BiPoly{T}) where {T}
  length(a) == length(b) || return nothing
  isempty(a) && return zero(T)
  k0, v0 = first(a)
  haskey(b, k0) || return nothing
  ratio = b[k0] / v0
  for (k, va) in a
    (haskey(b, k) && b[k] == ratio * va) || return nothing
  end
  return ratio
end

struct ExactBosonLadder{T}
  diagonal::Vector{Tuple{Int,Int,T}}
  losses::Dict{Int,T}
end

function extract_boson_ladder(
  representation::AlgebraicLiouvilleRepresentation{T}, L0::AlgebraSuperoperator{T}
) where {T}
  sites = representation.algebra.sites
  length(sites) == 1 || throw(
    TerminalGaugeUnsupported(
      "it needs a single bosonic site, but the model has $(length(sites))"
    ),
  )
  sites[1].kind == BOSON_SITE || throw(TerminalGaugeUnsupported("it needs a bosonic site"))
  diagonal = Tuple{Int,Int,T}[]
  losses = Dict{Int,T}()
  for ((X, M), c) in L0.terms
    if X[1] == 0 && M[2] == 0 && X[2] == M[1] && X[2] >= 1
      losses[X[2]] = get(losses, X[2], zero(T)) + c
    elseif X[1] == X[2] && M[1] == M[2]
      push!(diagonal, (X[1], M[1], c))
    else
      throw(
        TerminalGaugeUnsupported(
          "it needs a number-diagonal averaged generator plus multi-photon loss, " *
          "but the averaged generator has the term $X ρ $M",
        ),
      )
    end
  end
  for (p, v) in collect(losses)
    iszero(v) && delete!(losses, p)
  end
  return ExactBosonLadder{T}(diagonal, losses)
end

function ladder_lambda_poly(ladder::ExactBosonLadder{T}, dm::Int, dm2::Int) where {T}
  val = BiPoly{T}()
  for (k, k2, c) in ladder.diagonal
    term = bipoly_mul(bipoly_falling(T, 1, -dm, k), bipoly_falling(T, 2, -dm2, k2))
    val = bipoly_add(val, bipoly_scale(c, term))
  end
  return val
end

function certify_intra_sector_nonresonance(ladder::ExactBosonLadder{T}) where {T}
  isempty(ladder.losses) && throw(
    TerminalGaugeUnsupported(
      "the averaged generator is resonant on the Fock lattice: it has no multi-photon loss",
    ),
  )
  for (_, kp) in ladder.losses
    (iszero(imag(kp)) && exact_definitely_positive(real(kp))) || throw(
      TerminalGaugeUnsupported(
        "the averaged generator needs strictly positive real multi-photon loss rates"
      ),
    )
  end
  p_step = reduce(gcd, keys(ladder.losses))
  if p_step == 1
    haskey(ladder.losses, 1) || throw(
      TerminalGaugeUnsupported(
        "the averaged generator is resonant on the Fock lattice: it lacks positive " *
        "one-photon loss",
      ),
    )
  elseif p_step != 2
    throw(
      TerminalGaugeUnsupported(
        "the averaged generator is resonant on the Fock lattice: pure $p_step-photon loss " *
        "has a multi-dimensional steady-state manifold",
      ),
    )
  end
  step_gap = bipoly_sub(
    ladder_lambda_poly(ladder, 0, 0), ladder_lambda_poly(ladder, p_step, p_step)
  )
  const_real = real(get(step_gap, (0, 0), zero(T)))
  exact_definitely_positive(const_real) || throw(
    TerminalGaugeUnsupported(
      "the averaged generator is resonant along constant-charge Fock ladders"
    ),
  )
  for (_, v) in step_gap
    exact_definitely_nonnegative(real(v)) || throw(
      TerminalGaugeUnsupported(
        "the averaged generator cannot be certified non-resonant along constant-charge " *
        "Fock ladders",
      ),
    )
  end
  return true
end

function ladder_energy_coefficients(ladder::ExactBosonLadder{T}, ::Type{R}) where {T,R}
  lam = ladder_lambda_poly(ladder, 0, 0)
  max_deg = maximum(first, keys(lam); init=0)
  coeffs = exact_zeros(R, max_deg)
  for ((a, b), v) in lam
    (b == 0 && a >= 1) || continue
    coeffs[a] = -imag(v)
  end
  while !isempty(coeffs) && iszero(coeffs[end])
    pop!(coeffs)
  end
  return coeffs
end

function ladder_decay_poly(ladder::ExactBosonLadder{T}, ::Type{R}) where {T,R}
  lam = ladder_lambda_poly(ladder, 0, 0)
  out = BiPoly{R}()
  for (k, v) in lam
    rv = real(v)
    iszero(rv) || (out[k] = rv)
  end
  return out
end

function is_linear_decay_only(decay::BiPoly{R}, κ1::R) where {R}
  expected = BiPoly{R}()
  half = -κ1 / 2
  iszero(half) || (expected[(1, 0)]=half; expected[(0, 1)]=half)
  return decay == expected
end

function is_two_photon_decay(decay::BiPoly{R}, κ1::R, κ2::R) where {R}
  expected = BiPoly{R}()
  c1 = -(κ1 - κ2) / 2
  c2 = -κ2 / 2
  iszero(c1) || (expected[(1, 0)]=c1; expected[(0, 1)]=c1)
  iszero(c2) || (expected[(2, 0)]=c2; expected[(0, 2)]=c2)
  return decay == expected
end

function extract_linear_dephasing(decay::BiPoly{R}, κ1::R) where {R}
  has_cross = haskey(decay, (1, 1))
  has_cross || return nothing
  γ = decay[(1, 1)]
  exact_definitely_positive(γ) || return nothing
  expected = BiPoly{R}(
    (1, 0) => -κ1 / 2, (0, 1) => -κ1 / 2, (2, 0) => -γ / 2, (0, 2) => -γ / 2, (1, 1) => γ
  )
  for (k, v) in collect(expected)
    iszero(v) && delete!(expected, k)
  end
  return decay == expected ? γ : nothing
end

function certify_kerr_ratio_nonresonant(c1::R, c2::R) where {R<:Rational}
  ratio = -c1 / c2
  if denominator(ratio) == 1 && numerator(ratio) >= 1
    throw(
      TerminalGaugeUnsupported(
        "the averaged generator is resonant on the Fock lattice: c1 + c2 * S = 0 at " *
        "S = $(numerator(ratio))",
      ),
    )
  end
  return true
end

function certify_monotone_energy(coeffs::Vector{R}) where {R}
  all_pos =
    all(exact_definitely_nonnegative, coeffs) && any(exact_definitely_positive, coeffs)
  all_neg =
    all(x -> exact_definitely_nonnegative(-x), coeffs) &&
    any(exact_definitely_negative, coeffs)
  (all_pos || all_neg) && return true
  return throw(
    TerminalGaugeUnsupported(
      "global non-resonance cannot be certified for this anharmonic energy spectrum"
    ),
  )
end

function certify_two_photon_kerr_nonresonant(
  c1::R, c2::R, κ1::R, κ2::R, charges::Set{Int}
) where {R<:Rational}
  iszero(c2) && throw(
    TerminalGaugeUnsupported(
      "global non-resonance with two-photon loss requires nonzero Kerr anharmonicity"
    ),
  )
  r_c = c1 / c2
  r_k = κ1 / κ2 - 1
  signed_charges = union(charges, Set(-q for q in charges))
  for q in signed_charges
    aq = abs(q)
    if iseven(aq)
      S0 = -r_c
      if denominator(S0) == 1 &&
        numerator(S0) >= aq ÷ 2 &&
        mod(numerator(S0) - aq ÷ 2, 2) == 0
        throw(
          TerminalGaugeUnsupported(
            "the averaged generator is resonant on the Fock lattice at S = $(numerator(S0))"
          ),
        )
      end
    end
    if iszero(κ1) && aq == 1 && iszero(c1 + c2)
      throw(
        TerminalGaugeUnsupported(
          "the averaged generator is resonant on the Fock lattice at S = 1"
        ),
      )
    end
    for dS in 1:(aq - 2)
      num = q^2 * (2 * r_c + dS) - dS^2 * (dS + 2 * r_k)
      den = 2 * (dS^2 - q^2)
      S_prime = num / den
      (denominator(S_prime) == 1 && numerator(S_prime) >= 0) || continue
      Sp = Int(numerator(S_prime))
      S = Sp + dS
      D_rat = q * (r_c + Sp) / dS
      denominator(D_rat) == 1 || continue
      D = Int(numerator(D_rat))
      Dp = D + q
      if abs(D) <= S && abs(Dp) <= Sp && mod(S - D, 2) == 0 && mod(Sp - Dp, 2) == 0
        m, m2 = (S + D) ÷ 2, (S - D) ÷ 2
        n, n2 = (Sp + Dp) ÷ 2, (Sp - Dp) ÷ 2
        throw(
          TerminalGaugeUnsupported(
            "the averaged generator is resonant on the Fock lattice: the points " *
            "$((m, m2)) and $((n, n2)) have the same eigenvalue",
          ),
        )
      end
    end
  end
  return true
end

function certify_two_photon_kerr_nonresonant(c1, c2, κ1, κ2, charges::Set{Int})
  return throw(
    TerminalGaugeUnsupported(
      "global inter-sector non-resonance with two-photon loss is not certified for " *
      "symbolic parameters",
    ),
  )
end

function certify_dephasing_kerr_nonresonant(
  c1::R, c2::R, κ1::R, γ::R, charges::Set{Int}
) where {R<:Rational}
  iszero(c2) && throw(
    TerminalGaugeUnsupported(
      "global non-resonance with dephasing requires nonzero Kerr anharmonicity"
    ),
  )
  r_g = γ / κ1
  r_c = c1 / c2
  period_big = 2 * lcm(big(denominator(r_g)), big(denominator(r_c)))
  period_big <= 10_000 || throw(
    TerminalGaugeUnsupported(
      "cannot certify dephasing non-resonance: congruence period $period_big is too large"
    ),
  )
  period = Int(period_big)
  for q in charges, D in 0:(period - 1)
    Sp = r_g * D * (2 * D + q) - r_c
    S = Sp + r_g * q * (2 * D + q)
    (denominator(Sp) == 1 && denominator(S) == 1) || continue
    mod(numerator(Sp) - (D + q), 2) == 0 &&
      mod(numerator(S) - D, 2) == 0 &&
      throw(
        TerminalGaugeUnsupported(
          "the averaged generator is resonant on the Fock lattice with dephasing for " *
          "charge difference $q",
        ),
      )
  end
  return true
end

function certify_dephasing_kerr_nonresonant(c1, c2, κ1, γ, charges::Set{Int})
  return throw(
    TerminalGaugeUnsupported(
      "global inter-sector non-resonance with dephasing is not certified for symbolic " *
      "parameters",
    ),
  )
end

function nonzero_superoperator_charges(Y::AlgebraSuperoperator)
  charges = Set{Int}()
  for (((k, l), (k2, l2)), c) in Y.terms
    iszero(c) && continue
    q = (k - l) - (l2 - k2)
    iszero(q) || push!(charges, q)
  end
  return charges
end

function has_odd_zero_charge_term(Y::AlgebraSuperoperator)
  for (((k, l), (k2, l2)), c) in Y.terms
    iszero(c) && continue
    q = (k - l) - (l2 - k2)
    iszero(q) && isodd(k - l) && return true
  end
  return false
end

function certify_terminal_defect_nonresonance(
  ladder::ExactBosonLadder{T}, defect::AlgebraSuperoperator{T}, ::Type{R}
) where {T,R}
  if iszero(real(get(ladder.losses, 1, zero(T)))) && has_odd_zero_charge_term(defect)
    throw(
      TerminalGaugeUnsupported(
        "the averaged generator is resonant on the Fock lattice: pure two-photon loss " *
        "has degenerate steady states coupled by an odd-parity charge-zero defect",
      ),
    )
  end
  return certify_inter_sector_nonresonance(ladder, nonzero_superoperator_charges(defect), R)
end

function certify_inter_sector_nonresonance(
  ladder::ExactBosonLadder{T}, charges::Set{Int}, ::Type{R}
) where {T,R}
  isempty(charges) && return true
  decay = ladder_decay_poly(ladder, R)
  κ1 = real(get(ladder.losses, 1, zero(T)))
  coeffs = ladder_energy_coefficients(ladder, R)
  isempty(coeffs) && throw(
    TerminalGaugeUnsupported(
      "the averaged generator is resonant on the Fock lattice: its diagonal Hamiltonian " *
      "vanishes",
    ),
  )
  length(coeffs) == 1 && return true
  if !iszero(κ1) && is_linear_decay_only(decay, κ1)
    length(coeffs) == 2 && return certify_kerr_ratio_nonresonant(coeffs[1], coeffs[2])
    return certify_monotone_energy(coeffs)
  end
  if length(coeffs) == 2
    if haskey(ladder.losses, 2) &&
      (length(ladder.losses) == 1 || (length(ladder.losses) == 2 && !iszero(κ1)))
      κ2 = real(ladder.losses[2])
      if is_two_photon_decay(decay, κ1, κ2)
        return certify_two_photon_kerr_nonresonant(coeffs[1], coeffs[2], κ1, κ2, charges)
      end
    end
    if !iszero(κ1)
      γ = extract_linear_dephasing(decay, κ1)
      if !isnothing(γ)
        return certify_dephasing_kerr_nonresonant(coeffs[1], coeffs[2], κ1, γ, charges)
      end
    end
  end
  return throw(
    TerminalGaugeUnsupported(
      "global inter-sector non-resonance cannot be certified for this averaged generator"
    ),
  )
end

function exact_invariant_polys(ladder::ExactBosonLadder{T}, Y_terms::Vector) where {T}
  neutrals = Vector{Vector{Tuple{Int,Int,Int,T}}}()
  smax = 0
  for terms in Y_terms
    ts = Tuple{Int,Int,Int,T}[]
    for (((k, l), (k2, l2)), c) in terms
      if k - l == l2 - k2 && k - l >= 0
        s = k - l
        push!(ts, (s, l, k2, T(c)))
        s > smax && (smax = s)
      end
    end
    push!(neutrals, ts)
  end
  lam0 = ladder_lambda_poly(ladder, 0, 0)
  gap_minus = [bipoly_sub(lam0, ladder_lambda_poly(ladder, -s, -s)) for s in 1:smax]
  gap_plus = [bipoly_sub(lam0, ladder_lambda_poly(ladder, u, u)) for u in 1:smax]
  g = smax >= 1 ? gap_minus[1] : bipoly_const(one(T))
  cm_vals = Vector{T}(undef, smax)
  cp_vals = Vector{T}(undef, smax)
  all_prop = true
  for s in 1:smax
    rm = bipoly_proportional(g, gap_minus[s])
    rp = bipoly_proportional(g, gap_plus[s])
    if isnothing(rm) || isnothing(rp)
      all_prop = false
      break
    end
    cm_vals[s] = rm
    cp_vals[s] = rp
  end
  if all_prop
    R_hat = Vector{BiPoly{T}}(undef, smax + 1)
    L_hat = Vector{BiPoly{T}}(undef, smax + 1)
    R_hat[1] = bipoly_const(one(T))
    L_hat[1] = bipoly_const(one(T))
    g_pows = Vector{BiPoly{T}}(undef, smax + 1)
    g_pows[1] = bipoly_const(one(T))
    for k in 1:smax
      g_pows[k + 1] = bipoly_mul(g_pows[k], g)
    end
    for j in 1:smax
      racc = BiPoly{T}()
      lacc = BiPoly{T}()
      for (p, kp) in ladder.losses
        p <= j || continue
        racc = bipoly_add(
          racc, bipoly_scale(kp / cm_vals[j], bipoly_mul(g_pows[p], R_hat[j - p + 1]))
        )
        lacc = bipoly_add(
          lacc, bipoly_scale(kp / cp_vals[j], bipoly_mul(g_pows[p], L_hat[j - p + 1]))
        )
      end
      R_hat[j + 1] = racc
      L_hat[j + 1] = lacc
    end
    return BiPoly{T}[
      let acc = BiPoly{T}()
        for (s, l1, k2, c) in ts
          scale_g = g_pows[smax - s + 1]
          for j in 0:s
            i = s - j
            (isempty(R_hat[j + 1]) || isempty(L_hat[i + 1])) && continue
            p = bipoly_mul(R_hat[j + 1], L_hat[i + 1])
            p = bipoly_mul(p, scale_g)
            p = bipoly_mul(p, bipoly_falling(T, 1, 0, j + l1))
            p = bipoly_mul(p, bipoly_falling(T, 2, 0, j + k2))
            p = bipoly_mul(p, bipoly_rising(T, 1, i))
            p = bipoly_mul(p, bipoly_rising(T, 2, i))
            acc = bipoly_add(acc, bipoly_scale(c, p))
          end
        end
        acc
      end for ts in neutrals
    ]
  end
  R_num = Vector{BiPoly{T}}(undef, smax + 1)
  L_num = Vector{BiPoly{T}}(undef, smax + 1)
  R_num[1] = bipoly_const(one(T))
  L_num[1] = bipoly_const(one(T))
  for j in 1:smax
    racc = BiPoly{T}()
    lacc = BiPoly{T}()
    for (p, kp) in ladder.losses
      p <= j || continue
      rf = bipoly_const(kp)
      lf = bipoly_const(kp)
      for q in (j - p + 1):(j - 1)
        rf = bipoly_mul(rf, gap_minus[q])
        lf = bipoly_mul(lf, gap_plus[q])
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
    rem_m[k + 1] = bipoly_mul(rem_m[k + 2], gap_minus[k + 1])
    rem_p[k + 1] = bipoly_mul(rem_p[k + 2], gap_plus[k + 1])
  end
  return BiPoly{T}[
    let acc = BiPoly{T}()
      for (s, l1, k2, c) in ts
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
          acc = bipoly_add(acc, bipoly_scale(c, p))
        end
      end
      acc
    end for ts in neutrals
  ]
end

function poly_invariant_matrix(polys::Vector{BiPoly{T}}, ::Type{R}) where {T,R}
  monomials = sort!(collect(union(Set{Tuple{Int,Int}}(), (keys(p) for p in polys)...)))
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

function exact_invariant_vanishes(
  ladder::ExactBosonLadder{T}, Y::AlgebraSuperoperator{T}
) where {T}
  return isempty(only(exact_invariant_polys(ladder, [Y.terms])))
end

function boson_charge(monomial::Monomial)
  return monomial[1] - monomial[2]
end

function terminal_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R}, small::Vector{Int}, max_d::Int
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  m = length(small)
  cand_H = Int[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_terms = Vector{Dict{Tuple{Monomial,Monomial},T}}()
  for k in 1:max_d
    push!(cand_H, k)
    push!(cand_C, (0, 0, false))
    Hc = algebra_operator(algebra, [([k, k], one(T))])
    push!(Y_terms, (-im * (left_action(Hc) - right_action(Hc))).terms)
  end
  for i in 1:m, j in i:m
    μ, ν = small[i], small[j]
    boson_charge(frame[μ]) == boson_charge(frame[ν]) || continue
    F = frame_operator(representation, μ)
    Gd = adjoint(frame_operator(representation, ν))
    norm1 = Gd * F
    D1 = sandwich(F, Gd) - (1 // 2) * left_action(norm1) - (1 // 2) * right_action(norm1)
    if i == j
      push!(cand_H, 0)
      push!(cand_C, (i, i, false))
      push!(Y_terms, D1.terms)
    else
      G = frame_operator(representation, ν)
      Fd = adjoint(frame_operator(representation, μ))
      norm2 = Fd * G
      D2 = sandwich(G, Fd) - (1 // 2) * left_action(norm2) - (1 // 2) * right_action(norm2)
      push!(cand_H, 0)
      push!(cand_C, (i, j, false))
      push!(Y_terms, (D1 + D2).terms)
      push!(cand_H, 0)
      push!(cand_C, (i, j, true))
      push!(Y_terms, (im * D1 - im * D2).terms)
    end
  end
  return cand_H, cand_C, Y_terms
end

function embed_subvector(::Type{T}, n::Int, small::Vector{Int}, v::AbstractVector) where {T}
  full = exact_zeros(T, n)
  for (a, μ) in pairs(small)
    iszero(v[a]) || (full[μ] = T(v[a]))
  end
  return full
end

function embed_submatrix(::Type{T}, n::Int, small::Vector{Int}, M::AbstractMatrix) where {T}
  full = exact_zeros(T, n, n)
  for (b, ν) in pairs(small), (a, μ) in pairs(small)
    iszero(M[a, b]) || (full[μ, ν] = T(M[a, b]))
  end
  return full
end

function embed_subcolumns(
  ::Type{T}, n::Int, small::Vector{Int}, M::AbstractMatrix
) where {T}
  full = exact_zeros(T, n, size(M, 2))
  for j in axes(M, 2), (a, μ) in pairs(small)
    iszero(M[a, j]) || (full[μ, j] = T(M[a, j]))
  end
  return full
end

function active_tangent_enlargement(
  representation::AlgebraicLiouvilleRepresentation,
  small::Vector{Int},
  active::AbstractMatrix{<:Number},
)
  frame = representation.frame
  index_of = Dict{Monomial,Int}(mon => i for (i, mon) in pairs(frame))
  pure_active = Tuple{Int,Int,Int}[]
  for j in axes(active, 2)
    nz = Int[i for i in axes(active, 1) if !iszero(active[i, j])]
    length(nz) == 1 || continue
    mon = frame[nz[1]]
    push!(pure_active, (boson_charge(mon), mon[1], mon[2]))
  end
  enlarged = Set{Int}(small)
  for μ in small
    mon = frame[μ]
    k, l = mon[1], mon[2]
    q = k - l
    for (q0, k0, l0) in pure_active
      q == q0 || continue
      for cand in (Monomial([k + 1, l + 1]), Monomial([2 * k - k0, 2 * l - l0]))
        (cand[1] >= 0 && cand[2] >= 0) || continue
        idx = get(index_of, cand, 0)
        idx == 0 || push!(enlarged, idx)
      end
    end
  end
  return sort!(collect(enlarged))
end

function solve_terminal_on_frame(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  ladder::ExactBosonLadder{T},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  small::Vector{Int},
  allow_offdiag::Bool=true,
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  n = length(frame)
  m = length(small)
  max_d = maximum(μ -> sum(frame[μ]), small; init=0)
  cand_H, cand_C, Y_terms = terminal_candidates(representation, small, max_d)
  polys = exact_invariant_polys(ladder, Y_terms)
  null = exact_nullspace(poly_invariant_matrix(polys, R))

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
  exact_invariant_vanishes(ladder, defect) || throw(
    TerminalGaugeUnsupported(
      "the exact algebraic invariant of the terminal defect does not vanish identically"
    ),
  )
  certify_terminal_defect_nonresonance(ladder, defect, R)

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

function native_terminal_static_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  sites = representation.algebra.sites
  if length(sites) >= 2 && all(s -> s.kind == BOSON_SITE, sites)
    return solve_multimode_terminal_step(
      representation, L0, residual, known, active, weights
    )
  end
  if length(sites) == 2 &&
    any(s -> s.kind == BOSON_SITE, sites) &&
    any(s -> s.kind == LEVEL_SITE, sites)
    try
      return solve_dispersive_terminal_step(
        representation, L0, residual, known, active, weights
      )
    catch disp_err
      disp_err isa TerminalGaugeUnsupported || rethrow()
      try
        return solve_jaynes_cummings_terminal_step(
          representation, L0, residual, known, active, weights
        )
      catch jc_err
        jc_err isa TerminalGaugeUnsupported && throw(disp_err)
        rethrow()
      end
    end
  end
  ladder = try
    extract_boson_ladder(representation, L0)
  catch error
    error isa TerminalGaugeUnsupported || rethrow()
    if length(sites) == 1 && sites[1].kind == BOSON_SITE
      try
        return solve_thermal_terminal_step(
          representation, L0, residual, known, active, weights
        )
      catch thermal_err
        thermal_err isa TerminalGaugeUnsupported && throw(error)
        rethrow()
      end
    end
    rethrow()
  end
  certify_intra_sector_nonresonance(ladder)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  first_error = nothing
  for allow_offdiag in (true, false)
    try
      return solve_terminal_on_frame(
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
            return solve_terminal_on_frame(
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
          catch error2
            error2 isa Union{NativePositivityError,TerminalGaugeUnsupported} || rethrow()
            if allow_offdiag
              isnothing(first_error) && (first_error = error2)
            else
              isnothing(first_error) ? rethrow() : throw(first_error)
            end
          end
        elseif allow_offdiag
          isnothing(first_error) && (first_error = error)
        else
          isnothing(first_error) ? rethrow() : throw(first_error)
        end
      elseif error isa TerminalGaugeUnsupported
        if allow_offdiag
          isnothing(first_error) && (first_error = error)
        else
          isnothing(first_error) ? rethrow() : throw(first_error)
        end
      else
        rethrow()
      end
    end
  end
  return throw(
    if isnothing(first_error)
      TerminalGaugeUnsupported("single-mode bosonic terminal step failed")
    else
      first_error
    end,
  )
end

function native_order_step(
  representation::NativeRepresentation,
  families::AbstractVector{<:NativeGaugeFamily},
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  last_order::Int,
  use_catalyst::Bool=false,
  has_catalyst::Bool=false,
)
  try
    return native_static_step(
      representation, families, L0, residual, known, active, weights
    )
  catch error
    error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    if error isa NativePositivityError &&
      representation isa AlgebraicLiouvilleRepresentation
      prosen_step = try_prosen_quadratic_step(
        representation, L0, residual, known, active, weights
      )
      isnothing(prosen_step) || return prosen_step
    end
    if use_catalyst &&
      error isa NativePositivityError &&
      representation isa AlgebraicLiouvilleRepresentation
      obstructed =
        error.certificate isa FarkasCertificate ? error.certificate.obstructed : nothing
      if !has_catalyst && order >= 6
        anchored4 = try_active_anchored_step(
          representation, L0, residual, known, active, weights, min(order - 1, 4)
        )
        isnothing(anchored4) || return anchored4
        throw(CatalystRetryError(order, obstructed))
      end
      anchored = try_active_anchored_step(
        representation, L0, residual, known, active, weights, min(order - 1, 5)
      )
      isnothing(anchored) || return anchored
      order >= 4 && throw(CatalystRetryError(order, obstructed))
    end
    return native_terminal_order_step(
      representation, L0, residual, known, active, weights, order, last_order, error
    )
  end
end

function native_terminal_order_step(
  representation::AlgebraicLiouvilleRepresentation,
  L0,
  residual,
  known,
  active,
  weights,
  order::Int,
  last_order::Int,
  original_error,
)
  if order != last_order
    original_error isa ParameterSignError && throw(original_error)
    throw(
      ArgumentError(
        "retained order $order of the GKSL normal form has no static gauge of " *
        "polynomial degree at most $NATIVE_GAUGE_DEGREE, and a formal terminal gauge " *
        "exists only at the last retained order $last_order; lower the requested order",
      ),
    )
  end
  try
    return native_terminal_static_step(representation, L0, residual, known, active, weights)
  catch error
    error isa Union{TerminalGaugeUnsupported,NativePositivityError,ParameterSignError} ||
      rethrow()
    original_error isa ParameterSignError &&
      error isa TerminalGaugeUnsupported &&
      throw(original_error)
    error isa ParameterSignError && throw(error)
    throw(
      ArgumentError(
        "retained order $order of the GKSL normal form has no static gauge of " *
        "polynomial degree at most $NATIVE_GAUGE_DEGREE, and the terminal isospectral " *
        "gauge does not apply: $(error.message); lower the requested order",
      ),
    )
  end
end

function native_terminal_order_step(
  ::NativeRepresentation,
  L0,
  residual,
  known,
  active,
  weights,
  order::Int,
  last_order::Int,
  original_error,
)
  return throw(original_error)
end
