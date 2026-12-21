struct ExactJaynesCummingsLadder{T,R}
  boson_site::Int
  level_site::Int
  g_lvl::Int
  e_lvl::Int
  ωc::R
  ωg::R
  ωe::R
  g::T
  κ::R
  γ::R
end

function extract_jaynes_cummings_ladder(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  R <: Rational || throw(
    TerminalGaugeUnsupported(
      "Jaynes-Cummings terminal gauge currently requires numeric rational parameters"
    ),
  )
  algebra = representation.algebra
  sites = algebra.sites
  length(sites) == 2 || throw(
    TerminalGaugeUnsupported(
      "Jaynes-Cummings gauge requires one boson site and one 2-level site"
    ),
  )
  b_site = findfirst(s -> s.kind == BOSON_SITE, sites)
  l_site = findfirst(s -> s.kind == LEVEL_SITE, sites)
  (isnothing(b_site) || isnothing(l_site) || sites[l_site].levels != 2) && throw(
    TerminalGaugeUnsupported(
      "Jaynes-Cummings gauge requires one boson site and one 2-level site"
    ),
  )
  b_off = algebra.offsets[b_site]
  l_off = algebra.offsets[l_site]
  H0 = native_hamiltonian(representation, L0)
  C0 = native_kossakowski(representation, L0)

  g_lvl = 0
  e_lvl = 0
  g_val = zero(T)
  ωc = zero(R)
  ω_diag = exact_zeros(R, 2)
  for (mon, c) in H0.terms
    iszero(c) && continue
    bk, bl = mon[b_off + 1], mon[b_off + 2]
    la, lb = mon[l_off + 1], mon[l_off + 2]
    if bk == 1 && bl == 1 && la == 0 && lb == 0
      iszero(imag(c)) || throw(TerminalGaugeUnsupported("cavity frequency must be real"))
      ωc += real(c)
    elseif bk == 0 && bl == 0 && la == lb && la > 0
      iszero(imag(c)) || throw(TerminalGaugeUnsupported("qubit frequency must be real"))
      ω_diag[la] += real(c)
    elseif bk == 0 && bl == 1 && la != lb && la > 0 && lb > 0
      if g_lvl == 0
        e_lvl = la
        g_lvl = lb
        g_val = c
      elseif e_lvl == la && g_lvl == lb
        g_val += c
      else
        throw(
          TerminalGaugeUnsupported(
            "Jaynes-Cummings Hamiltonian cannot mix rotating and counter-rotating terms"
          ),
        )
      end
    elseif bk == 1 && bl == 0 && la != lb && la > 0 && lb > 0
      continue
    else
      throw(
        TerminalGaugeUnsupported(
          "Jaynes-Cummings Hamiltonian supports ωc a†a + ω_g|g><g| + ω_e|e><e| + g(aσ+ + a†σ-)",
        ),
      )
    end
  end
  (g_lvl > 0 && !iszero(g_val)) || throw(
    TerminalGaugeUnsupported(
      "Jaynes-Cummings gauge requires a nonzero rotating-wave coupling g(aσ+ + a†σ-)"
    ),
  )
  ad_sm_mon = copy(identity_monomial(algebra))
  ad_sm_mon[b_off + 1] = 1
  ad_sm_mon[l_off + 1] = g_lvl
  ad_sm_mon[l_off + 2] = e_lvl
  conj(g_val) == get(H0.terms, ad_sm_mon, zero(T)) ||
    throw(TerminalGaugeUnsupported("Jaynes-Cummings coupling must be Hermitian"))

  m_a = copy(identity_monomial(algebra))
  m_a[b_off + 2] = 1
  idx_a = get(representation.index, m_a, 0)
  m_sm = copy(identity_monomial(algebra))
  m_sm[l_off + 1] = g_lvl
  m_sm[l_off + 2] = e_lvl
  idx_sm = get(representation.index, m_sm, 0)

  n = length(representation.frame)
  κ = zero(R)
  γ = zero(R)
  for j in 1:n, i in 1:n
    v = C0[i, j]
    iszero(v) && continue
    if i == j && i == idx_a
      iszero(imag(v)) || throw(TerminalGaugeUnsupported("bosonic loss rate must be real"))
      κ = real(v)
    elseif i == j && i == idx_sm
      iszero(imag(v)) || throw(TerminalGaugeUnsupported("qubit decay rate must be real"))
      γ = real(v)
    else
      throw(
        TerminalGaugeUnsupported(
          "Jaynes-Cummings gauge supports cavity loss κ D[a] and qubit decay γ D[σ-]"
        ),
      )
    end
  end
  exact_definitely_positive(κ) ||
    throw(TerminalGaugeUnsupported("Jaynes-Cummings gauge requires positive cavity loss κ"))
  exact_definitely_nonnegative(γ) ||
    throw(TerminalGaugeUnsupported("Jaynes-Cummings qubit decay γ must be nonnegative"))

  return ExactJaynesCummingsLadder{T,R}(
    b_site, l_site, g_lvl, e_lvl, ωc, ω_diag[g_lvl], ω_diag[e_lvl], g_val, κ, γ
  )
end

struct JCRatComplex{E}
  re::E
  im::E
end

function jc_add(a::JCRatComplex{E}, b::JCRatComplex{E}) where {E}
  return JCRatComplex{E}(a.re + b.re, a.im + b.im)
end
function jc_sub(a::JCRatComplex{E}, b::JCRatComplex{E}) where {E}
  return JCRatComplex{E}(a.re - b.re, a.im - b.im)
end
jc_neg(a::JCRatComplex{E}) where {E} = JCRatComplex{E}(-a.re, -a.im)
function jc_mul(a::JCRatComplex{E}, b::JCRatComplex{E}) where {E}
  return JCRatComplex{E}(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
end
jc_iszero(a::JCRatComplex) = iszero(a.re) && iszero(a.im)
jc_zero(F) = JCRatComplex(zero(F), zero(F))
jc_one(F) = JCRatComplex(one(F), zero(F))

function jc_mat_zero(F, m::Int, n::Int)
  z = jc_zero(F)
  return fill(z, m, n)
end

function jc_mat_id(F, n::Int)
  M = jc_mat_zero(F, n, n)
  o = jc_one(F)
  for i in 1:n
    M[i, i] = o
  end
  return M
end

function jc_mat_mul(A::Matrix{JCRatComplex{E}}, B::Matrix{JCRatComplex{E}}, F) where {E}
  m, k = size(A)
  _, n = size(B)
  C = jc_mat_zero(F, m, n)
  for j in 1:n, l in 1:k
    b = B[l, j]
    jc_iszero(b) && continue
    for i in 1:m
      a = A[i, l]
      jc_iszero(a) || (C[i, j] = jc_add(C[i, j], jc_mul(a, b)))
    end
  end
  return C
end

function jc_mat_kron(A::Matrix{JCRatComplex{E}}, B::Matrix{JCRatComplex{E}}, F) where {E}
  m1, n1 = size(A)
  m2, n2 = size(B)
  C = jc_mat_zero(F, m1 * m2, n1 * n2)
  for j1 in 1:n1, i1 in 1:m1
    a = A[i1, j1]
    jc_iszero(a) && continue
    r0 = (i1 - 1) * m2
    c0 = (j1 - 1) * n2
    for j2 in 1:n2, i2 in 1:m2
      b = B[i2, j2]
      jc_iszero(b) || (C[r0 + i2, c0 + j2] = jc_mul(a, b))
    end
  end
  return C
end

function jc_mat_transpose(A::Matrix{JCRatComplex{E}}) where {E}
  m, n = size(A)
  return JCRatComplex{E}[A[j, i] for i in 1:n, j in 1:m]
end

function jc_const(F, c::T) where {T}
  return JCRatComplex(F(Nemo.QQ(real(c))), F(Nemo.QQ(imag(c))))
end

function jc_real_const(F, r)
  return JCRatComplex(F(Nemo.QQ(r)), zero(F))
end

function jc_imag_const(F, r)
  return JCRatComplex(zero(F), F(Nemo.QQ(r)))
end

function jc_H_eff_left(ladder::ExactJaynesCummingsLadder{T,R}, F, N_var) where {T,R}
  M = jc_mat_zero(F, 2, 2)
  z = zero(F)
  h_re = -F(Nemo.QQ(ladder.κ)) * N_var / 2
  h_im = -(F(Nemo.QQ(ladder.ωc)) * N_var + F(Nemo.QQ(ladder.ωg)))
  M[1, 1] = JCRatComplex(h_re, h_im)
  e_re = -(F(Nemo.QQ(ladder.κ)) * (N_var - one(F)) + F(Nemo.QQ(ladder.γ))) / 2
  e_im = -(F(Nemo.QQ(ladder.ωc)) * (N_var - one(F)) + F(Nemo.QQ(ladder.ωe)))
  M[2, 2] = JCRatComplex(e_re, e_im)
  gc = jc_const(F, conj(ladder.g))
  M[1, 2] = jc_mul(JCRatComplex(z, -one(F)), gc)
  gv = jc_const(F, ladder.g)
  M[2, 1] = jc_mul(JCRatComplex(z, -N_var), gv)
  return M
end

function jc_H_eff_right(ladder::ExactJaynesCummingsLadder{T,R}, F, Np_var) where {T,R}
  M = jc_mat_zero(F, 2, 2)
  z = zero(F)
  h_re = -F(Nemo.QQ(ladder.κ)) * Np_var / 2
  h_im = F(Nemo.QQ(ladder.ωc)) * Np_var + F(Nemo.QQ(ladder.ωg))
  M[1, 1] = JCRatComplex(h_re, h_im)
  e_re = -(F(Nemo.QQ(ladder.κ)) * (Np_var - one(F)) + F(Nemo.QQ(ladder.γ))) / 2
  e_im = F(Nemo.QQ(ladder.ωc)) * (Np_var - one(F)) + F(Nemo.QQ(ladder.ωe))
  M[2, 2] = JCRatComplex(e_re, e_im)
  gc = jc_const(F, conj(ladder.g))
  M[1, 2] = jc_mul(JCRatComplex(z, one(F)), gc)
  gv = jc_const(F, ladder.g)
  M[2, 1] = jc_mul(JCRatComplex(z, Np_var), gv)
  return M
end

function jc_mat_add(A::Matrix{JCRatComplex{E}}, B::Matrix{JCRatComplex{E}}) where {E}
  m, n = size(A)
  return Matrix{JCRatComplex{E}}(
    JCRatComplex{E}[jc_add(A[i, j], B[i, j]) for i in 1:m, j in 1:n]
  )
end

function jc_mat_neg(A::Matrix{JCRatComplex{E}}) where {E}
  m, n = size(A)
  return Matrix{JCRatComplex{E}}(JCRatComplex{E}[jc_neg(A[i, j]) for i in 1:m, j in 1:n])
end

function jc_A0(ladder::ExactJaynesCummingsLadder{T,R}, F, N_var, Np_var) where {T,R}
  I2 = jc_mat_id(F, 2)
  HL = jc_H_eff_left(ladder, F, N_var)
  HRt = jc_mat_transpose(jc_H_eff_right(ladder, F, Np_var))
  A = jc_mat_kron(I2, HL, F)
  B = jc_mat_kron(HRt, I2, F)
  return jc_mat_add(A, B)
end

function jc_J_jump(ladder::ExactJaynesCummingsLadder{T,R}, F, N_var) where {T,R}
  I2 = jc_mat_id(F, 2)
  Ma = jc_mat_zero(F, 2, 2)
  Ma[1, 1] = JCRatComplex(F(Nemo.QQ(ladder.κ)) * N_var, zero(F))
  Ma[2, 2] = JCRatComplex(F(Nemo.QQ(ladder.κ)) * (N_var - one(F)), zero(F))
  J = jc_mat_kron(I2, Ma, F)
  if !iszero(ladder.γ)
    Sm = jc_mat_zero(F, 2, 2)
    Sm[1, 2] = jc_real_const(F, ladder.γ)
    Spt = jc_mat_zero(F, 2, 2)
    Spt[1, 2] = jc_one(F)
    J_q = jc_mat_kron(Spt, Sm, F)
    J = jc_mat_add(J, J_q)
  end
  return J
end

function jc_solve_sylvester_4x4(
  A_left::Matrix{JCRatComplex{E}},
  A_right::Matrix{JCRatComplex{E}},
  RHS::Matrix{JCRatComplex{E}},
  F,
) where {E}
  M = Nemo.zero_matrix(F, 32, 32)
  b = Nemo.zero_matrix(F, 32, 1)
  for j in 1:4, i in 1:4
    idx = i + (j - 1) * 4
    r_re = 2 * idx - 1
    r_im = 2 * idx
    b[r_re, 1] = RHS[i, j].re
    b[r_im, 1] = RHS[i, j].im
    for k in 1:4
      al = A_left[i, k]
      if !jc_iszero(al)
        c_idx = k + (j - 1) * 4
        c_re = 2 * c_idx - 1
        c_im = 2 * c_idx
        M[r_re, c_re] += al.re
        M[r_re, c_im] -= al.im
        M[r_im, c_re] += al.im
        M[r_im, c_im] += al.re
      end
      ar = A_right[k, j]
      if !jc_iszero(ar)
        c_idx = i + (k - 1) * 4
        c_re = 2 * c_idx - 1
        c_im = 2 * c_idx
        M[r_re, c_re] -= ar.re
        M[r_re, c_im] += ar.im
        M[r_im, c_re] -= ar.im
        M[r_im, c_im] -= ar.re
      end
    end
  end
  ok, sol = Nemo.can_solve_with_solution(M, b; side=:right)
  ok || return nothing
  X = jc_mat_zero(F, 4, 4)
  for j in 1:4, i in 1:4
    idx = i + (j - 1) * 4
    X[i, j] = JCRatComplex(sol[2 * idx - 1, 1], sol[2 * idx, 1])
  end
  return X
end

function jc_monomial_excitation_shift(
  mon::Monomial, ladder::ExactJaynesCummingsLadder, algebra::OperatorAlgebra
)
  b_off = algebra.offsets[ladder.boson_site]
  l_off = algebra.offsets[ladder.level_site]
  db = mon[b_off + 1] - mon[b_off + 2]
  la, lb = mon[l_off + 1], mon[l_off + 2]
  dl = if la == lb
    0
  elseif la == ladder.e_lvl && lb == ladder.g_lvl
    1
  else
    -1
  end
  return db + dl
end

function jc_monomial_matrix(
  mon::Monomial, ladder::ExactJaynesCummingsLadder, algebra::OperatorAlgebra, F, N_var
)
  b_off = algebra.offsets[ladder.boson_site]
  l_off = algebra.offsets[ladder.level_site]
  bk, bl = mon[b_off + 1], mon[b_off + 2]
  la, lb = mon[l_off + 1], mon[l_off + 2]
  L_mat = jc_mat_zero(F, 2, 2)
  o = jc_one(F)
  if la == 0 && lb == 0
    L_mat[1, 1] = o
    L_mat[2, 2] = o
  else
    r = la == ladder.g_lvl ? 1 : 2
    c = lb == ladder.g_lvl ? 1 : 2
    L_mat[r, c] = o
  end
  dl = la == lb ? 0 : (la == ladder.e_lvl ? 1 : -1)
  N_after_lvl = N_var + F(dl)
  B_mat = jc_mat_id(F, 2)
  for s in 0:(bl - 1)
    step = jc_mat_zero(F, 2, 2)
    step[1, 1] = JCRatComplex(N_after_lvl - F(s), zero(F))
    step[2, 2] = JCRatComplex(N_after_lvl - F(s + 1), zero(F))
    B_mat = jc_mat_mul(step, B_mat, F)
  end
  return jc_mat_mul(B_mat, L_mat, F), bk - bl + dl
end

function jc_superoperator_invariants(
  ladder::ExactJaynesCummingsLadder{T,R}, Y_terms::Vector, algebra::OperatorAlgebra{T,R}
) where {T,R}
  PR, (N_poly, Np_poly) = Nemo.polynomial_ring(Nemo.QQ, [:N, :Np])
  F = Nemo.fraction_field(PR)
  N_var = F(N_poly)
  Np_var = F(Np_poly)

  smax = 0
  for terms in Y_terms, ((X, M), c) in terms
    iszero(c) && continue
    sx = jc_monomial_excitation_shift(X, ladder, algebra)
    sm = jc_monomial_excitation_shift(M, ladder, algebra)
    sx == -sm || continue
    sx > smax && (smax = sx)
  end

  A0_cur = jc_A0(ladder, F, N_var, Np_var)
  R_mats = Vector{Matrix{JCRatComplex{typeof(N_var)}}}(undef, smax + 1)
  L_mats = Vector{Matrix{JCRatComplex{typeof(N_var)}}}(undef, smax + 1)
  R_mats[1] = jc_mat_id(F, 4)
  L_mats[1] = jc_mat_id(F, 4)
  for j in 1:smax
    A_down = jc_A0(ladder, F, N_var - F(j), Np_var - F(j))
    J_down = jc_J_jump(ladder, F, N_var - F(j - 1))
    rhs_R = jc_mat_neg(jc_mat_mul(J_down, R_mats[j], F))
    Rj = jc_solve_sylvester_4x4(A_down, A0_cur, rhs_R, F)
    isnothing(Rj) &&
      throw(TerminalGaugeUnsupported("Jaynes-Cummings ladder is resonant at shift -$j"))
    R_mats[j + 1] = Rj

    A_up = jc_A0(ladder, F, N_var + F(j), Np_var + F(j))
    J_up = jc_J_jump(ladder, F, N_var + F(j))
    rhs_L = jc_mat_mul(L_mats[j], J_up, F)
    Lj = jc_solve_sylvester_4x4(A0_cur, A_up, rhs_L, F)
    isnothing(Lj) &&
      throw(TerminalGaugeUnsupported("Jaynes-Cummings ladder is resonant at shift +$j"))
    L_mats[j + 1] = Lj
  end

  I2 = jc_mat_id(F, 2)
  HL = jc_H_eff_left(ladder, F, N_var)
  HRt = jc_mat_transpose(jc_H_eff_right(ladder, F, Np_var))
  comm_basis = [
    jc_mat_id(F, 4),
    jc_mat_kron(I2, HL, F),
    jc_mat_kron(HRt, I2, F),
    jc_mat_kron(HRt, HL, F),
  ]

  E_type = typeof(N_var)
  out = Vector{Vector{JCRatComplex{E_type}}}(undef, length(Y_terms))
  for (idx, terms) in pairs(Y_terms)
    I_Y = jc_mat_zero(F, 4, 4)
    for ((X, M), c) in terms
      iszero(c) && continue
      sx = jc_monomial_excitation_shift(X, ladder, algebra)
      sm = jc_monomial_excitation_shift(M, ladder, algebra)
      (sx == -sm && sx >= 0) || continue
      s = sx
      cc = jc_const(F, c)
      for j in 0:s
        i = s - j
        N_in = N_var - F(j)
        Np_in = Np_var - F(j)
        MX, _ = jc_monomial_matrix(X, ladder, algebra, F, N_in)
        MY, _ = jc_monomial_matrix(M, ladder, algebra, F, Np_in + F(s))
        Y_blk = jc_mat_kron(jc_mat_transpose(MY), MX, F)
        term = jc_mat_mul(L_mats[i + 1], jc_mat_mul(Y_blk, R_mats[j + 1], F), F)
        for col in 1:4, row in 1:4
          I_Y[row, col] = jc_add(I_Y[row, col], jc_mul(cc, term[row, col]))
        end
      end
    end
    vals = JCRatComplex{E_type}[]
    for Ck in comm_basis
      tr_val = jc_zero(F)
      for b in 1:4, a in 1:4
        tr_val = jc_add(tr_val, jc_mul(Ck[a, b], I_Y[b, a]))
      end
      push!(vals, tr_val)
    end
    out[idx] = vals
  end
  return out
end

function jc_invariant_matrix(
  inv_vecs::Vector{Vector{JCRatComplex{E}}}, ::Type{R}
) where {E,R}
  isempty(inv_vecs) && return exact_zeros(R, 0, 0)
  n_cols = length(inv_vecs)
  n_inv = length(inv_vecs[1])
  poly_cols = Vector{Vector{Tuple{Any,Any}}}(undef, n_cols)
  for j in 1:n_cols
    poly_cols[j] = Tuple{Any,Any}[]
  end
  mon_sets = [Set{Tuple{Int,Int}}() for _ in 1:(2 * n_inv)]
  cleared = Matrix{Any}(undef, 2 * n_inv, n_cols)
  for k in 1:n_inv
    for comp in 1:2
      row_id = 2 * k - 2 + comp
      dens = Any[]
      for j in 1:n_cols
        el = comp == 1 ? inv_vecs[j][k].re : inv_vecs[j][k].im
        iszero(el) && continue
        d = denominator(el)
        any(==(d), dens) || push!(dens, d)
      end
      lcm_den = nothing
      for d in dens
        lcm_den = isnothing(lcm_den) ? d : Nemo.lcm(lcm_den, d)
      end
      for j in 1:n_cols
        el = comp == 1 ? inv_vecs[j][k].re : inv_vecs[j][k].im
        if iszero(el)
          cleared[row_id, j] = nothing
        else
          p = numerator(el) * Nemo.divexact(lcm_den, denominator(el))
          cleared[row_id, j] = p
          for exp_v in Nemo.exponent_vectors(p)
            push!(mon_sets[row_id], (exp_v[1], exp_v[2]))
          end
        end
      end
    end
  end
  sorted_mons = [sort!(collect(s)) for s in mon_sets]
  total_rows = sum(length, sorted_mons; init=0)
  M = exact_zeros(R, total_rows, n_cols)
  row_off = 0
  for row_id in 1:(2 * n_inv)
    mons = sorted_mons[row_id]
    mon_idx = Dict{Tuple{Int,Int},Int}(m => i for (i, m) in pairs(mons))
    for j in 1:n_cols
      p = cleared[row_id, j]
      isnothing(p) && continue
      for (c, exp_v) in zip(Nemo.coefficients(p), Nemo.exponent_vectors(p))
        M[row_off + mon_idx[(exp_v[1], exp_v[2])], j] = flint_from_qq(R, c)
      end
    end
    row_off += length(mons)
  end
  return M
end

function jc_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  small::Vector{Int},
  ladder::ExactJaynesCummingsLadder{T,R},
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  m = length(small)
  cand_H = AlgebraOperator{T,R}[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_terms = Vector{Dict{Tuple{Monomial,Monomial},T}}()
  selected = falses(length(frame))
  for μ in small
    jc_monomial_excitation_shift(frame[μ], ladder, algebra) == 0 && (selected[μ] = true)
  end
  zero_frame = exact_zeros(T, length(frame), length(frame))
  for h in hermitian_generators(representation, selected)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    push!(Y_terms, native_gksl(representation, h, zero_frame).terms)
  end
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for i in 1:m, j in i:m
    μ, ν = small[i], small[j]
    jc_monomial_excitation_shift(frame[μ], ladder, algebra) ==
    jc_monomial_excitation_shift(frame[ν], ladder, algebra) || continue
    if i == j
      push!(cand_H, empty_H)
      push!(cand_C, (i, i, false))
      push!(Y_terms, frame_dissipator_unit(representation, μ, μ).terms)
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, false))
      push!(Y_terms, re_dir.terms)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, true))
      push!(Y_terms, im_dir.terms)
    end
  end
  return cand_H, cand_C, Y_terms
end

function jc_charge_neutral(
  Y::AlgebraSuperoperator{T,R},
  ladder::ExactJaynesCummingsLadder{T,R},
  algebra::OperatorAlgebra,
) where {T,R}
  for ((X, M), c) in Y.terms
    iszero(c) && continue
    sx = jc_monomial_excitation_shift(X, ladder, algebra)
    sm = jc_monomial_excitation_shift(M, ladder, algebra)
    sx == -sm || return false
  end
  return true
end

function solve_jaynes_cummings_terminal_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  ladder = extract_jaynes_cummings_ladder(representation, L0)
  algebra = representation.algebra
  n = length(representation.frame)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  m = length(small)
  cand_H, cand_C, Y_terms = jc_candidates(representation, small, ladder)
  inv_vecs = jc_superoperator_invariants(ladder, Y_terms, algebra)
  null = exact_nullspace(jc_invariant_matrix(inv_vecs, R))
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
    (cand_C[k][1] != 0 || iszero(x[k])) && continue
    H_defect += scale_operator(T(coordinate * x[k]), cand_H[k])
  end
  full_coefficient = embed_submatrix(T, n, small, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  jc_charge_neutral(defect, ladder, algebra) || throw(
    TerminalGaugeUnsupported(
      "Jaynes-Cummings terminal defect introduces uncertified inter-sector coupling"
    ),
  )
  defect_inv = only(jc_superoperator_invariants(ladder, [defect.terms], algebra))
  all(jc_iszero, defect_inv) || throw(
    TerminalGaugeUnsupported(
      "the exact Jaynes-Cummings algebraic invariant of the terminal defect does not vanish",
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
    "Jaynes-Cummings terminal static step",
  )
end
