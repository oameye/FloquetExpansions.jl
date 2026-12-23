struct FrobeniusRCF{T}
  P::Matrix{T}
  Pinv::Matrix{T}
  factors::Vector{Vector{T}}
  offsets::Vector{Int}
end

struct FiniteSylvesterFamily{T,R}
  d::Int
  D::Int
  M0::Matrix{T}
  rcf::FrobeniusRCF{T}
  commutant_entries::Vector{Vector{Tuple{Int,Int,T}}}
  commutant_trace_cols::Matrix{T}
  frame_mats::Vector{Matrix{T}}
  unit_to_frame::Matrix{T}
  conj_perm::Vector{Int}
  conj_scale::Vector{R}
  hilbert_weights::Vector{R}
end

function is_pure_level_algebra(algebra::OperatorAlgebra)
  return !isempty(algebra.sites) && all(s -> s.kind == LEVEL_SITE, algebra.sites)
end

level_hilbert_dimension(algebra::OperatorAlgebra) = prod(s -> s.levels, algebra.sites)

function level_slot_matrix(N::Int, slot::Tuple{Int,Int}, ::Type{T}) where {T}
  slot == (0, 0) && return Matrix{T}(LinearAlgebra.I, N, N)
  M = exact_zeros(T, N, N)
  M[slot[1], slot[2]] = one(T)
  return M
end

function add_kron!(M::Matrix{T}, α::T, A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  iszero(α) && return M
  m1, n1 = size(A)
  m2, n2 = size(B)
  for j1 in 1:n1, i1 in 1:m1
    a = A[i1, j1]
    iszero(a) && continue
    αa = α * a
    r0 = (i1 - 1) * m2
    c0 = (j1 - 1) * n2
    for j2 in 1:n2, i2 in 1:m2
      b = B[i2, j2]
      iszero(b) || (M[r0 + i2, c0 + j2] += αa * b)
    end
  end
  return M
end

function level_monomial_matrix(algebra::OperatorAlgebra{T,R}, mon::Monomial) where {T,R}
  M = fill(one(T), 1, 1)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    loc = level_slot_matrix(site.levels, (mon[off + 1], mon[off + 2]), T)
    M = add_kron!(
      exact_zeros(T, size(M, 1) * site.levels, size(M, 2) * site.levels), one(T), M, loc
    )
  end
  return M
end

function level_superoperator_matrix(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}, d::Int
) where {T,R}
  M = exact_zeros(T, d * d, d * d)
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    add_kron!(
      M, c, transpose(level_monomial_matrix(algebra, Y)), level_monomial_matrix(algebra, X)
    )
  end
  return M
end

function level_dissipator_matrix(F::Matrix{T}, G::Matrix{T}, hw::Vector{R}) where {T,R}
  d = size(F, 1)
  M = exact_zeros(T, d * d, d * d)
  Gd = exact_zeros(T, d, d)
  for j in 1:d, i in 1:d
    v = G[j, i]
    iszero(v) || (Gd[i, j] = T(hw[j] / hw[i]) * conj(v))
  end
  GdF = exact_mul(Gd, F)
  Id = Matrix{T}(LinearAlgebra.I, d, d)
  neg_half = -T(1 // 2)
  add_kron!(M, one(T), transpose(Gd), F)
  add_kron!(M, neg_half, Id, GdF)
  add_kron!(M, neg_half, transpose(GdF), Id)
  return M
end

function level_hamiltonian_matrix(H::Matrix{T}) where {T}
  d = size(H, 1)
  M = exact_zeros(T, d * d, d * d)
  Id = Matrix{T}(LinearAlgebra.I, d, d)
  im_t = T(im)
  add_kron!(M, -im_t, Id, H)
  add_kron!(M, im_t, transpose(H), Id)
  return M
end

function upoly_trim!(p::Vector{T}) where {T}
  while !isempty(p) && iszero(p[end])
    pop!(p)
  end
  return p
end

upoly_deg(p::Vector) = length(p) - 1

function upoly_sub(a::Vector{T}, b::Vector{T}) where {T}
  n = max(length(a), length(b))
  out = exact_zeros(T, n)
  out[1:length(a)] = a
  for i in eachindex(b)
    out[i] -= b[i]
  end
  return upoly_trim!(out)
end

function upoly_mul(a::Vector{T}, b::Vector{T}) where {T}
  (isempty(a) || isempty(b)) && return T[]
  out = exact_zeros(T, length(a) + length(b) - 1)
  for (i, ca) in pairs(a)
    iszero(ca) && continue
    for (j, cb) in pairs(b)
      iszero(cb) && continue
      out[i + j - 1] += ca * cb
    end
  end
  return upoly_trim!(out)
end

function upoly_divrem(a::Vector{T}, b::Vector{T}) where {T}
  r = upoly_trim!(copy(a))
  den = upoly_trim!(copy(b))
  isempty(den) && throw(DivideError())
  db = length(den) - 1
  length(r) < length(den) && return T[], r
  q = exact_zeros(T, length(r) - db)
  inv_lc = inv(den[end])
  while length(r) >= length(den)
    shift = length(r) - length(den)
    coeff = r[end] * inv_lc
    q[shift + 1] = coeff
    for i in eachindex(den)
      r[shift + i] -= coeff * den[i]
    end
    upoly_trim!(r)
  end
  return upoly_trim!(q), r
end

upoly_div(a::Vector{T}, b::Vector{T}) where {T} = first(upoly_divrem(a, b))
upoly_rem(a::Vector{T}, b::Vector{T}) where {T} = last(upoly_divrem(a, b))
upoly_gcd(a::Vector{T}, b::Vector{T}) where {T} = first(upoly_gcdx(a, b))

function upoly_gcdx(a::Vector{T}, b::Vector{T}) where {T}
  r0 = upoly_trim!(copy(a))
  r1 = upoly_trim!(copy(b))
  s0, s1 = T[one(T)], T[]
  t0, t1 = T[], T[one(T)]
  while !isempty(r1)
    q, r2 = upoly_divrem(r0, r1)
    s0, s1 = s1, upoly_sub(s0, upoly_mul(q, s1))
    t0, t1 = t1, upoly_sub(t0, upoly_mul(q, t1))
    r0, r1 = r1, r2
  end
  isempty(r0) && return r0, s0, t0
  inv_lc = inv(r0[end])
  for v in (r0, s0, t0), i in eachindex(v)
    v[i] *= inv_lc
  end
  return r0, s0, t0
end

function upoly_apply_vec(A::Matrix{T}, p::Vector{T}, v::Vector{T}) where {T}
  isempty(p) && return exact_zeros(T, length(v))
  out = p[end] * v
  for k in (length(p) - 1):-1:1
    out = exact_mul(A, out)
    iszero(p[k]) || (out += p[k] * v)
  end
  return out
end

function cyclic_krylov(A::Matrix{T}, v::Vector{T}) where {T}
  n = size(A, 1)
  cols = Vector{T}[]
  pivots = Int[]
  echelon = Vector{T}[]
  combos = Vector{T}[]
  cur = copy(v)
  for _ in 1:(n + 1)
    d = length(cols)
    w = copy(cur)
    c_acc = exact_zeros(T, d)
    for (idx, p) in pairs(pivots)
      f = w[p]
      iszero(f) && continue
      ev = echelon[idx]
      for i in 1:n
        iszero(ev[i]) || (w[i] -= f * ev[i])
      end
      cv = combos[idx]
      for j in eachindex(cv)
        iszero(cv[j]) || (c_acc[j] += f * cv[j])
      end
    end
    p = findfirst(!iszero, w)
    if isnothing(p)
      poly = exact_zeros(T, d + 1)
      for i in 1:d
        poly[i] = -c_acc[i]
      end
      poly[d + 1] = one(T)
      return cols, poly
    end
    inv_p = inv(w[p])
    for i in 1:n
      iszero(w[i]) || (w[i] *= inv_p)
    end
    c_new = exact_zeros(T, d + 1)
    for i in 1:d
      iszero(c_acc[i]) || (c_new[i] = -c_acc[i] * inv_p)
    end
    c_new[d + 1] = inv_p
    push!(pivots, p)
    push!(echelon, w)
    push!(combos, c_new)
    push!(cols, cur)
    cur = exact_mul(A, cur)
  end
  return throw(ArgumentError("cyclic Krylov basis exceeded ambient dimension"))
end

function exact_maximal_cyclic_vector(A::Matrix{T}) where {T}
  n = size(A, 1)
  v = exact_zeros(T, n)
  v[1] = one(T)
  K, f = cyclic_krylov(A, v)
  length(K) == n && return v, K, f
  for j in 2:n
    ej = exact_zeros(T, n)
    ej[j] = one(T)
    _, g = cyclic_krylov(A, ej)
    isempty(upoly_rem(f, g)) && continue
    c = upoly_div(g, upoly_gcd(f, g))
    p1 = copy(f)
    while true
      d = upoly_gcd(p1, c)
      upoly_deg(d) == 0 && break
      p1 = upoly_div(p1, d)
    end
    p2 = upoly_div(f, p1)
    q1 = upoly_div(g, upoly_mul(p2, c))
    v = upoly_apply_vec(A, p2, v) + upoly_apply_vec(A, q1, ej)
    K, f = cyclic_krylov(A, v)
    length(K) == n && return v, K, f
  end
  return v, K, f
end

function exact_frobenius_rcf_dense(A::Matrix{T}) where {T}
  n = size(A, 1)
  n == 0 &&
    return FrobeniusRCF{T}(exact_zeros(T, 0, 0), exact_zeros(T, 0, 0), Vector{T}[], Int[])
  if n == 1
    return FrobeniusRCF{T}(
      fill(one(T), 1, 1), fill(one(T), 1, 1), Vector{T}[T[-A[1, 1], one(T)]], Int[1]
    )
  end
  P_cols = Vector{T}[]
  factors = Vector{T}[]
  offsets = Int[]
  B_embed = Matrix{T}(LinearAlgebra.I, n, n)
  A_cur = copy(A)
  while size(A_cur, 1) > 0
    m = size(A_cur, 1)
    _, K_cols, f = exact_maximal_cyclic_vector(A_cur)
    d = length(K_cols)
    push!(offsets, length(P_cols) + 1)
    push!(factors, f)
    for col in K_cols
      push!(P_cols, exact_mul(B_embed, col))
    end
    d == m && break
    K_mat = exact_columns(T, m, K_cols)
    e_last = exact_zeros(T, d)
    e_last[d] = one(T)
    ok_phi, phi = exact_particular_solve(Matrix(transpose(K_mat)), e_last)
    ok_phi || throw(ArgumentError("Frobenius RCF dual functional solve failed"))
    Phi = exact_zeros(T, d, m)
    At = Matrix(transpose(A_cur))
    cur_phi = phi
    for r in 1:d
      Phi[r, :] = cur_phi
      r < d && (cur_phi = exact_mul(At, cur_phi))
    end
    U_basis = exact_nullspace(Phi)
    U_mat = exact_columns(T, m, U_basis)
    AU = exact_mul(A_cur, U_mat)
    piv = exact_row_basis(U_mat)
    length(piv) == length(U_basis) ||
      throw(ArgumentError("Frobenius RCF invariant complement failed"))
    A_cur = exact_solve(Matrix{T}(U_mat[piv, :]), Matrix{T}(AU[piv, :]))
    B_embed = exact_mul(B_embed, U_mat)
  end
  P = exact_columns(T, n, P_cols)
  Pinv = exact_solve(P, Matrix{T}(LinearAlgebra.I, n, n))
  return FrobeniusRCF{T}(P, Pinv, factors, offsets)
end

function exact_frobenius_rcf(A::Matrix{T}) where {T}
  n = size(A, 1)
  n <= 1 && return exact_frobenius_rcf_dense(A)
  comps = matrix_connected_components(A)
  length(comps) == 1 && return exact_frobenius_rcf_dense(A)
  P = exact_zeros(T, n, n)
  Pinv = exact_zeros(T, n, n)
  factors = Vector{T}[]
  offsets = Int[]
  col_off = 0
  for comp in comps
    mc = length(comp)
    sub_rcf = exact_frobenius_rcf_dense(Matrix{T}(A[comp, comp]))
    for (f, off) in zip(sub_rcf.factors, sub_rcf.offsets)
      push!(factors, f)
      push!(offsets, col_off + off)
    end
    P[comp, (col_off + 1):(col_off + mc)] = sub_rcf.P
    Pinv[(col_off + 1):(col_off + mc), comp] = sub_rcf.Pinv
    col_off += mc
  end
  return FrobeniusRCF{T}(P, Pinv, factors, offsets)
end

function companion_mul_vec(f::Vector{T}, v::Vector{T}) where {T}
  m = length(v)
  out = exact_zeros(T, m)
  top = v[m]
  for i in 1:(m - 1)
    out[i + 1] = v[i]
  end
  if !iszero(top)
    for i in 1:m
      out[i] -= f[i] * top
    end
  end
  return out
end

function companion_poly_to_vec(p::Vector{T}, m::Int) where {T}
  v = exact_zeros(T, m)
  k = min(m, length(p))
  v[1:k] = p[1:k]
  return v
end

function companion_sylvester_commutant(f::Vector{T}, g::Vector{T}) where {T}
  m, n = length(f) - 1, length(g) - 1
  h = upoly_gcd(f, g)
  dh = upoly_deg(h)
  dh == 0 && return Matrix{T}[]
  q = upoly_div(f, h)
  out = Matrix{T}[]
  for t in 0:(dh - 1)
    y1_poly = exact_zeros(T, t + length(q))
    y1_poly[(t + 1):end] = q
    Y = exact_zeros(T, m, n)
    cur = companion_poly_to_vec(y1_poly, m)
    for col in 1:n
      Y[:, col] = cur
      col < n && (cur = companion_mul_vec(f, cur))
    end
    push!(out, Y)
  end
  return out
end

function companion_sylvester_solve(f::Vector{T}, g::Vector{T}, R_blk::Matrix{T}) where {T}
  m, n = length(f) - 1, length(g) - 1
  s_vecs = Vector{Vector{T}}(undef, n)
  s_vecs[1] = exact_zeros(T, m)
  for k in 1:(n - 1)
    s_vecs[k + 1] = companion_mul_vec(f, s_vecs[k]) + R_blk[:, k]
  end
  w = copy(R_blk[:, n]) + companion_mul_vec(f, s_vecs[n])
  for k in 1:(n - 1)
    gk = g[k + 1]
    iszero(gk) || (w += gk * s_vecs[k + 1])
  end
  h, u, _ = upoly_gcdx(g, f)
  q, rem_p = upoly_divrem(upoly_trim!(w), h)
  isempty(rem_p) || return nothing
  y1_poly = upoly_rem(upoly_mul(u, q), f)
  Y = exact_zeros(T, m, n)
  cur = companion_poly_to_vec(y1_poly, m)
  for col in 1:n
    Y[:, col] = cur
    col < n && (cur = companion_mul_vec(f, cur) - R_blk[:, col])
  end
  return Y
end

function rcf_exact_commutant(rcf::FrobeniusRCF{T}) where {T}
  nblk = length(rcf.factors)
  comm = Matrix{T}[]
  for a in 1:nblk, b in 1:nblk
    fa, fb = rcf.factors[a], rcf.factors[b]
    ma, nb = length(fa) - 1, length(fb) - 1
    oa, ob = rcf.offsets[a], rcf.offsets[b]
    Pa = Matrix{T}(rcf.P[:, oa:(oa + ma - 1)])
    Pinv_b = Matrix{T}(rcf.Pinv[ob:(ob + nb - 1), :])
    for Y in companion_sylvester_commutant(fa, fb)
      push!(comm, exact_mul(Pa, Y, Pinv_b))
    end
  end
  return comm
end

function sylvester_solve_rcf(rcf::FrobeniusRCF{T}, ΔM::Matrix{T}) where {T}
  D = size(rcf.P, 1)
  R_tilde = exact_mul(rcf.Pinv, ΔM, rcf.P)
  X_tilde = exact_zeros(T, D, D)
  nblk = length(rcf.factors)
  for a in 1:nblk, b in 1:nblk
    fa, fb = rcf.factors[a], rcf.factors[b]
    oa, ob = rcf.offsets[a], rcf.offsets[b]
    rows_a = oa:(oa + length(fa) - 2)
    cols_b = ob:(ob + length(fb) - 2)
    all(iszero, view(R_tilde, rows_a, cols_b)) && continue
    Y = companion_sylvester_solve(fa, fb, Matrix{T}(R_tilde[rows_a, cols_b]))
    isnothing(Y) && return nothing
    X_tilde[rows_a, cols_b] = Y
  end
  return exact_mul(rcf.P, X_tilde, rcf.Pinv)
end

function level_hilbert_weights(algebra::OperatorAlgebra{T,R}) where {T,R}
  w = R[one(R)]
  for site in algebra.sites
    w = R[a * b for a in w for b in site.hilbert]
  end
  return w
end

function sylvester_trace_row(S::Matrix{T}, d::Int) where {T}
  D = d * d
  tr_row = exact_zeros(T, D)
  for j in 1:D, i in 1:d
    v = S[i + (i - 1) * d, j]
    iszero(v) || (tr_row[j] += v)
  end
  return tr_row
end

function FiniteSylvesterFamily(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
  seed_degree_frame!(representation, 1)
  d = level_hilbert_dimension(algebra)
  D = d * d
  n = length(representation.frame)
  M0 = level_superoperator_matrix(algebra, L0, d)
  rcf = exact_frobenius_rcf(M0)
  commutant = rcf_exact_commutant(rcf)
  commutant_entries = Vector{Tuple{Int,Int,T}}[exact_nonzeros(C) for C in commutant]
  frame_mats = Matrix{T}[
    level_monomial_matrix(algebra, representation.frame[μ]) for μ in 1:n
  ]
  frame_to_unit = exact_zeros(T, D, D)
  for μ in 1:n
    frame_to_unit[:, μ] = vec(frame_mats[μ])
  end
  frame_to_unit[:, D] = vec(Matrix{T}(LinearAlgebra.I, d, d))
  unit_to_frame = exact_solve(frame_to_unit, Matrix{T}(LinearAlgebra.I, D, D))
  hw = level_hilbert_weights(algebra)
  conj_perm = Vector{Int}(undef, D)
  conj_scale = Vector{R}(undef, D)
  for j in 1:d, i in 1:d
    conj_perm[i + (j - 1) * d] = j + (i - 1) * d
    conj_scale[i + (j - 1) * d] = hw[i] / hw[j]
  end
  trace_cols = exact_zeros(T, D, length(commutant))
  for (k, Ck) in pairs(commutant)
    trace_cols[:, k] = sylvester_trace_row(Ck, d)
  end
  return FiniteSylvesterFamily{T,R}(
    d,
    D,
    M0,
    rcf,
    commutant_entries,
    trace_cols,
    frame_mats,
    unit_to_frame,
    conj_perm,
    conj_scale,
    hw,
  )
end

function sylvester_hp_symmetrize(
  S::Matrix{T}, family::FiniteSylvesterFamily{T,R}
) where {T,R}
  D = family.D
  cp, cs = family.conj_perm, family.conj_scale
  half = T(inv(one(R) + one(R)))
  out = exact_zeros(T, D, D)
  for j in 1:D, i in 1:D
    sij = S[i, j]
    scp = S[cp[i], cp[j]]
    (iszero(sij) && iszero(scp)) && continue
    out[i, j] = (sij + (cs[j] / cs[i]) * conj(scp)) * half
  end
  return out
end

function sylvester_project_hp_tp(
  S::Matrix{T}, family::FiniteSylvesterFamily{T,R}
) where {T,R}
  S_hp = sylvester_hp_symmetrize(S, family)
  tr_row = sylvester_trace_row(S_hp, family.d)
  all(iszero, tr_row) && return S_hp
  ok, coeffs = exact_particular_solve(family.commutant_trace_cols, tr_row)
  ok || return nothing
  for (k, c) in pairs(coeffs)
    iszero(c) && continue
    for (i, j, v) in family.commutant_entries[k]
      S_hp[i, j] -= c * v
    end
  end
  S_final = sylvester_hp_symmetrize(S_hp, family)
  all(iszero, sylvester_trace_row(S_final, family.d)) || return nothing
  return S_final
end

function sylvester_solve_exact(
  family::FiniteSylvesterFamily{T,R}, ΔM::Matrix{T}
) where {T,R}
  S_rcf = sylvester_solve_rcf(family.rcf, ΔM)
  isnothing(S_rcf) && return nothing
  S_proj = sylvester_project_hp_tp(S_rcf, family)
  isnothing(S_proj) && return nothing
  exact_mul(family.M0, S_proj) - exact_mul(S_proj, family.M0) == ΔM || return nothing
  return S_proj
end

function matrix_to_superoperator(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  S_M::Matrix{T},
) where {T,R}
  d, D = family.d, family.D
  W = exact_zeros(T, D, D)
  for l in 1:d, k in 1:d, j in 1:d, i in 1:d
    v = S_M[i + (l - 1) * d, j + (k - 1) * d]
    iszero(v) || (W[i + (j - 1) * d, k + (l - 1) * d] = v)
  end
  U = family.unit_to_frame
  CB = exact_mul(U, W, Matrix(transpose(U)))
  algebra = representation.algebra
  mons = Monomial[representation.frame..., algebra.identity]
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for b in 1:D, a in 1:D
    v = CB[a, b]
    iszero(v) || accumulate!(terms, (mons[a], mons[b]), v)
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

dual_image_type(::FiniteSylvesterFamily{T}) where {T} = Matrix{T}
dual_full_subframe_limit(::FiniteSylvesterFamily) = typemax(Int)
function dual_step_metadata(::FiniteSylvesterFamily)
  return ("finite Sylvester static step", :finite_sylvester)
end

function dual_hamiltonian_image(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  h::AlgebraOperator{T,R},
) where {T,R}
  H_mat = exact_zeros(T, family.d, family.d)
  for (mon, c) in h.terms
    iszero(c) && continue
    idx = get(representation.index, mon, 0)
    M_mon =
      idx > 0 ? family.frame_mats[idx] : level_monomial_matrix(representation.algebra, mon)
    exact_axpy!(H_mat, c, M_mon)
  end
  return level_hamiltonian_matrix(H_mat)
end

function dual_dissipator_image(
  ::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  μ::Int,
  ν::Int,
) where {T,R}
  return level_dissipator_matrix(
    family.frame_mats[μ], family.frame_mats[ν], family.hilbert_weights
  )
end

function dual_combine_images(
  ::FiniteSylvesterFamily{T}, a::T, y1::Matrix{T}, b::T, y2::Matrix{T}
) where {T}
  out = exact_zeros(T, size(y1, 1), size(y1, 2))
  exact_axpy!(out, a, y1)
  exact_axpy!(out, b, y2)
  return out
end

function dual_invariant_matrix(
  family::FiniteSylvesterFamily{T,R}, Y_mats::Vector{Matrix{T}}
) where {T,R}
  nc = length(family.commutant_entries)
  M = exact_zeros(R, 2 * nc, length(Y_mats))
  for (j, Y) in pairs(Y_mats), (i, entries) in pairs(family.commutant_entries)
    val = exact_trace_product(entries, Y)
    iszero(val) && continue
    M[2 * i - 1, j] = real(val)
    M[2 * i, j] = imag(val)
  end
  return M
end

function dual_invert_ad(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  ::AlgebraSuperoperator{T,R},
  defect::AlgebraSuperoperator{T,R},
) where {T,R}
  ΔM = level_superoperator_matrix(representation.algebra, defect, family.d)
  S_M = sylvester_solve_exact(family, ΔM)
  isnothing(S_M) &&
    throw(NativePositivityError("finite Sylvester solve failed to invert ad_L0 on defect"))
  return matrix_to_superoperator(representation, family, S_M), nothing
end

function native_static_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  return dual_oracle_step(
    representation, family, L0, residual, known, active, weights, mode, cover_target
  )
end
