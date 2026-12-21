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
  commutant::Vector{Matrix{T}}
  commutant_entries::Vector{Vector{Tuple{Int,Int,T}}}
  frame_mats::Vector{Matrix{T}}
  frame_to_unit::Matrix{T}
  unit_to_frame::Matrix{T}
  tri_perm::Vector{Int}
  conj_perm::Vector{Int}
  conj_scale::Vector{R}
  trace_vec::Vector{T}
end

function is_pure_level_algebra(algebra::OperatorAlgebra)
  return !isempty(algebra.sites) && all(s -> s.kind == LEVEL_SITE, algebra.sites)
end

function level_hilbert_dimension(algebra::OperatorAlgebra)
  d = 1
  for site in algebra.sites
    d *= site.levels
  end
  return d
end

function level_monomial_matrix(algebra::OperatorAlgebra{T,R}, mon::Monomial) where {T,R}
  M = fill(one(T), 1, 1)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    loc = level_slot_matrix(site.levels, (mon[off + 1], mon[off + 2]), T)
    M = kron_exact(M, loc)
  end
  return M
end

function kron_exact(A::Matrix{T}, B::Matrix{T}) where {T}
  m1, n1 = size(A)
  m2, n2 = size(B)
  out = exact_zeros(T, m1 * m2, n1 * n2)
  for j1 in 1:n1, i1 in 1:m1
    a = A[i1, j1]
    iszero(a) && continue
    r0 = (i1 - 1) * m2
    c0 = (j1 - 1) * n2
    for j2 in 1:n2, i2 in 1:m2
      b = B[i2, j2]
      iszero(b) || (out[r0 + i2, c0 + j2] = a * b)
    end
  end
  return out
end

function level_superoperator_matrix(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}, d::Int
) where {T,R}
  D = d * d
  M = exact_zeros(T, D, D)
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    AX = level_monomial_matrix(algebra, X)
    AY = level_monomial_matrix(algebra, Y)
    AYt = Matrix(transpose(AY))
    for j1 in 1:d, i1 in 1:d
      b = AYt[i1, j1]
      iszero(b) && continue
      cb = c * b
      r0 = (i1 - 1) * d
      c0 = (j1 - 1) * d
      for j2 in 1:d, i2 in 1:d
        a = AX[i2, j2]
        iszero(a) || (M[r0 + i2, c0 + j2] += cb * a)
      end
    end
  end
  return M
end

function level_dissipator_matrix(F::Matrix{T}, G::Matrix{T}) where {T}
  d = size(F, 1)
  D = d * d
  M = exact_zeros(T, D, D)
  Gd = Matrix(G')
  GdF = exact_mul(Gd, F)
  half = T(1 // 2)
  for j1 in 1:d, i1 in 1:d
    b = conj(G[i1, j1])
    if !iszero(b)
      r0 = (i1 - 1) * d
      c0 = (j1 - 1) * d
      for j2 in 1:d, i2 in 1:d
        a = F[i2, j2]
        iszero(a) || (M[r0 + i2, c0 + j2] += b * a)
      end
    end
  end
  for k in 1:d
    r0 = (k - 1) * d
    for j in 1:d, i in 1:d
      v = GdF[i, j]
      iszero(v) || (M[r0 + i, r0 + j] -= half * v)
    end
  end
  for j in 1:d, i in 1:d
    v = GdF[j, i]
    iszero(v) && continue
    hv = half * v
    r0 = (i - 1) * d
    c0 = (j - 1) * d
    for k in 1:d
      M[r0 + k, c0 + k] -= hv
    end
  end
  return M
end

function level_hamiltonian_matrix(H::Matrix{T}) where {T}
  d = size(H, 1)
  D = d * d
  M = exact_zeros(T, D, D)
  for k in 1:d
    r0 = (k - 1) * d
    for j in 1:d, i in 1:d
      v = H[i, j]
      iszero(v) || (M[r0 + i, r0 + j] -= im * v)
    end
  end
  for j in 1:d, i in 1:d
    v = H[j, i]
    iszero(v) && continue
    iv = im * v
    r0 = (i - 1) * d
    c0 = (j - 1) * d
    for k in 1:d
      M[r0 + k, c0 + k] += iv
    end
  end
  return M
end

function upoly_trim!(p::Vector{T}) where {T}
  while !isempty(p) && iszero(p[end])
    pop!(p)
  end
  return p
end

upoly_deg(p::Vector) = length(p) - 1

function upoly_monic(p::Vector{T}) where {T}
  q = upoly_trim!(copy(p))
  isempty(q) && return q
  inv_lc = inv(q[end])
  for i in eachindex(q)
    q[i] *= inv_lc
  end
  return q
end

function upoly_add(a::Vector{T}, b::Vector{T}) where {T}
  n = max(length(a), length(b))
  out = exact_zeros(T, n)
  for i in eachindex(a)
    out[i] += a[i]
  end
  for i in eachindex(b)
    out[i] += b[i]
  end
  return upoly_trim!(out)
end

function upoly_sub(a::Vector{T}, b::Vector{T}) where {T}
  n = max(length(a), length(b))
  out = exact_zeros(T, n)
  for i in eachindex(a)
    out[i] += a[i]
  end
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
  rem = upoly_trim!(copy(a))
  den = upoly_trim!(copy(b))
  isempty(den) && throw(DivideError())
  db = length(den) - 1
  if length(rem) < length(den)
    return T[], rem
  end
  q = exact_zeros(T, length(rem) - db)
  inv_lc = inv(den[end])
  while length(rem) >= length(den)
    shift = length(rem) - length(den)
    coeff = rem[end] * inv_lc
    q[shift + 1] = coeff
    for i in 1:length(den)
      rem[shift + i] -= coeff * den[i]
    end
    upoly_trim!(rem)
  end
  return upoly_trim!(q), rem
end

upoly_div(a::Vector{T}, b::Vector{T}) where {T} = first(upoly_divrem(a, b))
upoly_rem(a::Vector{T}, b::Vector{T}) where {T} = last(upoly_divrem(a, b))

function upoly_gcd(a::Vector{T}, b::Vector{T}) where {T}
  r0 = upoly_trim!(copy(a))
  r1 = upoly_trim!(copy(b))
  while !isempty(r1)
    r0, r1 = r1, upoly_rem(r0, r1)
  end
  return upoly_monic(r0)
end

function upoly_gcdx(a::Vector{T}, b::Vector{T}) where {T}
  r0 = upoly_trim!(copy(a))
  r1 = upoly_trim!(copy(b))
  s0 = T[one(T)]
  s1 = T[]
  t0 = T[]
  t1 = T[one(T)]
  while !isempty(r1)
    q, r2 = upoly_divrem(r0, r1)
    s2 = upoly_sub(s0, upoly_mul(q, s1))
    t2 = upoly_sub(t0, upoly_mul(q, t1))
    r0, r1 = r1, r2
    s0, s1 = s1, s2
    t0, t1 = t1, t2
  end
  isempty(r0) && return r0, s0, t0
  inv_lc = inv(r0[end])
  for v in (r0, s0, t0), i in eachindex(v)
    v[i] *= inv_lc
  end
  return r0, s0, t0
end

function upoly_apply_vec(A::Matrix{T}, p::Vector{T}, v::Vector{T}) where {T}
  n = length(v)
  out = exact_zeros(T, n)
  isempty(p) && return out
  cur = copy(v)
  for (k, c) in pairs(p)
    if !iszero(c)
      for i in 1:n
        out[i] += c * cur[i]
      end
    end
    k < length(p) && (cur = exact_mul(A, cur))
  end
  return out
end

function cyclic_krylov(A::Matrix{T}, v::Vector{T}) where {T}
  n = size(A, 1)
  cols = Vector{T}[]
  cur = copy(v)
  for _ in 1:(n + 1)
    if !isempty(cols)
      K = exact_columns(T, n, cols)
      solved = exact_rref_solve(K, cur)
      if !isnothing(solved)
        c, _ = solved
        d = length(cols)
        poly = exact_zeros(T, d + 1)
        for i in 1:d
          poly[i] = -c[i]
        end
        poly[d + 1] = one(T)
        return cols, poly
      end
    end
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
    q2 = upoly_mul(upoly_div(f, p1), c)
    p2 = upoly_div(f, p1)
    q1 = upoly_div(g, q2)
    v = upoly_apply_vec(A, p2, v) + upoly_apply_vec(A, q1, ej)
    K, f = cyclic_krylov(A, v)
    length(K) == n && return v, K, f
  end
  return v, K, f
end

function exact_frobenius_rcf(A::Matrix{T}) where {T}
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
    solved_phi = exact_rref_solve(Matrix(transpose(K_mat)), e_last)
    isnothing(solved_phi) &&
      throw(ArgumentError("Frobenius RCF dual functional solve failed"))
    phi, _ = solved_phi
    Phi = exact_zeros(T, d, m)
    At = Matrix(transpose(A_cur))
    cur_phi = phi
    for r in 1:d
      for c in 1:m
        Phi[r, c] = cur_phi[c]
      end
      r < d && (cur_phi = exact_mul(At, cur_phi))
    end
    U_basis = exact_nullspace(Phi)
    U_mat = exact_columns(T, m, U_basis)
    AU = exact_mul(A_cur, U_mat)
    A_next = exact_zeros(T, length(U_basis), length(U_basis))
    for j in 1:length(U_basis)
      sol_j = exact_rref_solve(U_mat, AU[:, j])
      isnothing(sol_j) && throw(ArgumentError("Frobenius RCF invariant complement failed"))
      A_next[:, j] = sol_j[1]
    end
    B_embed = exact_mul(B_embed, U_mat)
    A_cur = A_next
  end
  P = exact_columns(T, n, P_cols)
  Pinv = exact_solve(P, Matrix{T}(LinearAlgebra.I, n, n))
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
  for i in 1:min(m, length(p))
    v[i] = p[i]
  end
  return v
end

function companion_sylvester_commutant(f::Vector{T}, g::Vector{T}) where {T}
  m = length(f) - 1
  n = length(g) - 1
  h = upoly_gcd(f, g)
  dh = upoly_deg(h)
  dh == 0 && return Matrix{T}[]
  q = upoly_div(f, h)
  out = Matrix{T}[]
  for t in 0:(dh - 1)
    y1_poly = exact_zeros(T, t + length(q))
    for (i, c) in pairs(q)
      y1_poly[t + i] = c
    end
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
  m = length(f) - 1
  n = length(g) - 1
  s_vecs = Vector{Vector{T}}(undef, n)
  s_vecs[1] = exact_zeros(T, m)
  for k in 1:(n - 1)
    s_vecs[k + 1] = companion_mul_vec(f, s_vecs[k]) + R_blk[:, k]
  end
  w = copy(R_blk[:, n])
  w += companion_mul_vec(f, s_vecs[n])
  for k in 1:(n - 1)
    gk = g[k + 1]
    iszero(gk) && continue
    for i in 1:m
      w[i] += gk * s_vecs[k + 1][i]
    end
  end
  w_poly = upoly_trim!(copy(w))
  h, u, _ = upoly_gcdx(g, f)
  if upoly_deg(h) > 0
    q, rem = upoly_divrem(w_poly, h)
    isempty(rem) || return nothing
    y1_poly = upoly_rem(upoly_mul(u, q), f)
  else
    y1_poly = upoly_rem(upoly_mul(u, w_poly), f)
  end
  Y = exact_zeros(T, m, n)
  cur = companion_poly_to_vec(y1_poly, m)
  for col in 1:n
    Y[:, col] = cur
    col < n && (cur = companion_mul_vec(f, cur) - R_blk[:, col])
  end
  return Y
end

function rcf_exact_commutant(rcf::FrobeniusRCF{T}) where {T}
  D = size(rcf.P, 1)
  nblk = length(rcf.factors)
  comm = Matrix{T}[]
  for a in 1:nblk, b in 1:nblk
    fa = rcf.factors[a]
    fb = rcf.factors[b]
    ma = length(fa) - 1
    nb = length(fb) - 1
    oa = rcf.offsets[a]
    ob = rcf.offsets[b]
    for Y in companion_sylvester_commutant(fa, fb)
      C_tilde = exact_zeros(T, D, D)
      C_tilde[oa:(oa + ma - 1), ob:(ob + nb - 1)] = Y
      push!(comm, exact_mul(rcf.P, C_tilde, rcf.Pinv))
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
    fa = rcf.factors[a]
    fb = rcf.factors[b]
    ma = length(fa) - 1
    nb = length(fb) - 1
    oa = rcf.offsets[a]
    ob = rcf.offsets[b]
    R_blk = Matrix{T}(R_tilde[oa:(oa + ma - 1), ob:(ob + nb - 1)])
    Y = companion_sylvester_solve(fa, fb, R_blk)
    isnothing(Y) && return nothing
    X_tilde[oa:(oa + ma - 1), ob:(ob + nb - 1)] = Y
  end
  return exact_mul(rcf.P, X_tilde, rcf.Pinv)
end

function triangular_permutation(M::Matrix{T}) where {T}
  D = size(M, 1)
  indeg = zeros(Int, D)
  for i in 1:D, j in 1:D
    (i == j || iszero(M[i, j])) && continue
    indeg[i] += 1
  end
  order = Int[]
  used = falses(D)
  for _ in 1:D
    found = 0
    for i in 1:D
      if !used[i] && indeg[i] == 0
        found = i
        break
      end
    end
    found == 0 && return Int[]
    used[found] = true
    push!(order, found)
    for i in 1:D
      (i == found || iszero(M[i, found])) && continue
      indeg[i] -= 1
    end
  end
  return order
end

function level_exact_commutant(M0::Matrix{T}, ::Type{R}) where {T,R}
  return rcf_exact_commutant(exact_frobenius_rcf(M0))
end

function level_hilbert_weights(algebra::OperatorAlgebra{T,R}) where {T,R}
  w = R[one(R)]
  for site in algebra.sites
    next = R[]
    for a in w, b in site.hilbert
      push!(next, a * b)
    end
    w = next
  end
  return w
end

function FiniteSylvesterFamily(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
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
  tri_perm = triangular_permutation(M0)
  hw = level_hilbert_weights(algebra)
  conj_perm = Vector{Int}(undef, D)
  conj_scale = Vector{R}(undef, D)
  for j in 1:d, i in 1:d
    conj_perm[i + (j - 1) * d] = j + (i - 1) * d
    conj_scale[i + (j - 1) * d] = hw[i] / hw[j]
  end
  trace_vec = exact_zeros(T, D)
  for i in 1:d
    trace_vec[i + (i - 1) * d] = one(T)
  end
  return FiniteSylvesterFamily{T,R}(
    d,
    D,
    M0,
    rcf,
    commutant,
    commutant_entries,
    frame_mats,
    frame_to_unit,
    unit_to_frame,
    tri_perm,
    conj_perm,
    conj_scale,
    trace_vec,
  )
end

function sylvester_solve_triangular(
  M0::Matrix{T}, ΔM::Matrix{T}, perm::Vector{Int}
) where {T}
  D = size(M0, 1)
  A = M0[perm, perm]
  B = ΔM[perm, perm]
  X = exact_zeros(T, D, D)
  for j in D:-1:1, i in 1:D
    rhs = B[i, j]
    for k in 1:(i - 1)
      a = A[i, k]
      iszero(a) || (rhs -= a * X[k, j])
    end
    for k in (j + 1):D
      a = A[k, j]
      iszero(a) || (rhs += X[i, k] * a)
    end
    gap = A[i, i] - A[j, j]
    if iszero(gap)
      iszero(rhs) || return nothing
      X[i, j] = zero(T)
    else
      X[i, j] = rhs / gap
    end
  end
  S = exact_zeros(T, D, D)
  for j in 1:D, i in 1:D
    S[perm[i], perm[j]] = X[i, j]
  end
  return S
end

function sylvester_hp_symmetrize(
  S::Matrix{T}, family::FiniteSylvesterFamily{T,R}
) where {T,R}
  D = family.D
  cp = family.conj_perm
  cs = family.conj_scale
  S_hp = exact_zeros(T, D, D)
  for j in 1:D, i in 1:D
    S_hp[i, j] = (S[i, j] + (cs[i] / cs[j]) * conj(S[cp[i], cp[j]])) / 2
  end
  return S_hp
end

function sylvester_trace_row(S::Matrix{T}, trace_vec::Vector{T}) where {T}
  D = length(trace_vec)
  tr_row = exact_zeros(T, D)
  for j in 1:D, i in 1:D
    tv = trace_vec[i]
    iszero(tv) || (tr_row[j] += tv * S[i, j])
  end
  return tr_row
end

function sylvester_project_hp_tp(
  S::Matrix{T}, family::FiniteSylvesterFamily{T,R}
) where {T,R}
  D = family.D
  S_hp = sylvester_hp_symmetrize(S, family)
  tr_row = sylvester_trace_row(S_hp, family.trace_vec)
  all(iszero, tr_row) && return S_hp
  idx_tr = findfirst(!iszero, family.trace_vec)
  if !isnothing(idx_tr)
    α = tr_row[idx_tr] / family.trace_vec[idx_tr]
    if all(j -> tr_row[j] == α * family.trace_vec[j], 1:D)
      for i in 1:D
        S_hp[i, i] -= α
      end
      return S_hp
    end
  end
  nc = length(family.commutant)
  cols = exact_zeros(T, D, nc)
  for (k, Ck) in pairs(family.commutant)
    cols[:, k] = sylvester_trace_row(Ck, family.trace_vec)
  end
  solved = exact_rref_solve(cols, tr_row)
  isnothing(solved) && return nothing
  coeffs, _ = solved
  for (k, c) in pairs(coeffs)
    iszero(c) && continue
    Ck = family.commutant[k]
    for j in 1:D, i in 1:D
      S_hp[i, j] -= c * Ck[i, j]
    end
  end
  S_final = sylvester_hp_symmetrize(S_hp, family)
  all(iszero, sylvester_trace_row(S_final, family.trace_vec)) || return nothing
  return S_final
end

function sylvester_solve_exact(
  family::FiniteSylvesterFamily{T,R}, ΔM::Matrix{T}
) where {T,R}
  if !isempty(family.tri_perm)
    S_tri = sylvester_solve_triangular(family.M0, ΔM, family.tri_perm)
    if !isnothing(S_tri)
      S_proj = sylvester_project_hp_tp(S_tri, family)
      if !isnothing(S_proj) &&
        exact_mul(family.M0, S_proj) - exact_mul(S_proj, family.M0) == ΔM
        return S_proj
      end
    end
  end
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
  d = family.d
  D = family.D
  W = exact_zeros(T, D, D)
  for l in 1:d, k in 1:d, j in 1:d, i in 1:d
    v = S_M[i + (l - 1) * d, j + (k - 1) * d]
    iszero(v) || (W[i + (j - 1) * d, k + (l - 1) * d] = v)
  end
  U = family.unit_to_frame
  CB = exact_mul(U, W, Matrix(transpose(U)))
  algebra = representation.algebra
  id_mon = identity_monomial(algebra)
  mons = Monomial[representation.frame..., id_mon]
  terms = Dict{Tuple{Monomial,Monomial},T}()
  for b in 1:D, a in 1:D
    v = CB[a, b]
    iszero(v) || accumulate!(terms, (mons[a], mons[b]), v)
  end
  return AlgebraSuperoperator{T,R}(algebra, terms)
end

function finite_sylvester_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  sub::Vector{Int},
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  selected = falses(n)
  for μ in sub
    selected[μ] = true
  end
  cand_H = AlgebraOperator{T,R}[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_mats = Matrix{T}[]
  for h in hermitian_generators(representation, selected)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    H_mat = exact_zeros(T, family.d, family.d)
    for (mon, c) in h.terms
      iszero(c) && continue
      H_mat += c * level_monomial_matrix(algebra, mon)
    end
    push!(Y_mats, level_hamiltonian_matrix(H_mat))
  end
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for i in 1:m, j in i:m
    μ, ν = sub[i], sub[j]
    F_mat = family.frame_mats[μ]
    G_mat = family.frame_mats[ν]
    D1 = level_dissipator_matrix(F_mat, G_mat)
    if i == j
      push!(cand_H, empty_H)
      push!(cand_C, (i, i, false))
      push!(Y_mats, D1)
    else
      D2 = level_dissipator_matrix(G_mat, F_mat)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, false))
      push!(Y_mats, D1 + D2)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, true))
      push!(Y_mats, im * D1 - im * D2)
    end
  end
  return cand_H, cand_C, Y_mats
end

function finite_sylvester_invariant_matrix(
  family::FiniteSylvesterFamily{T,R}, Y_mats::Vector{Matrix{T}}
) where {T,R}
  nc = length(family.commutant)
  ny = length(Y_mats)
  M = exact_zeros(R, 2 * nc, ny)
  for (j, Y) in pairs(Y_mats)
    for (i, entries) in pairs(family.commutant_entries)
      val = zero(T)
      for (a, b, x) in entries
        y = Y[b, a]
        iszero(y) || (val += x * y)
      end
      iszero(val) && continue
      M[2 * i - 1, j] = real(val)
      M[2 * i, j] = imag(val)
    end
  end
  return M
end

function solve_sylvester_on_subframe(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  sub::Vector{Int},
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  cand_H, cand_C, Y_mats = finite_sylvester_candidates(representation, family, sub)
  null = exact_nullspace(finite_sylvester_invariant_matrix(family, Y_mats))
  images = unpack_dual_images(null, cand_C, m, T)
  target_sub = Matrix{T}(CV[sub, sub])
  known_sub = Matrix{T}(known[sub, sub])
  active_sub = Matrix{T}(active[sub, :])
  metric_sub = Matrix{T}(representation.metric[sub, sub])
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
  full_coefficient = embed_submatrix(T, n, sub, sub_solution.coefficient)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  ΔM = level_superoperator_matrix(algebra, defect, family.d)
  S_M = sylvester_solve_exact(family, ΔM)
  isnothing(S_M) &&
    throw(NativePositivityError("finite Sylvester solve failed to invert ad_L0 on defect"))
  S = matrix_to_superoperator(representation, family, S_M)
  return finish_dual_step(
    representation,
    L0,
    residual,
    sub,
    sub_solution,
    full_coefficient,
    S,
    zero(L0),
    false,
    "finite Sylvester static step",
  )
end

function native_static_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  n = length(representation.frame)
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  try
    return solve_sylvester_on_subframe(
      representation, family, L0, residual, CV, known, active, weights, small
    )
  catch error
    error isa NativePositivityError || rethrow()
    length(small) == n && rethrow()
    return solve_sylvester_on_subframe(
      representation, family, L0, residual, CV, known, active, weights, collect(1:n)
    )
  end
end

function native_order_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::FiniteSylvesterFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  last_order::Int,
  use_catalyst::Bool=false,
  has_catalyst::Bool=false,
) where {T,R}
  return native_static_step(representation, family, L0, residual, known, active, weights)
end
