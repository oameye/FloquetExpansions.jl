const ProsenKey = Tuple{Vector{Int},Vector{Int}}
const ProsenPoly{T} = Dict{ProsenKey,T}

struct ProsenComponent{T}
  indices::Vector{Int}
  ad_matrix::Matrix{T}
  left_null::Vector{Vector{T}}
end

struct ProsenBlockData{T}
  monomials::Vector{ProsenKey}
  index::Dict{ProsenKey,Int}
  components::Vector{ProsenComponent{T}}
  total_invs::Int
end

struct QuadraticProsenFamily{T,R}
  dim::Int
  shifted::Bool
  X::Matrix{T}
  Y::Matrix{T}
  u::Vector{T}
  Z::Matrix{T}
  w::Vector{T}
  c_prime_ops::Vector{AlgebraSuperoperator{T,R}}
  c_ops::Vector{AlgebraSuperoperator{T,R}}
  blocks::Dict{Tuple{Int,Int},ProsenBlockData{T}}
  graded_blocks::Dict{Int,ProsenBlockData{T}}
end

function prosen_mul_monomial!(
  out::ProsenPoly{T},
  α1::Vector{Int},
  β1::Vector{Int},
  α2::Vector{Int},
  β2::Vector{Int},
  coeff::T,
) where {T}
  iszero(coeff) && return out
  d = length(α1)
  α_cur = copy(α1)
  β_cur = copy(β2)
  function recurse(j::Int, c::T)
    if j > d
      accumulate!(out, (copy(α_cur), copy(β_cur)), c)
      return nothing
    end
    a = α2[j]
    b = β1[j]
    lim = min(a, b)
    fac = 1
    for s in 0:lim
      α_cur[j] = α1[j] + a - s
      β_cur[j] = b - s + β2[j]
      recurse(j + 1, c * T(fac))
      s < lim && (fac = (fac * (a - s) * (b - s)) ÷ (s + 1))
    end
    α_cur[j] = α1[j]
    β_cur[j] = β2[j]
    return nothing
  end
  recurse(1, coeff)
  return out
end

function prosen_mul(A::ProsenPoly{T}, B::ProsenPoly{T}) where {T}
  out = ProsenPoly{T}()
  for ((α1, β1), ca) in A
    iszero(ca) && continue
    for ((α2, β2), cb) in B
      iszero(cb) && continue
      prosen_mul_monomial!(out, α1, β1, α2, β2, ca * cb)
    end
  end
  return out
end

function prosen_linear_factor(::Type{T}, d::Int, terms::Vector{Tuple{Bool,Int,T}}) where {T}
  p = ProsenPoly{T}()
  for (is_prime, j, c) in terms
    iszero(c) && continue
    α = zeros(Int, d)
    β = zeros(Int, d)
    is_prime ? (α[j] = 1) : (β[j] = 1)
    accumulate!(p, (α, β), c)
  end
  return p
end

function superoperator_to_prosen(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}
) where {T,R}
  M = length(algebra.sites)
  d = 2 * M
  id_key = (zeros(Int, d), zeros(Int, d))
  out = ProsenPoly{T}()
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    left_poly = ProsenPoly{T}(id_key => c)
    right_poly = ProsenPoly{T}(id_key => one(T))
    for (r, site) in pairs(algebra.sites)
      off = algebra.offsets[r]
      k1, l1 = X[off + 1], X[off + 2]
      k2, l2 = Y[off + 1], Y[off + 2]
      j0 = 2 * r - 1
      j1 = 2 * r
      if site.kind == BOSON_SITE
        if k1 > 0 || l1 > 0
          next_left = ProsenPoly{T}()
          for ((α, β), val) in left_poly, u in 0:k1
            αn, βn = copy(α), copy(β)
            αn[j0] += u
            βn[j1] += k1 - u
            βn[j0] += l1
            accumulate!(next_left, (αn, βn), val * T(binomial(k1, u)))
          end
          left_poly = next_left
        end
        if k2 > 0 || l2 > 0
          next_right = ProsenPoly{T}()
          for ((α, β), val) in right_poly, v in 0:l2
            αn, βn = copy(α), copy(β)
            αn[j1] += v
            βn[j0] += l2 - v
            βn[j1] += k2
            accumulate!(next_right, (αn, βn), val * T(binomial(l2, v)))
          end
          right_poly = next_right
        end
      else
        if k1 > 0
          xL = prosen_linear_factor(T, d, [(false, j0, one(T))])
          for _ in 1:k1
            left_poly = prosen_mul(left_poly, xL)
          end
        end
        if l1 > 0
          pL = prosen_linear_factor(
            T, d, [(true, j0, T(zero(R), one(R))), (false, j1, T(zero(R), -one(R)))]
          )
          for _ in 1:l1
            left_poly = prosen_mul(left_poly, pL)
          end
        end
        if l2 > 0
          pR = prosen_linear_factor(T, d, [(false, j1, T(zero(R), -one(R)))])
          for _ in 1:l2
            right_poly = prosen_mul(right_poly, pR)
          end
        end
        if k2 > 0
          xR = prosen_linear_factor(T, d, [(false, j0, one(T)), (true, j1, -one(T))])
          for _ in 1:k2
            right_poly = prosen_mul(right_poly, xR)
          end
        end
      end
    end
    for (k, v) in prosen_mul(left_poly, right_poly)
      accumulate!(out, k, v)
    end
  end
  return out
end

function prosen_basis_superoperators(algebra::OperatorAlgebra{T,R}) where {T,R}
  c_prime_ops = AlgebraSuperoperator{T,R}[]
  c_ops = AlgebraSuperoperator{T,R}[]
  for (r, site) in pairs(algebra.sites)
    off = algebra.offsets[r]
    m1 = identity_monomial(algebra)
    m1[off + 1] = 1
    m2 = identity_monomial(algebra)
    m2[off + 2] = 1
    op1 = algebra_operator(algebra, [(m1, one(T))])
    op2 = algebra_operator(algebra, [(m2, one(T))])
    L1, R1 = left_action(op1), right_action(op1)
    L2, R2 = left_action(op2), right_action(op2)
    if site.kind == BOSON_SITE
      push!(c_prime_ops, L1 - R1, R2 - L2)
      push!(c_ops, L2, R1)
    else
      push!(c_prime_ops, T(zero(R), -one(R)) * (L2 - R2), L1 - R1)
      push!(c_ops, L1, T(zero(R), one(R)) * R2)
    end
  end
  return c_prime_ops, c_ops
end

function prosen_to_superoperator(
  algebra::OperatorAlgebra{T,R}, family::QuadraticProsenFamily{T,R}, poly::ProsenPoly{T}
) where {T,R}
  acc = AlgebraSuperoperator{T,R}(algebra, Dict{Tuple{Monomial,Monomial},T}())
  one_S = AlgebraSuperoperator{T,R}(
    algebra,
    Dict{Tuple{Monomial,Monomial},T}((algebra.identity, algebra.identity) => one(T)),
  )
  d = family.dim
  for ((α, β), c) in poly
    iszero(c) && continue
    term = one_S
    for j in 1:d, _ in 1:α[j]
      term = term * family.c_prime_ops[j]
    end
    for j in 1:d, _ in 1:β[j]
      term = term * family.c_ops[j]
    end
    add_scaled_superoperator!(acc, c, term)
  end
  return acc
end

function prosen_hp_project(S::AlgebraSuperoperator{T,R}) where {T,R}
  algebra = S.algebra
  out = AlgebraSuperoperator{T,R}(algebra, Dict{Tuple{Monomial,Monomial},T}())
  half = T(one(R) / 2)
  add_scaled_superoperator!(out, half, S)
  mirror = AlgebraSuperoperator{T,R}(algebra, Dict{Tuple{Monomial,Monomial},T}())
  add_adjoint_mirror!(mirror, S)
  add_scaled_superoperator!(out, half, mirror)
  return out
end

function prosen_solve_symmetric_lyapunov(X::Matrix{T}, Y::Matrix{T}) where {T}
  d = size(X, 1)
  iszero(Y) && return exact_zeros(T, d, d)
  pairs_idx = Tuple{Int,Int}[]
  pos = zeros(Int, d, d)
  for i in 1:d, j in i:d
    push!(pairs_idx, (i, j))
    idx = length(pairs_idx)
    pos[i, j] = idx
    pos[j, i] = idx
  end
  m = length(pairs_idx)
  A = exact_zeros(T, m, m)
  b = exact_zeros(T, m)
  for (row, (i, j)) in pairs(pairs_idx)
    b[row] = -Y[i, j]
    for k in 1:d
      iszero(X[i, k]) || (A[row, pos[k, j]] += X[i, k])
      iszero(X[j, k]) || (A[row, pos[i, k]] += X[j, k])
    end
  end
  ok, z = exact_particular_solve(A, b)
  ok || return nothing
  Z = exact_zeros(T, d, d)
  for (idx, (i, j)) in pairs(pairs_idx)
    Z[i, j] = z[idx]
    Z[j, i] = z[idx]
  end
  return Z
end

function prosen_shift_basis(Z::Matrix{T}, w::Vector{T}) where {T}
  d = length(w)
  shifted = Vector{ProsenPoly{T}}(undef, d)
  for k in 1:d
    p = ProsenPoly{T}()
    ek = zeros(Int, d)
    ek[k] = 1
    p[(zeros(Int, d), ek)] = one(T)
    for j in 1:d
      z = Z[k, j]
      iszero(z) && continue
      ej = zeros(Int, d)
      ej[j] = 1
      accumulate!(p, (ej, zeros(Int, d)), z)
    end
    iszero(w[k]) || accumulate!(p, (zeros(Int, d), zeros(Int, d)), w[k])
    shifted[k] = p
  end
  return shifted
end

function prosen_apply_shift(poly::ProsenPoly{T}, shifted::Vector{ProsenPoly{T}}) where {T}
  d = length(shifted)
  out = ProsenPoly{T}()
  for ((α, β), c) in poly
    iszero(c) && continue
    term = ProsenPoly{T}((copy(α), zeros(Int, d)) => c)
    for k in 1:d, _ in 1:β[k]
      term = prosen_mul(term, shifted[k])
    end
    for (key, val) in term
      accumulate!(out, key, val)
    end
  end
  return out
end

function prosen_shift_transform(poly::ProsenPoly{T}, Z::Matrix{T}, w::Vector{T}) where {T}
  (iszero(Z) && iszero(w)) && return copy(poly)
  return prosen_apply_shift(poly, prosen_shift_basis(Z, w))
end

function prosen_compositions(d::Int, total::Int)
  out = Vector{Int}[]
  cur = zeros(Int, d)
  function fill_rec(idx::Int, rem_t::Int)
    if idx == d
      cur[d] = rem_t
      push!(out, copy(cur))
      return nothing
    end
    for v in 0:rem_t
      cur[idx] = v
      fill_rec(idx + 1, rem_t - v)
    end
    return nothing
  end
  fill_rec(1, total)
  return out
end

function prosen_build_block_from_cols(
  mons::Vector{ProsenKey}, index::Dict{ProsenKey,Int}, cols::Vector{Dict{Int,T}}
) where {T}
  nb = length(mons)
  adj = [Int[] for _ in 1:nb]
  for col in 1:nb
    for (row, v) in cols[col]
      iszero(v) && continue
      row == col && continue
      push!(adj[col], row)
      push!(adj[row], col)
    end
  end
  visited = falses(nb)
  comps = ProsenComponent{T}[]
  queue = Int[]
  total_invs = 0
  for start in 1:nb
    visited[start] && continue
    visited[start] = true
    comp = Int[start]
    empty!(queue)
    push!(queue, start)
    head = 1
    while head <= length(queue)
      u = queue[head]
      head += 1
      for v in adj[u]
        visited[v] && continue
        visited[v] = true
        push!(comp, v)
        push!(queue, v)
      end
    end
    sort!(comp)
    mc = length(comp)
    pos = Dict{Int,Int}(idx => i for (i, idx) in pairs(comp))
    A_sub = exact_zeros(T, mc, mc)
    for (j, col) in pairs(comp)
      for (row, v) in cols[col]
        iszero(v) && continue
        A_sub[pos[row], j] += v
      end
    end
    ln = exact_nullspace(Matrix(transpose(A_sub)))
    total_invs += length(ln)
    push!(comps, ProsenComponent{T}(comp, A_sub, ln))
  end
  return ProsenBlockData{T}(mons, index, comps, total_invs)
end

function prosen_add_x_action!(
  cc::Dict{Int,T}, α::Vector{Int}, β::Vector{Int}, X::Matrix{T}, index::Dict{ProsenKey,Int}
) where {T}
  d = length(α)
  for j in 1:d
    αj = α[j]
    αj == 0 && continue
    for a in 1:d
      v = X[a, j]
      iszero(v) && continue
      αn = copy(α)
      αn[j] -= 1
      αn[a] += 1
      r = index[(αn, β)]
      cc[r] = get(cc, r, zero(T)) + T(αj) * v
    end
  end
  for k in 1:d
    βk = β[k]
    βk == 0 && continue
    for b in 1:d
      v = X[k, b]
      iszero(v) && continue
      βn = copy(β)
      βn[k] -= 1
      βn[b] += 1
      r = index[(α, βn)]
      cc[r] = get(cc, r, zero(T)) - T(βk) * v
    end
  end
  return cc
end

function prosen_block_data!(family::QuadraticProsenFamily{T,R}, p::Int, q::Int) where {T,R}
  return get!(family.blocks, (p, q)) do
    d = family.dim
    alphas = prosen_compositions(d, p)
    betas = prosen_compositions(d, q)
    mons = ProsenKey[(α, β) for α in alphas for β in betas]
    index = Dict{ProsenKey,Int}(m => i for (i, m) in pairs(mons))
    nb = length(mons)
    cols = [Dict{Int,T}() for _ in 1:nb]
    X = family.X
    for (col, (α, β)) in pairs(mons)
      prosen_add_x_action!(cols[col], α, β, X, index)
    end
    return prosen_build_block_from_cols(mons, index, cols)
  end
end

function prosen_graded_block_data!(
  family::QuadraticProsenFamily{T,R}, max_deg::Int
) where {T,R}
  return get!(family.graded_blocks, max_deg) do
    d = family.dim
    mons = ProsenKey[]
    for tot in 1:max_deg
      for p in 1:tot
        q = tot - p
        alphas = prosen_compositions(d, p)
        betas = prosen_compositions(d, q)
        for α in alphas, β in betas
          push!(mons, (α, β))
        end
      end
    end
    index = Dict{ProsenKey,Int}(m => i for (i, m) in pairs(mons))
    nb = length(mons)
    cols = [Dict{Int,T}() for _ in 1:nb]
    X = family.X
    Y = family.Y
    u = family.u
    half = T(1 // 2)
    for (col, (α, β)) in pairs(mons)
      cc = cols[col]
      prosen_add_x_action!(cc, α, β, X, index)
      for k in 1:d
        βk = β[k]
        βk == 0 && continue
        for a in 1:d
          v = Y[a, k]
          iszero(v) && continue
          αn = copy(α)
          βn = copy(β)
          αn[a] += 1
          βn[k] -= 1
          r = index[(αn, βn)]
          cc[r] = get(cc, r, zero(T)) - T(βk) * v
        end
        uk = u[k]
        if !iszero(uk)
          βn = copy(β)
          βn[k] -= 1
          r = index[(α, βn)]
          cc[r] = get(cc, r, zero(T)) - T(βk) * uk
        end
        for b in 1:d
          βb_eff = b == k ? βk - 1 : β[b]
          βb_eff <= 0 && continue
          v = Y[k, b]
          iszero(v) && continue
          βn = copy(β)
          βn[k] -= 1
          βn[b] -= 1
          r = index[(α, βn)]
          cc[r] = get(cc, r, zero(T)) - half * T(βk * βb_eff) * v
        end
      end
    end
    return prosen_build_block_from_cols(mons, index, cols)
  end
end

function try_build_prosen_family(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
  sites = algebra.sites
  (!isempty(sites) && all(s -> s.kind == BOSON_SITE || s.kind == PHASE_SITE, sites)) ||
    return nothing
  M = length(sites)
  d = 2 * M
  for ((X, Y), c) in L0.terms
    iszero(c) && continue
    monomial_degree(algebra, X) + monomial_degree(algebra, Y) <= 2 || return nothing
  end
  L0_poly = superoperator_to_prosen(algebra, L0)
  X = exact_zeros(T, d, d)
  Y = exact_zeros(T, d, d)
  u = exact_zeros(T, d)
  for ((α, β), c) in L0_poly
    iszero(c) && continue
    pa, pb = sum(α), sum(β)
    (pa >= 1 && pa + pb <= 2) || return nothing
    if pa == 1 && pb == 1
      X[findfirst(!iszero, α), findfirst(!iszero, β)] += c
    elseif pa == 2 && pb == 0
      nz = findall(!iszero, α)
      if length(nz) == 1
        Y[nz[1], nz[1]] += T(2) * c
      else
        Y[nz[1], nz[2]] += c
        Y[nz[2], nz[1]] += c
      end
    elseif pa == 1 && pb == 0
      u[findfirst(!iszero, α)] += c
    else
      return nothing
    end
  end
  Z = prosen_solve_symmetric_lyapunov(X, Y)
  shifted = !isnothing(Z)
  w = exact_zeros(T, d)
  if shifted && !iszero(u)
    ok_w, w_sol = exact_particular_solve(X, -u)
    if ok_w
      w = w_sol
    else
      shifted = false
    end
  end
  Z_mat = shifted ? Z : exact_zeros(T, d, d)
  w_vec = shifted ? w : exact_zeros(T, d)
  c_prime_ops, c_ops = prosen_basis_superoperators(algebra)
  return QuadraticProsenFamily{T,R}(
    d,
    shifted,
    X,
    Y,
    u,
    Z_mat,
    w_vec,
    c_prime_ops,
    c_ops,
    Dict{Tuple{Int,Int},ProsenBlockData{T}}(),
    Dict{Int,ProsenBlockData{T}}(),
  )
end

function prosen_poly_linear_comb(a::T, p1::ProsenPoly{T}, b::T, p2::ProsenPoly{T}) where {T}
  out = ProsenPoly{T}()
  for (k, v) in p1
    accumulate!(out, k, a * v)
  end
  for (k, v) in p2
    accumulate!(out, k, b * v)
  end
  return out
end

function prosen_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  sub::Vector{Int},
  charges::Vector{Vector{Int}}=Vector{Int}[],
  parities::Vector{Vector{Int}}=Vector{Int}[],
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  selected = falses(n)
  for μ in sub
    selected[μ] = true
  end
  filter_sym = !isempty(charges) || !isempty(parities)
  sym_keys = if filter_sym
    [monomial_symmetry_key(algebra, charges, parities, representation.frame[μ]) for μ in sub]
  else
    nothing
  end
  shift_basis = if family.shifted && !(iszero(family.Z) && iszero(family.w))
    prosen_shift_basis(family.Z, family.w)
  else
    nothing
  end
  to_poly(op) = begin
    raw = superoperator_to_prosen(algebra, op)
    isnothing(shift_basis) ? raw : prosen_apply_shift(raw, shift_basis)
  end
  cand_H = AlgebraOperator{T,R}[]
  cand_C = Tuple{Int,Int,Bool}[]
  Y_polys = ProsenPoly{T}[]
  for h in hermitian_generators(representation, selected, charges, parities)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    push!(Y_polys, to_poly(frame_hamiltonian_direction(representation, h)))
  end
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  im_pos = T(zero(R), one(R))
  im_neg = T(zero(R), -one(R))
  for i in 1:m, j in i:m
    if !isnothing(sym_keys) && sym_keys[i] != sym_keys[j]
      continue
    end
    μ, ν = sub[i], sub[j]
    p1 = to_poly(frame_dissipator_unit(representation, μ, ν))
    if i == j
      push!(cand_H, empty_H)
      push!(cand_C, (i, i, false))
      push!(Y_polys, p1)
    else
      p2 = to_poly(frame_dissipator_unit(representation, ν, μ))
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, false))
      push!(Y_polys, prosen_poly_linear_comb(one(T), p1, one(T), p2))
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, true))
      push!(Y_polys, prosen_poly_linear_comb(im_pos, p1, im_neg, p2))
    end
  end
  return cand_H, cand_C, Y_polys
end

function prosen_fill_invariants!(
  M::Matrix{R}, row_off::Int, blk::ProsenBlockData{T}, buckets::Vector{Dict{Int,T}}
) where {T,R}
  for comp in blk.components
    isempty(comp.left_null) && continue
    for (j, bucket) in pairs(buckets)
      isempty(bucket) && continue
      nz_entries = Tuple{Int,T}[]
      for (loc_i, idx) in pairs(comp.indices)
        c = get(bucket, idx, zero(T))
        iszero(c) || push!(nz_entries, (loc_i, c))
      end
      isempty(nz_entries) && continue
      for (k, nv) in pairs(comp.left_null)
        val = zero(T)
        for (loc_i, c) in nz_entries
          w = nv[loc_i]
          iszero(w) || (val += w * c)
        end
        iszero(val) && continue
        M[row_off + 2 * k - 1, j] = real(val)
        M[row_off + 2 * k, j] = imag(val)
      end
    end
    row_off += 2 * length(comp.left_null)
  end
  return row_off
end

function prosen_invariant_matrix(
  family::QuadraticProsenFamily{T,R}, Y_polys::Vector{ProsenPoly{T}}
) where {T,R}
  ny = length(Y_polys)
  if !family.shifted
    max_deg = 0
    for poly in Y_polys, ((α, β), c) in poly
      iszero(c) && continue
      p, q = sum(α), sum(β)
      p >= 1 || continue
      max_deg = max(max_deg, p + q)
    end
    max_deg == 0 && return exact_zeros(R, 0, ny)
    blk = prosen_graded_block_data!(family, max_deg)
    M = exact_zeros(R, 2 * blk.total_invs, ny)
    blk.total_invs == 0 && return M
    buckets = [Dict{Int,T}() for _ in 1:ny]
    for (j, poly) in pairs(Y_polys)
      bj = buckets[j]
      for ((α, β), c) in poly
        iszero(c) && continue
        sum(α) >= 1 || continue
        bj[blk.index[(α, β)]] = c
      end
    end
    prosen_fill_invariants!(M, 0, blk, buckets)
    return M
  end
  by_bd = Dict{Tuple{Int,Int},Vector{Tuple{Int,ProsenKey,T}}}()
  for (j, poly) in pairs(Y_polys), (key, c) in poly
    iszero(c) && continue
    p, q = sum(key[1]), sum(key[2])
    p >= 1 || continue
    push!(get!(Vector{Tuple{Int,ProsenKey,T}}, by_bd, (p, q)), (j, key, c))
  end
  sorted_bd = sort!(collect(keys(by_bd)))
  block_list = ProsenBlockData{T}[prosen_block_data!(family, p, q) for (p, q) in sorted_bd]
  total_invs = sum(b -> b.total_invs, block_list; init=0)
  M = exact_zeros(R, 2 * total_invs, ny)
  row_off = 0
  for (bd, blk) in zip(sorted_bd, block_list)
    blk.total_invs == 0 && continue
    buckets = [Dict{Int,T}() for _ in 1:ny]
    for (j, key, c) in by_bd[bd]
      buckets[j][blk.index[key]] = c
    end
    row_off = prosen_fill_invariants!(M, row_off, blk, buckets)
  end
  return M
end

function prosen_solve_block!(
  S_out::ProsenPoly{T}, blk::ProsenBlockData{T}, bucket::ProsenPoly{T}
) where {T}
  rhs_map = Dict{Int,T}()
  for (key, c) in bucket
    iszero(c) || (rhs_map[blk.index[key]] = c)
  end
  isempty(rhs_map) && return true
  for comp in blk.components
    mc = length(comp.indices)
    has_nz = false
    rhs_sub = exact_zeros(T, mc)
    for (loc_i, idx) in pairs(comp.indices)
      v = get(rhs_map, idx, zero(T))
      if !iszero(v)
        rhs_sub[loc_i] = v
        has_nz = true
      end
    end
    has_nz || continue
    ok, x = exact_particular_solve(comp.ad_matrix, rhs_sub)
    ok || return false
    for (loc_i, val) in pairs(x)
      iszero(val) || accumulate!(S_out, blk.monomials[comp.indices[loc_i]], val)
    end
  end
  return true
end

function prosen_solve_ad(
  family::QuadraticProsenFamily{T,R}, D_tilde::ProsenPoly{T}
) where {T,R}
  if !family.shifted
    max_deg = 0
    for ((α, β), c) in D_tilde
      iszero(c) && continue
      p, q = sum(α), sum(β)
      p >= 1 || return nothing
      max_deg = max(max_deg, p + q)
    end
    max_deg == 0 && return ProsenPoly{T}()
    blk = prosen_graded_block_data!(family, max_deg)
    S_poly = ProsenPoly{T}()
    prosen_solve_block!(S_poly, blk, D_tilde) || return nothing
    return S_poly
  end
  grouped = Dict{Tuple{Int,Int},ProsenPoly{T}}()
  for ((α, β), c) in D_tilde
    iszero(c) && continue
    p, q = sum(α), sum(β)
    p >= 1 || return nothing
    bucket = get!(ProsenPoly{T}, grouped, (p, q))
    bucket[(α, β)] = c
  end
  S_tilde = ProsenPoly{T}()
  for ((p, q), bucket) in grouped
    blk = prosen_block_data!(family, p, q)
    prosen_solve_block!(S_tilde, blk, bucket) || return nothing
  end
  return S_tilde
end

function solve_prosen_on_subframe(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  sub::Vector{Int},
  mode::Symbol=:minimal,
  cover_target=nothing,
  charges::Vector{Vector{Int}}=Vector{Int}[],
  parities::Vector{Vector{Int}}=Vector{Int}[],
) where {T,R}
  algebra = representation.algebra
  cand_H, cand_C, Y_polys = prosen_candidates(
    representation, family, sub, charges, parities
  )
  null = exact_nullspace(prosen_invariant_matrix(family, Y_polys))
  sub_solution, full_coefficient, defect = solve_dual_defect(
    representation,
    CV,
    known,
    active,
    weights,
    sub,
    cand_H,
    cand_C,
    null,
    mode,
    cover_target,
  )
  D_raw = superoperator_to_prosen(algebra, defect)
  D_tilde = family.shifted ? prosen_shift_transform(D_raw, family.Z, family.w) : D_raw
  S_tilde = prosen_solve_ad(family, D_tilde)
  isnothing(S_tilde) &&
    throw(NativePositivityError("Prosen quadratic engine failed to invert ad_L0 on defect"))
  S_poly = family.shifted ? prosen_shift_transform(S_tilde, -family.Z, -family.w) : S_tilde
  S = prosen_hp_project(prosen_to_superoperator(algebra, family, S_poly))
  comm = native_commutator(L0, S)
  native_matches(representation, comm, defect) || throw(
    NativePositivityError("Prosen quadratic engine failed exact commutator verification")
  )
  return finish_dual_step(
    representation,
    L0,
    residual,
    sub,
    sub_solution,
    full_coefficient,
    S,
    "Prosen quadratic static step",
    :prosen_quadratic,
    comm,
  )
end

function try_prosen_quadratic_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  CV, padded_known, padded_active, padded_cover, charges, parities, small = prepare_dual_subframe(
    representation, L0, residual, known, active, cover_target
  )
  n = size(CV, 1)
  subframes = length(small) < n && n <= 14 ? (small, collect(1:n)) : (small,)
  for sub in subframes
    try
      return solve_prosen_on_subframe(
        representation,
        family,
        L0,
        residual,
        CV,
        padded_known,
        padded_active,
        weights,
        sub,
        mode,
        padded_cover,
        charges,
        parities,
      )
    catch error
      error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    end
  end
  return nothing
end
