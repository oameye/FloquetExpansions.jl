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
  shift_fwd::Vector{ProsenPoly{T}}
  shift_inv::Vector{ProsenPoly{T}}
  c_prime_ops::Vector{AlgebraSuperoperator{T,R}}
  c_ops::Vector{AlgebraSuperoperator{T,R}}
  blocks::Dict{Tuple{Int,Int},ProsenBlockData{T}}
  graded_blocks::Dict{Int,ProsenBlockData{T}}
end

function prosen_mul_monomial_rec!(
  out::ProsenPoly{T},
  α_cur::Vector{Int},
  β_cur::Vector{Int},
  α1::Vector{Int},
  β1::Vector{Int},
  α2::Vector{Int},
  β2::Vector{Int},
  j::Int,
  d::Int,
  c::T,
) where {T}
  if j > d
    accumulate!(out, (copy(α_cur), copy(β_cur)), c)
    return nothing
  end
  a, b = α2[j], β1[j]
  lim = min(a, b)
  if lim <= 8 && max(a, b) <= 20
    fac = 1
    for s in 0:lim
      α_cur[j] = α1[j] + a - s
      β_cur[j] = b - s + β2[j]
      prosen_mul_monomial_rec!(out, α_cur, β_cur, α1, β1, α2, β2, j + 1, d, c * T(fac))
      s < lim && (fac = (fac * (a - s) * (b - s)) ÷ (s + 1))
    end
  else
    fac_big = one(BigInt)
    for s in 0:lim
      α_cur[j] = α1[j] + a - s
      β_cur[j] = b - s + β2[j]
      prosen_mul_monomial_rec!(out, α_cur, β_cur, α1, β1, α2, β2, j + 1, d, c * T(fac_big))
      s < lim && (fac_big = (fac_big * (a - s) * (b - s)) ÷ (s + 1))
    end
  end
  α_cur[j] = α1[j]
  β_cur[j] = β2[j]
  return nothing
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
  prosen_mul_monomial_rec!(out, copy(α1), copy(β2), α1, β1, α2, β2, 1, d, coeff)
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

function prosen_mul_pow(poly::ProsenPoly{T}, factor::ProsenPoly{T}, power::Int) where {T}
  for _ in 1:power
    poly = prosen_mul(poly, factor)
  end
  return poly
end

function superoperator_to_prosen(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}
) where {T,R}
  ns = length(algebra.sites)
  d = 2 * ns
  id_key = (zeros(Int, d), zeros(Int, d))
  im_t = T(zero(R), one(R))
  site_factors = Vector{NTuple{4,ProsenPoly{T}}}(undef, ns)
  for (r, site) in pairs(algebra.sites)
    j0, j1 = 2 * r - 1, 2 * r
    site_factors[r] = if site.kind == BOSON_SITE
      (
        prosen_linear_factor(T, d, [(true, j0, one(T)), (false, j1, one(T))]),
        prosen_linear_factor(T, d, [(false, j0, one(T))]),
        prosen_linear_factor(T, d, [(true, j1, one(T)), (false, j0, one(T))]),
        prosen_linear_factor(T, d, [(false, j1, one(T))]),
      )
    else
      (
        prosen_linear_factor(T, d, [(false, j0, one(T))]),
        prosen_linear_factor(T, d, [(true, j0, im_t), (false, j1, -im_t)]),
        prosen_linear_factor(T, d, [(false, j1, -im_t)]),
        prosen_linear_factor(T, d, [(false, j0, one(T)), (true, j1, -one(T))]),
      )
    end
  end
  out = ProsenPoly{T}()
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    poly = ProsenPoly{T}(id_key => c)
    for r in 1:ns
      off = algebra.offsets[r]
      k1, l1 = X[off + 1], X[off + 2]
      k2, l2 = Y[off + 1], Y[off + 2]
      f1, f2, f3, f4 = site_factors[r]
      k1 > 0 && (poly = prosen_mul_pow(poly, f1, k1))
      l1 > 0 && (poly = prosen_mul_pow(poly, f2, l1))
      l2 > 0 && (poly = prosen_mul_pow(poly, f3, l2))
      k2 > 0 && (poly = prosen_mul_pow(poly, f4, k2))
    end
    for (k, v) in poly
      accumulate!(out, k, v)
    end
  end
  return out
end

function prosen_basis_superoperators(algebra::OperatorAlgebra{T,R}) where {T,R}
  c_prime_ops = AlgebraSuperoperator{T,R}[]
  c_ops = AlgebraSuperoperator{T,R}[]
  im_t = T(zero(R), one(R))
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
      push!(c_prime_ops, -im_t * (L2 - R2), L1 - R1)
      push!(c_ops, L1, im_t * R2)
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
    pos[i, j] = pos[j, i] = length(pairs_idx)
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
    Z[i, j] = Z[j, i] = z[idx]
  end
  return Z
end

function prosen_shift_basis(Z::Matrix{T}, w::Vector{T}) where {T}
  (iszero(Z) && iszero(w)) && return ProsenPoly{T}[]
  d = length(w)
  shifted = Vector{ProsenPoly{T}}(undef, d)
  for k in 1:d
    terms = Tuple{Bool,Int,T}[(false, k, one(T))]
    for j in 1:d
      iszero(Z[k, j]) || push!(terms, (true, j, Z[k, j]))
    end
    p = prosen_linear_factor(T, d, terms)
    iszero(w[k]) || accumulate!(p, (zeros(Int, d), zeros(Int, d)), w[k])
    shifted[k] = p
  end
  return shifted
end

function prosen_apply_shift(poly::ProsenPoly{T}, shifted::Vector{ProsenPoly{T}}) where {T}
  isempty(shifted) && return copy(poly)
  d = length(shifted)
  out = ProsenPoly{T}()
  for ((α, β), c) in poly
    iszero(c) && continue
    term = ProsenPoly{T}((copy(α), zeros(Int, d)) => c)
    for k in 1:d
      term = prosen_mul_pow(term, shifted[k], β[k])
    end
    for (key, val) in term
      accumulate!(out, key, val)
    end
  end
  return out
end

function prosen_compositions_rec!(
  out::Vector{Vector{Int}}, cur::Vector{Int}, d::Int, idx::Int, rem_t::Int
)
  if idx == d
    cur[d] = rem_t
    push!(out, copy(cur))
    return nothing
  end
  for v in 0:rem_t
    cur[idx] = v
    prosen_compositions_rec!(out, cur, d, idx + 1, rem_t - v)
  end
  return nothing
end

function prosen_compositions(d::Int, total::Int)
  d == 0 && return total == 0 ? Vector{Int}[Int[]] : Vector{Int}[]
  out = Vector{Int}[]
  cur = zeros(Int, d)
  prosen_compositions_rec!(out, cur, d, 1, total)
  return out
end

function prosen_bidegree_monomials(d::Int, p::Int, q::Int)
  return ProsenKey[
    (α, β) for α in prosen_compositions(d, p) for β in prosen_compositions(d, q)
  ]
end

function prosen_build_block_from_cols(
  mons::Vector{ProsenKey}, index::Dict{ProsenKey,Int}, cols::Vector{Dict{Int,T}}
) where {T}
  nb = length(mons)
  adj = [Int[] for _ in 1:nb]
  for col in 1:nb, (row, v) in cols[col]
    (iszero(v) || row == col) && continue
    push!(adj[col], row)
    push!(adj[row], col)
  end
  raw_comps = connected_components(nb) do push_neighbor!, u
    for v in adj[u]
      push_neighbor!(v)
    end
  end
  comps = ProsenComponent{T}[]
  total_invs = 0
  for comp in raw_comps
    mc = length(comp)
    pos = Dict{Int,Int}(idx => i for (i, idx) in pairs(comp))
    A_sub = exact_zeros(T, mc, mc)
    for (j, col) in pairs(comp), (row, v) in cols[col]
      iszero(v) || (A_sub[pos[row], j] += v)
    end
    ln = exact_nullspace(Matrix(transpose(A_sub)))
    total_invs += length(ln)
    push!(comps, ProsenComponent{T}(comp, A_sub, ln))
  end
  return ProsenBlockData{T}(mons, index, comps, total_invs)
end

function prosen_add_entry!(
  cc::Dict{Int,T}, index::Dict{ProsenKey,Int}, α::Vector{Int}, β::Vector{Int}, coeff::T
) where {T}
  r = index[(α, β)]
  cc[r] = get(cc, r, zero(T)) + coeff
  return cc
end

function prosen_add_x_action!(
  cc::Dict{Int,T},
  α_buf::Vector{Int},
  β_buf::Vector{Int},
  α::Vector{Int},
  β::Vector{Int},
  X::Matrix{T},
  index::Dict{ProsenKey,Int},
) where {T}
  d = length(α)
  copyto!(α_buf, α)
  copyto!(β_buf, β)
  for j in 1:d
    αj = α[j]
    αj == 0 && continue
    for a in 1:d
      v = X[a, j]
      iszero(v) && continue
      α_buf[j] -= 1
      α_buf[a] += 1
      prosen_add_entry!(cc, index, α_buf, β_buf, T(αj) * v)
      α_buf[a] -= 1
      α_buf[j] += 1
    end
  end
  for k in 1:d
    βk = β[k]
    βk == 0 && continue
    for b in 1:d
      v = X[k, b]
      iszero(v) && continue
      β_buf[k] -= 1
      β_buf[b] += 1
      prosen_add_entry!(cc, index, α_buf, β_buf, -T(βk) * v)
      β_buf[b] -= 1
      β_buf[k] += 1
    end
  end
  return cc
end

function prosen_block_data!(family::QuadraticProsenFamily{T,R}, p::Int, q::Int) where {T,R}
  return get!(family.blocks, (p, q)) do
    mons = prosen_bidegree_monomials(family.dim, p, q)
    index = Dict{ProsenKey,Int}(m => i for (i, m) in pairs(mons))
    cols = [Dict{Int,T}() for _ in eachindex(mons)]
    α_buf = Vector{Int}(undef, family.dim)
    β_buf = Vector{Int}(undef, family.dim)
    for (col, (α, β)) in pairs(mons)
      prosen_add_x_action!(cols[col], α_buf, β_buf, α, β, family.X, index)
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
    for tot in 1:max_deg, p in 1:tot
      append!(mons, prosen_bidegree_monomials(d, p, tot - p))
    end
    index = Dict{ProsenKey,Int}(m => i for (i, m) in pairs(mons))
    cols = [Dict{Int,T}() for _ in eachindex(mons)]
    X, Y, u = family.X, family.Y, family.u
    half = T(1 // 2)
    α_buf = Vector{Int}(undef, d)
    β_buf = Vector{Int}(undef, d)
    for (col, (α, β)) in pairs(mons)
      cc = cols[col]
      prosen_add_x_action!(cc, α_buf, β_buf, α, β, X, index)
      for k in 1:d
        βk = β[k]
        βk == 0 && continue
        for a in 1:d
          v = Y[a, k]
          iszero(v) && continue
          α_buf[a] += 1
          β_buf[k] -= 1
          prosen_add_entry!(cc, index, α_buf, β_buf, -T(βk) * v)
          α_buf[a] -= 1
          β_buf[k] += 1
        end
        if !iszero(u[k])
          β_buf[k] -= 1
          prosen_add_entry!(cc, index, α_buf, β_buf, -T(βk) * u[k])
          β_buf[k] += 1
        end
        for b in 1:d
          βb_eff = b == k ? βk - 1 : β[b]
          (βb_eff <= 0 || iszero(Y[k, b])) && continue
          β_buf[k] -= 1
          β_buf[b] -= 1
          prosen_add_entry!(cc, index, α_buf, β_buf, -half * T(βk * βb_eff) * Y[k, b])
          β_buf[b] += 1
          β_buf[k] += 1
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
  d = 2 * length(sites)
  for ((X, Y), c) in L0.terms
    iszero(c) && continue
    monomial_degree(algebra, X) + monomial_degree(algebra, Y) <= 2 || return nothing
  end
  X = exact_zeros(T, d, d)
  Y = exact_zeros(T, d, d)
  u = exact_zeros(T, d)
  for ((α, β), c) in superoperator_to_prosen(algebra, L0)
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
    ok_w ? (w = w_sol) : (shifted = false)
  end
  shift_fwd = shifted ? prosen_shift_basis(Z, w) : ProsenPoly{T}[]
  shift_inv = shifted ? prosen_shift_basis(-Z, -w) : ProsenPoly{T}[]
  c_prime_ops, c_ops = prosen_basis_superoperators(algebra)
  return QuadraticProsenFamily{T,R}(
    d,
    shifted,
    X,
    Y,
    u,
    shift_fwd,
    shift_inv,
    c_prime_ops,
    c_ops,
    Dict{Tuple{Int,Int},ProsenBlockData{T}}(),
    Dict{Int,ProsenBlockData{T}}(),
  )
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

function prosen_has_p0(polys::Vector{ProsenPoly{T}}) where {T}
  for poly in polys, ((α, _), c) in poly
    (!iszero(c) && sum(α) == 0) && return true
  end
  return false
end

function prosen_block_buckets(
  family::QuadraticProsenFamily{T,R}, polys::Vector{ProsenPoly{T}}
) where {T,R}
  ny = length(polys)
  if !family.shifted
    max_deg = 0
    for poly in polys, ((α, β), c) in poly
      iszero(c) && continue
      p, q = sum(α), sum(β)
      p == 0 && continue
      max_deg = max(max_deg, p + q)
    end
    max_deg == 0 && return Tuple{ProsenBlockData{T},Vector{Dict{Int,T}}}[]
    blk = prosen_graded_block_data!(family, max_deg)
    buckets = [Dict{Int,T}() for _ in 1:ny]
    for (j, poly) in pairs(polys), (key, c) in poly
      (iszero(c) || sum(key[1]) == 0) && continue
      buckets[j][blk.index[key]] = c
    end
    return Tuple{ProsenBlockData{T},Vector{Dict{Int,T}}}[(blk, buckets)]
  end
  by_bd = Dict{Tuple{Int,Int},Vector{Tuple{Int,ProsenKey,T}}}()
  for (j, poly) in pairs(polys), (key, c) in poly
    iszero(c) && continue
    p, q = sum(key[1]), sum(key[2])
    p == 0 && continue
    push!(get!(Vector{Tuple{Int,ProsenKey,T}}, by_bd, (p, q)), (j, key, c))
  end
  out = Tuple{ProsenBlockData{T},Vector{Dict{Int,T}}}[]
  for (p, q) in sort!(collect(keys(by_bd)))
    blk = prosen_block_data!(family, p, q)
    buckets = [Dict{Int,T}() for _ in 1:ny]
    for (j, key, c) in by_bd[(p, q)]
      buckets[j][blk.index[key]] = c
    end
    push!(out, (blk, buckets))
  end
  return out
end

function prosen_solve_block!(
  S_out::ProsenPoly{T}, blk::ProsenBlockData{T}, rhs_map::Dict{Int,T}
) where {T}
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
  polys = ProsenPoly{T}[D_tilde]
  prosen_has_p0(polys) && return nothing
  grouped = prosen_block_buckets(family, polys)
  S_out = ProsenPoly{T}()
  for (blk, buckets) in grouped
    prosen_solve_block!(S_out, blk, buckets[1]) || return nothing
  end
  return S_out
end

dual_image_type(::QuadraticProsenFamily{T}) where {T} = ProsenPoly{T}
dual_full_subframe_limit(::QuadraticProsenFamily) = 14
function dual_step_metadata(::QuadraticProsenFamily)
  return ("Prosen quadratic static step", :prosen_quadratic)
end

function prosen_shifted_poly(
  algebra::OperatorAlgebra{T,R},
  family::QuadraticProsenFamily{T,R},
  op::AlgebraSuperoperator{T,R},
) where {T,R}
  return prosen_apply_shift(superoperator_to_prosen(algebra, op), family.shift_fwd)
end

function dual_hamiltonian_image(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  h::AlgebraOperator{T,R},
) where {T,R}
  return prosen_shifted_poly(
    representation.algebra, family, frame_hamiltonian_direction(representation, h)
  )
end

function dual_dissipator_image(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  μ::Int,
  ν::Int,
) where {T,R}
  return prosen_shifted_poly(
    representation.algebra, family, frame_dissipator_unit(representation, μ, ν)
  )
end

function dual_combine_images(
  ::QuadraticProsenFamily{T}, a::T, p1::ProsenPoly{T}, b::T, p2::ProsenPoly{T}
) where {T}
  out = ProsenPoly{T}()
  for (k, v) in p1
    accumulate!(out, k, a * v)
  end
  for (k, v) in p2
    accumulate!(out, k, b * v)
  end
  return out
end

function dual_invariant_matrix(
  family::QuadraticProsenFamily{T,R}, Y_polys::Vector{ProsenPoly{T}}
) where {T,R}
  grouped = prosen_block_buckets(family, Y_polys)
  total_invs = sum(p -> p[1].total_invs, grouped; init=0)
  M = exact_zeros(R, 2 * total_invs, length(Y_polys))
  row_off = 0
  for (blk, buckets) in grouped
    blk.total_invs == 0 && continue
    row_off = prosen_fill_invariants!(M, row_off, blk, buckets)
  end
  return M
end

function dual_invert_ad(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
  L0::AlgebraSuperoperator{T,R},
  defect::AlgebraSuperoperator{T,R},
) where {T,R}
  algebra = representation.algebra
  D_tilde = prosen_shifted_poly(algebra, family, defect)
  S_tilde = prosen_solve_ad(family, D_tilde)
  isnothing(S_tilde) &&
    throw(NativePositivityError("Prosen quadratic engine failed to invert ad_L0 on defect"))
  S_poly = prosen_apply_shift(S_tilde, family.shift_inv)
  S = prosen_hp_project(prosen_to_superoperator(algebra, family, S_poly))
  comm = native_commutator(L0, S)
  native_matches(representation, comm, defect) || throw(
    NativePositivityError("Prosen quadratic engine failed exact commutator verification")
  )
  return S, comm
end

function native_static_step(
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
  return dual_oracle_step(
    representation, family, L0, residual, known, active, weights, mode, cover_target
  )
end
