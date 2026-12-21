const ProsenKey = Tuple{Vector{Int},Vector{Int}}
const ProsenPoly{T} = Dict{ProsenKey,T}

struct ProsenBlockData{T}
  monomials::Vector{ProsenKey}
  index::Dict{ProsenKey,Int}
  ad_matrix::Matrix{T}
  left_null::Vector{Vector{T}}
end

struct QuadraticProsenFamily{T,R}
  nmodes::Int
  dim::Int
  X::Matrix{T}
  Z::Matrix{T}
  w::Vector{T}
  c_prime_ops::Vector{AlgebraSuperoperator{T,R}}
  c_ops::Vector{AlgebraSuperoperator{T,R}}
  blocks::Dict{Tuple{Int,Int},ProsenBlockData{T}}
end

function prosen_accumulate!(poly::ProsenPoly{T}, key::ProsenKey, coeff::T) where {T}
  iszero(coeff) && return poly
  next = get(poly, key, zero(T)) + coeff
  if iszero(next)
    delete!(poly, key)
  else
    poly[key] = next
  end
  return poly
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
      prosen_accumulate!(out, (copy(α_cur), copy(β_cur)), c)
      return nothing
    end
    a = α2[j]
    b = β1[j]
    lim = min(a, b)
    for s in 0:lim
      fac = factorial(big(s)) * binomial(big(a), s) * binomial(big(b), s)
      α_cur[j] = α1[j] + a - s
      β_cur[j] = b - s + β2[j]
      recurse(j + 1, c * T(fac))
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

function superoperator_to_prosen(
  algebra::OperatorAlgebra{T,R}, S::AlgebraSuperoperator{T,R}
) where {T,R}
  M = length(algebra.sites)
  d = 2 * M
  out = ProsenPoly{T}()
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    left_poly = ProsenPoly{T}((zeros(Int, d), zeros(Int, d)) => c)
    right_poly = ProsenPoly{T}((zeros(Int, d), zeros(Int, d)) => one(T))
    for r in 1:M
      off = algebra.offsets[r]
      k1, l1 = X[off + 1], X[off + 2]
      k2, l2 = Y[off + 1], Y[off + 2]
      j0 = 2 * r - 1
      j1 = 2 * r
      if k1 > 0 || l1 > 0
        next_left = ProsenPoly{T}()
        for ((α, β), val) in left_poly
          for u in 0:k1
            αn = copy(α)
            βn = copy(β)
            αn[j0] += u
            βn[j1] += k1 - u
            βn[j0] += l1
            prosen_accumulate!(next_left, (αn, βn), val * T(binomial(big(k1), u)))
          end
        end
        left_poly = next_left
      end
      if k2 > 0 || l2 > 0
        next_right = ProsenPoly{T}()
        for ((α, β), val) in right_poly
          for v in 0:l2
            αn = copy(α)
            βn = copy(β)
            αn[j1] += v
            βn[j0] += l2 - v
            βn[j1] += k2
            prosen_accumulate!(next_right, (αn, βn), val * T(binomial(big(l2), v)))
          end
        end
        right_poly = next_right
      end
    end
    prod = prosen_mul(left_poly, right_poly)
    for (k, v) in prod
      prosen_accumulate!(out, k, v)
    end
  end
  return out
end

function prosen_basis_superoperators(algebra::OperatorAlgebra{T,R}) where {T,R}
  M = length(algebra.sites)
  c_prime_ops = AlgebraSuperoperator{T,R}[]
  c_ops = AlgebraSuperoperator{T,R}[]
  for r in 1:M
    off = algebra.offsets[r]
    m_a = copy(identity_monomial(algebra))
    m_a[off + 2] = 1
    m_ad = copy(identity_monomial(algebra))
    m_ad[off + 1] = 1
    a_op = algebra_operator(algebra, [(m_a, one(T))])
    ad_op = algebra_operator(algebra, [(m_ad, one(T))])
    aL = left_action(a_op)
    adL = left_action(ad_op)
    aR = right_action(a_op)
    adR = right_action(ad_op)
    push!(c_prime_ops, adL - adR, aR - aL)
    push!(c_ops, aL, adR)
  end
  return c_prime_ops, c_ops
end

function prosen_zero_superoperator(algebra::OperatorAlgebra{T,R}) where {T,R}
  return AlgebraSuperoperator{T,R}(algebra, Dict{Tuple{Monomial,Monomial},T}())
end

function prosen_one_superoperator(algebra::OperatorAlgebra{T,R}) where {T,R}
  id = identity_monomial(algebra)
  return AlgebraSuperoperator{T,R}(
    algebra, Dict{Tuple{Monomial,Monomial},T}((id, id) => one(T))
  )
end

function prosen_to_superoperator(
  algebra::OperatorAlgebra{T,R}, family::QuadraticProsenFamily{T,R}, poly::ProsenPoly{T}
) where {T,R}
  acc = prosen_zero_superoperator(algebra)
  one_S = prosen_one_superoperator(algebra)
  d = family.dim
  for ((α, β), c) in poly
    iszero(c) && continue
    term = one_S
    for j in 1:d
      for _ in 1:α[j]
        term = term * family.c_prime_ops[j]
      end
    end
    for j in 1:d
      for _ in 1:β[j]
        term = term * family.c_ops[j]
      end
    end
    acc = acc + scale_superoperator(c, term)
  end
  return acc
end

function prosen_boson_hp_project(S::AlgebraSuperoperator{T,R}) where {T,R}
  algebra = S.algebra
  M = length(algebra.sites)
  out = Dict{Tuple{Monomial,Monomial},T}()
  half = T(one(R) / 2)
  for ((X, Y), c) in S.terms
    iszero(c) && continue
    accumulate!(out, (X, Y), half * c)
    Xd = copy(X)
    Yd = copy(Y)
    for r in 1:M
      off = algebra.offsets[r]
      Xd[off + 1], Xd[off + 2] = X[off + 2], X[off + 1]
      Yd[off + 1], Yd[off + 2] = Y[off + 2], Y[off + 1]
    end
    accumulate!(out, (Yd, Xd), half * conj(c))
  end
  return AlgebraSuperoperator{T,R}(algebra, out)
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
      xik = X[i, k]
      iszero(xik) || (A[row, pos[k, j]] += xik)
      xjk = X[j, k]
      iszero(xjk) || (A[row, pos[i, k]] += xjk)
    end
  end
  solved = exact_rref_solve(A, b)
  isnothing(solved) && return nothing
  z, _ = solved
  Z = exact_zeros(T, d, d)
  for (idx, (i, j)) in pairs(pairs_idx)
    Z[i, j] = z[idx]
    Z[j, i] = z[idx]
  end
  return Z
end

function prosen_shift_transform(poly::ProsenPoly{T}, Z::Matrix{T}, w::Vector{T}) where {T}
  (iszero(Z) && iszero(w)) && return copy(poly)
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
      prosen_accumulate!(p, (ej, zeros(Int, d)), z)
    end
    iszero(w[k]) || prosen_accumulate!(p, (zeros(Int, d), zeros(Int, d)), w[k])
    shifted[k] = p
  end
  out = ProsenPoly{T}()
  for ((α, β), c) in poly
    iszero(c) && continue
    term = ProsenPoly{T}((copy(α), zeros(Int, d)) => c)
    for k in 1:d
      for _ in 1:β[k]
        term = prosen_mul(term, shifted[k])
      end
    end
    for (key, val) in term
      prosen_accumulate!(out, key, val)
    end
  end
  return out
end

function prosen_compositions(d::Int, total::Int)
  out = Vector{Int}[]
  cur = zeros(Int, d)
  function fill_rec(idx::Int, rem::Int)
    if idx == d
      cur[d] = rem
      push!(out, copy(cur))
      return nothing
    end
    for v in 0:rem
      cur[idx] = v
      fill_rec(idx + 1, rem - v)
    end
    return nothing
  end
  fill_rec(1, total)
  return out
end

function prosen_block_data!(family::QuadraticProsenFamily{T,R}, p::Int, q::Int) where {T,R}
  return get!(family.blocks, (p, q)) do
    d = family.dim
    alphas = prosen_compositions(d, p)
    betas = prosen_compositions(d, q)
    mons = ProsenKey[]
    for α in alphas, β in betas
      push!(mons, (α, β))
    end
    index = Dict{ProsenKey,Int}(m => i for (i, m) in pairs(mons))
    nb = length(mons)
    A = exact_zeros(T, nb, nb)
    X = family.X
    for (col, (α, β)) in pairs(mons)
      for j in 1:d
        αj = α[j]
        αj == 0 && continue
        for a in 1:d
          v = X[a, j]
          iszero(v) && continue
          αn = copy(α)
          αn[j] -= 1
          αn[a] += 1
          row = index[(αn, β)]
          A[row, col] += T(αj) * v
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
          row = index[(α, βn)]
          A[row, col] -= T(βk) * v
        end
      end
    end
    left_null = exact_nullspace(Matrix(transpose(A)))
    return ProsenBlockData{T}(mons, index, A, left_null)
  end
end

function try_build_prosen_family(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0::AlgebraSuperoperator{T,R}
) where {T,R}
  algebra = representation.algebra
  sites = algebra.sites
  (!isempty(sites) && all(s -> s.kind == BOSON_SITE, sites)) || return nothing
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
    pa = sum(α)
    pb = sum(β)
    pa >= 1 || return nothing
    pa + pb <= 2 || return nothing
    if pa == 1 && pb == 1
      j = findfirst(!iszero, α)
      k = findfirst(!iszero, β)
      X[j, k] += c
    elseif pa == 2 && pb == 0
      nz = findall(!iszero, α)
      if length(nz) == 1
        j = nz[1]
        Y[j, j] += T(2) * c
      else
        j, k = nz[1], nz[2]
        Y[j, k] += c
        Y[k, j] += c
      end
    elseif pa == 1 && pb == 0
      j = findfirst(!iszero, α)
      u[j] += c
    else
      return nothing
    end
  end
  Z = prosen_solve_symmetric_lyapunov(X, Y)
  isnothing(Z) && return nothing
  w = if iszero(u)
    exact_zeros(T, d)
  else
    solved_w = exact_rref_solve(X, -u)
    isnothing(solved_w) && return nothing
    solved_w[1]
  end
  c_prime_ops, c_ops = prosen_basis_superoperators(algebra)
  return QuadraticProsenFamily{T,R}(
    M, d, X, Z, w, c_prime_ops, c_ops, Dict{Tuple{Int,Int},ProsenBlockData{T}}()
  )
end

function prosen_candidates(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family::QuadraticProsenFamily{T,R},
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
  Y_polys = ProsenPoly{T}[]
  zero_frame = exact_zeros(T, n, n)
  for h in hermitian_generators(representation, selected)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    op = native_gksl(representation, h, zero_frame)
    push!(
      Y_polys,
      prosen_shift_transform(superoperator_to_prosen(algebra, op), family.Z, family.w),
    )
  end
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for i in 1:m, j in i:m
    μ, ν = sub[i], sub[j]
    if i == j
      op = frame_dissipator_unit(representation, μ, μ)
      push!(cand_H, empty_H)
      push!(cand_C, (i, i, false))
      push!(
        Y_polys,
        prosen_shift_transform(superoperator_to_prosen(algebra, op), family.Z, family.w),
      )
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, false))
      push!(
        Y_polys,
        prosen_shift_transform(
          superoperator_to_prosen(algebra, re_dir), family.Z, family.w
        ),
      )
      push!(cand_H, empty_H)
      push!(cand_C, (i, j, true))
      push!(
        Y_polys,
        prosen_shift_transform(
          superoperator_to_prosen(algebra, im_dir), family.Z, family.w
        ),
      )
    end
  end
  return cand_H, cand_C, Y_polys
end

function prosen_invariant_matrix(
  family::QuadraticProsenFamily{T,R}, Y_polys::Vector{ProsenPoly{T}}
) where {T,R}
  bidegrees = Set{Tuple{Int,Int}}()
  for poly in Y_polys, ((α, β), c) in poly
    iszero(c) && continue
    p = sum(α)
    q = sum(β)
    p >= 1 && push!(bidegrees, (p, q))
  end
  sorted_bd = sort!(collect(bidegrees))
  block_list = ProsenBlockData{T}[prosen_block_data!(family, p, q) for (p, q) in sorted_bd]
  total_invs = sum(b -> length(b.left_null), block_list; init=0)
  ny = length(Y_polys)
  M = exact_zeros(R, 2 * total_invs, ny)
  row_off = 0
  for ((p, q), blk) in zip(sorted_bd, block_list)
    isempty(blk.left_null) && continue
    for (j, poly) in pairs(Y_polys)
      for (k, nv) in pairs(blk.left_null)
        val = zero(T)
        for ((α, β), c) in poly
          iszero(c) && continue
          (sum(α) == p && sum(β) == q) || continue
          idx = blk.index[(α, β)]
          w = nv[idx]
          iszero(w) || (val += w * c)
        end
        iszero(val) && continue
        M[row_off + 2 * k - 1, j] = real(val)
        M[row_off + 2 * k, j] = imag(val)
      end
    end
    row_off += 2 * length(blk.left_null)
  end
  return M
end

function prosen_solve_ad(
  family::QuadraticProsenFamily{T,R}, D_tilde::ProsenPoly{T}
) where {T,R}
  grouped = Dict{Tuple{Int,Int},ProsenPoly{T}}()
  for ((α, β), c) in D_tilde
    iszero(c) && continue
    p = sum(α)
    q = sum(β)
    p >= 1 || return nothing
    bucket = get!(grouped, (p, q)) do
      return ProsenPoly{T}()
    end
    bucket[(α, β)] = c
  end
  S_tilde = ProsenPoly{T}()
  for ((p, q), bucket) in grouped
    blk = prosen_block_data!(family, p, q)
    nb = length(blk.monomials)
    rhs = exact_zeros(T, nb)
    for (key, c) in bucket
      rhs[blk.index[key]] = c
    end
    solved = exact_rref_solve(blk.ad_matrix, rhs)
    isnothing(solved) && return nothing
    x, _ = solved
    for (idx, val) in pairs(x)
      iszero(val) || prosen_accumulate!(S_tilde, blk.monomials[idx], val)
    end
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
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  cand_H, cand_C, Y_polys = prosen_candidates(representation, family, sub)
  null = exact_nullspace(prosen_invariant_matrix(family, Y_polys))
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
  D_tilde = prosen_shift_transform(
    superoperator_to_prosen(algebra, defect), family.Z, family.w
  )
  S_tilde = prosen_solve_ad(family, D_tilde)
  isnothing(S_tilde) &&
    throw(NativePositivityError("Prosen quadratic engine failed to invert ad_L0 on defect"))
  S_poly = prosen_shift_transform(S_tilde, -family.Z, -family.w)
  S_raw = prosen_to_superoperator(algebra, family, S_poly)
  S = prosen_boson_hp_project(S_raw)
  native_matches(representation, native_commutator(L0, S), defect) || throw(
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
    zero(L0),
    false,
    "Prosen quadratic static step",
  )
end

function try_prosen_quadratic_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
) where {T,R}
  family = try_build_prosen_family(representation, L0)
  isnothing(family) && return nothing
  CV = native_kossakowski(representation, residual)
  small = dual_subframe_indices(CV, known, active)
  try
    return solve_prosen_on_subframe(
      representation, family, L0, residual, CV, known, active, weights, small
    )
  catch error
    error isa NativePositivityError || rethrow()
    enlarged = active_tangent_enlargement(representation, small, active)
    if length(enlarged) > length(small)
      try
        return solve_prosen_on_subframe(
          representation, family, L0, residual, CV, known, active, weights, enlarged
        )
      catch error2
        error2 isa NativePositivityError || rethrow()
      end
    end
    return nothing
  end
end
