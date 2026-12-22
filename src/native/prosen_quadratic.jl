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
  iszero(next) ? delete!(poly, key) : (poly[key] = next)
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
    prosen_accumulate!(p, (α, β), c)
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
            prosen_accumulate!(next_left, (αn, βn), val * T(binomial(k1, u)))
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
            prosen_accumulate!(next_right, (αn, βn), val * T(binomial(l2, v)))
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
      prosen_accumulate!(out, k, v)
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
    for k in 1:d, _ in 1:β[k]
      term = prosen_mul(term, shifted[k])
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

function prosen_block_data!(family::QuadraticProsenFamily{T,R}, p::Int, q::Int) where {T,R}
  return get!(family.blocks, (p, q)) do
    d = family.dim
    alphas = prosen_compositions(d, p)
    betas = prosen_compositions(d, q)
    mons = ProsenKey[(α, β) for α in alphas for β in betas]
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
          A[index[(αn, β)], col] += T(αj) * v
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
          A[index[(α, βn)], col] -= T(βk) * v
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
  isnothing(Z) && return nothing
  w = if iszero(u)
    exact_zeros(T, d)
  else
    ok_w, w_sol = exact_particular_solve(X, -u)
    ok_w || return nothing
    w_sol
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
  for h in hermitian_generators(representation, selected)
    push!(cand_H, h)
    push!(cand_C, (0, 0, false))
    op = frame_hamiltonian_direction(representation, h)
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
    p, q = sum(α), sum(β)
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
      bucket = Tuple{Int,T}[]
      for ((α, β), c) in poly
        iszero(c) && continue
        (sum(α) == p && sum(β) == q) || continue
        push!(bucket, (blk.index[(α, β)], c))
      end
      isempty(bucket) && continue
      for (k, nv) in pairs(blk.left_null)
        val = zero(T)
        for (idx, c) in bucket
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
    p, q = sum(α), sum(β)
    p >= 1 || return nothing
    bucket = get!(ProsenPoly{T}, grouped, (p, q))
    bucket[(α, β)] = c
  end
  S_tilde = ProsenPoly{T}()
  for ((p, q), bucket) in grouped
    blk = prosen_block_data!(family, p, q)
    rhs = exact_zeros(T, length(blk.monomials))
    for (key, c) in bucket
      rhs[blk.index[key]] = c
    end
    ok, x = exact_particular_solve(blk.ad_matrix, rhs)
    ok || return nothing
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
  images, kept_null = unpack_dual_images(null, cand_C, m, T)
  target_sub = Matrix{T}(CV[sub, sub])
  known_sub = Matrix{T}(known[sub, sub])
  active_sub = Matrix{T}(active[sub, :])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    LinearAlgebra.I,
    Matrix{R}(LinearAlgebra.I, p, p),
  )
  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, kept_null), k in eachindex(cand_H)
    (cand_C[k][1] != 0 || iszero(x[k])) && continue
    add_scaled!(H_defect.terms, T(coordinate * x[k]), cand_H[k])
  end
  full_coefficient = embed_submatrix(sub_solution.coefficient, sub, n)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  D_tilde = prosen_shift_transform(
    superoperator_to_prosen(algebra, defect), family.Z, family.w
  )
  S_tilde = prosen_solve_ad(family, D_tilde)
  isnothing(S_tilde) &&
    throw(NativePositivityError("Prosen quadratic engine failed to invert ad_L0 on defect"))
  S_poly = prosen_shift_transform(S_tilde, -family.Z, -family.w)
  S = prosen_hp_project(prosen_to_superoperator(algebra, family, S_poly))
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
    "Prosen quadratic static step",
    :prosen_quadratic,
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
) where {T,R}
  CV = native_kossakowski(representation, residual)
  n = size(CV, 1)
  padded_known = size(known, 1) == n ? known : _pad_square(known, n)
  padded_active = size(active, 1) == n ? active : _pad_rows(active, n)
  small = dual_subframe_indices(CV, padded_known, padded_active)
  try
    return solve_prosen_on_subframe(
      representation, family, L0, residual, CV, padded_known, padded_active, weights, small
    )
  catch error
    error isa NativePositivityError || rethrow()
    enlarged, _, _, _ = active_tangent_enlargement(
      representation,
      padded_active,
      weights,
      small,
      Matrix{T}(CV[small, small]),
      Matrix{T}(padded_known[small, small]),
    )
    if length(enlarged) > length(small)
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
          enlarged,
        )
      catch error2
        error2 isa NativePositivityError || rethrow()
      end
    end
    return nothing
  end
end
