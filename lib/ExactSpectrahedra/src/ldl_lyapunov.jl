"""
    hermitian_part(X::AbstractMatrix) -> Matrix

Return the exact Hermitian part ``(X + X^\\dagger) / 2`` of `X`.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> hermitian_part(Q[2 2; 0 4]) == Q[2 1; 1 4]
true
```
"""
function hermitian_part(X::AbstractMatrix)
  S = typeof((zero(eltype(X)) + zero(eltype(X))) / 2)
  result = Matrix{S}(undef, size(X))
  half = one(S) / 2
  for j in axes(X, 2), i in axes(X, 1)
    result[i, j] = (X[i, j] + conj(X[j, i])) * half
  end
  return result
end

"""
    ExactSpectrahedra.is_sign_error(err::Exception) -> Bool

Return `true` if `err` represents an undecidable sign in a custom ordered scalar field.
Non-throwing internal probes catch errors for which `is_sign_error(err)` holds and report
`:sign_error` instead of aborting.
"""
is_sign_error(::Exception) = false

exact_definitely_negative(x::Real) = x < 0
exact_definitely_positive(x::Real) = x > 0

"""
    ExactSpectrahedra.exact_sign(x) -> Int

Return `-1`, `0`, or `1` giving the certified sign of the real exact scalar `x`, or throw an
exception flagged by [`ExactSpectrahedra.is_sign_error`](@ref) if the sign is not fixed.
"""
function exact_sign(x::Real)
  iszero(x) && return 0
  return x < 0 ? -1 : 1
end

"""
    ExactSpectrahedra.exact_bit_height(x) -> Int

Return an integer complexity measure used to break ties among sparse pivots during exact
``LDL^\\dagger`` elimination. Smaller values are preferred.
"""
function exact_bit_height(x::Rational)
  return ndigits(abs(numerator(x)); base=2) + ndigits(denominator(x); base=2)
end
exact_bit_height(::Any) = 1

function exact_metric_mul(G::AbstractMatrix{T}, X::AbstractMatrix{T}) where {T}
  return exact_mul(G, X)
end
exact_metric_mul(::LinearAlgebra.UniformScaling, X::AbstractMatrix{T}) where {T} = X

function exact_quad_form(w::AbstractVector{T}, M::AbstractMatrix{T}) where {T}
  n = length(w)
  acc = zero(T)
  for j in 1:n
    wj = w[j]
    iszero(wj) && continue
    for i in 1:n
      wi = w[i]
      iszero(wi) && continue
      mij = M[i, j]
      iszero(mij) || (acc += conj(wi) * mij * wj)
    end
  end
  return acc
end

function exact_nonzeros(M::AbstractMatrix{T}) where {T}
  entries = Tuple{Int,Int,T}[]
  for j in axes(M, 2), i in axes(M, 1)
    v = M[i, j]
    iszero(v) || push!(entries, (i, j, v))
  end
  return entries
end

function exact_trace_product(
  entries::Vector{Tuple{Int,Int,T}}, B::AbstractMatrix{T}
) where {T}
  acc = zero(T)
  for (i, j, a) in entries
    b = B[j, i]
    iszero(b) || (acc += a * b)
  end
  return acc
end

function exact_trace_product(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  acc = zero(T)
  for j in axes(A, 2), i in axes(A, 1)
    a = A[i, j]
    iszero(a) && continue
    b = B[j, i]
    iszero(b) || (acc += a * b)
  end
  return acc
end

function matrix_connected_components(A::AbstractMatrix)
  n = size(A, 1)
  return connected_components(n) do push_neighbor!, u
    for v in 1:n
      (!iszero(A[u, v]) || !iszero(A[v, u])) && push_neighbor!(v)
    end
  end
end

function ldl_backsolve_witness!(
  w::Vector{T}, pivots::Vector{Int}, eliminators::Vector{Vector{T}}
) where {T}
  n = length(w)
  for step in length(pivots):-1:1
    p = pivots[step]
    elim = eliminators[step]
    acc = zero(T)
    for k in 1:n
      (k == p || iszero(w[k]) || iszero(elim[k])) && continue
      acc += conj(elim[k]) * w[k]
    end
    w[p] -= acc
  end
  return w
end

function exact_ldl_dense_or_witness!(work::Matrix{T}, ::Type{R}) where {T,R}
  n = size(work, 1)
  for j in 1:n, i in j:n
    work[i, j] == conj(work[j, i]) ||
      return :non_hermitian, Vector{T}[], R[], exact_zeros(T, 0)
  end
  cols = Vector{T}[]
  weights = R[]
  pivots = Int[]
  used = falses(n)
  for _ in 1:n
    best_i = 0
    best_nnz = n + 1
    best_bits = typemax(Int)
    for i in 1:n
      used[i] && continue
      d = real(work[i, i])
      s = exact_sign(d)
      if s < 0
        w = exact_zeros(T, n)
        w[i] = one(T)
        return :indefinite, cols, weights, ldl_backsolve_witness!(w, pivots, cols)
      elseif s > 0
        nnz = 0
        for r in 1:n
          !used[r] && !iszero(work[r, i]) && (nnz += 1)
        end
        bits = exact_bit_height(d)
        if nnz < best_nnz || (nnz == best_nnz && bits < best_bits)
          best_i = i
          best_nnz = nnz
          best_bits = bits
        end
      end
    end
    if best_i == 0
      for j in 1:n
        used[j] && continue
        for i in (j + 1):n
          used[i] && continue
          v = work[i, j]
          iszero(v) && continue
          w = exact_zeros(T, n)
          w[j] = one(T)
          w[i] = -v / abs2(v)
          return :indefinite, cols, weights, ldl_backsolve_witness!(w, pivots, cols)
        end
      end
      return :psd, cols, weights, exact_zeros(T, 0)
    end
    p = best_i
    used[p] = true
    d = real(work[p, p])
    col = exact_zeros(T, n)
    col[p] = one(T)
    for r in 1:n
      (used[r] || iszero(work[r, p])) && continue
      col[r] = work[r, p] / d
    end
    push!(cols, col)
    push!(weights, d)
    push!(pivots, p)
    for j in 1:n
      used[j] && continue
      cj = col[j]
      iszero(cj) && continue
      dcj = d * conj(cj)
      work[j, j] -= cj * dcj
      for i in (j + 1):n
        used[i] && continue
        ci = col[i]
        if !iszero(ci)
          val = work[i, j] - ci * dcj
          work[i, j] = val
          work[j, i] = conj(val)
        end
      end
    end
    for k in 1:n
      work[p, k] = zero(T)
      work[k, p] = zero(T)
    end
  end
  return :psd, cols, weights, exact_zeros(T, 0)
end

function exact_ldl_or_witness(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  n = size(A, 1)
  n == 0 && return :psd, exact_zeros(T, 0, 0), R[], exact_zeros(T, 0)
  components = matrix_connected_components(A)
  if length(components) == 1
    status, cols, weights, w = exact_ldl_dense_or_witness!(copy(Matrix{T}(A)), R)
    if status !== :psd
      return status, exact_zeros(T, n, 0), R[], w
    end
    return :psd, exact_columns(T, n, cols), weights, exact_zeros(T, 0)
  end
  all_cols = Vector{T}[]
  all_weights = R[]
  for comp in components
    if length(comp) == 1
      idx = comp[1]
      v = A[idx, idx]
      iszero(imag(v)) || return :non_hermitian, exact_zeros(T, n, 0), R[], exact_zeros(T, 0)
      d = real(v)
      s = exact_sign(d)
      if s < 0
        w = exact_zeros(T, n)
        w[idx] = one(T)
        return :indefinite, exact_zeros(T, n, 0), R[], w
      elseif s > 0
        col = exact_zeros(T, n)
        col[idx] = one(T)
        push!(all_cols, col)
        push!(all_weights, d)
      end
    else
      sub = Matrix{T}(A[comp, comp])
      status, sub_cols, sub_weights, sub_w = exact_ldl_dense_or_witness!(sub, R)
      if status !== :psd
        w = status === :indefinite ? embed_subvector(sub_w, comp, n) : exact_zeros(T, n)
        return status, exact_zeros(T, n, 0), R[], w
      end
      for (col, wt) in zip(sub_cols, sub_weights)
        push!(all_cols, embed_subvector(col, comp, n))
        push!(all_weights, wt)
      end
    end
  end
  return :psd, exact_columns(T, n, all_cols), all_weights, exact_zeros(T, 0)
end

function exact_ldl_or_witness_safe(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  try
    return exact_ldl_or_witness(A, R)
  catch error
    is_sign_error(error) &&
      return :sign_error, exact_zeros(T, size(A, 1), 0), R[], exact_zeros(T, 0)
    rethrow()
  end
end

function exact_is_psd(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, _, _, _ = exact_ldl_or_witness(A, R)
  return status === :psd
end

function exact_is_psd_safe(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, _, _, _ = exact_ldl_or_witness_safe(A, R)
  return status === :psd
end

function exact_is_positive_definite(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, M, _, _ = exact_ldl_or_witness(A, R)
  return status === :psd && size(M, 2) == size(A, 1)
end

function exact_is_positive_definite_safe(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, M, _, _ = exact_ldl_or_witness_safe(A, R)
  return status === :psd && size(M, 2) == size(A, 1)
end

function exact_psd_factor(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, M, weights, _ = exact_ldl_or_witness(A, R)
  status === :psd ||
    throw(InfeasibleSpectrahedronError("matrix is not positive semidefinite"))
  return M, weights
end

function pack_hermitian_vector!(
  dest::AbstractVector{R}, M::AbstractMatrix{T}, offdiag_scale::R=one(R)
) where {T,R}
  m = size(M, 1)
  idx = 1
  for i in 1:m
    v = real(M[i, i])
    iszero(v) || (dest[idx] = v)
    idx += 1
  end
  for i in 1:m, j in (i + 1):m
    v = M[i, j]
    re, imv = real(v), imag(v)
    iszero(re) || (dest[idx] = offdiag_scale * re)
    iszero(imv) || (dest[idx + 1] = offdiag_scale * imv)
    idx += 2
  end
  return dest
end

function unpack_hermitian_vector(v::AbstractVector{R}, m::Int, ::Type{T}) where {T,R}
  M = exact_zeros(T, m, m)
  idx = 1
  for i in 1:m
    iszero(v[idx]) || (M[i, i] = T(v[idx]))
    idx += 1
  end
  for i in 1:m, j in (i + 1):m
    re, imv = v[idx], v[idx + 1]
    if !iszero(re) || !iszero(imv)
      M[i, j] = T(re, imv)
      M[j, i] = T(re, -imv)
    end
    idx += 2
  end
  return M
end

function lyapunov_basis_image!(
  M::Matrix{T}, L::AbstractMatrix{T}, p::Int, q::Int, s::T
) where {T}
  fill!(M, zero(T))
  for r in 1:size(L, 1)
    v = L[r, p] * s
    if !iszero(v)
      M[r, q] += v
      M[q, r] += conj(v)
    end
  end
  if p != q
    cs = conj(s)
    for r in 1:size(L, 1)
      v = L[r, q] * cs
      if !iszero(v)
        M[r, p] += v
        M[p, r] += conj(v)
      end
    end
  end
  return M
end

function exact_hermitian_lyapunov_dense(
  L::AbstractMatrix{T}, U::AbstractMatrix{T}, ::Type{R}
) where {T,R}
  k = size(L, 1)
  k == 0 && return exact_zeros(T, 0, 0)
  k == 1 && return reshape(T[U[1, 1] / (L[1, 1] + conj(L[1, 1]))], 1, 1)
  dim = k * k
  A_sys = exact_zeros(R, dim, dim)
  b_sys = pack_hermitian_vector!(exact_zeros(R, dim), U)
  M = exact_zeros(T, k, k)
  col = 1
  for p in 1:k
    pack_hermitian_vector!(view(A_sys, :, col), lyapunov_basis_image!(M, L, p, p, one(T)))
    col += 1
  end
  for p in 1:k, q in (p + 1):k
    pack_hermitian_vector!(view(A_sys, :, col), lyapunov_basis_image!(M, L, p, q, one(T)))
    pack_hermitian_vector!(
      view(A_sys, :, col + 1), lyapunov_basis_image!(M, L, p, q, T(zero(R), one(R)))
    )
    col += 2
  end
  return unpack_hermitian_vector(exact_solve(A_sys, b_sys), k, T)
end

function exact_hermitian_lyapunov(
  L::AbstractMatrix{T}, U::AbstractMatrix{T}, ::Type{R}
) where {T,R}
  k = size(L, 1)
  k == 0 && return exact_zeros(T, 0, 0)
  if all(j -> all(i -> i == j || iszero(L[i, j]), 1:k), 1:k)
    return T[U[i, j] / (L[i, i] + conj(L[j, j])) for i in 1:k, j in 1:k]
  end
  comps = matrix_connected_components(L)
  length(comps) == 1 && return exact_hermitian_lyapunov_dense(L, U, R)
  X = exact_zeros(T, k, k)
  for (ci, c1) in pairs(comps)
    L1 = Matrix{T}(L[c1, c1])
    X[c1, c1] = exact_hermitian_lyapunov_dense(L1, Matrix{T}(U[c1, c1]), R)
    for cj in (ci + 1):length(comps)
      c2 = comps[cj]
      m1, m2 = length(c1), length(c2)
      if m1 == 1 && m2 == 1
        i, j = c1[1], c2[1]
        val = U[i, j] / (L[i, i] + conj(L[j, j]))
        X[i, j] = val
        X[j, i] = conj(val)
        continue
      end
      L2d = Matrix(Matrix{T}(L[c2, c2])')
      S = exact_zeros(T, m1 * m2, m1 * m2)
      rhs = exact_zeros(T, m1 * m2)
      for j in 1:m2, i in 1:m1
        row = i + (j - 1) * m1
        rhs[row] = U[c1[i], c2[j]]
        for l in 1:m1
          iszero(L1[i, l]) || (S[row, l + (j - 1) * m1] += L1[i, l])
        end
        for l in 1:m2
          iszero(L2d[l, j]) || (S[row, i + (l - 1) * m1] += L2d[l, j])
        end
      end
      sol = exact_solve(S, rhs)
      for j in 1:m2, i in 1:m1
        val = sol[i + (j - 1) * m1]
        X[c1[i], c2[j]] = val
        X[c2[j], c1[i]] = conj(val)
      end
    end
  end
  return X
end

function exact_scale_cols(M::AbstractMatrix{T}, scales::AbstractVector) where {T}
  out = exact_zeros(T, size(M, 1), size(M, 2))
  for j in axes(M, 2)
    sj = T(scales[j])
    for i in axes(M, 1)
      v = M[i, j]
      iszero(v) || (out[i, j] = v * sj)
    end
  end
  return out
end
