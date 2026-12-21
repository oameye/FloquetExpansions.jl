struct FarkasCertificate{T}
  witness::Matrix{T}
  obstructed::Matrix{T}
  stage::Symbol
end

struct NativePositivityError{C} <: Exception
  message::String
  certificate::C
end

NativePositivityError(message::String) = NativePositivityError{Nothing}(message, nothing)

Base.showerror(io::IO, error::NativePositivityError) = print(io, error.message)

struct ParameterSignError{T} <: Exception
  value::T
end

struct ExactStaticSolution{T,R}
  coordinates::Vector{R}
  newborn::Matrix{T}
  newborn_weights::Vector{R}
  correction::Matrix{T}
  coefficient::Matrix{T}
  dark_residual::Matrix{T}
end

exact_zeros(::Type{S}, dims::Int...) where {S} = fill!(Array{S}(undef, dims...), zero(S))

function exact_columns(::Type{S}, height::Int, columns::AbstractVector) where {S}
  result = exact_zeros(S, height, length(columns))
  for (j, column) in pairs(columns)
    result[:, j] = column
  end
  return result
end

function exact_find_pivot(M::AbstractMatrix, from::Int, column::Int)
  for r in from:size(M, 1)
    iszero(M[r, column]) || return r
  end
  return 0
end

function exact_swap_rows!(M::AbstractMatrix, i::Int, j::Int)
  i == j && return M
  for c in axes(M, 2)
    M[i, c], M[j, c] = M[j, c], M[i, c]
  end
  return M
end

function exact_scale_row!(M::AbstractMatrix, row::Int, scale)
  for c in axes(M, 2)
    M[row, c] *= scale
  end
  return M
end

function exact_row_axpy!(M::AbstractMatrix, row::Int, factor, pivot::Int)
  for c in axes(M, 2)
    M[row, c] -= factor * M[pivot, c]
  end
  return M
end

function exact_mul(A::AbstractMatrix{S}, B::AbstractMatrix{S}) where {S}
  size(A, 2) == size(B, 1) || throw(DimensionMismatch("exact product dimension mismatch"))
  if (S <: Rational || S <: Complex{<:Rational}) && flint_should_mul(A, B)
    return flint_mul(A, B)
  end
  result = exact_zeros(S, size(A, 1), size(B, 2))
  for j in axes(B, 2), k in axes(A, 2)
    b = B[k, j]
    iszero(b) && continue
    for i in axes(A, 1)
      a = A[i, k]
      iszero(a) || (result[i, j] += a * b)
    end
  end
  return result
end

function exact_mul(A::AbstractMatrix{S}, x::AbstractVector{S}) where {S}
  size(A, 2) == length(x) || throw(DimensionMismatch("exact product dimension mismatch"))
  result = exact_zeros(S, size(A, 1))
  for k in axes(A, 2)
    b = x[k]
    iszero(b) && continue
    for i in axes(A, 1)
      a = A[i, k]
      iszero(a) || (result[i] += a * b)
    end
  end
  return result
end

function exact_mul(A::AbstractMatrix, B::AbstractMatrix, C::AbstractMatrix)
  m, k = size(A)
  p, q = size(C)
  if m * k * p + m * p * q <= k * p * q + m * k * q
    return exact_mul(exact_mul(A, B), C)
  end
  return exact_mul(A, exact_mul(B, C))
end

exact_mul(A, B, C, D, rest...) = exact_mul(exact_mul(A, B, C), D, rest...)

function flint_use_linear(m::Int, n::Int, ::Type{S}) where {S}
  (S <: Rational || S <: Complex{<:Rational}) || return false
  thresh = (S === Rational{BigInt} || S === Complex{Rational{BigInt}}) ? 2 : 4
  return max(m, n) >= thresh
end

function exact_solve(A::AbstractMatrix{S}, B::AbstractVecOrMat{S}) where {S}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("exact solve needs a square matrix"))
  if flint_use_linear(n, n, S)
    return flint_solve(A, B)
  end
  M = Matrix{S}(A)
  X = Array{S}(B)
  Xm = reshape(X, n, :)
  for column in 1:n
    pivot = exact_find_pivot(M, column, column)
    pivot == 0 && throw(ArgumentError("exact solve met a singular matrix"))
    exact_swap_rows!(M, column, pivot)
    exact_swap_rows!(Xm, column, pivot)
    scale = inv(M[column, column])
    exact_scale_row!(M, column, scale)
    exact_scale_row!(Xm, column, scale)
    for r in 1:n
      factor = M[r, column]
      (r == column || iszero(factor)) && continue
      exact_row_axpy!(M, r, factor, column)
      exact_row_axpy!(Xm, r, factor, column)
    end
  end
  return X
end

function exact_row_basis(A::AbstractMatrix{T}) where {T}
  if flint_use_linear(size(A, 1), size(A, 2), T)
    return flint_row_basis(A)
  end
  basis = Vector{T}[]
  pivots = Int[]
  selected = Int[]
  for r in axes(A, 1)
    v = T[A[r, c] for c in axes(A, 2)]
    for (b, p) in zip(basis, pivots)
      iszero(v[p]) && continue
      factor = v[p] / b[p]
      for c in eachindex(v)
        v[c] -= factor * b[c]
      end
    end
    p = findfirst(!iszero, v)
    isnothing(p) && continue
    push!(basis, v)
    push!(pivots, p)
    push!(selected, r)
  end
  return selected
end

function exact_rref_solve(A::Matrix{R}, b::Vector{R}) where {R}
  if flint_use_linear(size(A, 1), size(A, 2), R)
    return flint_rref_solve(A, b)
  end
  total_rows, columns = size(A)
  nonzero = Int[
    r for r in 1:total_rows if !iszero(b[r]) || any(!iszero(A[r, c]) for c in 1:columns)
  ]
  rows = length(nonzero)
  if rows == 0
    return exact_zeros(R, columns), Matrix{R}(LinearAlgebra.I, columns, columns)
  end
  M = exact_zeros(R, rows, columns + 1)
  for (i, r) in pairs(nonzero)
    for c in 1:columns
      M[i, c] = A[r, c]
    end
    M[i, columns + 1] = b[r]
  end
  pivots = Int[]
  row = 1
  for column in 1:columns
    row > rows && break
    pivot = exact_find_pivot(M, row, column)
    pivot == 0 && continue
    exact_swap_rows!(M, row, pivot)
    exact_scale_row!(M, row, inv(M[row, column]))
    for r in 1:rows
      factor = M[r, column]
      (r == row || iszero(factor)) && continue
      exact_row_axpy!(M, r, factor, row)
    end
    push!(pivots, column)
    row += 1
  end
  for r in row:rows
    iszero(M[r, columns + 1]) || return nothing
  end
  x = exact_zeros(R, columns)
  for (r, column) in pairs(pivots)
    x[column] = M[r, columns + 1]
  end
  free = setdiff(1:columns, pivots)
  Z = exact_zeros(R, columns, length(free))
  for (j, f) in pairs(free)
    Z[f, j] = one(R)
    for (r, column) in pairs(pivots)
      Z[column, j] = -M[r, f]
    end
  end
  return x, Z
end

exact_weighted_transpose(::LinearAlgebra.UniformScaling, Ar) = Matrix(transpose(Ar))

function exact_weighted_transpose(metric::AbstractMatrix, Ar)
  exact_isidentity(metric) && return Matrix(transpose(Ar))
  return exact_solve(metric, Matrix(transpose(Ar)))
end

function exact_min_norm_solve(A::AbstractMatrix{R}, b::AbstractVector{R}, metric) where {R}
  rows = exact_row_basis(A)
  isempty(rows) && return exact_zeros(R, size(A, 2))
  Ar = A[rows, :]
  weighted = exact_weighted_transpose(metric, Ar)
  solution = exact_mul(weighted, exact_solve(exact_mul(Ar, weighted), b[rows]))
  exact_mul(A, solution) == b || throw(ArgumentError("exact linear system is inconsistent"))
  return solution
end

struct ExactDarkMap{T}
  B::Matrix{T}
  C::Matrix{T}
  H::Matrix{T}
end

function exact_dark_map(B::AbstractMatrix{T}, G::AbstractMatrix{T}) where {T}
  size(B, 2) == 0 && return ExactDarkMap{T}(
    Matrix{T}(B), exact_zeros(T, 0, size(G, 1)), exact_zeros(T, 0, 0)
  )
  Bd = Matrix(B')
  BdG = exact_isidentity(G) ? Bd : exact_mul(Bd, G)
  H = exact_mul(BdG, B)
  return ExactDarkMap{T}(Matrix{T}(B), exact_solve(H, BdG), H)
end

function dark_sandwich(map::ExactDarkMap{T}, X::AbstractMatrix{T}) where {T}
  iszero(X) && return exact_zeros(T, size(X)...)
  size(map.C, 1) == 0 && return Matrix(X)
  Y = X - exact_mul(map.B, exact_mul(map.C, X))
  return Y - exact_mul(Y, Matrix(map.C'), Matrix(map.B'))
end

function exact_isidentity(G::AbstractMatrix)
  size(G, 1) == size(G, 2) || return false
  return all(
    G[i, j] == (i == j ? one(eltype(G)) : zero(eltype(G))) for
    j in axes(G, 2), i in axes(G, 1)
  )
end

function exact_nonzeros(X::AbstractMatrix)
  return [(a, b, X[a, b]) for b in axes(X, 2) for a in axes(X, 1) if !iszero(X[a, b])]
end

function exact_trace_product(entries, Y::AbstractMatrix{T}) where {T}
  value = zero(T)
  for (a, b, x) in entries
    y = Y[b, a]
    iszero(y) || (value += x * y)
  end
  return real(value)
end

function exact_rank_one_downdate!(
  work::AbstractMatrix{T}, column::AbstractVector{T}, weight
) where {T}
  for j in axes(work, 2)
    scaled = weight * conj(column[j])
    iszero(scaled) && continue
    for i in axes(work, 1)
      work[i, j] -= column[i] * scaled
    end
  end
  return work
end

function exact_is_hermitian(work::AbstractMatrix)
  n = size(work, 1)
  size(work, 2) == n || return false
  for j in 1:n
    iszero(imag(work[j, j])) || return false
    for i in 1:(j - 1)
      work[i, j] == conj(work[j, i]) || return false
    end
  end
  return true
end

function exact_ldl_connected_components(work::Matrix{T}) where {T}
  n = size(work, 1)
  visited = falses(n)
  comps = Vector{Vector{Int}}()
  queue = Int[]
  for start in 1:n
    visited[start] && continue
    has_nz = !iszero(work[start, start])
    if !has_nz
      for j in 1:n
        if !iszero(work[start, j])
          has_nz = true
          break
        end
      end
    end
    has_nz || (visited[start]=true; continue)
    comp = Int[start]
    visited[start] = true
    empty!(queue)
    push!(queue, start)
    head = 1
    while head <= length(queue)
      u = queue[head]
      head += 1
      for v in 1:n
        visited[v] && continue
        if !iszero(work[u, v])
          visited[v] = true
          push!(comp, v)
          push!(queue, v)
        end
      end
    end
    push!(comps, comp)
  end
  return comps
end

function exact_ldl_dense!(
  columns::Vector{Vector{T}}, weights::Vector{R}, work::Matrix{T}
) where {T,R}
  n = size(work, 1)
  for _ in 1:n
    pivot = 0
    for i in 1:n
      d = real(work[i, i])
      d < 0 && return false
      pivot == 0 && d > 0 && (pivot = i)
    end
    pivot == 0 && return iszero(work)
    weight = R(real(work[pivot, pivot]))
    column = T[work[i, pivot] / weight for i in 1:n]
    push!(columns, column)
    push!(weights, weight)
    exact_rank_one_downdate!(work, column, weight)
  end
  return true
end

function exact_ldl!(
  columns::Vector{Vector{T}}, weights::Vector{R}, work::Matrix{T}
) where {T,R}
  exact_is_hermitian(work) || return false
  n = size(work, 1)
  if n < 4
    return exact_ldl_dense!(columns, weights, work)
  end
  comps = exact_ldl_connected_components(work)
  isempty(comps) && return true
  if length(comps) == 1 && length(comps[1]) == n
    return exact_ldl_dense!(columns, weights, work)
  end
  for comp in comps
    sub = Matrix{T}(work[comp, comp])
    sub_cols = Vector{T}[]
    sub_weights = R[]
    exact_ldl_dense!(sub_cols, sub_weights, sub) || return false
    for (col, w) in zip(sub_cols, sub_weights)
      full = exact_zeros(T, n)
      for (idx, pos) in pairs(comp)
        full[pos] = col[idx]
      end
      push!(columns, full)
      push!(weights, w)
    end
  end
  return true
end

function exact_psd_factor(P::AbstractMatrix{T}, ::Type{R}) where {T,R}
  columns = Vector{T}[]
  weights = R[]
  exact_ldl!(columns, weights, Matrix{T}(P)) || throw(
    NativePositivityError(
      "the exact canonical dark residual is not Hermitian positive semidefinite"
    ),
  )
  return exact_columns(T, size(P, 1), columns), weights
end

function exact_is_diagonal(H::AbstractMatrix)
  n = size(H, 1)
  for j in 1:n, i in 1:n
    (i == j || iszero(H[i, j])) || return false
  end
  return true
end

function exact_hermitian_lyapunov(H::Matrix{T}, rhs::Matrix{T}, ::Type{R}) where {T,R}
  k = size(H, 1)
  if exact_is_diagonal(H)
    K = exact_zeros(T, k, k)
    for b in 1:k, a in 1:k
      v = rhs[a, b]
      iszero(v) || (K[a, b] = v / (H[a, a] + H[b, b]))
    end
    return K
  end
  nvars = k * k
  basis = Matrix{T}[]
  for a in 1:k
    E = exact_zeros(T, k, k)
    E[a, a] = one(T)
    push!(basis, E)
  end
  for b in 1:k, a in 1:(b - 1)
    Er = exact_zeros(T, k, k)
    Er[a, b] = one(T)
    Er[b, a] = one(T)
    Ei = exact_zeros(T, k, k)
    Ei[a, b] = im
    Ei[b, a] = -im
    push!(basis, Er, Ei)
  end
  A_sys = exact_zeros(R, nvars, nvars)
  b_sys = exact_zeros(R, nvars)
  row = 0
  for a in 1:k
    row += 1
    b_sys[row] = real(rhs[a, a])
  end
  for b in 1:k, a in 1:(b - 1)
    row += 1
    b_sys[row] = real(rhs[a, b])
    row += 1
    b_sys[row] = imag(rhs[a, b])
  end
  for (col, E) in pairs(basis)
    HE = exact_mul(H, E)
    L = HE + Matrix(HE')
    r = 0
    for a in 1:k
      r += 1
      A_sys[r, col] = real(L[a, a])
    end
    for b in 1:k, a in 1:(b - 1)
      r += 1
      A_sys[r, col] = real(L[a, b])
      r += 1
      A_sys[r, col] = imag(L[a, b])
    end
  end
  coords = exact_solve(A_sys, b_sys)
  K = exact_zeros(T, k, k)
  for (c, E) in zip(coords, basis)
    iszero(c) && continue
    for j in 1:k, i in 1:k
      v = E[i, j]
      iszero(v) || (K[i, j] += c * v)
    end
  end
  return K
end

function exact_tangent_lift(
  dark::ExactDarkMap{T}, weights::AbstractVector{R}, target::AbstractMatrix{T}
) where {T,R}
  B = dark.B
  C = dark.C
  H = dark.H
  n, k = size(B)
  k == 0 && return exact_zeros(T, n, 0)
  Ct = Matrix(C')
  Winv = Matrix{T}(LinearAlgebra.Diagonal(inv.(weights)))
  dark_part = exact_mul(target - exact_mul(B, exact_mul(C, target)), Ct, Winv)
  M = exact_mul(C, target, Ct)
  HM = exact_mul(H, M)
  half = one(R) / 2
  rhs = T(zero(R), half) * (HM - exact_mul(M, H))
  K = exact_hermitian_lyapunov(H, rhs, R)
  A = exact_zeros(T, k, k)
  for b in 1:k
    invw = inv(weights[b])
    for a in 1:k
      A[a, b] = (T(half, zero(R)) * M[a, b] + T(zero(R), one(R)) * K[a, b]) * invw
    end
  end
  return exact_mul(B, A) + dark_part
end

function exact_tangent_lift(
  B::AbstractMatrix{T},
  weights::AbstractVector{R},
  target::AbstractMatrix{T},
  G::AbstractMatrix{T},
) where {T,R}
  return exact_tangent_lift(exact_dark_map(B, G), weights, target)
end

function exact_complex_coordinates(X::AbstractMatrix, ::Type{R}) where {R}
  return vcat(R[real(x) for x in vec(X)], R[imag(x) for x in vec(X)])
end

function exact_combination(J::Vector{Matrix{T}}, x::AbstractVector, n::Int) where {T}
  result = exact_zeros(T, n, n)
  for (k, xk) in pairs(x)
    iszero(xk) && continue
    Jk = J[k]
    for j in 1:n, i in 1:n
      v = Jk[i, j]
      iszero(v) || (result[i, j] += xk * v)
    end
  end
  return result
end

function exact_column_product(F::AbstractMatrix{T}, columns, N::AbstractMatrix) where {T}
  result = exact_zeros(T, size(F, 1), size(N, 2))
  for (j, column) in pairs(columns), a in axes(F, 1)
    f = F[a, column]
    iszero(f) && continue
    for l in axes(N, 2)
      v = N[j, l]
      iszero(v) || (result[a, l] += f * v)
    end
  end
  return result
end

function exact_fixed_block(free, n::Int)
  fixed = Int[i for i in 1:n if all(iszero(F[i, i]) for F in free)]
  m = length(fixed)
  m <= 1 && return fixed
  adj = [Int[] for _ in 1:m]
  deg = zeros(Int, m)
  for a in 1:m, b in (a + 1):m
    ia, ib = fixed[a], fixed[b]
    coupled = false
    for F in free
      if !iszero(F[ia, ib]) || !iszero(F[ib, ia])
        coupled = true
        break
      end
    end
    if coupled
      push!(adj[a], b)
      push!(adj[b], a)
      deg[a] += 1
      deg[b] += 1
    end
  end
  alive = trues(m)
  while true
    worst = 0
    best_deg = 0
    for a in 1:m
      if alive[a] && deg[a] > best_deg
        best_deg = deg[a]
        worst = a
      end
    end
    worst == 0 && break
    alive[worst] = false
    for nb in adj[worst]
      alive[nb] && (deg[nb] -= 1)
    end
  end
  return Int[fixed[a] for a in 1:m if alive[a]]
end

function exact_free_directions(J::Vector{Matrix{T}}, Z::Matrix, n::Int) where {T}
  exact_isidentity(Z) && return J
  free = Matrix{T}[]
  for j in axes(Z, 2)
    push!(free, exact_combination(J, view(Z, :, j), n))
  end
  return free
end

function exact_coordinate_columns(
  matrices::Vector{Matrix{T}}, fixed::Vector{Int}, N::Matrix{T}, ::Type{R}, height::Int
) where {T,R}
  result = exact_zeros(R, height, length(matrices))
  for (j, F) in pairs(matrices)
    result[:, j] = exact_complex_coordinates(exact_column_product(F, fixed, N), R)
  end
  return result
end

function exact_negative_pivot_witness(block::Matrix{T}, ::Type{R}) where {T,R}
  m = size(block, 1)
  work = Matrix{T}(block)
  exact_is_hermitian(work) || return nothing
  cols = Vector{T}[]
  pivots = Int[]
  for _ in 1:m
    pivot = 0
    neg_idx = 0
    for i in 1:m
      d = real(work[i, i])
      if d < 0
        neg_idx = i
        break
      end
      pivot == 0 && d > 0 && (pivot = i)
    end
    if neg_idx != 0
      w = exact_zeros(T, m)
      w[neg_idx] = one(T)
      for k in length(cols):-1:1
        c = cols[k]
        p_idx = pivots[k]
        dot_val = zero(T)
        for i in 1:m
          (i == p_idx || iszero(w[i]) || iszero(c[i])) && continue
          dot_val += conj(c[i]) * w[i]
        end
        w[p_idx] = -dot_val
      end
      return w
    end
    pivot == 0 && return nothing
    weight = R(real(work[pivot, pivot]))
    column = T[work[i, pivot] / weight for i in 1:m]
    push!(cols, column)
    push!(pivots, pivot)
    exact_rank_one_downdate!(work, column, weight)
  end
  return nothing
end

function exact_rank1_farkas(v::Vector{T}, stage::Symbol) where {T}
  n = length(v)
  W = exact_zeros(T, n, n)
  for j in 1:n
    vj = conj(v[j])
    iszero(vj) && continue
    for i in 1:n
      iszero(v[i]) || (W[i, j] = v[i] * vj)
    end
  end
  obs = exact_zeros(T, n, 1)
  obs[:, 1] = v
  return FarkasCertificate{T}(W, obs, stage)
end

function exact_common_kernel_subspace(
  current::Matrix{T}, free::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  n = size(current, 1)
  isempty(free) && return exact_zeros(T, n, 0)
  supp = exact_support_indices(current, free)
  length(supp) <= 1 && return exact_zeros(T, n, 0)
  m = length(supp)
  stacked = exact_zeros(T, length(free) * m, m)
  for (k, Fk) in pairs(free)
    r0 = (k - 1) * m
    for b in 1:m, a in 1:m
      v = Fk[supp[a], supp[b]]
      iszero(v) || (stacked[r0 + a, b] = v)
    end
  end
  null_k = exact_nullspace(stacked)
  isempty(null_k) && return exact_zeros(T, n, 0)
  K_sub = exact_columns(T, m, null_k)
  P_sub = Matrix{T}(current[supp, supp])
  B_K = exact_mul(Matrix(K_sub'), exact_mul(P_sub, K_sub))
  if !exact_is_psd(B_K, R)
    w = exact_negative_pivot_witness(B_K, R)
    if !isnothing(w)
      v_sub = exact_mul(K_sub, w)
      v_full = exact_zeros(T, n)
      for (idx, pos) in pairs(supp)
        v_full[pos] = v_sub[idx]
      end
      throw(
        NativePositivityError(
          "no PSD lift exists in this static gauge family",
          exact_rank1_farkas(v_full, :common_kernel),
        ),
      )
    end
    throw(NativePositivityError("no PSD lift exists in this static gauge family"))
  end
  nk = exact_nullspace(B_K)
  isempty(nk) && return exact_zeros(T, n, 0)
  U_sub = exact_mul(K_sub, exact_columns(T, size(K_sub, 2), nk))
  U_full = exact_zeros(T, n, size(U_sub, 2))
  for j in axes(U_sub, 2), (idx, pos) in pairs(supp)
    U_full[pos, j] = U_sub[idx, j]
  end
  return U_full
end

function exact_facial_kernel(current::Matrix{T}, fixed::Vector{Int}, ::Type{R}) where {T,R}
  isempty(fixed) && return exact_zeros(T, 0, 0)
  block = current[fixed, fixed]
  if !exact_is_psd(block, R)
    w = exact_negative_pivot_witness(block, R)
    if !isnothing(w)
      v_full = exact_zeros(T, size(current, 1))
      for (idx, pos) in pairs(fixed)
        v_full[pos] = w[idx]
      end
      throw(
        NativePositivityError(
          "no PSD lift exists in this static gauge family",
          exact_rank1_farkas(v_full, :fixed_block),
        ),
      )
    end
    throw(NativePositivityError("no PSD lift exists in this static gauge family"))
  end
  return exact_columns(T, length(fixed), exact_nullspace(block))
end

function exact_definitely_positive(x)
  try
    return x > 0
  catch error
    error isa ParameterSignError || rethrow()
    return false
  end
end

function exact_definitely_nonnegative(x)
  iszero(x) && return true
  return exact_definitely_positive(x)
end

function exact_definitely_negative(x)
  return exact_definitely_positive(-x)
end

function exact_zero_singletons(
  current::Matrix{T}, free::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  n = size(current, 1)
  zeros_idx = Int[]
  for i in 1:n
    all(iszero(F[i, i]) for F in free) || continue
    if iszero(current[i, i])
      push!(zeros_idx, i)
    else
      if !exact_is_psd(current[i:i, i:i], R)
        e_i = exact_zeros(T, n)
        e_i[i] = one(T)
        throw(
          NativePositivityError(
            "no PSD lift exists in this static gauge family",
            exact_rank1_farkas(e_i, :zero_singleton),
          ),
        )
      end
    end
  end
  return zeros_idx
end

function exact_facial_constraints(
  P0::Matrix{T}, J::Vector{Matrix{T}}, x0::Vector{R}, Z::Matrix{R}, ::Type{R}
) where {T,R}
  n = size(P0, 1)
  free = exact_free_directions(J, Z, n)
  current = P0 + exact_combination(J, x0, n)
  while true
    singletons = exact_zero_singletons(current, free, R)
    if !isempty(singletons)
      fixed = singletons
      N = Matrix{T}(LinearAlgebra.I, length(fixed), length(fixed))
    else
      fixed = exact_fixed_block(free, n)
      N = exact_facial_kernel(current, fixed, R)
    end
    if size(N, 2) == 0
      U = exact_common_kernel_subspace(current, free, R)
      size(U, 2) == 0 && break
      height = 2 * n * size(U, 2)
      rows = exact_zeros(R, height, length(free))
      for (j, Fk) in pairs(free)
        rows[:, j] = exact_complex_coordinates(exact_mul(Fk, U), R)
      end
      rhs = -exact_complex_coordinates(exact_mul(current, U), R)
      solved = exact_rref_solve(rows, rhs)
      isnothing(solved) &&
        throw(NativePositivityError("no PSD lift exists in this static gauge family"))
      y, reduced = solved
      x0 += exact_mul(Z, y)
      current += exact_combination(free, y, n)
      size(reduced, 2) == size(Z, 2) && break
      Z = exact_mul(Z, reduced)
      free = exact_free_directions(free, reduced, n)
      continue
    end
    height = 2 * n * size(N, 2)
    rows = exact_coordinate_columns(free, fixed, N, R, height)
    rhs = -exact_complex_coordinates(exact_mul(current[:, fixed], N), R)
    solved = exact_rref_solve(rows, rhs)
    isnothing(solved) &&
      throw(NativePositivityError("no PSD lift exists in this static gauge family"))
    y, reduced = solved
    x0 += exact_mul(Z, y)
    current += exact_combination(free, y, n)
    size(reduced, 2) == size(Z, 2) && break
    Z = exact_mul(Z, reduced)
    free = exact_free_directions(free, reduced, n)
  end
  return x0, Z
end

function exact_row_cancellation(
  P0::Matrix{T}, J::Vector{Matrix{T}}, x0::Vector{R}, Z::Matrix{R}, ::Type{R}
) where {T,R}
  n = size(P0, 1)
  free = exact_free_directions(J, Z, n)
  current = P0 + exact_combination(J, x0, n)
  for i in 1:n
    size(Z, 2) == 0 && break
    rows = exact_columns(
      R, 2 * n, [exact_complex_coordinates(Fk[:, i:i], R) for Fk in free]
    )
    rhs = -exact_complex_coordinates(current[:, i:i], R)
    iszero(rows) && iszero(rhs) && continue
    solved = exact_rref_solve(rows, rhs)
    isnothing(solved) && continue
    y, reduced = solved
    x0 += exact_mul(Z, y)
    current += exact_combination(free, y, n)
    Z = exact_mul(Z, reduced)
    free = exact_free_directions(free, reduced, n)
  end
  return exact_facial_constraints(P0, J, x0, Z, R)
end

function exact_affine_section(
  P0::Matrix{T},
  J::Vector{Matrix{T}},
  x0::Vector{R},
  Z::Matrix{R},
  metric::Matrix{T},
  gauge_metric::Matrix{R},
  ::Type{R},
) where {T,R}
  size(Z, 2) == 0 && return x0
  n = size(P0, 1)
  Pbase = P0 + exact_combination(J, x0, n)
  free = exact_free_directions(J, Z, n)
  active_cols = Int[k for k in eachindex(free) if !iszero(free[k])]
  kernel_cols = Int[k for k in eachindex(free) if iszero(free[k])]
  if isempty(active_cols)
    x1 = x0
    V = Z
  else
    Za = Z[:, active_cols]
    A, b = exact_normal_equations(Pbase, free[active_cols], metric, R)
    solved = exact_rref_solve(A, b)
    isnothing(solved) && throw(ArgumentError("exact normal equations are inconsistent"))
    u0, W = solved
    x1 = x0 + exact_mul(Za, u0)
    Va = exact_mul(Za, W)
    V = isempty(kernel_cols) ? Va : hcat(Va, Z[:, kernel_cols])
  end
  size(V, 2) == 0 && return x1
  GV = exact_isidentity(gauge_metric) ? V : exact_mul(gauge_metric, V)
  v =
    -exact_solve(exact_mul(Matrix(transpose(V)), GV), exact_mul(Matrix(transpose(GV)), x1))
  return x1 + exact_mul(V, v)
end

function exact_is_psd(P::AbstractMatrix{T}, ::Type{R}) where {T,R}
  return exact_ldl!(Vector{T}[], R[], Matrix{T}(P))
end

function exact_try_psd(P::AbstractMatrix{T}, ::Type{R}) where {T,R}
  try
    return exact_is_psd(P, R), nothing
  catch error
    error isa ParameterSignError || rethrow()
    return false, error
  end
end

function exact_normal_equations(
  P0::Matrix{T}, J::Vector{Matrix{T}}, metric::Matrix{T}, ::Type{R}
) where {T,R}
  identity_metric = exact_isidentity(metric)
  GJ = identity_metric ? J : [exact_mul(metric, X) for X in J]
  GP = identity_metric ? P0 : exact_mul(metric, P0)
  entries = [exact_nonzeros(X) for X in GJ]
  p = length(J)
  normal_matrix = exact_zeros(R, p, p)
  for i in 1:p, j in i:p
    value = exact_trace_product(entries[i], GJ[j])
    normal_matrix[i, j] = value
    normal_matrix[j, i] = value
  end
  normal_rhs = R[-exact_trace_product(entries[i], GP) for i in 1:p]
  return normal_matrix, normal_rhs
end

function exact_support_indices(P::Matrix{T}, F::Vector{Matrix{T}}) where {T}
  n = size(P, 1)
  return Int[
    i for i in 1:n if
    any(!iszero(P[i, j]) for j in 1:n) || any(!iszero(Fk[i, j]) for Fk in F for j in 1:n)
  ]
end

function exact_is_positive_definite(D::Matrix{T}, ::Type{R}) where {T,R}
  columns = Vector{T}[]
  weights = R[]
  try
    return exact_ldl!(columns, weights, Matrix{T}(D)) && length(weights) == size(D, 1)
  catch error
    error isa ParameterSignError || rethrow()
    return false
  end
end

function exact_shrink_lift(
  Pb::Matrix{T}, D::Matrix{T}, hi::R, ::Type{R}
) where {T,R<:Rational}
  lo = hi == one(R) ? zero(R) : hi / 2
  for _ in 1:8
    mid = (lo + hi) / 2
    if exact_is_psd(Pb + mid * D, R)
      hi = mid
    else
      lo = mid
    end
  end
  return hi
end

exact_shrink_lift(::Matrix, ::Matrix, hi::R, ::Type{R}) where {R} = hi

exact_scalar_majorant(x::Rational) = abs(x)
exact_scalar_majorant(x) = iszero(x) ? zero(x) : one(x)

function exact_complex_majorant(z::Complex{R}) where {R}
  return exact_scalar_majorant(real(z)) + exact_scalar_majorant(imag(z))
end

function exact_gershgorin_target(Pb::Matrix{T}, ::Type{R}) where {T,R}
  m = size(Pb, 1)
  target = exact_zeros(T, m, m)
  for i in 1:m
    radius = zero(R)
    for j in 1:m
      iszero(Pb[i, j]) && continue
      radius += exact_complex_majorant(Pb[i, j])
    end
    target[i, i] = T(iszero(radius) ? one(R) : radius)
  end
  return target
end

function exact_try_diagonal_1d(Pb::Matrix{T}, F1::Matrix{T}, ::Type{R}) where {T,R}
  m = size(Pb, 1)
  has_lo = false
  has_hi = false
  lo = zero(R)
  hi = zero(R)
  for i in 1:m
    b = real(F1[i, i])
    iszero(b) && continue
    bound = -real(Pb[i, i]) / b
    if exact_definitely_positive(b)
      if !has_lo || exact_definitely_positive(bound - lo)
        lo = bound
        has_lo = true
      end
    elseif exact_definitely_negative(b)
      if !has_hi || exact_definitely_positive(hi - bound)
        hi = bound
        has_hi = true
      end
    end
  end
  if has_lo && has_hi
    for u in ((lo + hi) / 2, lo, hi)
      ok, _ = exact_try_psd(Pb + u * F1, R)
      ok && return R[u]
    end
  elseif has_lo
    for u in (lo, lo + one(R))
      ok, _ = exact_try_psd(Pb + u * F1, R)
      ok && return R[u]
    end
  elseif has_hi
    for u in (hi, hi - one(R))
      ok, _ = exact_try_psd(Pb + u * F1, R)
      ok && return R[u]
    end
  end
  return nothing
end

function exact_closed_gershgorin_scale(Pb::Matrix{T}, D::Matrix{T}, ::Type{R}) where {T,R}
  m = size(Pb, 1)
  total = zero(R)
  for i in 1:m
    off = zero(R)
    for j in 1:m
      i == j && continue
      iszero(D[i, j]) && continue
      off += exact_complex_majorant(D[i, j])
    end
    margin = real(D[i, i]) - off
    exact_definitely_positive(margin) || return nothing
    radius = zero(R)
    for j in 1:m
      iszero(Pb[i, j]) && continue
      radius += exact_complex_majorant(Pb[i, j])
    end
    ratio = radius / margin
    if R <: Rational
      ratio > total && (total = ratio)
    else
      total += ratio
    end
  end
  return iszero(total) ? one(R) : total
end

function exact_lift_along_direction(
  Pb::Matrix{T}, D::Matrix{T}, w::Vector{R}, ::Type{R}
) where {T,R}
  exact_is_positive_definite(D, R) || return nothing
  t_closed = exact_closed_gershgorin_scale(Pb, D, R)
  if !isnothing(t_closed)
    ok, _ = exact_try_psd(Pb + t_closed * D, R)
    if ok
      t = exact_shrink_lift(Pb, D, t_closed, R)
      return R[t * wk for wk in w]
    end
  end
  t = one(R)
  for _ in 1:60
    ok, _ = exact_try_psd(Pb + t * D, R)
    if ok
      t = exact_shrink_lift(Pb, D, t, R)
      return R[t * wk for wk in w]
    end
    t = t + t
  end
  return nothing
end

function exact_algebraic_psd_lift(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  m = size(Pb, 1)
  d = length(Fa)
  if d == 1
    found = exact_try_diagonal_1d(Pb, Fa[1], R)
    isnothing(found) || return found
  end
  for k in 1:d
    for sgn in (one(R), -one(R))
      w = exact_zeros(R, d)
      w[k] = sgn
      D = sgn == one(R) ? Fa[k] : -Fa[k]
      lifted = exact_lift_along_direction(Pb, D, w, R)
      isnothing(lifted) || return lifted
    end
  end
  Im = Matrix{T}(LinearAlgebra.I, m, m)
  target = exact_gershgorin_target(Pb, R)
  for rhs_target in (target, Im)
    A, b = exact_normal_equations(-rhs_target, Fa, Im, R)
    solved = exact_rref_solve(A, b)
    isnothing(solved) && continue
    w, _ = solved
    D = exact_combination(Fa, w, m)
    lifted = exact_lift_along_direction(Pb, D, w, R)
    isnothing(lifted) || return lifted
  end
  return nothing
end

function exact_numeric_psd_search(
  ::Matrix{T},
  ::Vector{Matrix{T}},
  ::Matrix{T},
  ::Vector{Float64},
  ::Matrix{Float64},
  ::Matrix{Float64},
  ::Vector{Int},
  ::Int,
  ::Type{R},
) where {T,R}
  return nothing, nothing
end

function float_hermitian(M::Matrix{T}) where {T}
  m = size(M, 1)
  H = Matrix{ComplexF64}(undef, m, m)
  for j in 1:m, i in 1:m
    H[i, j] = ComplexF64(Float64(real(M[i, j])), Float64(imag(M[i, j])))
  end
  return (H + Matrix(H')) / 2
end

function float_hermitian_vec(M::Matrix{ComplexF64})
  m = size(M, 1)
  v = Vector{Float64}(undef, m * m)
  idx = 0
  s2 = sqrt(2.0)
  for i in 1:m
    idx += 1
    v[idx] = real(M[i, i])
  end
  for j in 1:m, i in 1:(j - 1)
    idx += 1
    v[idx] = s2 * real(M[i, j])
    idx += 1
    v[idx] = s2 * imag(M[i, j])
  end
  return v
end

function float_unvec_hermitian(v::Vector{Float64}, m::Int)
  M = zeros(ComplexF64, m, m)
  idx = 0
  inv_s2 = inv(sqrt(2.0))
  for i in 1:m
    idx += 1
    M[i, i] = ComplexF64(v[idx], 0.0)
  end
  for j in 1:m, i in 1:(j - 1)
    idx += 1
    re = v[idx] * inv_s2
    idx += 1
    imv = v[idx] * inv_s2
    M[i, j] = ComplexF64(re, imv)
    M[j, i] = ComplexF64(re, -imv)
  end
  return M
end

function float_normalized_basis(Ff::Vector{Matrix{ComplexF64}})
  isempty(Ff) && return Int[], Float64[], Matrix{Float64}(undef, 0, 0)
  m = size(Ff[1], 1)
  nz = Int[]
  norms = Float64[]
  for (k, Fk) in pairs(Ff)
    nrm = LinearAlgebra.norm(Fk)
    if nrm > 0.0
      push!(nz, k)
      push!(norms, nrm)
    end
  end
  isempty(nz) && return Int[], Float64[], Matrix{Float64}(undef, m * m, 0)
  cols = Matrix{Float64}(undef, m * m, length(nz))
  for (j, idx) in pairs(nz)
    cols[:, j] = float_hermitian_vec(Ff[idx]) ./ norms[j]
  end
  F = LinearAlgebra.qr(cols, LinearAlgebra.ColumnNorm())
  r = size(F.R, 1)
  scale = r > 0 ? abs(F.R[1, 1]) : 0.0
  scale == 0.0 && return Int[], Float64[], Matrix{Float64}(undef, m * m, 0)
  rank = 0
  for i in 1:min(r, length(nz))
    abs(F.R[i, i]) > 1.0e-10 * scale || break
    rank = i
  end
  sel = sort!(F.p[1:rank])
  basis = nz[sel]
  basis_norms = norms[sel]
  Q = Matrix(LinearAlgebra.qr(cols[:, sel]).Q)
  return basis, basis_norms, Q
end

function float_trace_product(A::Matrix{ComplexF64}, B::Matrix{ComplexF64})
  acc = 0.0
  m = size(A, 1)
  for j in 1:m, i in 1:m
    acc += real(A[i, j] * B[j, i])
  end
  return acc
end

function has_farkas_certificate(
  Y::Matrix{ComplexF64}, Q::Matrix{Float64}, Pf::Matrix{ComplexF64}
)
  m = size(Pf, 1)
  yv = float_hermitian_vec(Y)
  y_perp = size(Q, 2) == 0 ? yv : yv - Q * (Q' * yv)
  Yp = float_unvec_hermitian(y_perp, m)
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(Yp))
  ev.values[1] > -1.0e-10 || return false
  ev.values[end] > 1.0e-10 || return false
  return float_trace_product(Yp, Pf) < -1.0e-10
end

function extract_farkas_obstructed(
  Y::Matrix{ComplexF64},
  Q::Matrix{Float64},
  V_embed::Matrix{T},
  support::Vector{Int},
  n::Int,
  ::Type{T},
  ::Type{R},
) where {T,R<:Rational}
  m_cur = size(Y, 1)
  yv = float_hermitian_vec(Y)
  y_perp = size(Q, 2) == 0 ? yv : yv - Q * (Q' * yv)
  Yp = float_unvec_hermitian(y_perp, m_cur)
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(Yp))
  top = ev.values[end]
  top <= 1.0e-10 && return nothing
  pos_idx = Int[i for i in eachindex(ev.values) if ev.values[i] > 1.0e-4 * top]
  isempty(pos_idx) && return nothing
  U_rref = Matrix(transpose(float_rref_rows(Matrix(transpose(ev.vectors[:, pos_idx])))))
  U_rat = rationalize_complex_matrix(U_rref, 1.0e-4, T, R)
  isnothing(U_rat) && return nothing
  U_sub = exact_mul(V_embed, U_rat)
  k = size(U_sub, 2)
  obs = exact_zeros(T, n, k)
  for col in 1:k, (idx, pos) in pairs(support)
    obs[pos, col] = U_sub[idx, col]
  end
  W = exact_mul(obs, Matrix(obs'))
  return FarkasCertificate{T}(W, obs, :dual_farkas)
end

function exact_round_and_certify(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, basis::Vector{Int}, u::Vector{Float64}, ::Type{R}
) where {T,R<:Rational}
  m = size(Pb, 1)
  d = length(Fa)
  for tol in (1.0e-2, 1.0e-4, 1.0e-7, 1.0e-10, 1.0e-13)
    candidate = exact_zeros(R, d)
    ok = true
    for (k, index) in pairs(basis)
      try
        q = rationalize(BigInt, u[k]; tol=tol)
        candidate[index] = R(q)
      catch error
        error isa Union{OverflowError,InexactError} || rethrow()
        ok = false
        break
      end
    end
    ok || continue
    exact_is_psd(Pb + exact_combination(Fa, candidate, m), R) && return candidate
  end
  return nothing
end

function barrier_value(M::Matrix{ComplexF64}, s::Float64, μ::Float64)
  F = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
  LinearAlgebra.issuccess(F) || return Inf
  return s - μ * LinearAlgebra.logdet(F)
end

function objective_barrier_value(
  M::Matrix{ComplexF64},
  u::Vector{Float64},
  b::Vector{Float64},
  Q::Matrix{Float64},
  μ::Float64,
)
  F = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
  LinearAlgebra.issuccess(F) || return Inf
  return LinearAlgebra.dot(b, u) + 0.5 * LinearAlgebra.dot(u, Q * u) -
         μ * LinearAlgebra.logdet(F)
end

function barrier_phase1(
  Pf::Matrix{ComplexF64}, Ff::Vector{Matrix{ComplexF64}}, Q::Matrix{Float64}
)
  m = size(Pf, 1)
  d = length(Ff)
  u = zeros(Float64, d)
  s = max(0.0, -LinearAlgebra.eigmin(LinearAlgebra.Hermitian(Pf))) + 1.0
  Im = Matrix{ComplexF64}(LinearAlgebra.I, m, m)
  M = Pf + s * Im
  μ = 1.0
  for _ in 1:14
    for _ in 1:16
      F = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
      LinearAlgebra.issuccess(F) || break
      Minv = inv(F)
      MinvF = Matrix{ComplexF64}[Minv * Fk for Fk in Ff]
      grad = Vector{Float64}(undef, d + 1)
      for k in 1:d
        grad[k] = -μ * real(LinearAlgebra.tr(MinvF[k]))
      end
      grad[d + 1] = 1.0 - μ * real(LinearAlgebra.tr(Minv))
      H = Matrix{Float64}(undef, d + 1, d + 1)
      for j in 1:d, i in 1:j
        v = μ * float_trace_product(MinvF[i], MinvF[j])
        H[i, j] = v
        H[j, i] = v
      end
      for i in 1:d
        v = μ * float_trace_product(MinvF[i], Minv)
        H[i, d + 1] = v
        H[d + 1, i] = v
      end
      H[d + 1, d + 1] = μ * float_trace_product(Minv, Minv)
      for i in 1:(d + 1)
        H[i, i] += 1.0e-12
      end
      step = try
        -(H \ grad)
      catch
        break
      end
      dec = -LinearAlgebra.dot(grad, step)
      dec <= 1.0e-11 && break
      base_val = barrier_value(M, s, μ)
      α = 1.0
      accepted = false
      while α >= 1.0e-8
        un = u + α * step[1:d]
        sn = s + α * step[d + 1]
        Mn = Pf + sn * Im
        for k in 1:d
          Mn .+= un[k] .* Ff[k]
        end
        val = barrier_value(Mn, sn, μ)
        if val < base_val
          u, s, M = un, sn, Mn
          accepted = true
          break
        end
        α *= 0.5
      end
      accepted || break
      s < -1.0e-8 && return :feasible, u, s, M, μ
    end
    F = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
    if LinearAlgebra.issuccess(F)
      Y = μ * inv(F)
      has_farkas_certificate(Y, Q, Pf) && return :infeasible, u, s, M, μ
    end
    s < -1.0e-8 && return :feasible, u, s, M, μ
    μ *= 0.25
  end
  return :boundary, u, s, M, μ
end

function barrier_phase2(
  Pb::Matrix{T},
  Fa::Vector{Matrix{T}},
  basis::Vector{Int},
  scales::Vector{Float64},
  Pf::Matrix{ComplexF64},
  Ff::Vector{Matrix{ComplexF64}},
  Gf::Matrix{ComplexF64},
  Γf::Matrix{Float64},
  g_lin::Vector{Float64},
  u_init::Vector{Float64},
  ::Type{R},
) where {T,R<:Rational}
  m = size(Pf, 1)
  d = length(Ff)
  ε1 = 1.0e-3
  ε2 = 1.0e-6
  GFf = Matrix{ComplexF64}[Gf * Fk for Fk in Ff]
  GPf = Gf * Pf
  b_obj = Vector{Float64}(undef, d)
  Q_obj = Matrix{Float64}(undef, d, d)
  for i in 1:d
    b_obj[i] =
      float_trace_product(Gf, Ff[i]) + ε1 * float_trace_product(GFf[i], GPf) + ε2 * g_lin[i]
    for j in 1:i
      v = ε1 * float_trace_product(GFf[i], GFf[j]) + ε2 * Γf[i, j]
      Q_obj[i, j] = v
      Q_obj[j, i] = v
    end
  end
  u = copy(u_init)
  M = copy(Pf)
  for k in 1:d
    M .+= u[k] .* Ff[k]
  end
  best = exact_round_and_certify(Pb, Fa, basis, u .* scales, R)
  best_val = if isnothing(best)
    Inf
  else
    (LinearAlgebra.dot(b_obj, u) + 0.5 * LinearAlgebra.dot(u, Q_obj * u))
  end
  μ = 1.0
  for _ in 1:10
    for _ in 1:10
      F = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
      LinearAlgebra.issuccess(F) || break
      Minv = inv(F)
      MinvF = Matrix{ComplexF64}[Minv * Fk for Fk in Ff]
      grad = b_obj + Q_obj * u
      for k in 1:d
        grad[k] -= μ * real(LinearAlgebra.tr(MinvF[k]))
      end
      H = copy(Q_obj)
      for j in 1:d, i in 1:j
        v = μ * float_trace_product(MinvF[i], MinvF[j])
        H[i, j] += v
        i == j || (H[j, i] += v)
      end
      for i in 1:d
        H[i, i] += 1.0e-12
      end
      step = try
        -(H \ grad)
      catch
        break
      end
      dec = -LinearAlgebra.dot(grad, step)
      dec <= 1.0e-10 && break
      base_val = objective_barrier_value(M, u, b_obj, Q_obj, μ)
      α = 1.0
      accepted = false
      while α >= 1.0e-8
        un = u + α * step
        Mn = copy(Pf)
        for k in 1:d
          Mn .+= un[k] .* Ff[k]
        end
        val = objective_barrier_value(Mn, un, b_obj, Q_obj, μ)
        if val < base_val
          u, M = un, Mn
          accepted = true
          break
        end
        α *= 0.5
      end
      accepted || break
    end
    cand = exact_round_and_certify(Pb, Fa, basis, u .* scales, R)
    if !isnothing(cand)
      val = LinearAlgebra.dot(b_obj, u) + 0.5 * LinearAlgebra.dot(u, Q_obj * u)
      if val < best_val
        best = cand
        best_val = val
      end
    end
    μ *= 0.2
  end
  return best
end

function float_rref_rows(A::Matrix{ComplexF64})
  M = copy(A)
  rows, cols = size(M)
  row = 1
  for col in 1:cols
    row > rows && break
    best_r = row
    best_v = abs(M[row, col])
    for r in (row + 1):rows
      v = abs(M[r, col])
      if v > best_v
        best_v = v
        best_r = r
      end
    end
    best_v <= 1.0e-7 && continue
    if best_r != row
      for c in 1:cols
        M[row, c], M[best_r, c] = M[best_r, c], M[row, c]
      end
    end
    piv = M[row, col]
    for c in 1:cols
      M[row, c] /= piv
    end
    for r in 1:rows
      r == row && continue
      fac = M[r, col]
      abs(fac) <= 1.0e-14 && continue
      for c in 1:cols
        M[r, c] -= fac * M[row, c]
      end
    end
    row += 1
  end
  return M[1:(row - 1), :]
end

function rationalize_complex_matrix(
  U::Matrix{ComplexF64}, tol::Float64, ::Type{T}, ::Type{R}
) where {T,R<:Rational}
  rows, cols = size(U)
  out = exact_zeros(T, rows, cols)
  for j in 1:cols, i in 1:rows
    try
      re =
        abs(real(U[i, j])) <= tol ? zero(R) : R(rationalize(BigInt, real(U[i, j]); tol=tol))
      imv =
        abs(imag(U[i, j])) <= tol ? zero(R) : R(rationalize(BigInt, imag(U[i, j]); tol=tol))
      out[i, j] = T(re, imv)
    catch error
      error isa Union{OverflowError,InexactError} || rethrow()
      return nothing
    end
  end
  return out
end

function exact_certify_exposing_subspace(
  Pb::Matrix{T},
  Fa::Vector{Matrix{T}},
  Uhat::Matrix{T},
  M_num::Matrix{ComplexF64},
  μ::Float64,
  ::Type{R},
) where {T,R<:Rational}
  Ud = Matrix(Uhat')
  P_sub = exact_mul(Ud, Pb, Uhat)
  F_subs = Matrix{T}[exact_mul(Ud, Fk, Uhat) for Fk in Fa]
  if iszero(P_sub) && all(iszero, F_subs)
    return true
  end
  k = size(Uhat, 2)
  basis_S = Matrix{T}[]
  for i in 1:k
    E = exact_zeros(T, k, k)
    E[i, i] = one(T)
    push!(basis_S, E)
  end
  for j in 1:k, i in 1:(j - 1)
    Er = exact_zeros(T, k, k)
    Er[i, j] = one(T)
    Er[j, i] = one(T)
    Ei = exact_zeros(T, k, k)
    Ei[i, j] = im
    Ei[j, i] = -im
    push!(basis_S, Er, Ei)
  end
  nb = length(basis_S)
  constraints = Matrix{T}[P_sub; F_subs...]
  A = exact_zeros(R, length(constraints), nb)
  for (r, C) in pairs(constraints)
    entries = exact_nonzeros(C)
    for (c, E) in pairs(basis_S)
      A[r, c] = exact_trace_product(entries, E)
    end
  end
  null_S = exact_nullspace(A)
  isempty(null_S) && return false
  F_ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M_num); check=false)
  LinearAlgebra.issuccess(F_ch) || return false
  Y_num = μ * inv(F_ch)
  Uf = ComplexF64[ComplexF64(Float64(real(x)), Float64(imag(x))) for x in Uhat]
  gram = Uf' * Uf
  S_num = gram \ (Uf' * Y_num * Uf) / gram
  S_num = (S_num + Matrix(S_num')) / 2
  null_mats = Matrix{T}[exact_combination(basis_S, v, k) for v in null_S]
  null_f = Matrix{ComplexF64}[float_hermitian(X) for X in null_mats]
  cols = Matrix{Float64}(undef, k * k, length(null_f))
  for (j, X) in pairs(null_f)
    cols[:, j] = float_hermitian_vec(X)
  end
  coeffs = cols \ float_hermitian_vec(S_num)
  for tol in (1.0e-2, 1.0e-5, 1.0e-8)
    S_rat = exact_zeros(T, k, k)
    ok = true
    for (j, c) in pairs(coeffs)
      try
        q = R(rationalize(BigInt, c; tol=tol))
        S_rat += q * null_mats[j]
      catch error
        error isa Union{OverflowError,InexactError} || rethrow()
        ok = false
        break
      end
    end
    ok || continue
    exact_is_positive_definite(S_rat, R) && return true
  end
  return false
end

function exact_ray_pullback(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, u::Vector{R}, ::Type{R}
) where {T,R<:Rational}
  m = size(Pb, 1)
  ΔP = exact_combination(Fa, u, m)
  iszero(ΔP) && return u
  lo = zero(R)
  hi = one(R)
  for _ in 1:8
    mid = (lo + hi) / 2
    if exact_is_psd(Pb + mid * ΔP, R)
      hi = mid
    else
      lo = mid
    end
  end
  return R[hi * uk for uk in u]
end

function spectral_gap_candidates(vals::Vector{Float64}, μ::Float64)
  m = length(vals)
  m <= 1 && return Int[]
  candidates = Int[]
  thresh = max(1.0e-4, 100.0 * μ)
  k_th = count(<=(thresh), vals)
  (1 <= k_th < m) && push!(candidates, k_th)
  top = max(1.0, abs(vals[end]))
  gaps = Tuple{Float64,Int}[]
  for k in 1:(m - 1)
    vals[k] <= 1.0e-2 * top || continue
    ratio = vals[k + 1] / max(abs(vals[k]), 1.0e-15)
    ratio > 5.0 && push!(gaps, (ratio, k))
  end
  sort!(gaps; by=first, rev=true)
  for (_, k) in gaps
    k in candidates || push!(candidates, k)
    length(candidates) >= 4 && break
  end
  return candidates
end

function exact_snap_minimal_face(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, cand::Vector{R}, ::Type{R}
) where {T,R<:Rational}
  m = size(Pb, 1)
  m <= 1 && return cand
  M = Pb + exact_combination(Fa, cand, m)
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(float_hermitian(M)))
  top = max(1.0, abs(ev.values[end]))
  small = Int[i for i in eachindex(ev.values) if ev.values[i] <= 1.0e-5 * top]
  (isempty(small) || length(small) >= m) && return cand
  U_rref = Matrix(transpose(float_rref_rows(Matrix(transpose(ev.vectors[:, small])))))
  for tol in (1.0e-3, 1.0e-5, 1.0e-8)
    U_snap = rationalize_complex_matrix(U_rref, tol, T, R)
    isnothing(U_snap) && continue
    k = size(U_snap, 2)
    rows = exact_zeros(R, 2 * m * k, length(Fa))
    for (j, Fk) in pairs(Fa)
      rows[:, j] = exact_complex_coordinates(exact_mul(Fk, U_snap), R)
    end
    rhs = -exact_complex_coordinates(exact_mul(Pb, U_snap), R)
    solved = exact_rref_solve(rows, rhs)
    isnothing(solved) && continue
    y_snap, _ = solved
    exact_is_psd(Pb + exact_combination(Fa, y_snap, m), R) && return y_snap
  end
  return cand
end

function exact_numeric_psd_search(
  Pb::Matrix{T},
  Fa::Vector{Matrix{T}},
  metric_sub::Matrix{T},
  x0_f::Vector{Float64},
  Za_f::Matrix{Float64},
  Γ0_f::Matrix{Float64},
  support::Vector{Int},
  n_full::Int,
  ::Type{R},
) where {T,R<:Rational}
  m0 = size(Pb, 1)
  d0 = length(Fa)
  d0 == 0 && return nothing, nothing
  u_off = exact_zeros(R, d0)
  Z_cur = Matrix{R}(LinearAlgebra.I, d0, d0)
  V_embed = Matrix{T}(LinearAlgebra.I, m0, m0)
  Pb_cur = copy(Pb)
  Fa_cur = copy(Fa)
  G_cur = copy(metric_sub)
  for _ in 1:m0
    m_cur = size(Pb_cur, 1)
    d_cur = length(Fa_cur)
    (m_cur == 0 || d_cur == 0) && break
    Pf_raw = float_hermitian(Pb_cur)
    p_scale = max(1.0, LinearAlgebra.norm(Pf_raw))
    Pf = Pf_raw ./ p_scale
    all_Ff = Matrix{ComplexF64}[float_hermitian(Fk) for Fk in Fa_cur]
    basis, basis_norms, Q = float_normalized_basis(all_Ff)
    isempty(basis) && return nothing, nothing
    Ff = Matrix{ComplexF64}[all_Ff[idx] ./ nrm for (idx, nrm) in zip(basis, basis_norms)]
    scales = Float64[p_scale / nrm for nrm in basis_norms]
    status, u_n, s, M, μ = barrier_phase1(Pf, Ff, Q)
    if status === :infeasible
      F_ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
      cert = if LinearAlgebra.issuccess(F_ch)
        extract_farkas_obstructed(μ * inv(F_ch), Q, V_embed, support, n_full, T, R)
      else
        nothing
      end
      return nothing, cert
    end
    if status === :feasible
      Gf_raw = float_hermitian(G_cur)
      Gf = Gf_raw ./ max(1.0, LinearAlgebra.norm(Gf_raw))
      Zb_f = Float64[
        Float64(Z_cur[i, basis[j]]) * scales[j] for i in 1:d0, j in eachindex(basis)
      ]
      Z_full_f = Za_f * Zb_f
      x_base_f = x0_f + Za_f * Float64[Float64(v) for v in u_off]
      ΓZ_f = Γ0_f * Z_full_f
      Γf = transpose(Z_full_f) * ΓZ_f
      g_lin = vec(transpose(ΓZ_f) * x_base_f)
      g_scale = max(1.0, LinearAlgebra.norm(Γf))
      Γf ./= g_scale
      g_lin ./= g_scale
      cand = barrier_phase2(Pb_cur, Fa_cur, basis, scales, Pf, Ff, Gf, Γf, g_lin, u_n, R)
      if isnothing(cand)
        cand = exact_round_and_certify(Pb_cur, Fa_cur, basis, u_n .* scales, R)
      end
      if !isnothing(cand)
        snapped = exact_snap_minimal_face(Pb_cur, Fa_cur, cand, R)
        full_u = u_off + exact_mul(Z_cur, snapped)
        return exact_ray_pullback(Pb, Fa, full_u, R), nothing
      end
    end
    cand = exact_round_and_certify(Pb_cur, Fa_cur, basis, u_n .* scales, R)
    if !isnothing(cand)
      full_u = u_off + exact_mul(Z_cur, cand)
      return exact_ray_pullback(Pb, Fa, full_u, R), nothing
    end
    ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(M))
    Uhat = nothing
    for k_cand in spectral_gap_candidates(ev.values, μ)
      U_rref = Matrix(
        transpose(float_rref_rows(Matrix(transpose(ev.vectors[:, 1:k_cand]))))
      )
      for tol in (1.0e-3, 1.0e-5, 1.0e-8)
        trial = rationalize_complex_matrix(U_rref, tol, T, R)
        isnothing(trial) && continue
        if exact_certify_exposing_subspace(Pb_cur, Fa_cur, trial, M, μ, R)
          Uhat = trial
          break
        end
      end
      isnothing(Uhat) || break
    end
    isnothing(Uhat) && return nothing, nothing
    k_exp = size(Uhat, 2)
    rows = exact_zeros(R, 2 * m_cur * k_exp, d_cur)
    for (j, Fk) in pairs(Fa_cur)
      rows[:, j] = exact_complex_coordinates(exact_mul(Fk, Uhat), R)
    end
    rhs = -exact_complex_coordinates(exact_mul(Pb_cur, Uhat), R)
    solved = exact_rref_solve(rows, rhs)
    isnothing(solved) && return nothing, nothing
    y, reduced = solved
    u_off = u_off + exact_mul(Z_cur, y)
    Z_cur = exact_mul(Z_cur, reduced)
    exact_is_psd(Pb + exact_combination(Fa, u_off, m0), R) && return u_off, nothing
    size(Z_cur, 2) == 0 && return nothing, nothing
    V_basis = exact_nullspace(Matrix(Uhat'))
    isempty(V_basis) && return nothing, nothing
    V = exact_columns(T, m_cur, V_basis)
    V_embed = exact_mul(V_embed, V)
    Vd = Matrix(V')
    P_next = Pb_cur + exact_combination(Fa_cur, y, m_cur)
    Pb_cur = exact_mul(Vd, P_next, V)
    G_cur = exact_mul(Vd, G_cur, V)
    Fa_next = exact_free_directions(Fa_cur, reduced, m_cur)
    Fa_cur = Matrix{T}[exact_mul(Vd, Fk, V) for Fk in Fa_next]
  end
  return nothing, nothing
end

function exact_reproject_kernel(
  x::Vector{R}, Z_zero::Matrix{R}, gauge_metric::Matrix{R}
) where {R}
  size(Z_zero, 2) == 0 && return x
  GZ = exact_mul(gauge_metric, Z_zero)
  gram = exact_mul(Matrix(transpose(Z_zero)), GZ)
  rhs = -exact_mul(Matrix(transpose(GZ)), x)
  solved = exact_rref_solve(gram, rhs)
  isnothing(solved) && return x
  y, _ = solved
  return x + exact_mul(Z_zero, y)
end

function exact_psd_search(
  P0::Matrix{T},
  J::Vector{Matrix{T}},
  x0::Vector{R},
  Z::Matrix{R},
  metric::Matrix{T},
  gauge_metric::Matrix{R},
  ::Type{R},
) where {T,R}
  size(Z, 2) == 0 && return nothing, nothing
  n = size(P0, 1)
  Pbase = P0 + exact_combination(J, x0, n)
  F = exact_free_directions(J, Z, n)
  support = exact_support_indices(Pbase, F)
  isempty(support) && return x0, nothing
  Pb = Matrix{T}(Pbase[support, support])
  Fb = Matrix{T}[Matrix{T}(Fk[support, support]) for Fk in F]
  nz = Int[k for k in eachindex(Fb) if !iszero(Fb[k])]
  isempty(nz) && return nothing, nothing
  zero_cols = Int[k for k in eachindex(Fb) if iszero(Fb[k])]
  Fa = Fb[nz]
  Za = Z[:, nz]
  Z_zero = Z[:, zero_cols]
  cert = nothing
  if R <: Rational
    metric_sub = Matrix{T}(metric[support, support])
    x0_f = Float64[Float64(v) for v in x0]
    Za_f = Float64[Float64(v) for v in Za]
    Γ0_f = Float64[Float64(v) for v in gauge_metric]
    searched, cert = exact_numeric_psd_search(
      Pb, Fa, metric_sub, x0_f, Za_f, Γ0_f, support, n, R
    )
    if !isnothing(searched)
      return exact_reproject_kernel(x0 + exact_mul(Za, searched), Z_zero, gauge_metric),
      nothing
    end
  end
  lifted = exact_algebraic_psd_lift(Pb, Fa, R)
  if !isnothing(lifted)
    return exact_reproject_kernel(x0 + exact_mul(Za, lifted), Z_zero, gauge_metric), nothing
  end
  return nothing, cert
end

function exact_select_coordinates(
  P0::Matrix{T}, J::Vector{Matrix{T}}, metric::Matrix{T}, gauge_metric::Matrix{R}, ::Type{R}
) where {T,R}
  n = size(P0, 1)
  p = length(J)
  x0, Z = exact_facial_constraints(
    P0, J, exact_zeros(R, p), Matrix{R}(LinearAlgebra.I, p, p), R
  )
  coordinates = exact_affine_section(P0, J, x0, Z, metric, gauge_metric, R)
  ok, sign_error = exact_try_psd(P0 + exact_combination(J, coordinates, n), R)
  ok && return coordinates
  cancelled = coordinates
  try
    rx0, rZ = exact_row_cancellation(P0, J, copy(x0), copy(Z), R)
    cancelled = exact_affine_section(P0, J, rx0, rZ, metric, gauge_metric, R)
    ok, sign_error2 = exact_try_psd(P0 + exact_combination(J, cancelled, n), R)
    ok && return cancelled
    isnothing(sign_error) && (sign_error = sign_error2)
  catch error
    error isa NativePositivityError || rethrow()
  end
  searched, cert = exact_psd_search(P0, J, coordinates, Z, metric, gauge_metric, R)
  isnothing(searched) || return searched
  isnothing(sign_error) || throw(sign_error)
  if isnothing(cert)
    P_end = P0 + exact_combination(J, cancelled, n)
    w = exact_negative_pivot_witness(P_end, R)
    if !isnothing(w) && (
      size(Z, 2) == 0 || all(
        iszero(
          exact_trace_product(
            exact_nonzeros(exact_mul(reshape(w, :, 1), Matrix(reshape(w, :, 1)'))), Fk
          ),
        ) for Fk in J
      )
    )
      cert = exact_rank1_farkas(w, :facial_farkas)
    end
  end
  isnothing(cert) ||
    throw(NativePositivityError("no PSD lift exists in this static gauge family", cert))
  return cancelled
end

function native_exact_static_solve(
  residual::Matrix{T},
  known::Matrix{T},
  active::Matrix{T},
  weights::Vector{R},
  gauge_images::Vector{Matrix{T}},
  metric::Matrix{T},
  gauge_metric::Matrix{R},
) where {T,R}
  n = size(residual, 1)
  size(known) == size(metric) == (n, n) && size(active, 1) == n || throw(
    DimensionMismatch("exact static slot inputs must share the Kossakowski dimension")
  )
  length(weights) == size(active, 2) ||
    throw(DimensionMismatch("one rate weight is required per active channel"))
  size(gauge_metric) == (length(gauge_images), length(gauge_images)) ||
    throw(DimensionMismatch("the gauge metric must match the number of gauge directions"))

  dark = exact_dark_map(active, metric)
  P0 = dark_sandwich(dark, residual - known)
  J = [dark_sandwich(dark, image) for image in gauge_images]
  coordinates = exact_select_coordinates(P0, J, metric, gauge_metric, R)

  solved = copy(residual)
  for (coordinate, image) in zip(coordinates, gauge_images)
    iszero(coordinate) && continue
    for j in 1:n, i in 1:n
      v = image[i, j]
      iszero(v) || (solved[i, j] += coordinate * v)
    end
  end
  P = dark_sandwich(dark, solved - known)
  newborn, newborn_weights = exact_psd_factor(P, R)
  born = exact_zeros(T, n, n)
  for (c, w) in pairs(newborn_weights)
    for j in 1:n
      wj = w * conj(newborn[j, c])
      iszero(wj) && continue
      for i in 1:n
        v = newborn[i, c]
        iszero(v) || (born[i, j] += v * wj)
      end
    end
  end
  correction = exact_tangent_lift(dark, weights, solved - known - born)
  Bw = exact_mul(active, Matrix{T}(LinearAlgebra.Diagonal(weights)))
  coefficient =
    known + exact_mul(Bw, Matrix(correction')) + exact_mul(correction, Matrix(Bw')) + born
  coefficient == solved ||
    throw(ArgumentError("exact native static slot failed to reconstruct its coefficient"))
  return ExactStaticSolution(
    coordinates, newborn, newborn_weights, correction, coefficient, P
  )
end

function exact_nullspace(A::Matrix{R}) where {R}
  if flint_use_linear(size(A, 1), size(A, 2), R)
    return flint_nullspace(A)
  end
  rows, columns = size(A)
  M = copy(A)
  pivots = Int[]
  row = 1
  for column in 1:columns
    row > rows && break
    pivot = exact_find_pivot(M, row, column)
    pivot == 0 && continue
    exact_swap_rows!(M, row, pivot)
    exact_scale_row!(M, row, inv(M[row, column]))
    for r in 1:rows
      factor = M[r, column]
      (r == row || iszero(factor)) && continue
      exact_row_axpy!(M, r, factor, row)
    end
    push!(pivots, column)
    row += 1
  end
  free = setdiff(1:columns, pivots)
  basis = Vector{R}[]
  for f in free
    v = exact_zeros(R, columns)
    v[f] = one(R)
    for (r, p) in pairs(pivots)
      v[p] = -M[r, f]
    end
    push!(basis, v)
  end
  return basis
end
