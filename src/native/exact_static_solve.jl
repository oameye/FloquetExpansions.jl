struct NativePositivityError <: Exception
  message::String
end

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
  result = exact_zeros(S, size(A, 1), size(B, 2))
  for j in axes(B, 2), k in axes(A, 2)
    b = B[k, j]
    iszero(b) && continue
    for i in axes(A, 1)
      result[i, j] += A[i, k] * b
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
      result[i] += A[i, k] * b
    end
  end
  return result
end

exact_mul(A, B, C, rest...) = exact_mul(exact_mul(A, B), C, rest...)

function exact_solve(A::AbstractMatrix{S}, B::AbstractVecOrMat{S}) where {S}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("exact solve needs a square matrix"))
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
    p = exact_find_pivot(reshape(v, :, 1), 1, 1)
    p == 0 && continue
    push!(basis, v)
    push!(pivots, p)
    push!(selected, r)
  end
  return selected
end

function exact_rref_solve(A::Matrix{R}, b::Vector{R}) where {R}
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
end

function exact_dark_map(B::AbstractMatrix{T}, G::AbstractMatrix{T}) where {T}
  size(B, 2) == 0 && return ExactDarkMap{T}(Matrix{T}(B), exact_zeros(T, 0, size(G, 1)))
  Bd = Matrix(B')
  BdG = exact_mul(Bd, G)
  return ExactDarkMap{T}(Matrix{T}(B), exact_solve(exact_mul(BdG, B), BdG))
end

function dark_sandwich(map::ExactDarkMap{T}, X::AbstractMatrix{T}) where {T}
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

function exact_ldl!(
  columns::Vector{Vector{T}}, weights::Vector{R}, work::Matrix{T}
) where {T,R}
  work == Matrix(work') || return false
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

function exact_tangent_lift(
  B::AbstractMatrix{T},
  weights::AbstractVector{R},
  target::AbstractMatrix{T},
  G::AbstractMatrix{T},
) where {T,R}
  n, k = size(B)
  k == 0 && return exact_zeros(T, n, 0)
  Bd = Matrix(B')
  BdG = exact_mul(Bd, G)
  H = exact_mul(BdG, B)
  C = exact_solve(H, BdG)
  W = Matrix{T}(LinearAlgebra.Diagonal(weights))
  Winv = Matrix{T}(LinearAlgebra.Diagonal(inv.(weights)))
  Ct = Matrix(C')
  dark = exact_mul(target - exact_mul(B, C, target), Ct, Winv)
  M = exact_mul(C, target, Ct)
  system = exact_zeros(R, 4 * k^2, 2 * k^2)
  for u in 1:(2 * k ^ 2)
    A = exact_zeros(T, k, k)
    A[(u + 1) ÷ 2] = isodd(u) ? one(T) : im * one(T)
    system[:, u] = exact_tangent_equations(A, W, H, R)
  end
  unknowns = 2 * k^2
  rhs = vcat(exact_complex_coordinates(M, R), exact_zeros(R, 2 * k^2))
  x = exact_min_norm_solve(system, rhs, LinearAlgebra.I)
  A = exact_zeros(T, k, k)
  for u in 1:unknowns
    A[(u + 1) ÷ 2] += isodd(u) ? x[u] : im * x[u]
  end
  return exact_mul(B, A) + dark
end

function exact_tangent_equations(
  A::Matrix{T}, W::Matrix{T}, H::Matrix{T}, ::Type{R}
) where {T,R}
  WHAW = exact_mul(W, H, A, W)
  return vcat(
    exact_complex_coordinates(exact_mul(W, Matrix(A')) + exact_mul(A, W), R),
    exact_complex_coordinates(WHAW - Matrix(WHAW'), R),
  )
end

function exact_complex_coordinates(X::AbstractMatrix, ::Type{R}) where {R}
  return vcat(R[real(x) for x in vec(X)], R[imag(x) for x in vec(X)])
end

function exact_combination(J::Vector{Matrix{T}}, x::AbstractVector, n::Int) where {T}
  result = exact_zeros(T, n, n)
  for (k, xk) in pairs(x)
    iszero(xk) && continue
    result += xk * J[k]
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
  fixed = [i for i in 1:n if all(iszero(F[i, i]) for F in free)]
  while !isempty(fixed)
    violations = [count(j -> any(!iszero(F[i, j]) for F in free), fixed) for i in fixed]
    worst = argmax(violations)
    violations[worst] == 0 && return fixed
    deleteat!(fixed, worst)
  end
  return fixed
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

function exact_facial_kernel(current::Matrix{T}, fixed::Vector{Int}, ::Type{R}) where {T,R}
  isempty(fixed) && return exact_zeros(T, 0, 0)
  block = current[fixed, fixed]
  exact_is_psd(block, R) ||
    throw(NativePositivityError("no PSD lift exists in this static gauge family"))
  return exact_columns(T, length(fixed), exact_nullspace(block))
end

function exact_facial_constraints(
  P0::Matrix{T}, J::Vector{Matrix{T}}, x0::Vector{R}, Z::Matrix{R}, ::Type{R}
) where {T,R}
  n = size(P0, 1)
  free = exact_free_directions(J, Z, n)
  current = P0 + exact_combination(J, x0, n)
  while true
    fixed = exact_fixed_block(free, n)
    N = exact_facial_kernel(current, fixed, R)
    size(N, 2) == 0 && break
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

function exact_algebraic_psd_lift(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  m = size(Pb, 1)
  Im = Matrix{T}(LinearAlgebra.I, m, m)
  target = exact_gershgorin_target(Pb, R)
  for rhs_target in (target, Im)
    A, b = exact_normal_equations(-rhs_target, Fa, Im, R)
    solved = exact_rref_solve(A, b)
    isnothing(solved) && continue
    w, _ = solved
    D = exact_combination(Fa, w, m)
    exact_is_positive_definite(D, R) || continue
    t = one(R)
    for _ in 1:60
      ok, _ = exact_try_psd(Pb + t * D, R)
      if ok
        t = exact_shrink_lift(Pb, D, t, R)
        return R[t * wk for wk in w]
      end
      t = t + t
    end
  end
  return nothing
end

function exact_numeric_psd_search(::Matrix{T}, ::Vector{Matrix{T}}, ::Type{R}) where {T,R}
  return nothing
end

function float_hermitian(M::Matrix{T}) where {T}
  m = size(M, 1)
  H = Matrix{ComplexF64}(undef, m, m)
  for j in 1:m, i in 1:m
    H[i, j] = ComplexF64(Float64(real(M[i, j])), Float64(imag(M[i, j])))
  end
  return (H + Matrix(H')) / 2
end

function float_independent_subset(Ff::Vector{Matrix{ComplexF64}})
  isempty(Ff) && return Int[]
  m = size(Ff[1], 1)
  d = length(Ff)
  cols = Matrix{Float64}(undef, 2 * m^2, d)
  for (k, Fk) in pairs(Ff)
    idx = 0
    for j in 1:m, i in 1:m
      idx += 1
      cols[idx, k] = real(Fk[i, j])
      cols[m ^ 2 + idx, k] = imag(Fk[i, j])
    end
  end
  F = LinearAlgebra.qr(cols, LinearAlgebra.ColumnNorm())
  r = size(F.R, 1)
  scale = r > 0 ? abs(F.R[1, 1]) : 0.0
  scale == 0.0 && return Int[]
  rank = 0
  for i in 1:min(r, d)
    abs(F.R[i, i]) > 1.0e-10 * scale || break
    rank = i
  end
  return sort!(F.p[1:rank])
end

function float_trace_product(A::Matrix{ComplexF64}, B::Matrix{ComplexF64})
  acc = 0.0
  m = size(A, 1)
  for j in 1:m, i in 1:m
    acc += real(A[i, j] * B[j, i])
  end
  return acc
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

function exact_numeric_psd_search(
  Pb::Matrix{T}, Fa::Vector{Matrix{T}}, ::Type{R}
) where {T,R<:Rational}
  all_Ff = Matrix{ComplexF64}[float_hermitian(Fk) for Fk in Fa]
  basis = float_independent_subset(all_Ff)
  d = length(basis)
  d == 0 && return nothing
  m = size(Pb, 1)
  Pf = float_hermitian(Pb)
  Ff = all_Ff[basis]
  u = zeros(Float64, d)
  s = max(0.0, -LinearAlgebra.eigmin(LinearAlgebra.Hermitian(Pf))) + 1.0
  Im = Matrix{ComplexF64}(LinearAlgebra.I, m, m)
  M = Pf + s * Im
  μ = 1.0
  for _ in 1:12
    converged = false
    for _ in 1:14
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
      if dec <= 1.0e-10
        converged = true
        break
      end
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
      if s < -1.0e-9
        certified = exact_round_and_certify(Pb, Fa, basis, u, R)
        isnothing(certified) || return certified
      end
    end
    if converged && s - μ * m > 1.0e-7
      return nothing
    end
    if s < 1.0e-7
      certified = exact_round_and_certify(Pb, Fa, basis, u, R)
      isnothing(certified) || return certified
    end
    μ *= 0.25
  end
  return exact_round_and_certify(Pb, Fa, basis, u, R)
end

function exact_psd_search(
  P0::Matrix{T}, J::Vector{Matrix{T}}, x0::Vector{R}, Z::Matrix{R}, ::Type{R}
) where {T,R}
  size(Z, 2) == 0 && return nothing
  n = size(P0, 1)
  Pbase = P0 + exact_combination(J, x0, n)
  F = exact_free_directions(J, Z, n)
  support = exact_support_indices(Pbase, F)
  isempty(support) && return x0
  Pb = Matrix{T}(Pbase[support, support])
  Fb = Matrix{T}[Matrix{T}(Fk[support, support]) for Fk in F]
  nz = Int[k for k in eachindex(Fb) if !iszero(Fb[k])]
  isempty(nz) && return nothing
  Fa = Fb[nz]
  Za = Z[:, nz]
  lifted = exact_algebraic_psd_lift(Pb, Fa, R)
  isnothing(lifted) || return x0 + exact_mul(Za, lifted)
  searched = exact_numeric_psd_search(Pb, Fa, R)
  isnothing(searched) || return x0 + exact_mul(Za, searched)
  return nothing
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
  rx0, rZ = exact_row_cancellation(P0, J, copy(x0), copy(Z), R)
  cancelled = exact_affine_section(P0, J, rx0, rZ, metric, gauge_metric, R)
  ok, sign_error2 = exact_try_psd(P0 + exact_combination(J, cancelled, n), R)
  ok && return cancelled
  isnothing(sign_error) && (sign_error = sign_error2)
  searched = exact_psd_search(P0, J, x0, Z, R)
  isnothing(searched) || return searched
  isnothing(sign_error) || throw(sign_error)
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
    solved += coordinate * image
  end
  P = dark_sandwich(dark, solved - known)
  newborn, newborn_weights = exact_psd_factor(P, R)
  born = exact_mul(
    newborn, Matrix{T}(LinearAlgebra.Diagonal(newborn_weights)), Matrix(newborn')
  )
  correction = exact_tangent_lift(active, weights, solved - known - born, metric)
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
