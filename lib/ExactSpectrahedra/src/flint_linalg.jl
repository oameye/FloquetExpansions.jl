function exact_zeros(::Type{T}, dims::Int...) where {T}
  A = Array{T}(undef, dims...)
  fill!(A, zero(T))
  return A
end

function exact_columns(::Type{T}, m::Int, cols::Vector{Vector{T}}) where {T}
  M = exact_zeros(T, m, length(cols))
  for (j, col) in pairs(cols)
    M[:, j] = col
  end
  return M
end

function exact_unit_basis(::Type{T}, n::Int) where {T}
  basis = Vector{Vector{T}}(undef, n)
  for j in 1:n
    v = exact_zeros(T, n)
    v[j] = one(T)
    basis[j] = v
  end
  return basis
end

function exact_select_independent_vectors(raw::Vector{Vector{T}}, target::Int) where {T}
  target == 0 && return Vector{T}[]
  selected = Vector{T}[]
  pivots = Int[]
  basis_rows = Vector{Vector{T}}()
  for v in raw
    length(selected) == target && break
    w = copy(v)
    for (p, brow) in zip(pivots, basis_rows)
      f = w[p]
      iszero(f) && continue
      for i in eachindex(w)
        bi = brow[i]
        iszero(bi) || (w[i] -= f * bi)
      end
    end
    p = findfirst(!iszero, w)
    isnothing(p) && continue
    inv_p = inv(w[p])
    for i in eachindex(w)
      iszero(w[i]) || (w[i] *= inv_p)
    end
    push!(pivots, p)
    push!(basis_rows, w)
    push!(selected, v)
  end
  return selected
end

function realify_matrix(A::AbstractMatrix{Complex{R}}) where {R}
  m, n = size(A)
  M = exact_zeros(R, 2 * m, 2 * n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    re, imv = real(v), imag(v)
    if !iszero(re)
      M[2 * i - 1, 2 * j - 1] = re
      M[2 * i, 2 * j] = re
    end
    if !iszero(imv)
      M[2 * i - 1, 2 * j] = -imv
      M[2 * i, 2 * j - 1] = imv
    end
  end
  return M
end

function realify_rhs(B::AbstractVector{Complex{R}}) where {R}
  n = length(B)
  out = exact_zeros(R, 2 * n)
  for i in 1:n
    out[2 * i - 1] = real(B[i])
    out[2 * i] = imag(B[i])
  end
  return out
end

function realify_rhs(B::AbstractMatrix{Complex{R}}) where {R}
  n, ncols = size(B)
  out = exact_zeros(R, 2 * n, ncols)
  for j in 1:ncols, i in 1:n
    out[2 * i - 1, j] = real(B[i, j])
    out[2 * i, j] = imag(B[i, j])
  end
  return out
end

function unrealify_rhs(X::AbstractVector{R}) where {R}
  n = length(X) ÷ 2
  return Complex{R}[Complex{R}(X[2 * i - 1], X[2 * i]) for i in 1:n]
end

function unrealify_rhs(X::AbstractMatrix{R}) where {R}
  m2, ncols = size(X)
  n = m2 ÷ 2
  return Complex{R}[Complex{R}(X[2 * i - 1, j], X[2 * i, j]) for i in 1:n, j in 1:ncols]
end

function complex_null_from_real(real_vecs::Vector{Vector{R}}) where {R}
  target = length(real_vecs) ÷ 2
  target == 0 && return Vector{Complex{R}}[]
  raw = Vector{Complex{R}}[unrealify_rhs(v) for v in real_vecs]
  return exact_select_independent_vectors(raw, target)
end

flint_from_zz(::Type{I}, z::Nemo.ZZRingElem) where {I<:Integer} = I(z)

function flint_from_qq(::Type{Rational{I}}, q::Nemo.QQFieldElem) where {I<:Integer}
  return Rational{I}(flint_from_zz(I, numerator(q)), flint_from_zz(I, denominator(q)))
end

"""
    ExactSpectrahedra.flint_use_linear(::Type{T}, m::Int, n::Int) -> Bool

Return `true` if exact linear-algebra operations on `m × n` matrices with element type `T`
should dispatch to [`ExactSpectrahedra.flint_solve`](@ref),
[`ExactSpectrahedra.flint_rref_solve`](@ref), [`ExactSpectrahedra.flint_nullspace`](@ref),
and [`ExactSpectrahedra.flint_row_basis`](@ref) instead of generic Julia RREF.

Extend this hook when adding a custom exact scalar field backed by a fraction-free or CAS
linear solver.
"""
flint_use_linear(::Type, m::Int, n::Int) = false
function flint_use_linear(::Type{<:Union{Rational,Complex{<:Rational}}}, m::Int, n::Int)
  return m >= 2 && n >= 2
end

flint_should_mul(::Type, m::Int, k::Int, n::Int) = false
function flint_should_mul(
  ::Type{<:Union{Rational,Complex{<:Rational}}}, m::Int, k::Int, n::Int
)
  return m * k * n >= 256
end

function flint_to_qq(A::AbstractMatrix{R}) where {R<:Rational}
  m, n = size(A)
  M = Nemo.zero_matrix(Nemo.QQ, m, n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    iszero(v) || (M[i, j] = Nemo.QQ(v))
  end
  return M
end

function split_complex_qq(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  Ar = Nemo.zero_matrix(Nemo.QQ, m, n)
  Ai = Nemo.zero_matrix(Nemo.QQ, m, n)
  has_im = false
  for j in 1:n, i in 1:m
    v = A[i, j]
    iszero(real(v)) || (Ar[i, j] = Nemo.QQ(real(v)))
    if !iszero(imag(v))
      Ai[i, j] = Nemo.QQ(imag(v))
      has_im = true
    end
  end
  return Ar, Ai, has_im
end

function flint_rowwise_zz(A::AbstractMatrix{R}) where {R<:Rational}
  m, n = size(A)
  Z = Nemo.zero_matrix(Nemo.ZZ, m, n)
  lcms = Vector{Nemo.ZZRingElem}(undef, m)
  for i in 1:m
    row_lcm = one(Nemo.ZZ)
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      d = denominator(v)
      isone(d) || (row_lcm = lcm(row_lcm, Nemo.ZZ(d)))
    end
    lcms[i] = row_lcm
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      num = Nemo.ZZ(numerator(v))
      den = denominator(v)
      Z[i, j] = isone(den) ? num * row_lcm : num * Nemo.divexact(row_lcm, Nemo.ZZ(den))
    end
  end
  return Z, lcms
end

function flint_reduce_zz_columns(N::Nemo.ZZMatrix, r::Int)
  r >= 2 || return N
  max_bits = 0
  m = Nemo.nrows(N)
  for j in 1:r, i in 1:m
    v = N[i, j]
    iszero(v) && continue
    b = Nemo.nbits(v)
    b > max_bits && (max_bits = b)
  end
  max_bits > 32 || return N
  Nt = Nemo.zero_matrix(Nemo.ZZ, r, m)
  for j in 1:r, i in 1:m
    Nt[j, i] = N[i, j]
  end
  return transpose(Nemo.lll(Nt))
end

function flint_primitive_real_col(
  N::Nemo.ZZMatrix, col::Int, ::Type{Rational{I}}
) where {I<:Integer}
  n = Nemo.nrows(N)
  g = zero(Nemo.ZZ)
  last_sign = 1
  for i in 1:n
    v = N[i, col]
    iszero(v) && continue
    g = iszero(g) ? abs(v) : gcd(g, abs(v))
    last_sign = v < 0 ? -1 : 1
  end
  out = Vector{Rational{I}}(undef, n)
  denom = last_sign < 0 ? -g : g
  for i in 1:n
    v = N[i, col]
    out[i] = if iszero(v)
      zero(Rational{I})
    else
      Rational{I}(flint_from_zz(I, Nemo.divexact(v, denom)), one(I))
    end
  end
  return out
end

function exact_rref!(M::Matrix{T}, ncols::Int=size(M, 2)) where {T}
  m, total = size(M)
  pivots = Int[]
  row = 1
  for col in 1:ncols
    pivot = findfirst(i -> !iszero(M[i, col]), row:m)
    isnothing(pivot) && continue
    pivot += row - 1
    if pivot != row
      for j in col:total
        M[row, j], M[pivot, j] = M[pivot, j], M[row, j]
      end
    end
    inv_scale = inv(M[row, col])
    M[row, col] = one(T)
    for j in (col + 1):total
      iszero(M[row, j]) || (M[row, j] *= inv_scale)
    end
    for i in 1:m
      i == row && continue
      factor = M[i, col]
      iszero(factor) && continue
      M[i, col] = zero(T)
      for j in (col + 1):total
        iszero(M[row, j]) || (M[i, j] -= factor * M[row, j])
      end
    end
    push!(pivots, col)
    row += 1
    row > m && break
  end
  return pivots
end

function rref_nullspace_cols(M::Matrix{T}, pivots::Vector{Int}, n::Int) where {T}
  is_pivot = falses(n)
  for col in pivots
    is_pivot[col] = true
  end
  kernel = Vector{T}[]
  for free in 1:n
    is_pivot[free] && continue
    v = exact_zeros(T, n)
    v[free] = one(T)
    for (row, pcol) in pairs(pivots)
      iszero(M[row, free]) || (v[pcol] = -M[row, free])
    end
    push!(kernel, v)
  end
  return kernel
end

function exact_mul_julia(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  m, k = size(A)
  n = size(B, 2)
  C = exact_zeros(T, m, n)
  for j in 1:n, l in 1:k
    b = B[l, j]
    iszero(b) && continue
    for i in 1:m
      a = A[i, l]
      iszero(a) || (C[i, j] += a * b)
    end
  end
  return C
end

"""
    ExactSpectrahedra.exact_mul(A::AbstractMatrix, B::AbstractMatrix) -> Matrix
    ExactSpectrahedra.exact_mul(A::AbstractMatrix, x::AbstractVector) -> Vector
    ExactSpectrahedra.exact_mul(A::AbstractMatrix, B::AbstractMatrix, C::AbstractMatrix) -> Matrix

Compute an exact matrix or matrix-vector product without floating-point rounding.

# Examples

```jldoctest
julia> R = Rational{BigInt};

julia> ExactSpectrahedra.exact_mul(R[1 2; 3 4], R[5; 6]) == R[17; 39]
true
```
"""
function exact_mul(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  size(A, 2) == size(B, 1) ||
    throw(DimensionMismatch("incompatible dimensions $(size(A)) and $(size(B))"))
  m, k = size(A)
  n = size(B, 2)
  flint_should_mul(T, m, k, n) && return flint_mul(A, B)
  return exact_mul_julia(A, B)
end

function exact_mul(A::AbstractMatrix{T}, x::AbstractVector{T}) where {T}
  size(A, 2) == length(x) ||
    throw(DimensionMismatch("incompatible dimensions $(size(A)) and $(length(x))"))
  m, k = size(A)
  y = exact_zeros(T, m)
  for l in 1:k
    xl = x[l]
    iszero(xl) && continue
    for i in 1:m
      a = A[i, l]
      iszero(a) || (y[i] += a * xl)
    end
  end
  return y
end

function exact_mul(A::AbstractMatrix, B::AbstractMatrix, C::AbstractMatrix)
  return exact_mul(exact_mul(A, B), C)
end

function flint_mul(A::AbstractMatrix{R}, B::AbstractMatrix{R}) where {R<:Rational}
  C = flint_to_qq(A) * flint_to_qq(B)
  m, n = size(A, 1), size(B, 2)
  return R[flint_from_qq(R, C[i, j]) for i in 1:m, j in 1:n]
end

function flint_mul(
  A::AbstractMatrix{Complex{R}}, B::AbstractMatrix{Complex{R}}
) where {R<:Rational}
  Ar, Ai, has_ai = split_complex_qq(A)
  Br, Bi, has_bi = split_complex_qq(B)
  Cr = has_ai && has_bi ? Ar * Br - Ai * Bi : Ar * Br
  Ci = if has_ai && has_bi
    Ar * Bi + Ai * Br
  elseif has_ai
    Ai * Br
  elseif has_bi
    Ar * Bi
  else
    nothing
  end
  m, n = size(A, 1), size(B, 2)
  if isnothing(Ci)
    return Complex{R}[
      Complex{R}(flint_from_qq(R, Cr[i, j]), zero(R)) for i in 1:m, j in 1:n
    ]
  end
  return Complex{R}[
    Complex{R}(flint_from_qq(R, Cr[i, j]), flint_from_qq(R, Ci[i, j])) for
    i in 1:m, j in 1:n
  ]
end

"""
    ExactSpectrahedra.exact_solve(A::AbstractMatrix, B::AbstractVecOrMat)

Solve the square full-rank exact linear system ``A X = B`` without mutating `A` or `B`.
Throws `ArgumentError` if `A` is singular.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> A = Q[1 1im; 0 2]; b = Q[3, 4];

julia> A * ExactSpectrahedra.exact_solve(A, b) == b
true
```
"""
function exact_solve(A::AbstractMatrix{T}, B::AbstractVecOrMat{T}) where {T}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("expected a square matrix, got $(size(A))"))
  size(B, 1) == n ||
    throw(DimensionMismatch("incompatible right-hand side size $(size(B))"))
  n == 0 && return copy(B)
  flint_use_linear(T, n, n) && return flint_solve(A, B)
  ncols = size(B, 2)
  M = Matrix{T}(undef, n, n + ncols)
  M[:, 1:n] = A
  M[:, (n + 1):(n + ncols)] = B
  pivots = exact_rref!(M, n)
  length(pivots) == n || throw(ArgumentError("exact linear system is singular"))
  return B isa AbstractVector ? M[:, n + 1] : M[:, (n + 1):(n + ncols)]
end

"""
    ExactSpectrahedra.flint_solve(A::AbstractMatrix, B::AbstractVecOrMat)

Backend hook called by [`exact_solve`](@ref) when [`ExactSpectrahedra.flint_use_linear`](@ref)
returns `true`. Must return the exact solution to ``A X = B`` or throw `ArgumentError` when
`A` is singular.
"""
function flint_solve(A::AbstractMatrix{R}, B::AbstractVecOrMat{R}) where {R<:Rational}
  n = size(A, 1)
  ncols = size(B, 2)
  Bq = Nemo.zero_matrix(Nemo.QQ, n, ncols)
  for j in 1:ncols, i in 1:n
    v = B[i, j]
    iszero(v) || (Bq[i, j] = Nemo.QQ(v))
  end
  ok, Xq, Kq = Nemo.can_solve_with_solution_and_kernel(flint_to_qq(A), Bq; side=:right)
  (ok && Nemo.ncols(Kq) == 0) || throw(ArgumentError("exact linear system is singular"))
  out = similar(B, R)
  for j in 1:ncols, i in 1:n
    out[i, j] = flint_from_qq(R, Xq[i, j])
  end
  return out
end

function flint_solve(
  A::AbstractMatrix{Complex{R}}, B::AbstractVecOrMat{Complex{R}}
) where {R<:Rational}
  return unrealify_rhs(flint_solve(realify_matrix(A), realify_rhs(B)))
end

function exact_rref_solve_impl(
  A::AbstractMatrix{T}, b::AbstractVector{T}, need_nullspace::Bool
) where {T}
  m, n = size(A)
  length(b) == m || throw(DimensionMismatch("incompatible linear system"))
  if m == 0
    Z_full = need_nullspace ? Matrix{T}(LinearAlgebra.I, n, n) : exact_zeros(T, n, 0)
    return true, exact_zeros(T, n), Z_full
  end
  if n == 0
    return all(iszero, b), T[], exact_zeros(T, 0, 0)
  end
  flint_use_linear(T, m, n) && return flint_rref_solve(A, b, need_nullspace)
  M = Matrix{T}(undef, m, n + 1)
  M[:, 1:n] = A
  M[:, n + 1] = b
  pivots = exact_rref!(M, n)
  for i in (length(pivots) + 1):m
    iszero(M[i, n + 1]) || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
  end
  x = exact_zeros(T, n)
  for (row, col) in pairs(pivots)
    x[col] = M[row, n + 1]
  end
  need_nullspace || return true, x, exact_zeros(T, n, 0)
  return true, x, exact_columns(T, n, rref_nullspace_cols(M, pivots, n))
end

"""
    ExactSpectrahedra.exact_particular_solve(A::AbstractMatrix, b::AbstractVector) -> (ok::Bool, x::Vector)

Find one exact solution `x` to ``A x = b`` without computing the nullspace of `A`.
Returns `(false, zero_vector)` if the system is inconsistent.

# Examples

```jldoctest
julia> R = Rational{BigInt};

julia> ok, x = ExactSpectrahedra.exact_particular_solve(R[1 2 3; 2 4 6], R[4, 8]);

julia> ok && R[1 2 3; 2 4 6] * x == R[4, 8]
true
```
"""
function exact_particular_solve(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T}
  ok, x, _ = exact_rref_solve_impl(A, b, false)
  return ok, x
end

"""
    ExactSpectrahedra.exact_rref_solve(A::AbstractMatrix, b::AbstractVector) -> (ok::Bool, x::Vector, Z::Matrix)

Solve the exact linear system ``A y = b``, returning a particular solution `x` and a matrix
`Z` whose columns form an exact basis of ``\\ker(A)``. Returns `ok == false` if the system
has no solution.

# Examples

```jldoctest
julia> R = Rational{BigInt};

julia> ok, x, Z = ExactSpectrahedra.exact_rref_solve(R[1 2; 2 4], R[3, 6]);

julia> ok && R[1 2; 2 4] * x == R[3, 6] && all(iszero, R[1 2; 2 4] * Z) && size(Z, 2) == 1
true
```
"""
function exact_rref_solve(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T}
  return exact_rref_solve_impl(A, b, true)
end

"""
    ExactSpectrahedra.flint_rref_solve(A::AbstractMatrix, b::AbstractVector, need_nullspace::Bool=true)

Backend hook called by [`exact_rref_solve`](@ref) and [`exact_particular_solve`](@ref) when
[`ExactSpectrahedra.flint_use_linear`](@ref) returns `true`. Returns `(ok, x, Z)`.
"""
function flint_rref_solve(
  A::AbstractMatrix{R}, b::AbstractVector{R}, need_nullspace::Bool=true
) where {R<:Rational}
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :)) || !iszero(b[i])]
  if isempty(nz_rows)
    Z_full = need_nullspace ? Matrix{R}(LinearAlgebra.I, n, n) : exact_zeros(R, n, 0)
    return true, exact_zeros(R, n), Z_full
  end
  rows = length(nz_rows)
  Anz = rows == m ? A : A[nz_rows, :]
  bnz = rows == m ? b : b[nz_rows]
  Zmat, lcms = flint_rowwise_zz(Anz)
  Aq = Nemo.change_base_ring(Nemo.QQ, Zmat)
  bq = Nemo.zero_matrix(Nemo.QQ, rows, 1)
  for i in 1:rows
    v = bnz[i]
    iszero(v) || (bq[i, 1] = Nemo.QQ(v) * lcms[i])
  end
  ok, xq = Nemo.can_solve_with_solution(Aq, bq; side=:right)
  ok || return false, exact_zeros(R, n), exact_zeros(R, n, 0)
  x = R[flint_from_qq(R, xq[j, 1]) for j in 1:n]
  need_nullspace || return true, x, exact_zeros(R, n, 0)
  r, N = Nemo.nullspace_right_rational(Zmat)
  Nred = flint_reduce_zz_columns(N, r)
  return true,
  x,
  exact_columns(R, n, Vector{R}[flint_primitive_real_col(Nred, col, R) for col in 1:r])
end

function flint_rref_solve(
  A::AbstractMatrix{Complex{R}}, b::AbstractVector{Complex{R}}, need_nullspace::Bool=true
) where {R<:Rational}
  T = Complex{R}
  n = size(A, 2)
  ok, xr, Zr = flint_rref_solve(realify_matrix(A), realify_rhs(b), need_nullspace)
  ok || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
  x = unrealify_rhs(xr)
  need_nullspace || return true, x, exact_zeros(T, n, 0)
  real_cols = Vector{R}[Zr[:, j] for j in axes(Zr, 2)]
  return true, x, exact_columns(T, n, complex_null_from_real(real_cols))
end

"""
    ExactSpectrahedra.exact_nullspace(A::AbstractMatrix) -> Vector{Vector}

Compute an exact basis of the right nullspace ``\\ker(A)``.

# Examples

```jldoctest
julia> R = Rational{BigInt};

julia> A = R[1 2 3; 2 4 6];

julia> ker = ExactSpectrahedra.exact_nullspace(A);

julia> length(ker) == 2 && all(v -> all(iszero, A * v), ker)
true
```
"""
function exact_nullspace(A::AbstractMatrix{T}) where {T}
  m, n = size(A)
  n == 0 && return Vector{T}[]
  m == 0 && return exact_unit_basis(T, n)
  flint_use_linear(T, m, n) && return flint_nullspace(A)
  M = Matrix{T}(A)
  pivots = exact_rref!(M, n)
  return rref_nullspace_cols(M, pivots, n)
end

"""
    ExactSpectrahedra.flint_nullspace(A::AbstractMatrix) -> Vector{Vector}

Backend hook called by [`exact_nullspace`](@ref) when
[`ExactSpectrahedra.flint_use_linear`](@ref) returns `true`.
"""
function flint_nullspace(A::AbstractMatrix{R}) where {R<:Rational}
  Zmat, _ = flint_rowwise_zz(A)
  r, N = Nemo.nullspace_right_rational(Zmat)
  return Vector{R}[flint_primitive_real_col(N, col, R) for col in 1:r]
end

function flint_nullspace(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  return complex_null_from_real(flint_nullspace(realify_matrix(A)))
end

"""
    ExactSpectrahedra.exact_row_basis(A::AbstractMatrix) -> Vector{Int}

Return pivot row indices forming a basis of the row space of `A`.

# Examples

```jldoctest
julia> R = Rational{BigInt};

julia> ExactSpectrahedra.exact_row_basis(R[1 2; 2 4; 0 1; 1 3])
2-element Vector{Int64}:
 1
 3
```
"""
function exact_row_basis(A::AbstractMatrix{T}) where {T}
  m, n = size(A)
  (m == 0 || n == 0) && return Int[]
  flint_use_linear(T, m, n) && return flint_row_basis(A)
  Mt = Matrix{T}(transpose(A))
  return exact_rref!(Mt, m)
end

"""
    ExactSpectrahedra.flint_row_basis(A::AbstractMatrix) -> Vector{Int}

Backend hook called by [`exact_row_basis`](@ref) when
[`ExactSpectrahedra.flint_use_linear`](@ref) returns `true`.
"""
function flint_row_basis(A::AbstractMatrix{R}) where {R<:Rational}
  rk, Rmat = Nemo.rref(transpose(flint_to_qq(A)))
  rows = Int[]
  m = size(A, 1)
  col = 1
  for i in 1:rk
    while col <= m && iszero(Rmat[i, col])
      col += 1
    end
    col <= m && push!(rows, col)
    col += 1
  end
  return rows
end

function flint_row_basis(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  return unique!(Int[(c + 1) ÷ 2 for c in flint_row_basis(realify_matrix(A))])
end

function embed_subvector(v::AbstractVector{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n)
  out[sub] = v
  return out
end

function embed_submatrix(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, n)
  out[sub, sub] = M
  return out
end

function embed_subcolumns(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, size(M, 2))
  out[sub, :] = M
  return out
end

function connected_components(visit_neighbors!::F, n::Int) where {F}
  visited = falses(n)
  components = Vector{Int}[]
  queue = Int[]
  for start in 1:n
    visited[start] && continue
    visited[start] = true
    comp = Int[start]
    empty!(queue)
    push!(queue, start)
    head = 1
    while head <= length(queue)
      u = queue[head]
      head += 1
      visit_neighbors!(u) do v
        if !visited[v]
          visited[v] = true
          push!(comp, v)
          push!(queue, v)
        end
      end
    end
    sort!(comp)
    push!(components, comp)
  end
  return components
end
