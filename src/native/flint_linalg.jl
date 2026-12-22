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
        w[i] -= f * brow[i]
      end
    end
    p = findfirst(!iszero, w)
    isnothing(p) && continue
    inv_p = inv(w[p])
    for i in eachindex(w)
      w[i] *= inv_p
    end
    push!(pivots, p)
    push!(basis_rows, w)
    push!(selected, v)
  end
  return selected
end

function flint_from_zz(::Type{I}, z::Nemo.ZZRingElem) where {I<:Integer}
  return I === BigInt ? BigInt(z) : I(z)
end

function flint_from_qq(::Type{Rational{I}}, q::Nemo.QQFieldElem) where {I<:Integer}
  return Rational{I}(flint_from_zz(I, numerator(q)), flint_from_zz(I, denominator(q)))
end

flint_use_linear(::Type{T}, m::Int, n::Int) where {T} = false
function flint_use_linear(::Type{R}, m::Int, n::Int) where {R<:Rational}
  return m >= 2 && n >= 2
end
function flint_use_linear(::Type{Complex{R}}, m::Int, n::Int) where {R<:Rational}
  return m >= 2 && n >= 2
end

flint_should_mul(::Type{T}, m::Int, k::Int, n::Int) where {T} = false
function flint_should_mul(::Type{R}, m::Int, k::Int, n::Int) where {R<:Rational}
  return m * k * n >= 256
end
function flint_should_mul(::Type{Complex{R}}, m::Int, k::Int, n::Int) where {R<:Rational}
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

function flint_to_realified_qq(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  M = Nemo.zero_matrix(Nemo.QQ, 2 * m, 2 * n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    re = real(v)
    imv = imag(v)
    if !iszero(re)
      qre = Nemo.QQ(re)
      M[2 * i - 1, 2 * j - 1] = qre
      M[2 * i, 2 * j] = qre
    end
    if !iszero(imv)
      qim = Nemo.QQ(imv)
      M[2 * i - 1, 2 * j] = -qim
      M[2 * i, 2 * j - 1] = qim
    end
  end
  return M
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

function flint_realified_rowwise_zz(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  Z = Nemo.zero_matrix(Nemo.ZZ, 2 * m, 2 * n)
  lcms = Vector{Nemo.ZZRingElem}(undef, m)
  for i in 1:m
    row_lcm = one(Nemo.ZZ)
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      re = real(v)
      imv = imag(v)
      iszero(re) ||
        isone(denominator(re)) ||
        (row_lcm = lcm(row_lcm, Nemo.ZZ(denominator(re))))
      iszero(imv) ||
        isone(denominator(imv)) ||
        (row_lcm = lcm(row_lcm, Nemo.ZZ(denominator(imv))))
    end
    lcms[i] = row_lcm
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      re = real(v)
      imv = imag(v)
      if !iszero(re)
        zre = if isone(denominator(re))
          Nemo.ZZ(numerator(re)) * row_lcm
        else
          Nemo.ZZ(numerator(re)) * Nemo.divexact(row_lcm, Nemo.ZZ(denominator(re)))
        end
        Z[2 * i - 1, 2 * j - 1] = zre
        Z[2 * i, 2 * j] = zre
      end
      if !iszero(imv)
        zim = if isone(denominator(imv))
          Nemo.ZZ(numerator(imv)) * row_lcm
        else
          Nemo.ZZ(numerator(imv)) * Nemo.divexact(row_lcm, Nemo.ZZ(denominator(imv)))
        end
        Z[2 * i - 1, 2 * j] = -zim
        Z[2 * i, 2 * j - 1] = zim
      end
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

function flint_complex_null_columns(
  N::Nemo.ZZMatrix, r::Int, n::Int, ::Type{Rational{I}}
) where {I<:Integer}
  T = Complex{Rational{I}}
  target = r ÷ 2
  target == 0 && return Vector{T}[]
  raw = Vector{Vector{T}}(undef, r)
  for c in 1:r
    g = zero(Nemo.ZZ)
    for i in 1:(2 * n)
      v = N[i, c]
      iszero(v) && continue
      g = iszero(g) ? abs(v) : gcd(g, abs(v))
    end
    vec_c = Vector{T}(undef, n)
    for i in 1:n
      vre = N[2 * i - 1, c]
      vim = N[2 * i, c]
      re = if iszero(vre)
        zero(Rational{I})
      else
        Rational{I}(flint_from_zz(I, Nemo.divexact(vre, g)), one(I))
      end
      imv = if iszero(vim)
        zero(Rational{I})
      else
        Rational{I}(flint_from_zz(I, Nemo.divexact(vim, g)), one(I))
      end
      vec_c[i] = T(re, imv)
    end
    raw[c] = vec_c
  end
  return exact_select_independent_vectors(raw, target)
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
    scale = M[row, col]
    M[row, col] = one(T)
    for j in (col + 1):total
      iszero(M[row, j]) || (M[row, j] /= scale)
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

function exact_mul(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  size(A, 2) == size(B, 1) ||
    throw(DimensionMismatch("incompatible dimensions $(size(A)) and $(size(B))"))
  m, k = size(A)
  n = size(B, 2)
  flint_should_mul(T, m, k, n) && return flint_mul(A, B)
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
  out = Matrix{R}(undef, m, n)
  for j in 1:n, i in 1:m
    out[i, j] = flint_from_qq(R, C[i, j])
  end
  return out
end

function flint_mul(
  A::AbstractMatrix{Complex{R}}, B::AbstractMatrix{Complex{R}}
) where {R<:Rational}
  m, k = size(A)
  n = size(B, 2)
  Ar = Nemo.zero_matrix(Nemo.QQ, m, k)
  Ai = Nemo.zero_matrix(Nemo.QQ, m, k)
  has_ai = false
  for j in 1:k, i in 1:m
    v = A[i, j]
    iszero(real(v)) || (Ar[i, j] = Nemo.QQ(real(v)))
    if !iszero(imag(v))
      Ai[i, j] = Nemo.QQ(imag(v))
      has_ai = true
    end
  end
  Br = Nemo.zero_matrix(Nemo.QQ, k, n)
  Bi = Nemo.zero_matrix(Nemo.QQ, k, n)
  has_bi = false
  for j in 1:n, i in 1:k
    v = B[i, j]
    iszero(real(v)) || (Br[i, j] = Nemo.QQ(real(v)))
    if !iszero(imag(v))
      Bi[i, j] = Nemo.QQ(imag(v))
      has_bi = true
    end
  end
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
  out = Matrix{Complex{R}}(undef, m, n)
  for j in 1:n, i in 1:m
    re = flint_from_qq(R, Cr[i, j])
    imv = isnothing(Ci) ? zero(R) : flint_from_qq(R, Ci[i, j])
    out[i, j] = Complex{R}(re, imv)
  end
  return out
end

function exact_solve(A::AbstractMatrix{T}, B::AbstractVecOrMat{T}) where {T}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("expected a square matrix, got $(size(A))"))
  size(B, 1) == n ||
    throw(DimensionMismatch("incompatible right-hand side size $(size(B))"))
  n == 0 && return copy(B)
  flint_use_linear(T, n, n) && return flint_solve(A, B)
  ncols = B isa AbstractVector ? 1 : size(B, 2)
  M = Matrix{T}(undef, n, n + ncols)
  M[:, 1:n] = A
  if B isa AbstractVector
    M[:, n + 1] = B
  else
    M[:, (n + 1):(n + ncols)] = B
  end
  pivots = exact_rref!(M, n)
  length(pivots) == n || throw(ArgumentError("exact linear system is singular"))
  return B isa AbstractVector ? M[:, n + 1] : M[:, (n + 1):(n + ncols)]
end

function flint_solve(A::AbstractMatrix{R}, B::AbstractVecOrMat{R}) where {R<:Rational}
  n = size(A, 1)
  ncols = B isa AbstractVector ? 1 : size(B, 2)
  Aq = flint_to_qq(A)
  Bq = Nemo.zero_matrix(Nemo.QQ, n, ncols)
  if B isa AbstractVector
    for i in 1:n
      iszero(B[i]) || (Bq[i, 1] = Nemo.QQ(B[i]))
    end
  else
    for j in 1:ncols, i in 1:n
      iszero(B[i, j]) || (Bq[i, j] = Nemo.QQ(B[i, j]))
    end
  end
  ok, Xq = Nemo.can_solve_with_solution(Aq, Bq; side=:right)
  ok || throw(ArgumentError("exact linear system is singular"))
  if B isa AbstractVector
    return R[flint_from_qq(R, Xq[i, 1]) for i in 1:n]
  end
  out = Matrix{R}(undef, n, ncols)
  for j in 1:ncols, i in 1:n
    out[i, j] = flint_from_qq(R, Xq[i, j])
  end
  return out
end

function flint_solve(
  A::AbstractMatrix{Complex{R}}, B::AbstractVecOrMat{Complex{R}}
) where {R<:Rational}
  n = size(A, 1)
  ncols = B isa AbstractVector ? 1 : size(B, 2)
  Aq = flint_to_realified_qq(A)
  Bq = Nemo.zero_matrix(Nemo.QQ, 2 * n, ncols)
  if B isa AbstractVector
    for i in 1:n
      v = B[i]
      iszero(real(v)) || (Bq[2 * i - 1, 1] = Nemo.QQ(real(v)))
      iszero(imag(v)) || (Bq[2 * i, 1] = Nemo.QQ(imag(v)))
    end
  else
    for j in 1:ncols, i in 1:n
      v = B[i, j]
      iszero(real(v)) || (Bq[2 * i - 1, j] = Nemo.QQ(real(v)))
      iszero(imag(v)) || (Bq[2 * i, j] = Nemo.QQ(imag(v)))
    end
  end
  ok, Xq = Nemo.can_solve_with_solution(Aq, Bq; side=:right)
  ok || throw(ArgumentError("exact linear system is singular"))
  if B isa AbstractVector
    return Complex{R}[
      Complex{R}(flint_from_qq(R, Xq[2 * i - 1, 1]), flint_from_qq(R, Xq[2 * i, 1])) for
      i in 1:n
    ]
  end
  out = Matrix{Complex{R}}(undef, n, ncols)
  for j in 1:ncols, i in 1:n
    out[i, j] = Complex{R}(
      flint_from_qq(R, Xq[2 * i - 1, j]), flint_from_qq(R, Xq[2 * i, j])
    )
  end
  return out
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
  is_pivot = falses(n)
  for col in pivots
    is_pivot[col] = true
  end
  free_cols = Int[col for col in 1:n if !is_pivot[col]]
  Z = exact_zeros(T, n, length(free_cols))
  for (k, free_col) in pairs(free_cols)
    Z[free_col, k] = one(T)
    for (row, pcol) in pairs(pivots)
      v = M[row, free_col]
      iszero(v) || (Z[pcol, k] = -v)
    end
  end
  return true, x, Z
end

function exact_particular_solve(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T}
  ok, x, _ = exact_rref_solve_impl(A, b, false)
  return ok, x
end

function exact_rref_solve(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T}
  return exact_rref_solve_impl(A, b, true)
end

function flint_rref_solve(
  A::AbstractMatrix{R}, b::AbstractVector{R}, need_nullspace::Bool=true
) where {R<:Rational}
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :)) || !iszero(b[i])]
  if isempty(nz_rows)
    Z_full = need_nullspace ? Matrix{R}(LinearAlgebra.I, n, n) : exact_zeros(R, n, 0)
    return true, exact_zeros(R, n), Z_full
  end
  Anz = A[nz_rows, :]
  bnz = b[nz_rows]
  rows = length(nz_rows)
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
  Z = exact_zeros(R, n, r)
  for col in 1:r
    Z[:, col] = flint_primitive_real_col(Nred, col, R)
  end
  return true, x, Z
end

function flint_rref_solve(
  A::AbstractMatrix{Complex{R}}, b::AbstractVector{Complex{R}}, need_nullspace::Bool=true
) where {R<:Rational}
  T = Complex{R}
  m, n = size(A)
  nz_rows = Int[i for i in 1:m if any(!iszero, view(A, i, :)) || !iszero(b[i])]
  if isempty(nz_rows)
    Z_full = need_nullspace ? Matrix{T}(LinearAlgebra.I, n, n) : exact_zeros(T, n, 0)
    return true, exact_zeros(T, n), Z_full
  end
  Anz = A[nz_rows, :]
  bnz = b[nz_rows]
  rows = length(nz_rows)
  Zmat, lcms = flint_realified_rowwise_zz(Anz)
  Aq = Nemo.change_base_ring(Nemo.QQ, Zmat)
  bq = Nemo.zero_matrix(Nemo.QQ, 2 * rows, 1)
  for i in 1:rows
    v = bnz[i]
    iszero(real(v)) || (bq[2 * i - 1, 1] = Nemo.QQ(real(v)) * lcms[i])
    iszero(imag(v)) || (bq[2 * i, 1] = Nemo.QQ(imag(v)) * lcms[i])
  end
  ok, xq = Nemo.can_solve_with_solution(Aq, bq; side=:right)
  ok || return false, exact_zeros(T, n), exact_zeros(T, n, 0)
  x = T[T(flint_from_qq(R, xq[2 * j - 1, 1]), flint_from_qq(R, xq[2 * j, 1])) for j in 1:n]
  need_nullspace || return true, x, exact_zeros(T, n, 0)
  r, N = Nemo.nullspace_right_rational(Zmat)
  cols = flint_complex_null_columns(N, r, n, R)
  return true, x, exact_columns(T, n, cols)
end

function exact_nullspace(A::AbstractMatrix{T}) where {T}
  m, n = size(A)
  n == 0 && return Vector{T}[]
  if m == 0
    return [Vector{T}(Matrix{T}(LinearAlgebra.I, n, n)[:, j]) for j in 1:n]
  end
  if flint_use_linear(T, m, n)
    return flint_nullspace(A)
  end
  M = copy(Matrix{T}(A))
  pivots = exact_rref!(M, n)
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
      M[row, free] == zero(T) || (v[pcol] = -M[row, free])
    end
    push!(kernel, v)
  end
  return kernel
end

function flint_nullspace(A::AbstractMatrix{R}) where {R<:Rational}
  Zmat, _ = flint_rowwise_zz(A)
  r, N = Nemo.nullspace_right_rational(Zmat)
  return Vector{R}[flint_primitive_real_col(N, col, R) for col in 1:r]
end

function flint_nullspace(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  Zmat, _ = flint_realified_rowwise_zz(A)
  r, N = Nemo.nullspace_right_rational(Zmat)
  return flint_complex_null_columns(N, r, size(A, 2), R)
end

function exact_row_basis(A::AbstractMatrix{T}) where {T}
  m, n = size(A)
  (m == 0 || n == 0) && return Int[]
  if flint_use_linear(T, m, n)
    return flint_row_basis(A)
  end
  Mt = Matrix{T}(transpose(A))
  return exact_rref!(Mt, m)
end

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
  rk, Rmat = Nemo.rref(transpose(flint_to_realified_qq(A)))
  rows = Int[]
  m = size(A, 1)
  col = 1
  for i in 1:rk
    while col <= 2 * m && iszero(Rmat[i, col])
      col += 1
    end
    if col <= 2 * m
      idx = (col + 1) ÷ 2
      (isempty(rows) || rows[end] != idx) && push!(rows, idx)
    end
    col += 1
  end
  return rows
end
