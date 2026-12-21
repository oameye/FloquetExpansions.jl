function flint_from_zz(::Type{I}, z::Nemo.ZZRingElem) where {I<:Integer}
  return I(z)
end

function flint_from_qq(::Type{Rational{I}}, q::Nemo.QQFieldElem) where {I<:Integer}
  return Rational{I}(I(numerator(q)) // I(denominator(q)))
end

function flint_to_qq(A::AbstractMatrix{<:Rational})
  m, n = size(A)
  M = Nemo.zero_matrix(Nemo.QQ, m, n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    iszero(v) || (M[i, j] = Nemo.QQ(v))
  end
  return M
end

function flint_from_qq_matrix(M::Nemo.QQMatrix, ::Type{R}) where {R<:Rational}
  m, n = size(M)
  out = exact_zeros(R, m, n)
  for j in 1:n, i in 1:m
    v = M[i, j]
    iszero(v) || (out[i, j] = flint_from_qq(R, v))
  end
  return out
end

function flint_to_rowwise_zz(A::AbstractMatrix{<:Rational})
  m, n = size(A)
  Z = Nemo.zero_matrix(Nemo.ZZ, m, n)
  for i in 1:m
    row_lcm = one(Nemo.ZZ)
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      d = denominator(v)
      isone(d) || (row_lcm = Nemo.lcm(row_lcm, Nemo.ZZ(d)))
    end
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      num = Nemo.ZZ(numerator(v))
      den = denominator(v)
      Z[i, j] = isone(den) ? num * row_lcm : num * Nemo.divexact(row_lcm, Nemo.ZZ(den))
    end
  end
  return Z
end

function flint_to_realified_qq(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  M = Nemo.zero_matrix(Nemo.QQ, 2 * m, 2 * n)
  for j in 1:n, i in 1:m
    v = A[i, j]
    iszero(v) && continue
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

function flint_to_realified_rowwise_zz(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  Z = Nemo.zero_matrix(Nemo.ZZ, 2 * m, 2 * n)
  for i in 1:m
    row_lcm = one(Nemo.ZZ)
    for j in 1:n
      v = A[i, j]
      iszero(v) && continue
      re = real(v)
      imv = imag(v)
      iszero(re) ||
        isone(denominator(re)) ||
        (row_lcm = Nemo.lcm(row_lcm, Nemo.ZZ(denominator(re))))
      iszero(imv) ||
        isone(denominator(imv)) ||
        (row_lcm = Nemo.lcm(row_lcm, Nemo.ZZ(denominator(imv))))
    end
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
  return Z
end

function flint_primitive_zz_column(
  N::Nemo.ZZMatrix, col::Int, ::Type{Rational{I}}
) where {I<:Integer}
  n = size(N, 1)
  pivot_val = zero(Nemo.ZZ)
  for i in n:-1:1
    v = N[i, col]
    if !iszero(v)
      pivot_val = v
      break
    end
  end
  vec_out = exact_zeros(Rational{I}, n)
  iszero(pivot_val) && return vec_out
  for i in 1:n
    v = N[i, col]
    iszero(v) && continue
    vec_out[i] = flint_from_qq(Rational{I}, Nemo.QQ(v, pivot_val))
  end
  return vec_out
end

function flint_primitive_complex_zz_column(
  N::Nemo.ZZMatrix, col::Int, ::Type{Rational{I}}
) where {I<:Integer}
  n = size(N, 1) ÷ 2
  pivot_val = zero(Nemo.ZZ)
  for i in n:-1:1
    vre = N[2 * i - 1, col]
    if !iszero(vre)
      pivot_val = vre
      break
    end
  end
  vec_out = exact_zeros(Complex{Rational{I}}, n)
  iszero(pivot_val) && return vec_out
  for i in 1:n
    vre = N[2 * i - 1, col]
    vim = N[2 * i, col]
    (iszero(vre) && iszero(vim)) && continue
    re =
      iszero(vre) ? zero(Rational{I}) : flint_from_qq(Rational{I}, Nemo.QQ(vre, pivot_val))
    imv =
      iszero(vim) ? zero(Rational{I}) : flint_from_qq(Rational{I}, Nemo.QQ(vim, pivot_val))
    vec_out[i] = Complex{Rational{I}}(re, imv)
  end
  return vec_out
end

function flint_nullspace(A::AbstractMatrix{R}) where {R<:Rational}
  m, n = size(A)
  if m == 0
    return Vector{R}[
      let v = exact_zeros(R, n)
        v[j] = one(R)
        v
      end for j in 1:n
    ]
  end
  n == 0 && return Vector{R}[]
  Z = flint_to_rowwise_zz(A)
  r, N = Nemo.nullspace_right_rational(Z)
  return Vector{R}[flint_primitive_zz_column(N, col, R) for col in 1:r]
end

function flint_nullspace(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  if m == 0
    return Vector{Complex{R}}[
      let v = exact_zeros(Complex{R}, n)
        v[j] = one(Complex{R})
        v
      end for j in 1:n
    ]
  end
  n == 0 && return Vector{Complex{R}}[]
  Z = flint_to_realified_rowwise_zz(A)
  r, N = Nemo.nullspace_right_rational(Z)
  return Vector{Complex{R}}[flint_primitive_complex_zz_column(N, col, R) for col in 1:2:r]
end

function flint_rref_solve(A::AbstractMatrix{R}, b::AbstractVector{R}) where {R<:Rational}
  total_rows, cols = size(A)
  nonzero = Int[
    r for r in 1:total_rows if !iszero(b[r]) || any(!iszero(A[r, c]) for c in 1:cols)
  ]
  rows = length(nonzero)
  if rows == 0
    return exact_zeros(R, cols), Matrix{R}(LinearAlgebra.I, cols, cols)
  end
  Anz = A[nonzero, :]
  bnz = b[nonzero]
  Aq = flint_to_qq(Anz)
  bq = Nemo.zero_matrix(Nemo.QQ, rows, 1)
  for i in 1:rows
    v = bnz[i]
    iszero(v) || (bq[i, 1] = Nemo.QQ(v))
  end
  ok, xq = Nemo.can_solve_with_solution(Aq, bq; side=:right)
  ok || return nothing
  x = exact_zeros(R, cols)
  for j in 1:cols
    v = xq[j, 1]
    iszero(v) || (x[j] = flint_from_qq(R, v))
  end
  r, N = Nemo.nullspace_right_rational(flint_to_rowwise_zz(Anz))
  Zmat = exact_zeros(R, cols, r)
  for col in 1:r
    Zmat[:, col] = flint_primitive_zz_column(N, col, R)
  end
  return x, Zmat
end

function flint_rref_solve(
  A::AbstractMatrix{Complex{R}}, b::AbstractVector{Complex{R}}
) where {R<:Rational}
  total_rows, cols = size(A)
  nonzero = Int[
    r for r in 1:total_rows if !iszero(b[r]) || any(!iszero(A[r, c]) for c in 1:cols)
  ]
  rows = length(nonzero)
  if rows == 0
    return exact_zeros(Complex{R}, cols), Matrix{Complex{R}}(LinearAlgebra.I, cols, cols)
  end
  Anz = A[nonzero, :]
  bnz = b[nonzero]
  Aq = flint_to_realified_qq(Anz)
  bq = Nemo.zero_matrix(Nemo.QQ, 2 * rows, 1)
  for i in 1:rows
    v = bnz[i]
    iszero(v) && continue
    iszero(real(v)) || (bq[2 * i - 1, 1] = Nemo.QQ(real(v)))
    iszero(imag(v)) || (bq[2 * i, 1] = Nemo.QQ(imag(v)))
  end
  ok, xq = Nemo.can_solve_with_solution(Aq, bq; side=:right)
  ok || return nothing
  x = exact_zeros(Complex{R}, cols)
  for j in 1:cols
    vre = xq[2 * j - 1, 1]
    vim = xq[2 * j, 1]
    (iszero(vre) && iszero(vim)) && continue
    x[j] = Complex{R}(
      iszero(vre) ? zero(R) : flint_from_qq(R, vre),
      iszero(vim) ? zero(R) : flint_from_qq(R, vim),
    )
  end
  r, N = Nemo.nullspace_right_rational(flint_to_realified_rowwise_zz(Anz))
  k = r ÷ 2
  Zmat = exact_zeros(Complex{R}, cols, k)
  for idx in 1:k
    Zmat[:, idx] = flint_primitive_complex_zz_column(N, 2 * idx - 1, R)
  end
  return x, Zmat
end

function flint_solve(A::AbstractMatrix{R}, B::AbstractVecOrMat{R}) where {R<:Rational}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("exact solve needs a square matrix"))
  n == 0 && return copy(B)
  Aq = flint_to_qq(A)
  isvec = B isa AbstractVector
  ncols = isvec ? 1 : size(B, 2)
  Bq = Nemo.zero_matrix(Nemo.QQ, n, ncols)
  if isvec
    for i in 1:n
      v = B[i]
      iszero(v) || (Bq[i, 1] = Nemo.QQ(v))
    end
  else
    for j in 1:ncols, i in 1:n
      v = B[i, j]
      iszero(v) || (Bq[i, j] = Nemo.QQ(v))
    end
  end
  Xq = try
    Nemo._solve_dixon(Aq, Bq)
  catch error
    error isa ErrorException && throw(ArgumentError("exact solve met a singular matrix"))
    rethrow()
  end
  if isvec
    x = exact_zeros(R, n)
    for i in 1:n
      v = Xq[i, 1]
      iszero(v) || (x[i] = flint_from_qq(R, v))
    end
    return x
  end
  return flint_from_qq_matrix(Xq, R)
end

function flint_solve(
  A::AbstractMatrix{Complex{R}}, B::AbstractVecOrMat{Complex{R}}
) where {R<:Rational}
  n = size(A, 1)
  size(A, 2) == n || throw(DimensionMismatch("exact solve needs a square matrix"))
  n == 0 && return copy(B)
  Aq = flint_to_realified_qq(A)
  isvec = B isa AbstractVector
  ncols = isvec ? 1 : size(B, 2)
  Bq = Nemo.zero_matrix(Nemo.QQ, 2 * n, ncols)
  if isvec
    for i in 1:n
      v = B[i]
      iszero(v) && continue
      iszero(real(v)) || (Bq[2 * i - 1, 1] = Nemo.QQ(real(v)))
      iszero(imag(v)) || (Bq[2 * i, 1] = Nemo.QQ(imag(v)))
    end
  else
    for j in 1:ncols, i in 1:n
      v = B[i, j]
      iszero(v) && continue
      iszero(real(v)) || (Bq[2 * i - 1, j] = Nemo.QQ(real(v)))
      iszero(imag(v)) || (Bq[2 * i, j] = Nemo.QQ(imag(v)))
    end
  end
  Xq = try
    Nemo._solve_dixon(Aq, Bq)
  catch error
    error isa ErrorException && throw(ArgumentError("exact solve met a singular matrix"))
    rethrow()
  end
  if isvec
    x = exact_zeros(Complex{R}, n)
    for i in 1:n
      vre = Xq[2 * i - 1, 1]
      vim = Xq[2 * i, 1]
      (iszero(vre) && iszero(vim)) && continue
      x[i] = Complex{R}(
        iszero(vre) ? zero(R) : flint_from_qq(R, vre),
        iszero(vim) ? zero(R) : flint_from_qq(R, vim),
      )
    end
    return x
  end
  X = exact_zeros(Complex{R}, n, ncols)
  for j in 1:ncols, i in 1:n
    vre = Xq[2 * i - 1, j]
    vim = Xq[2 * i, j]
    (iszero(vre) && iszero(vim)) && continue
    X[i, j] = Complex{R}(
      iszero(vre) ? zero(R) : flint_from_qq(R, vre),
      iszero(vim) ? zero(R) : flint_from_qq(R, vim),
    )
  end
  return X
end

function flint_row_basis(A::AbstractMatrix{R}) where {R<:Rational}
  m, n = size(A)
  (m == 0 || n == 0) && return Int[]
  rk, Rmat = Nemo.rref(transpose(flint_to_qq(A)))
  selected = Int[]
  col = 1
  for r in 1:rk
    while col <= m && iszero(Rmat[r, col])
      col += 1
    end
    col <= m || break
    push!(selected, col)
    col += 1
  end
  return selected
end

function flint_row_basis(A::AbstractMatrix{Complex{R}}) where {R<:Rational}
  m, n = size(A)
  (m == 0 || n == 0) && return Int[]
  rk, Rmat = Nemo.rref(transpose(flint_to_realified_qq(A)))
  selected = Int[]
  col = 1
  for r in 1:rk
    while col <= 2 * m && iszero(Rmat[r, col])
      col += 1
    end
    col <= 2 * m || break
    isodd(col) && push!(selected, (col + 1) ÷ 2)
    col += 1
  end
  return selected
end

function flint_should_mul(A::AbstractMatrix{S}, B::AbstractMatrix{S}) where {S}
  m, k = size(A)
  n = size(B, 2)
  thresh = (S === Rational{BigInt} || S === Complex{Rational{BigInt}}) ? 3 : 6
  min(m, k, n) >= thresh || return false
  nnz_a = count(!iszero, A)
  nnz_b = count(!iszero, B)
  return (20 * nnz_a >= m * k) && (20 * nnz_b >= k * n)
end

function flint_mul(A::AbstractMatrix{R}, B::AbstractMatrix{R}) where {R<:Rational}
  return flint_from_qq_matrix(flint_to_qq(A) * flint_to_qq(B), R)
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
    iszero(v) && continue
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
    iszero(v) && continue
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
  out = exact_zeros(Complex{R}, m, n)
  if isnothing(Ci)
    for j in 1:n, i in 1:m
      v = Cr[i, j]
      iszero(v) || (out[i, j] = Complex{R}(flint_from_qq(R, v), zero(R)))
    end
  else
    for j in 1:n, i in 1:m
      vr = Cr[i, j]
      vi = Ci[i, j]
      (iszero(vr) && iszero(vi)) && continue
      out[i, j] = Complex{R}(
        iszero(vr) ? zero(R) : flint_from_qq(R, vr),
        iszero(vi) ? zero(R) : flint_from_qq(R, vi),
      )
    end
  end
  return out
end
