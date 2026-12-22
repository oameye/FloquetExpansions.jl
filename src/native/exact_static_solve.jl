struct FarkasCertificate{T}
  witness::Matrix{T}
  obstructed::Matrix{T}
  stage::Symbol
end

struct NativePositivityError{C} <: Exception
  message::String
  certificate::C
  failed_order::Int
end

function NativePositivityError(message::String)
  return NativePositivityError{Nothing}(message, nothing, 0)
end

function NativePositivityError(message::String, certificate::C) where {C}
  return NativePositivityError{C}(message, certificate, 0)
end

Base.showerror(io::IO, error::NativePositivityError) = print(io, error.message)

struct ParameterSignError{T} <: Exception
  value::T
end

struct ExactStaticSolution{T,R}
  coordinates::Vector{R}
  coefficient::Matrix{T}
  dark_residual::Matrix{T}
  newborn::Matrix{T}
  newborn_weights::Vector{R}
  correction::Matrix{T}
end

struct ExactDarkMap{T}
  projector::Matrix{T}
  left_inverse::Matrix{T}
  basis::Matrix{T}
  pivot_cols::Vector{Int}
  is_identity::Bool
end

exact_definitely_negative(x::Real) = x < 0
exact_definitely_positive(x::Real) = x > 0
exact_definitely_nonnegative(x::Real) = iszero(x) || exact_definitely_positive(x)

function exact_sign(x::Real)
  iszero(x) && return 0
  return x < 0 ? -1 : 1
end

function exact_bit_height(x::Rational)
  return ndigits(abs(numerator(x)); base=2) + ndigits(denominator(x); base=2)
end
exact_bit_height(::Any) = 1

function exact_metric_mul(G::AbstractMatrix{T}, X::AbstractMatrix{T}) where {T}
  return exact_mul(G, X)
end
exact_metric_mul(::LinearAlgebra.UniformScaling, X::AbstractMatrix{T}) where {T} = X

function exact_metric_mul(G::AbstractMatrix{T}, x::AbstractVector{T}) where {T}
  return exact_mul(G, x)
end
exact_metric_mul(::LinearAlgebra.UniformScaling, x::AbstractVector{T}) where {T} = x

function exact_dark_map(
  active::AbstractMatrix{T}, metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling}
) where {T}
  n, k = size(active)
  if k == 0
    return ExactDarkMap{T}(
      exact_zeros(T, 0, 0), exact_zeros(T, 0, n), exact_zeros(T, n, 0), Int[], true
    )
  end
  pivot_cols = exact_row_basis(Matrix(transpose(active)))
  if isempty(pivot_cols)
    return ExactDarkMap{T}(
      exact_zeros(T, 0, 0), exact_zeros(T, 0, n), exact_zeros(T, n, 0), Int[], true
    )
  end
  basis = length(pivot_cols) == k ? Matrix{T}(active) : Matrix{T}(active[:, pivot_cols])
  GA = exact_metric_mul(metric, basis)
  gram = exact_mul(Matrix(basis'), GA)
  left_inverse = exact_solve(gram, Matrix(GA'))
  projector = Matrix{T}(LinearAlgebra.I, n, n) - exact_mul(basis, left_inverse)
  return ExactDarkMap{T}(projector, left_inverse, basis, pivot_cols, false)
end

function dark_sandwich(dark::ExactDarkMap{T}, X::AbstractMatrix{T}) where {T}
  dark.is_identity && return copy(Matrix{T}(X))
  n = size(X, 1)
  B = dark.basis
  C = dark.left_inverse
  r = size(B, 2)
  X_nz = exact_nonzeros(X)
  isempty(X_nz) && return exact_zeros(T, n, n)
  CX = exact_zeros(T, r, n)
  XCt = exact_zeros(T, n, r)
  for (i, j, v) in X_nz
    for a in 1:r
      ci = C[a, i]
      iszero(ci) || (CX[a, j] += ci * v)
      cj = C[a, j]
      iszero(cj) || (XCt[i, a] += v * conj(cj))
    end
  end
  CXCt = exact_zeros(T, r, r)
  for j in 1:n, b in 1:r
    c = C[b, j]
    iszero(c) && continue
    cc = conj(c)
    for a in 1:r
      v = CX[a, j]
      iszero(v) || (CXCt[a, b] += v * cc)
    end
  end
  out = copy(Matrix{T}(X))
  for j in 1:n, a in 1:r
    v = CX[a, j]
    iszero(v) && continue
    for i in 1:n
      bi = B[i, a]
      iszero(bi) || (out[i, j] -= bi * v)
    end
  end
  for b in 1:r, j in 1:n
    bj = B[j, b]
    iszero(bj) && continue
    cbj = conj(bj)
    for i in 1:n
      v = XCt[i, b]
      iszero(v) || (out[i, j] -= v * cbj)
    end
  end
  BCXCt = exact_zeros(T, n, r)
  for b in 1:r, a in 1:r
    v = CXCt[a, b]
    iszero(v) && continue
    for i in 1:n
      bi = B[i, a]
      iszero(bi) || (BCXCt[i, b] += bi * v)
    end
  end
  for b in 1:r, j in 1:n
    bj = B[j, b]
    iszero(bj) && continue
    cbj = conj(bj)
    for i in 1:n
      v = BCXCt[i, b]
      iszero(v) || (out[i, j] += v * cbj)
    end
  end
  return hermitian_part(out)
end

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

function exact_ldl_connected_components(A::AbstractMatrix)
  n = size(A, 1)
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
      for v in 1:n
        visited[v] && continue
        if !iszero(A[u, v]) || !iszero(A[v, u])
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

function exact_ldl_dense_or_witness!(work::Matrix{T}, ::Type{R}) where {T,R}
  n = size(work, 1)
  for j in 1:n, i in j:n
    work[i, j] == conj(work[j, i]) ||
      return :non_hermitian, Vector{T}[], R[], exact_zeros(T, 0)
  end
  cols = Vector{T}[]
  weights = R[]
  pivots = Int[]
  eliminators = Vector{T}[]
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
        return :indefinite, cols, weights, w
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
          return :indefinite, cols, weights, w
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
    push!(eliminators, col)
    for j in 1:n
      used[j] && continue
      cj = col[j]
      iszero(cj) && continue
      dcj = d * conj(cj)
      for i in 1:n
        used[i] && continue
        ci = col[i]
        iszero(ci) || (work[i, j] -= ci * dcj)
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
  components = exact_ldl_connected_components(A)
  if length(components) == 1
    status, cols, weights, w = exact_ldl_dense_or_witness!(copy(Matrix{T}(A)), R)
    if status !== :psd
      return status, exact_zeros(T, n, 0), R[], w
    end
    M = exact_zeros(T, n, length(cols))
    for (j, col) in pairs(cols)
      M[:, j] = col
    end
    return :psd, M, weights, exact_zeros(T, 0)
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
        w = exact_zeros(T, n)
        if status === :indefinite
          for (i, idx) in pairs(comp)
            w[idx] = sub_w[i]
          end
        end
        return status, exact_zeros(T, n, 0), R[], w
      end
      for (col, wt) in zip(sub_cols, sub_weights)
        full = exact_zeros(T, n)
        for (i, idx) in pairs(comp)
          full[idx] = col[i]
        end
        push!(all_cols, full)
        push!(all_weights, wt)
      end
    end
  end
  M = exact_zeros(T, n, length(all_cols))
  for (j, col) in pairs(all_cols)
    M[:, j] = col
  end
  return :psd, M, all_weights, exact_zeros(T, 0)
end

function exact_is_psd(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, _, _, _ = exact_ldl_or_witness(A, R)
  return status === :psd
end

function exact_is_psd_safe(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  try
    return exact_is_psd(A, R)
  catch error
    error isa ParameterSignError && return false
    rethrow()
  end
end

function exact_is_positive_definite(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, M, _, _ = exact_ldl_or_witness(A, R)
  return status === :psd && size(M, 2) == size(A, 1)
end

function exact_is_positive_definite_safe(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  try
    return exact_is_positive_definite(A, R)
  catch error
    error isa ParameterSignError && return false
    rethrow()
  end
end

function exact_psd_factor(A::AbstractMatrix{T}, ::Type{R}) where {T,R}
  status, M, weights, _ = exact_ldl_or_witness(A, R)
  status === :psd || throw(NativePositivityError("matrix is not positive semidefinite"))
  return M, weights
end

function exact_hermitian_basis(k::Int, ::Type{T}, ::Type{R}) where {T,R}
  basis = Matrix{T}[]
  for i in 1:k
    E = exact_zeros(T, k, k)
    E[i, i] = one(T)
    push!(basis, E)
  end
  for i in 1:k, j in (i + 1):k
    Er = exact_zeros(T, k, k)
    Er[i, j] = one(T)
    Er[j, i] = one(T)
    push!(basis, Er)
    Ei = exact_zeros(T, k, k)
    Ei[i, j] = T(zero(R), one(R))
    Ei[j, i] = T(zero(R), -one(R))
    push!(basis, Ei)
  end
  return basis
end

function exact_hermitian_lyapunov_dense(
  L::AbstractMatrix{T}, U::AbstractMatrix{T}, ::Type{R}
) where {T,R}
  k = size(L, 1)
  k == 0 && return exact_zeros(T, 0, 0)
  k == 1 && return reshape(T[U[1, 1] / (L[1, 1] + conj(L[1, 1]))], 1, 1)
  if all(j -> all(i -> i == j || iszero(L[i, j]), 1:k), 1:k)
    X = exact_zeros(T, k, k)
    for j in 1:k, i in 1:k
      X[i, j] = U[i, j] / (L[i, i] + conj(L[j, j]))
    end
    return X
  end
  basis = exact_hermitian_basis(k, T, R)
  dim = length(basis)
  A_sys = exact_zeros(R, dim, dim)
  b_sys = exact_zeros(R, dim)
  function pack!(dest::AbstractVector{R}, M::AbstractMatrix{T})
    row = 1
    for i in 1:k
      dest[row] = real(M[i, i])
      row += 1
    end
    for i in 1:k, j in (i + 1):k
      dest[row] = real(M[i, j])
      dest[row + 1] = imag(M[i, j])
      row += 2
    end
    return dest
  end
  pack!(b_sys, U)
  col_buf = exact_zeros(R, dim)
  for (col, E) in pairs(basis)
    LE = exact_mul(L, E)
    pack!(col_buf, LE + Matrix(LE'))
    A_sys[:, col] = col_buf
  end
  x = exact_solve(A_sys, b_sys)
  X = exact_zeros(T, k, k)
  for (coeff, E) in zip(x, basis)
    iszero(coeff) && continue
    for j in 1:k, i in 1:k
      X[i, j] += coeff * E[i, j]
    end
  end
  return X
end

function exact_hermitian_lyapunov(
  L::AbstractMatrix{T}, U::AbstractMatrix{T}, ::Type{R}
) where {T,R}
  k = size(L, 1)
  k == 0 && return exact_zeros(T, 0, 0)
  comps = exact_ldl_connected_components(L)
  if length(comps) == 1
    return exact_hermitian_lyapunov_dense(L, U, R)
  end
  X = exact_zeros(T, k, k)
  for (ci, c1) in pairs(comps)
    L1 = Matrix{T}(L[c1, c1])
    X11 = exact_hermitian_lyapunov_dense(L1, Matrix{T}(U[c1, c1]), R)
    for (jj, j) in pairs(c1), (ii, i) in pairs(c1)
      X[i, j] = X11[ii, jj]
    end
    for cj in (ci + 1):length(comps)
      c2 = comps[cj]
      L2d = Matrix(Matrix{T}(L[c2, c2])')
      m1, m2 = length(c1), length(c2)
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

function exact_tangent_lift(
  active::AbstractMatrix{T},
  weights::AbstractVector{R},
  dark::ExactDarkMap{T},
  target::AbstractMatrix{T},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
) where {T,R}
  n, k = size(active)
  (k == 0 || isempty(dark.pivot_cols)) && return exact_zeros(T, n, k)
  C_map = dark.left_inverse
  U = hermitian_part(exact_mul(C_map, target, Matrix(C_map')))
  W_diag = exact_zeros(T, k, k)
  for j in 1:k
    W_diag[j, j] = T(weights[j])
  end
  if length(dark.pivot_cols) == k
    W_inv = exact_zeros(T, k, k)
    for j in 1:k
      W_inv[j, j] = T(inv(weights[j]))
    end
    G_mat = hermitian_part(exact_mul(Matrix(active'), exact_metric_mul(metric, active)))
    L_lyap = exact_mul(G_mat, W_diag)
    RHS = hermitian_part(exact_mul(G_mat, U, G_mat))
    X_mat = exact_hermitian_lyapunov(L_lyap, RHS, R)
    A_mat = exact_solve(G_mat, X_mat)
    Y_bright = exact_mul(active, A_mat)
    Y_dark = exact_mul(
      dark.is_identity ? target : exact_mul(dark.projector, target),
      exact_mul(Matrix(C_map'), W_inv),
    )
    return Y_bright + Y_dark
  end
  R_mat = exact_mul(C_map, active)
  M_B = hermitian_part(exact_mul(R_mat, exact_mul(W_diag, Matrix(R_mat'))))
  Minv_R = exact_solve(M_B, R_mat)
  half = T(inv(one(R) + one(R)))
  Y_bright = exact_mul(dark.basis, half * exact_mul(U, Minv_R))
  P_target = dark.is_identity ? target : exact_mul(dark.projector, target)
  Y_dark = exact_mul(exact_mul(P_target, Matrix(C_map')), Minv_R)
  return Y_bright + Y_dark
end

function exact_rank1_farkas(w::AbstractVector{T}, stage::Symbol) where {T}
  n = length(w)
  W = exact_zeros(T, n, n)
  for j in 1:n, i in 1:n
    W[i, j] = w[i] * conj(w[j])
  end
  return FarkasCertificate{T}(W, reshape(Vector{T}(w), n, 1), stage)
end

function exact_zero_singletons(
  P::AbstractMatrix{T}, F::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  n = size(P, 1)
  zeros_out = Int[]
  for i in 1:n
    any(Fk -> !iszero(Fk[i, i]), F) && continue
    d = real(P[i, i])
    s = exact_sign(d)
    if s < 0
      w = exact_zeros(T, n)
      w[i] = one(T)
      throw(
        NativePositivityError(
          "the gauge family cannot lift a negative untouched dark diagonal",
          exact_rank1_farkas(w, :zero_singleton),
        ),
      )
    elseif s == 0
      push!(zeros_out, i)
    end
  end
  return zeros_out
end

function exact_fixed_block(P::AbstractMatrix{T}, F::Vector{Matrix{T}}) where {T}
  n = size(P, 1)
  fixed = Int[]
  for i in 1:n
    any(Fk -> !iszero(Fk[i, i]), F) && continue
    push!(fixed, i)
  end
  isempty(fixed) && return Int[]
  block = Int[]
  for i in fixed
    untouched = all(j -> all(Fk -> iszero(Fk[i, j]), F), fixed)
    untouched && push!(block, i)
  end
  return block
end

function exact_common_kernel_subspace(
  P::AbstractMatrix{T}, F::Vector{Matrix{T}}, ::Type{R}
) where {T,R}
  n = size(P, 1)
  isempty(F) && return exact_zeros(T, n, 0)
  U = Matrix{T}(LinearAlgebra.I, n, n)
  any_nz = false
  for Fk in F
    nz_rows = Int[i for i in 1:n if any(!iszero, view(Fk, i, :))]
    isempty(nz_rows) && continue
    any_nz = true
    B = exact_mul(Matrix{T}(Fk[nz_rows, :]), U)
    all(iszero, B) && continue
    ker = exact_nullspace(B)
    isempty(ker) && return exact_zeros(T, n, 0)
    V = exact_zeros(T, size(U, 2), length(ker))
    for (j, v) in pairs(ker)
      V[:, j] = v
    end
    U = exact_mul(U, V)
  end
  (!any_nz || size(U, 2) == 0) && return exact_zeros(T, n, 0)
  P_sub = hermitian_part(exact_mul(Matrix(U'), P, U))
  status, _, _, w_sub = exact_ldl_or_witness(P_sub, R)
  if status !== :psd
    cert = if status === :indefinite
      exact_rank1_farkas(exact_mul(U, w_sub), :common_kernel)
    else
      nothing
    end
    throw(
      NativePositivityError(
        "the gauge family cannot lift an indefinite common-kernel dark block", cert
      ),
    )
  end
  sub_ker = exact_nullspace(P_sub)
  isempty(sub_ker) && return exact_zeros(T, n, 0)
  K = exact_zeros(T, n, length(sub_ker))
  for (j, v) in pairs(sub_ker)
    K[:, j] = exact_mul(U, v)
  end
  return K
end

function exact_null_constraints(
  P::AbstractMatrix{T}, F::Vector{Matrix{T}}, U::AbstractMatrix{T}, ::Type{R}
) where {T,R}
  n = size(P, 1)
  d = length(F)
  k = size(U, 2)
  rows = Vector{R}[]
  rhs = R[]
  PU = exact_mul(P, U)
  FUs = [exact_mul(Fk, U) for Fk in F]
  for j in 1:k, i in 1:n
    v0 = PU[i, j]
    re_row = R[real(FUs[c][i, j]) for c in 1:d]
    if !iszero(real(v0)) || any(!iszero, re_row)
      push!(rows, re_row)
      push!(rhs, -real(v0))
    end
    im_row = R[imag(FUs[c][i, j]) for c in 1:d]
    if !iszero(imag(v0)) || any(!iszero, im_row)
      push!(rows, im_row)
      push!(rhs, -imag(v0))
    end
  end
  isempty(rows) && return exact_zeros(R, 0, d), R[]
  A = exact_zeros(R, length(rows), d)
  for (i, r) in pairs(rows)
    A[i, :] = r
  end
  return A, rhs
end

function exact_apply_subspace_constraints(
  P::AbstractMatrix{T},
  F::Vector{Matrix{T}},
  x0::Vector{R},
  Z::Matrix{R},
  U::AbstractMatrix{T},
  ::Type{R},
  stage::Symbol,
) where {T,R}
  A, rhs = exact_null_constraints(P, F, U, R)
  isempty(rhs) && return false, P, F, x0, Z
  ok, dx, W = exact_rref_solve(A, rhs)
  if !ok
    cert = if size(U, 2) >= 1
      W_obs = hermitian_part(exact_mul(U, Matrix(U')))
      FarkasCertificate{T}(W_obs, Matrix{T}(U), stage)
    else
      nothing
    end
    throw(
      NativePositivityError(
        "the gauge family cannot clear rows coupled to a vanishing dark kernel", cert
      ),
    )
  end
  P_new = copy(Matrix{T}(P))
  for (c, val) in pairs(dx)
    iszero(val) && continue
    Fc = F[c]
    for j in axes(P_new, 2), i in axes(P_new, 1)
      v = Fc[i, j]
      iszero(v) || (P_new[i, j] += val * v)
    end
  end
  P_new = hermitian_part(P_new)
  x0_new = x0 + exact_mul(Z, dx)
  Z_new = exact_mul(Z, W)
  F_new = Matrix{T}[]
  for col in axes(W, 2)
    M = exact_zeros(T, size(P, 1), size(P, 2))
    for c in axes(W, 1)
      w = W[c, col]
      iszero(w) && continue
      Fc = F[c]
      for j in axes(M, 2), i in axes(M, 1)
        v = Fc[i, j]
        iszero(v) || (M[i, j] += w * v)
      end
    end
    push!(F_new, hermitian_part(M))
  end
  changed = size(W, 2) < length(F) || any(!iszero, dx)
  return changed, P_new, F_new, x0_new, Z_new
end

function exact_facial_constraints(
  P0::AbstractMatrix{T}, F0::Vector{Matrix{T}}, x0::Vector{R}, Z0::Matrix{R}, ::Type{R}
) where {T,R}
  n = size(P0, 1)
  P = copy(Matrix{T}(P0))
  F = Matrix{T}[copy(Fk) for Fk in F0]
  x = copy(x0)
  Z = copy(Z0)
  while true
    zs = exact_zero_singletons(P, F, R)
    if !isempty(zs)
      U = exact_zeros(T, n, length(zs))
      for (j, idx) in pairs(zs)
        U[idx, j] = one(T)
      end
      changed, P, F, x, Z = exact_apply_subspace_constraints(
        P, F, x, Z, U, R, :zero_singleton
      )
      changed && continue
    end
    block = exact_fixed_block(P, F)
    if !isempty(block)
      sub = Matrix{T}(P[block, block])
      status, _, _, w_sub = exact_ldl_or_witness(sub, R)
      if status !== :psd
        cert = if status === :indefinite
          w_full = exact_zeros(T, n)
          for (i, idx) in pairs(block)
            w_full[idx] = w_sub[i]
          end
          exact_rank1_farkas(w_full, :fixed_block)
        else
          nothing
        end
        throw(
          NativePositivityError(
            "the gauge family cannot lift an indefinite untouched dark block", cert
          ),
        )
      end
      sub_ker = exact_nullspace(sub)
      if !isempty(sub_ker)
        U = exact_zeros(T, n, length(sub_ker))
        for (j, v) in pairs(sub_ker), (i, idx) in pairs(block)
          U[idx, j] = v[i]
        end
        changed, P, F, x, Z = exact_apply_subspace_constraints(
          P, F, x, Z, U, R, :fixed_block
        )
        changed && continue
      end
    end
    K = exact_common_kernel_subspace(P, F, R)
    if size(K, 2) > 0
      changed, P, F, x, Z = exact_apply_subspace_constraints(
        P, F, x, Z, K, R, :common_kernel
      )
      changed && continue
    end
    return P, F, x, Z
  end
end

function exact_normal_equations(
  P0::AbstractMatrix{T},
  F::Vector{Matrix{T}},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
  ::Type{R},
) where {T,R}
  d = length(F)
  M = exact_zeros(R, d, d)
  rhs = exact_zeros(R, d)
  if metric isa LinearAlgebra.UniformScaling
    F_nz = [exact_nonzeros(Fk) for Fk in F]
    for i in 1:d
      rhs[i] = -real(exact_trace_product(F_nz[i], P0))
      for j in i:d
        v = real(exact_trace_product(F_nz[i], F[j]))
        M[i, j] = v
        M[j, i] = v
      end
    end
  else
    GP0 = exact_mul(metric, P0, metric)
    GF = [exact_mul(metric, Fk, metric) for Fk in F]
    for i in 1:d
      rhs[i] = -real(exact_trace_product(F[i], GP0))
      for j in i:d
        v = real(exact_trace_product(F[i], GF[j]))
        M[i, j] = v
        M[j, i] = v
      end
    end
  end
  return M, rhs
end

function exact_affine_section(
  P0::AbstractMatrix{T},
  F::Vector{Matrix{T}},
  x0::Vector{R},
  Z::Matrix{R},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
  gauge_metric::AbstractMatrix{R},
) where {T,R}
  d = length(F)
  d == 0 && return copy(x0), copy(Matrix{T}(P0)), exact_zeros(R, size(Z, 1), 0)
  M, rhs = exact_normal_equations(P0, F, metric, R)
  ok, u0, K = exact_rref_solve(M, rhs)
  ok || throw(ArgumentError("inconsistent normal equations in exact static slot"))
  x = x0 + exact_mul(Z, u0)
  ZK = exact_mul(Z, K)
  if size(ZK, 2) > 0
    GZK = exact_mul(gauge_metric, ZK)
    H = exact_mul(Matrix(transpose(ZK)), GZK)
    g = -exact_mul(Matrix(transpose(ZK)), exact_mul(gauge_metric, x))
    ok_h, sol_h = exact_particular_solve(H, g)
    ok_h && (x += exact_mul(ZK, sol_h))
  end
  P = copy(Matrix{T}(P0))
  for (c, val) in pairs(u0)
    iszero(val) || (P += val * F[c])
  end
  return x, hermitian_part(P), ZK
end

function exact_support_indices(P::AbstractMatrix, F::Vector{Matrix{T}}) where {T}
  n = size(P, 1)
  active = Int[]
  for i in 1:n
    nz = any(!iszero, view(P, i, :)) || any(!iszero, view(P, :, i))
    if !nz
      for Fk in F
        if any(!iszero, view(Fk, i, :)) || any(!iszero, view(Fk, :, i))
          nz = true
          break
        end
      end
    end
    nz && push!(active, i)
  end
  return active
end

function simplest_rational(lo::Rational{I}, hi::Rational{I}) where {I<:Integer}
  lo >= hi && return lo
  lo < 0 && hi > 0 && return zero(Rational{I})
  if hi <= 0
    return -simplest_rational(-hi, -lo)
  end
  f_lo = fld(numerator(lo), denominator(lo))
  f_hi = fld(numerator(hi), denominator(hi))
  if lo == f_lo
    return lo
  end
  if f_lo < f_hi
    return Rational{I}(f_lo + 1, one(I))
  end
  return Rational{I}(f_lo, one(I)) + inv(simplest_rational(inv(hi - f_lo), inv(lo - f_lo)))
end

function exact_scalar_majorant(a::Real)
  return abs(a)
end

function exact_matrix_majorant(P::AbstractMatrix{T}, ::Type{R}) where {T,R}
  n = size(P, 1)
  bound = zero(R)
  for i in 1:n
    row_sum = exact_scalar_majorant(real(P[i, i]))
    for j in 1:n
      j == i && continue
      v = P[i, j]
      iszero(v) && continue
      row_sum += exact_scalar_majorant(real(v)) + exact_scalar_majorant(imag(v))
    end
    if i == 1
      bound = row_sum
    elseif R <: Rational
      exact_definitely_positive(row_sum - bound) && (bound = row_sum)
    else
      bound += row_sum
    end
  end
  return bound
end

function exact_lift_along_direction(
  P::AbstractMatrix{T}, D::AbstractMatrix{T}, ::Type{R}; shrink::Bool=true
) where {T,R}
  exact_is_positive_definite_safe(D, R) || return nothing
  bound = exact_matrix_majorant(P, R)
  t = if iszero(bound)
    one(R)
  elseif R <: Rational
    bound + one(R)
  else
    bound + bound
  end
  for _ in 1:48
    if exact_is_psd_safe(hermitian_part(P + t * D), R)
      if shrink && R <: Rational
        lo = zero(R)
        hi = t
        for _ in 1:8
          mid = (lo + hi) / 2
          if exact_is_psd_safe(hermitian_part(P + mid * D), R)
            hi = mid
          else
            lo = mid
          end
        end
        cand = simplest_rational(lo, hi)
        if cand > 0 && exact_is_psd_safe(hermitian_part(P + cand * D), R)
          return cand
        end
        return hi
      end
      return t
    end
    t = t + t
  end
  return nothing
end

function exact_algebraic_psd_lift(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  ::Type{R};
  shrink::Bool=true,
  target_bonus::Union{Nothing,Matrix{T}}=nothing,
) where {T,R}
  d = length(Fa)
  d == 0 && return nothing
  m = size(Pb, 1)
  for (j, Fj) in pairs(Fa)
    for sgn in (one(R), -one(R))
      D = sgn * Fj
      t = exact_lift_along_direction(Pb, D, R; shrink=shrink)
      if !isnothing(t)
        u = exact_zeros(R, d)
        u[j] = sgn * t
        return u
      end
    end
  end
  Id = Matrix{T}(LinearAlgebra.I, m, m)
  targets = Matrix{T}[Id]
  G_diag = exact_zeros(T, m, m)
  for i in 1:m
    row_sum = (R <: Rational ? one(R) : zero(R)) + exact_scalar_majorant(real(Pb[i, i]))
    for j in 1:m
      j == i && continue
      v = Pb[i, j]
      iszero(v) && continue
      row_sum += exact_scalar_majorant(real(v)) + exact_scalar_majorant(imag(v))
    end
    iszero(row_sum) && (row_sum = one(R))
    G_diag[i, i] = T(row_sum)
  end
  push!(targets, G_diag)
  if !isnothing(target_bonus)
    push!(targets, hermitian_part(G_diag + target_bonus))
  end
  M, _ = exact_normal_equations(exact_zeros(T, m, m), Fa, LinearAlgebra.I, R)
  for target in targets
    rhs = R[real(exact_trace_product(Fk, target)) for Fk in Fa]
    ok, u_dir, _ = exact_rref_solve(M, rhs)
    ok || continue
    D = exact_zeros(T, m, m)
    for (c, val) in pairs(u_dir)
      iszero(val) || (D += val * Fa[c])
    end
    D = hermitian_part(D)
    t = exact_lift_along_direction(Pb, D, R; shrink=shrink)
    isnothing(t) || return t * u_dir
  end
  return nothing
end

function float_matrix(M::AbstractMatrix{Complex{R}}) where {R<:Rational}
  out = Matrix{ComplexF64}(undef, size(M))
  for i in eachindex(M)
    out[i] = ComplexF64(Float64(real(M[i])), Float64(imag(M[i])))
  end
  return out
end

function float_hermitian_vec(M::AbstractMatrix{ComplexF64})
  m = size(M, 1)
  out = Vector{Float64}(undef, m * m)
  idx = 1
  for i in 1:m
    out[idx] = real(M[i, i])
    idx += 1
  end
  s2 = sqrt(2.0)
  for j in 1:m, i in (j + 1):m
    out[idx] = s2 * real(M[i, j])
    out[idx + 1] = s2 * imag(M[i, j])
    idx += 2
  end
  return out
end

function float_normalized_basis(F::Vector{Matrix{ComplexF64}})
  d = length(F)
  d == 0 && return Int[], Float64[], zeros(Float64, 0, 0)
  m = size(F[1], 1)
  cols = Vector{Vector{Float64}}(undef, d)
  norms = Vector{Float64}(undef, d)
  for k in 1:d
    v = float_hermitian_vec(F[k])
    nrm = LinearAlgebra.norm(v)
    norms[k] = nrm
    cols[k] = nrm > 1.0e-14 ? v ./ nrm : zeros(Float64, length(v))
  end
  V = zeros(Float64, m * m, d)
  for k in 1:d
    V[:, k] = cols[k]
  end
  qrF = LinearAlgebra.qr(V, LinearAlgebra.ColumnNorm())
  r_diag = abs.(LinearAlgebra.diag(qrF.R))
  tol = isempty(r_diag) ? 1.0e-12 : max(1.0e-12, 1.0e-11 * maximum(r_diag))
  rk = count(>(tol), r_diag)
  kept = sort!(Int[qrF.p[i] for i in 1:rk])
  kept_norms = Float64[norms[i] for i in kept]
  Q = Matrix{Float64}(LinearAlgebra.I, rk, rk)
  return kept, kept_norms, Q
end

function float_eval_pencil(
  P::Matrix{ComplexF64}, F::Vector{Matrix{ComplexF64}}, u::Vector{Float64}
)
  M = copy(P)
  for (k, uk) in pairs(u)
    uk == 0.0 && continue
    LinearAlgebra.axpy!(uk, F[k], M)
  end
  for j in axes(M, 2), i in 1:j
    avg = 0.5 * (M[i, j] + conj(M[j, i]))
    M[i, j] = avg
    M[j, i] = conj(avg)
  end
  return M
end

function barrier_solve(
  P::Matrix{ComplexF64},
  F::Vector{Matrix{ComplexF64}},
  c_lin::Vector{Float64},
  Q_quad::Matrix{Float64},
  u_init::Vector{Float64};
  phase1::Bool=false,
  μ_init::Float64=1.0,
  μ_factor::Float64=0.25,
  n_outer::Int=14,
  n_inner::Int=10,
)
  m = size(P, 1)
  d = length(F)
  u = copy(u_init)
  P_cur = float_eval_pencil(P, F, u)
  ev0 = LinearAlgebra.eigmin(LinearAlgebra.Hermitian(P_cur))
  s = phase1 ? max(0.25, -ev0 + 0.5) : 0.0
  Im = Matrix{ComplexF64}(LinearAlgebra.I, m, m)
  μ = μ_init
  dim = phase1 ? d + 1 : d
  G_mat = Matrix{Float64}(undef, m * m, dim)
  last_Y = zeros(ComplexF64, m, m)
  last_H = Matrix{Float64}(LinearAlgebra.I, d, d)

  function objective(u_try::Vector{Float64}, s_try::Float64, μ_cur::Float64)
    M = float_eval_pencil(P, F, u_try)
    if phase1
      for i in 1:m
        M[i, i] += s_try
      end
    end
    ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
    LinearAlgebra.issuccess(ch) || return Inf, ch, M
    logdet_M = 2.0 * sum(i -> log(real(ch.U[i, i])), 1:m)
    val = if phase1
      s_try - μ_cur * logdet_M + 1.0e-10 * LinearAlgebra.dot(u_try, u_try)
    else
      LinearAlgebra.dot(c_lin, u_try) + 0.5 * LinearAlgebra.dot(u_try, Q_quad * u_try) -
      μ_cur * logdet_M
    end
    return val, ch, M
  end

  for outer in 1:n_outer
    for _ in 1:n_inner
      val, ch, _ = objective(u, s, μ)
      isfinite(val) || break
      L = ch.L
      Linv = inv(L)
      Minv = Linv' * Linv
      last_Y = μ * Minv
      g = zeros(Float64, dim)
      for k in 1:d
        W_k = Linv * F[k] * Linv'
        G_mat[:, k] = float_hermitian_vec(W_k)
        tr_k = real(LinearAlgebra.tr(W_k))
        if phase1
          g[k] = -μ * tr_k + 2.0e-10 * u[k]
        else
          g[k] = c_lin[k] + LinearAlgebra.dot(view(Q_quad, k, :), u) - μ * tr_k
        end
      end
      if phase1
        W_s = Linv * Linv'
        G_mat[:, d + 1] = float_hermitian_vec(W_s)
        g[d + 1] = 1.0 - μ * real(LinearAlgebra.tr(W_s))
      end
      H = μ * (G_mat' * G_mat)
      if phase1
        for k in 1:d
          H[k, k] += 2.0e-10
        end
        H[d + 1, d + 1] += 1.0e-12
      else
        H .+= Q_quad
        for k in 1:d
          H[k, k] += 1.0e-12
        end
      end
      last_H = Matrix{Float64}(H[1:d, 1:d])
      step = try
        -(LinearAlgebra.cholesky(LinearAlgebra.Hermitian(H)) \ g)
      catch
        -(H + 1.0e-8 * LinearAlgebra.I) \ g
      end
      dec = -LinearAlgebra.dot(g, step)
      dec <= 1.0e-12 && break
      t = 1.0
      while t > 1.0e-12
        u_try = u .+ t .* step[1:d]
        s_try = phase1 ? s + t * step[d + 1] : 0.0
        v_try, _, _ = objective(u_try, s_try, μ)
        if v_try <= val - 1.0e-4 * t * dec
          u = u_try
          s = s_try
          break
        end
        t *= 0.5
      end
      t <= 1.0e-12 && break
      if phase1 && s < -1.0e-6
        return :feasible, u, s, last_Y, last_H
      end
    end
    if phase1
      if s < -1.0e-9
        return :feasible, u, s, last_Y, last_H
      end
      if s - μ * m > 1.0e-6 && outer >= 4
        return :infeasible, u, s, last_Y, last_H
      end
    end
    μ *= μ_factor
    μ < 1.0e-12 && break
  end
  if phase1
    status = s < -1.0e-10 ? :feasible : (s > 1.0e-6 ? :infeasible : :boundary)
    return status, u, s, last_Y, last_H
  end
  return :ok, u, 0.0, last_Y, last_H
end

function cf_rationalize(::Type{Rational{I}}, x::Float64, max_den::Int) where {I<:Integer}
  isfinite(x) || return zero(Rational{I})
  abs(x) <= 0.5 / max_den && return zero(Rational{I})
  sgn = x < 0 ? -one(I) : one(I)
  ax = abs(x)
  p0, p1 = zero(I), one(I)
  q0, q1 = one(I), zero(I)
  rem_x = ax
  for _ in 1:64
    a = floor(I, rem_x)
    p2 = a * p1 + p0
    q2 = a * q1 + q0
    if q2 > max_den
      k = fld(I(max_den) - q0, q1)
      if k > 0
        pc = k * p1 + p0
        qc = k * q1 + q0
        if abs(ax - Float64(pc) / Float64(qc)) < abs(ax - Float64(p1) / Float64(q1))
          return Rational{I}(sgn * pc, qc)
        end
      end
      return Rational{I}(sgn * p1, q1)
    end
    p0, p1 = p1, p2
    q0, q1 = q1, q2
    frac = rem_x - Float64(a)
    frac <= 1.0e-14 && break
    rem_x = 1.0 / frac
  end
  return Rational{I}(sgn * p1, q1)
end

function exact_eval_pencil(
  Pb::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, u::Vector{R}
) where {T,R}
  P = copy(Matrix{T}(Pb))
  for (c, val) in pairs(u)
    iszero(val) || (P += val * Fa[c])
  end
  return hermitian_part(P)
end

function float_is_pd_margin(
  Pf::Matrix{ComplexF64}, Ff::Vector{Matrix{ComplexF64}}, u_rat::Vector{R}, margin::Float64
) where {R<:Rational}
  M = copy(Pf)
  for (k, val) in pairs(u_rat)
    iszero(val) && continue
    LinearAlgebra.axpy!(Float64(val), Ff[k], M)
  end
  scale = max(1.0e-30, LinearAlgebra.norm(Pf))
  scaled_margin = margin * scale
  for i in axes(M, 1)
    M[i, i] -= scaled_margin
  end
  ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
  return LinearAlgebra.issuccess(ch)
end

function exact_coordinate_polish!(
  u::Vector{R}, Pb::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, strict_pd::Bool
) where {T,R<:Rational}
  d = length(u)
  order = sortperm(1:d; by=k -> denominator(u[k]), rev=true)
  for k in order
    denominator(u[k]) <= 1 && continue
    cur = u[k]
    lo = cur
    hi = cur
    step = R(1, max(2, denominator(cur)))
    for _ in 1:6
      u[k] = lo - step
      P_try = exact_eval_pencil(Pb, Fa, u)
      ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
      if ok
        lo -= step
        step *= 2
      else
        break
      end
    end
    step = R(1, max(2, denominator(cur)))
    for _ in 1:6
      u[k] = hi + step
      P_try = exact_eval_pencil(Pb, Fa, u)
      ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
      if ok
        hi += step
        step *= 2
      else
        break
      end
    end
    cand = simplest_rational(lo, hi)
    u[k] = cand
    P_try = exact_eval_pencil(Pb, Fa, u)
    ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
    ok || (u[k] = cur)
  end
  return u
end

function exact_dikin_lll_round(
  u_num::Vector{Float64},
  H_bar::Matrix{Float64},
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  Pf::Matrix{ComplexF64},
  Ff::Vector{Matrix{ComplexF64}},
  ::Type{R},
  strict_pd::Bool,
) where {T,R<:Rational}
  d = length(u_num)
  (d == 0 || d > 48) && return nothing
  ch = LinearAlgebra.cholesky(
    LinearAlgebra.Hermitian(H_bar + 1.0e-12 * LinearAlgebra.I); check=false
  )
  LinearAlgebra.issuccess(ch) || return nothing
  RH = Matrix{Float64}(ch.U)
  all(isfinite, RH) || return nothing
  RHu = RH * u_num
  all(isfinite, RHu) || return nothing
  for M_scale in (16.0, 256.0, 4096.0, 65536.0, 1.0e8)
    max_entry = max(maximum(abs, RH; init=0.0), maximum(abs, RHu; init=0.0))
    (isfinite(M_scale * max_entry) && M_scale * max_entry < 1.0e150) || continue
    L = Nemo.zero_matrix(Nemo.ZZ, d + 1, d + 1)
    for j in 1:d, i in 1:d
      L[i, j] = Nemo.ZZ(round(BigInt, M_scale * RH[j, i]))
    end
    for j in 1:d
      L[d + 1, j] = Nemo.ZZ(round(BigInt, -M_scale * RHu[j]))
    end
    L[d + 1, d + 1] = one(Nemo.ZZ)
    _, U_tr = Nemo.lll_with_transform(L)
    for r in 1:(d + 1)
      q = U_tr[r, d + 1]
      iszero(q) && continue
      q_int = q < 0 ? -q : q
      sgn = q < 0 ? -one(Nemo.ZZ) : one(Nemo.ZZ)
      q_val = try
        flint_from_zz(typeof(numerator(zero(R))), q_int)
      catch
        continue
      end
      cand = Vector{R}(undef, d)
      overflowed = false
      for k in 1:d
        pk = try
          flint_from_zz(typeof(numerator(zero(R))), sgn * U_tr[r, k])
        catch
          overflowed = true
          break
        end
        cand[k] = R(pk, q_val)
      end
      overflowed && continue
      float_is_pd_margin(Pf, Ff, cand, strict_pd ? 1.0e-12 : -1.0e-11) || continue
      P_try = exact_eval_pencil(Pb, Fa, cand)
      ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
      ok && return cand
    end
  end
  return nothing
end

function exact_round_and_certify(
  u_num::Vector{Float64},
  H_bar::Matrix{Float64},
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  ::Type{R};
  strict_pd::Bool=false,
) where {T,R<:Rational}
  Pf = float_matrix(Pb)
  Ff = Matrix{ComplexF64}[float_matrix(Fk) for Fk in Fa]
  for budget in (1, 2, 4, 8, 16, 64, 256, 4096, 10^6, 10^10)
    cand = R[cf_rationalize(R, x, budget) for x in u_num]
    float_is_pd_margin(Pf, Ff, cand, strict_pd ? 1.0e-12 : -1.0e-11) || continue
    P_try = exact_eval_pencil(Pb, Fa, cand)
    ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
    if ok
      return exact_coordinate_polish!(cand, Pb, Fa, strict_pd)
    end
  end
  lll_cand = exact_dikin_lll_round(u_num, H_bar, Pb, Fa, Pf, Ff, R, strict_pd)
  !isnothing(lll_cand) && return exact_coordinate_polish!(lll_cand, Pb, Fa, strict_pd)
  for tol in (1.0e-10, 1.0e-13)
    cand = R[rationalize(typeof(numerator(zero(R))), x; tol=tol) for x in u_num]
    P_try = exact_eval_pencil(Pb, Fa, cand)
    ok = strict_pd ? exact_is_positive_definite(P_try, R) : exact_is_psd(P_try, R)
    ok && return exact_coordinate_polish!(cand, Pb, Fa, strict_pd)
  end
  return nothing
end

function exact_certify_dual_certificate(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  Y_num::Matrix{ComplexF64},
  ::Type{R};
  strict_negative::Bool=true,
  stage::Symbol=:farkas,
) where {T,R<:Rational}
  m = size(Pb, 1)
  basis = exact_hermitian_basis(m, T, R)
  dim = length(basis)
  d = length(Fa)
  n_eq = strict_negative ? d : d + 1
  A = exact_zeros(R, n_eq, dim)
  for j in 1:dim, i in 1:d
    A[i, j] = real(exact_trace_product(Fa[i], basis[j]))
  end
  if !strict_negative
    for j in 1:dim
      A[d + 1, j] = real(exact_trace_product(Pb, basis[j]))
    end
  end
  ker = exact_nullspace(A)
  isempty(ker) && return nothing
  k = length(ker)
  W_basis = Matrix{T}[]
  for v in ker
    M = exact_zeros(T, m, m)
    for (c, val) in pairs(v)
      iszero(val) || (M += val * basis[c])
    end
    push!(W_basis, hermitian_part(M))
  end
  Y_h = (Y_num + Matrix(Y_num')) / 2
  M_f = zeros(Float64, k, k)
  b_f = zeros(Float64, k)
  Wb_f = Matrix{ComplexF64}[float_matrix(W) for W in W_basis]
  for i in 1:k
    b_f[i] = real(LinearAlgebra.tr(Wb_f[i] * Y_h))
    for j in i:k
      v = real(LinearAlgebra.tr(Wb_f[i] * Wb_f[j]))
      M_f[i, j] = v
      M_f[j, i] = v
    end
  end
  coords_f = try
    M_f \ b_f
  catch
    LinearAlgebra.pinv(M_f) * b_f
  end
  all(isfinite, coords_f) || return nothing
  for budget in (8, 64, 4096, 10^6, 10^10)
    coords = R[cf_rationalize(R, x, budget) for x in coords_f]
    all(iszero, coords) && continue
    W = exact_zeros(T, m, m)
    for (c, val) in pairs(coords)
      iszero(val) || (W += val * W_basis[c])
    end
    W = hermitian_part(W)
    status, cols, _, _ = exact_ldl_or_witness(W, R)
    (status === :psd && size(cols, 2) > 0) || continue
    tr_val = real(exact_trace_product(W, Pb))
    if strict_negative
      exact_definitely_negative(tr_val) || continue
    else
      exact_definitely_positive(tr_val) && continue
    end
    all(Fk -> iszero(exact_trace_product(W, Fk)), Fa) || continue
    return FarkasCertificate{T}(W, cols, stage)
  end
  return nothing
end

function exact_snap_minimal_face(
  P_cur::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, u_cur::Vector{R}, ::Type{R}
) where {T,R<:Rational}
  m = size(P_cur, 1)
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(float_matrix(P_cur)))
  scale = max(1.0, maximum(abs, ev.values))
  for cutoff in (1.0e-4, 1.0e-6, 1.0e-8)
    small = Int[i for i in 1:m if ev.values[i] <= cutoff * scale]
    (isempty(small) || length(small) == m) && continue
    V_f = ev.vectors[:, small]
    k_small = length(small)
    M_f = Matrix{ComplexF64}(transpose(V_f))
    pivot_row = 1
    for col in 1:m
      pivot_row > k_small && break
      best_r = pivot_row
      best_val = abs(M_f[pivot_row, col])
      for r in (pivot_row + 1):k_small
        v = abs(M_f[r, col])
        if v > best_val
          best_val = v
          best_r = r
        end
      end
      best_val <= 1.0e-9 && continue
      if best_r != pivot_row
        for c in 1:m
          M_f[pivot_row, c], M_f[best_r, c] = M_f[best_r, c], M_f[pivot_row, c]
        end
      end
      piv = M_f[pivot_row, col]
      for c in 1:m
        M_f[pivot_row, c] /= piv
      end
      for r in 1:k_small
        r == pivot_row && continue
        fac = M_f[r, col]
        abs(fac) <= 1.0e-14 && continue
        for c in 1:m
          M_f[r, c] -= fac * M_f[pivot_row, c]
        end
      end
      pivot_row += 1
    end
    U_rat = exact_zeros(T, m, k_small)
    for j in 1:k_small, i in 1:m
      re = cf_rationalize(R, real(M_f[j, i]), 4096)
      imv = cf_rationalize(R, imag(M_f[j, i]), 4096)
      U_rat[i, j] = T(re, imv)
    end
    A, rhs = exact_null_constraints(P_cur, Fa, U_rat, R)
    isempty(rhs) && continue
    ok, du, _ = exact_rref_solve(A, rhs)
    ok || continue
    u_try = u_cur + du
    P_try = exact_eval_pencil(P_cur, Fa, du)
    exact_is_psd(P_try, R) && return u_try
  end
  return u_cur
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  ::Type{R};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {T,R}
  return nothing, nothing
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{Complex{R}},
  Fa::Vector{Matrix{Complex{R}}},
  ::Type{R};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{Complex{R}}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {R<:Rational}
  T = Complex{R}
  d = length(Fa)
  d == 0 && return nothing, nothing
  m = size(Pb, 1)
  Pf_raw = float_matrix(Pb)
  p_scale = max(1.0, LinearAlgebra.norm(Pf_raw))
  Pf = Pf_raw ./ p_scale
  Ff_raw = Matrix{ComplexF64}[float_matrix(Fk) for Fk in Fa]
  kept, kept_norms, Q_id = float_normalized_basis(Ff_raw)
  isempty(kept) && return nothing, nothing
  rk = length(kept)
  Ff = Matrix{ComplexF64}[Ff_raw[idx] ./ nrm for (idx, nrm) in zip(kept, kept_norms)]
  scales = Float64[p_scale / nrm for nrm in kept_norms]

  status, u_n, _, Y_num, H_bar = barrier_solve(
    Pf, Ff, zeros(Float64, rk), Q_id, zeros(Float64, rk); phase1=true
  )
  if status === :infeasible
    cert = exact_certify_dual_certificate(
      Pb, Fa, Y_num, R; strict_negative=true, stage=:farkas
    )
    !isnothing(cert) && return nothing, cert
    status = :boundary
  end
  if status === :boundary
    cert = exact_certify_dual_certificate(
      Pb, Fa, Y_num, R; strict_negative=false, stage=:exposing_face
    )
    if !isnothing(cert)
      A, rhs = exact_null_constraints(Pb, Fa, cert.obstructed, R)
      ok, du, W = exact_rref_solve(A, rhs)
      if ok && (size(W, 2) < d || size(cert.obstructed, 2) > 0)
        Pb_sub = exact_eval_pencil(Pb, Fa, du)
        if mode === :minimal && exact_is_psd(Pb_sub, R)
          return du, nothing
        end
        size(W, 2) == 0 && return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
        Fa_sub = Matrix{T}[]
        for col in axes(W, 2)
          M_c = exact_zeros(T, m, m)
          for r in axes(W, 1)
            iszero(W[r, col]) || (M_c += W[r, col] * Fa[r])
          end
          push!(Fa_sub, hermitian_part(M_c))
        end
        comp = exact_nullspace(Matrix(cert.obstructed'))
        if isempty(comp)
          return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
        end
        if length(comp) < m
          Q = exact_zeros(T, m, length(comp))
          for (j, v) in pairs(comp)
            Q[:, j] = v
          end
          Qt = Matrix(Q')
          Pb_red = hermitian_part(exact_mul(Qt, Pb_sub, Q))
          Fa_red_all = Matrix{T}[hermitian_part(exact_mul(Qt, Fk, Q)) for Fk in Fa_sub]
          nz_idx = Int[i for (i, Fk) in pairs(Fa_red_all) if !all(iszero, Fk)]
          if isempty(nz_idx)
            return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
          end
          Fa_red = Matrix{T}[Fa_red_all[i] for i in nz_idx]
          W_red = if isnothing(cover_target)
            nothing
          else
            hermitian_part(exact_mul(Qt, cover_target, Q))
          end
          sub_u, sub_cert = exact_numeric_psd_search(
            Pb_red, Fa_red, R; mode=mode, cover_target=W_red
          )
          if !isnothing(sub_u)
            full_sub_u = exact_zeros(R, size(W, 2))
            for (j, idx) in pairs(nz_idx)
              full_sub_u[idx] = sub_u[j]
            end
            return du + exact_mul(W, full_sub_u), nothing
          end
          if !isnothing(sub_cert)
            W_lift = hermitian_part(exact_mul(Q, sub_cert.witness, Qt))
            obs_lift = exact_mul(Q, sub_cert.obstructed)
            W_comb = hermitian_part(cert.witness + W_lift)
            obs_comb = hcat(cert.obstructed, obs_lift)
            return nothing, FarkasCertificate{T}(W_comb, obs_comb, sub_cert.stage)
          end
          return nothing, cert
        elseif size(W, 2) < d
          nz_idx = Int[i for (i, Fk) in pairs(Fa_sub) if !all(iszero, Fk)]
          if isempty(nz_idx)
            return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
          end
          sub_u, sub_cert = exact_numeric_psd_search(
            Pb_sub,
            Matrix{T}[Fa_sub[i] for i in nz_idx],
            R;
            mode=mode,
            cover_target=cover_target,
          )
          if !isnothing(sub_u)
            full_sub_u = exact_zeros(R, size(W, 2))
            for (j, idx) in pairs(nz_idx)
              full_sub_u[idx] = sub_u[j]
            end
            return du + exact_mul(W, full_sub_u), nothing
          end
          return nothing, isnothing(sub_cert) ? cert : sub_cert
        end
      end
    end
    return nothing, cert
  end

  if mode === :cover
    Q_eff = if isnothing(gauge_Q)
      Q_id
    else
      Q_sub = Matrix{Float64}(undef, rk, rk)
      for j in 1:rk, i in 1:rk
        Q_sub[i, j] = gauge_Q[kept[i], kept[j]] * scales[i] * scales[j]
      end
      q_nrm = max(1.0, LinearAlgebra.norm(Q_sub))
      Q_sub ./ q_nrm + 1.0e-6 * Q_id
    end
    c_lin = zeros(Float64, rk)
    if !isnothing(cover_target)
      W_f = float_matrix(cover_target)
      tr_w = real(LinearAlgebra.tr(W_f))
      if tr_w > 1.0e-12
        W_hat = W_f ./ tr_w
        for k in 1:rk
          c_lin[k] = -real(LinearAlgebra.tr(W_hat * Ff[k]))
        end
      end
    end
    _, u_n, _, _, H_bar = barrier_solve(
      Pf,
      Ff,
      c_lin,
      Q_eff,
      u_n;
      phase1=false,
      μ_init=1.0,
      μ_factor=1.0,
      n_outer=1,
      n_inner=20,
    )
  else
    c_min = Float64[real(LinearAlgebra.tr(Ff[k])) for k in 1:rk]
    _, u_n, _, _, H_bar = barrier_solve(
      Pf,
      Ff,
      c_min,
      1.0e-6 * Q_id,
      u_n;
      phase1=false,
      μ_init=0.25,
      μ_factor=0.2,
      n_outer=8,
      n_inner=8,
    )
  end

  u_full = zeros(Float64, d)
  H_full = 1.0e-6 * Matrix{Float64}(LinearAlgebra.I, d, d)
  for (j, idx) in pairs(kept)
    u_full[idx] = u_n[j] * scales[j]
  end
  for (j, idx_j) in pairs(kept), (i, idx_i) in pairs(kept)
    H_full[idx_i, idx_j] = H_bar[i, j] / (scales[i] * scales[j])
  end
  u_rat = exact_round_and_certify(u_full, H_full, Pb, Fa, R; strict_pd=(mode === :cover))
  if isnothing(u_rat) && mode === :cover
    u_rat = exact_round_and_certify(u_full, H_full, Pb, Fa, R; strict_pd=false)
  end
  isnothing(u_rat) && return nothing, nothing
  if mode === :minimal
    P_sol = exact_eval_pencil(Pb, Fa, u_rat)
    u_rat = exact_snap_minimal_face(P_sol, Fa, u_rat, R)
  end
  return u_rat, nothing
end

function exact_reproject_kernel(
  x::Vector{R}, Z_zero::Matrix{R}, gauge_metric::AbstractMatrix{R}
) where {R}
  size(Z_zero, 2) == 0 && return x
  GZz = exact_mul(gauge_metric, Z_zero)
  H = exact_mul(Matrix(transpose(Z_zero)), GZz)
  g = -exact_mul(Matrix(transpose(Z_zero)), exact_mul(gauge_metric, x))
  ok, sol = exact_particular_solve(H, g)
  return ok ? x + exact_mul(Z_zero, sol) : x
end

function exact_compress_pencil(
  P_fac::AbstractMatrix{T},
  F_act::Vector{Matrix{T}},
  Z_act::Matrix{R},
  Z_zero::Matrix{R},
  ::Type{R},
) where {T,R}
  d = length(F_act)
  d <= 2 && return F_act, Z_act, Z_zero
  supp = exact_support_indices(P_fac, F_act)
  m = length(supp)
  if !(R <: Rational) && d <= max(4, m * m)
    return F_act, Z_act, Z_zero
  end
  rows = Vector{R}[]
  for i in supp
    r = R[real(Fk[i, i]) for Fk in F_act]
    any(!iszero, r) && push!(rows, r)
  end
  for (a, i) in pairs(supp)
    for b in (a + 1):m
      j = supp[b]
      rr = R[real(Fk[i, j]) for Fk in F_act]
      any(!iszero, rr) && push!(rows, rr)
      ri = R[imag(Fk[i, j]) for Fk in F_act]
      any(!iszero, ri) && push!(rows, ri)
    end
  end
  isempty(rows) &&
    return Matrix{T}[], exact_zeros(R, size(Z_act, 1), 0), hcat(Z_zero, Z_act)
  V = exact_zeros(R, length(rows), d)
  for (r_idx, row) in pairs(rows)
    V[r_idx, :] = row
  end
  basis_cols = exact_row_basis(Matrix(transpose(V)))
  length(basis_cols) == d && return F_act, Z_act, Z_zero
  ker = exact_nullspace(V)
  if isempty(ker)
    return F_act, Z_act, Z_zero
  end
  K_mat = exact_zeros(R, d, length(ker))
  for (j, v) in pairs(ker)
    K_mat[:, j] = v
  end
  F_ind = Matrix{T}[F_act[c] for c in basis_cols]
  Z_ind = Z_act[:, basis_cols]
  Z_zero_all = hcat(Z_zero, exact_mul(Z_act, K_mat))
  return F_ind, Z_ind, Z_zero_all
end

function exact_psd_search(
  P_cur::AbstractMatrix{T},
  F_cur::Vector{Matrix{T}},
  x_cur::Vector{R},
  Z_cur::Matrix{R},
  gauge_metric::AbstractMatrix{R},
  ::Type{R};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
) where {T,R}
  n = size(P_cur, 1)
  d = length(F_cur)
  d == 0 && return nothing, nothing
  active = exact_support_indices(P_cur, F_cur)
  isempty(active) && return copy(x_cur), nothing
  Pb = Matrix{T}(P_cur[active, active])
  Fa = Matrix{T}[Matrix{T}(Fk[active, active]) for Fk in F_cur]
  W_sub = isnothing(cover_target) ? nothing : Matrix{T}(cover_target[active, active])

  u_alg = exact_algebraic_psd_lift(
    Pb, Fa, R; shrink=(mode === :minimal), target_bonus=W_sub
  )
  if !isnothing(u_alg) && mode === :minimal
    return x_cur + exact_mul(Z_cur, u_alg), nothing
  end

  gauge_Q = if mode === :cover && R <: Rational
    G_red = exact_mul(Matrix(transpose(Z_cur)), gauge_metric, Z_cur)
    Float64[Float64(G_red[i, j]) for i in axes(G_red, 1), j in axes(G_red, 2)]
  else
    nothing
  end
  u_num, cert_sub = exact_numeric_psd_search(
    Pb, Fa, R; mode=mode, cover_target=W_sub, gauge_Q=gauge_Q
  )
  if !isnothing(u_num)
    return x_cur + exact_mul(Z_cur, u_num), nothing
  end
  if !isnothing(u_alg)
    return x_cur + exact_mul(Z_cur, u_alg), nothing
  end
  if !isnothing(cert_sub)
    W_full = exact_zeros(T, n, n)
    for (j, ν) in pairs(active), (i, μ) in pairs(active)
      W_full[μ, ν] = cert_sub.witness[i, j]
    end
    obs_full = exact_zeros(T, n, size(cert_sub.obstructed, 2))
    for j in axes(cert_sub.obstructed, 2), (i, μ) in pairs(active)
      obs_full[μ, j] = cert_sub.obstructed[i, j]
    end
    return nothing, FarkasCertificate{T}(W_full, obs_full, cert_sub.stage)
  end
  return nothing, nothing
end

function exact_select_coordinates(
  P0::AbstractMatrix{T},
  J::Vector{Matrix{T}},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
  gauge_metric::AbstractMatrix{R};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
) where {T,R}
  p = length(J)
  x0 = exact_zeros(R, p)
  Z0 = Matrix{R}(LinearAlgebra.I, p, p)
  P_fac, F_fac, x_fac, Z_fac = exact_facial_constraints(P0, J, x0, Z0, R)

  nonzero_idx = Int[k for (k, Fk) in pairs(F_fac) if !all(iszero, Fk)]
  zero_idx = Int[k for (k, Fk) in pairs(F_fac) if all(iszero, Fk)]
  Z_zero = isempty(zero_idx) ? exact_zeros(R, p, 0) : Z_fac[:, zero_idx]
  Z_act = isempty(nonzero_idx) ? exact_zeros(R, p, 0) : Z_fac[:, nonzero_idx]
  F_act = Matrix{T}[F_fac[k] for k in nonzero_idx]
  F_act, Z_act, Z_zero = exact_compress_pencil(P_fac, F_act, Z_act, Z_zero, R)

  if mode === :cover && !isempty(F_act)
    x_cov, cert = exact_psd_search(
      P_fac, F_act, x_fac, Z_act, gauge_metric, R; mode=:cover, cover_target=cover_target
    )
    if !isnothing(x_cov)
      x_cov = exact_reproject_kernel(x_cov, Z_zero, gauge_metric)
      P_cov = exact_eval_pencil(P0, J, x_cov)
      exact_is_psd_safe(P_cov, R) && return x_cov, P_cov
    end
    throw(
      NativePositivityError(
        "the gauge family could not expand the dark face to cover the obstruction", cert
      ),
    )
  end

  x_sec, P_sec, _ = exact_affine_section(P_fac, F_act, x_fac, Z_act, metric, gauge_metric)
  x_sec = exact_reproject_kernel(x_sec, Z_zero, gauge_metric)
  if exact_is_psd_safe(P_sec, R)
    return x_sec, P_sec
  end

  if !isempty(F_act)
    x_psd, cert = exact_psd_search(
      P_fac, F_act, x_fac, Z_act, gauge_metric, R; mode=:minimal
    )
    if !isnothing(x_psd)
      x_psd = exact_reproject_kernel(x_psd, Z_zero, gauge_metric)
      P_psd = exact_eval_pencil(P0, J, x_psd)
      exact_is_psd_safe(P_psd, R) && return x_psd, P_psd
    end
    if !isnothing(cert)
      throw(
        NativePositivityError(
          "the gauge family admits no positive semidefinite dark residual", cert
        ),
      )
    end
  end

  status, _, _, w = exact_ldl_or_witness(P_sec, R)
  cert = if status === :indefinite && all(Fk -> iszero(exact_quad_form(w, Fk)), F_act)
    exact_rank1_farkas(w, :indefinite_residual)
  else
    nothing
  end
  return throw(
    NativePositivityError(
      "the gauge family admits no positive semidefinite dark residual", cert
    ),
  )
end

function native_exact_static_solve(
  residual::AbstractMatrix{T},
  known::AbstractMatrix{T},
  active::AbstractMatrix{T},
  weights::AbstractVector{R},
  images::AbstractVector{<:AbstractMatrix{T}},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
  gauge_metric::AbstractMatrix{R};
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
) where {T,R}
  n = size(residual, 1)
  size(residual, 2) == n || throw(DimensionMismatch("residual must be square"))
  size(known) == (n, n) || throw(DimensionMismatch("known must match residual"))
  size(active, 1) == n || throw(DimensionMismatch("active channels must match residual"))
  length(weights) == size(active, 2) ||
    throw(DimensionMismatch("one rate weight is required per active channel"))
  p = length(images)
  size(gauge_metric) == (p, p) ||
    throw(DimensionMismatch("gauge metric must match image count"))

  dark = exact_dark_map(active, metric)
  P0 = dark_sandwich(dark, hermitian_part(residual - known))
  J = Matrix{T}[dark_sandwich(dark, image) for image in images]
  coordinates, dark_residual = exact_select_coordinates(
    P0, J, metric, gauge_metric; mode=mode, cover_target=cover_target
  )

  coefficient = copy(Matrix{T}(residual))
  for (c, image) in zip(coordinates, images)
    iszero(c) || (coefficient += c * image)
  end
  coefficient = hermitian_part(coefficient)
  newborn, newborn_weights = exact_psd_factor(dark_residual, R)
  correction = exact_tangent_lift(
    active, weights, dark, hermitian_part(coefficient - known - dark_residual), metric
  )
  return ExactStaticSolution{T,R}(
    coordinates, coefficient, dark_residual, newborn, newborn_weights, correction
  )
end
