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
  left_inverse::Matrix{T}
  basis::Matrix{T}
  pivot_cols::Vector{Int}
  is_identity::Bool
end

exact_definitely_negative(x::Real) = x < 0
exact_definitely_positive(x::Real) = x > 0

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

function exact_dark_map(
  active::AbstractMatrix{T}, metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling}
) where {T}
  n, k = size(active)
  if k == 0
    return ExactDarkMap{T}(exact_zeros(T, 0, n), exact_zeros(T, n, 0), Int[], true)
  end
  pivot_cols = exact_row_basis(Matrix(transpose(active)))
  if isempty(pivot_cols)
    return ExactDarkMap{T}(exact_zeros(T, 0, n), exact_zeros(T, n, 0), Int[], true)
  end
  basis = length(pivot_cols) == k ? Matrix{T}(active) : Matrix{T}(active[:, pivot_cols])
  GA = exact_metric_mul(metric, basis)
  gram = exact_mul(Matrix(basis'), GA)
  left_inverse = exact_solve(gram, Matrix(GA'))
  return ExactDarkMap{T}(left_inverse, basis, pivot_cols, false)
end

function dark_sandwich(dark::ExactDarkMap{T}, X::AbstractMatrix{T}) where {T}
  dark.is_identity && return copy(Matrix{T}(X))
  all(iszero, X) && return exact_zeros(T, size(X, 1), size(X, 2))
  B = dark.basis
  C = dark.left_inverse
  CX = exact_mul_julia(C, X)
  Ct = Matrix(C')
  W = exact_mul_julia(X, Ct) - exact_mul_julia(B, exact_mul_julia(CX, Ct))
  out = copy(Matrix{T}(X)) - exact_mul_julia(B, CX) - exact_mul_julia(W, Matrix(B'))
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
  components = exact_ldl_connected_components(A)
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
    error isa ParameterSignError &&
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
  status === :psd || throw(NativePositivityError("matrix is not positive semidefinite"))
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
  comps = exact_ldl_connected_components(L)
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
  TCt = exact_mul(target, Matrix(C_map'))
  C_TCt = exact_mul(C_map, TCt)
  U = hermitian_part(C_TCt)
  P_TCt = dark.is_identity ? TCt : TCt - exact_mul(dark.basis, C_TCt)
  if length(dark.pivot_cols) == k
    G_mat = hermitian_part(exact_mul(Matrix(active'), exact_metric_mul(metric, active)))
    L_lyap = exact_scale_cols(G_mat, weights)
    RHS = hermitian_part(exact_mul(G_mat, U, G_mat))
    A_mat = exact_solve(G_mat, exact_hermitian_lyapunov(L_lyap, RHS, R))
    return exact_mul(active, A_mat) + exact_scale_cols(P_TCt, R[inv(w) for w in weights])
  end
  R_mat = exact_mul(C_map, active)
  M_B = hermitian_part(exact_mul(exact_scale_cols(R_mat, weights), Matrix(R_mat')))
  Minv_R = exact_solve(M_B, R_mat)
  half = T(inv(one(R) + one(R)))
  return exact_mul(dark.basis, half * exact_mul(U, Minv_R)) + exact_mul(P_TCt, Minv_R)
end

function exact_axpy!(P::Matrix{T}, val, F::AbstractMatrix{T}) where {T}
  iszero(val) && return P
  for j in axes(P, 2), i in axes(P, 1)
    v = F[i, j]
    iszero(v) || (P[i, j] += val * v)
  end
  return P
end

function exact_eval_pencil(
  Pb::AbstractMatrix{T}, Fa::AbstractVector{<:AbstractMatrix{T}}, u::AbstractVector
) where {T}
  P = copy(Matrix{T}(Pb))
  for (c, val) in pairs(u)
    exact_axpy!(P, val, Fa[c])
  end
  return hermitian_part(P)
end

function exact_linear_combination(
  Fa::AbstractVector{<:AbstractMatrix{T}}, u::AbstractVector
) where {T}
  m = size(Fa[1], 1)
  return exact_eval_pencil(exact_zeros(T, m, m), Fa, u)
end

function exact_combine_pencil(
  Fa::AbstractVector{<:AbstractMatrix{T}}, W::AbstractMatrix
) where {T}
  return Matrix{T}[exact_linear_combination(Fa, view(W, :, col)) for col in axes(W, 2)]
end

function exact_rank1_farkas(w::AbstractVector{T}, stage::Symbol) where {T}
  n = length(w)
  W = T[w[i] * conj(w[j]) for i in 1:n, j in 1:n]
  return FarkasCertificate{T}(W, reshape(Vector{T}(w), n, 1), stage)
end

function exact_zero_singletons(P::AbstractMatrix{T}, F::Vector{Matrix{T}}) where {T}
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

function exact_fixed_block(n::Int, F::Vector{Matrix{T}}) where {T}
  fixed = Int[i for i in 1:n if !any(Fk -> !iszero(Fk[i, i]), F)]
  return Int[i for i in fixed if all(j -> all(Fk -> iszero(Fk[i, j]), F), fixed)]
end

function exact_subspace_kernel_or_throw(
  P_sub::AbstractMatrix{T}, lift_vec::Function, ::Type{R}, stage::Symbol, message::String
) where {T,R}
  status, M_sub, _, w_sub = exact_ldl_or_witness(P_sub, R)
  if status !== :psd
    cert = status === :indefinite ? exact_rank1_farkas(lift_vec(w_sub), stage) : nothing
    throw(NativePositivityError(message, cert))
  end
  size(M_sub, 2) == size(P_sub, 1) && return Vector{T}[]
  return Vector{T}[lift_vec(v) for v in exact_nullspace(P_sub)]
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
    U = exact_mul(U, exact_columns(T, size(U, 2), ker))
  end
  (!any_nz || size(U, 2) == 0) && return exact_zeros(T, n, 0)
  P_sub = hermitian_part(exact_mul(Matrix(U'), P, U))
  lifted = exact_subspace_kernel_or_throw(
    P_sub,
    v -> exact_mul(U, v),
    R,
    :common_kernel,
    "the gauge family cannot lift an indefinite common-kernel dark block",
  )
  return exact_columns(T, n, lifted)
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
    cert = FarkasCertificate{T}(
      hermitian_part(exact_mul(U, Matrix(U'))), Matrix{T}(U), stage
    )
    throw(
      NativePositivityError(
        "the gauge family cannot clear rows coupled to a vanishing dark kernel", cert
      ),
    )
  end
  P_new = exact_eval_pencil(P, F, dx)
  x0_new = x0 + exact_mul(Z, dx)
  Z_new = exact_mul(Z, W)
  F_new = exact_combine_pencil(F, W)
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
    zs = exact_zero_singletons(P, F)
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
    block = exact_fixed_block(n, F)
    if !isempty(block)
      lifted = exact_subspace_kernel_or_throw(
        Matrix{T}(P[block, block]),
        v -> embed_subvector(v, block, n),
        R,
        :fixed_block,
        "the gauge family cannot lift an indefinite untouched dark block",
      )
      if !isempty(lifted)
        changed, P, F, x, Z = exact_apply_subspace_constraints(
          P, F, x, Z, exact_columns(T, n, lifted), R, :fixed_block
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
  F_nz = [exact_nonzeros(Fk) for Fk in F]
  GP0 = metric isa LinearAlgebra.UniformScaling ? P0 : exact_mul(metric, P0, metric)
  GF = if metric isa LinearAlgebra.UniformScaling
    F
  else
    Matrix{T}[exact_mul(metric, Fk, metric) for Fk in F]
  end
  for i in 1:d
    rhs[i] = -real(exact_trace_product(F_nz[i], GP0))
    for j in i:d
      v = real(exact_trace_product(F_nz[i], GF[j]))
      M[i, j] = v
      M[j, i] = v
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
  ZK = exact_mul(Z, K)
  x = exact_reproject_kernel(x0 + exact_mul(Z, u0), ZK, gauge_metric)
  return x, exact_eval_pencil(P0, F, u0), ZK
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

function gershgorin_row_sum(P::AbstractMatrix, i::Int, ::Type{R}) where {R}
  row_sum = exact_scalar_majorant(real(P[i, i]))
  for j in axes(P, 2)
    j == i && continue
    v = P[i, j]
    iszero(v) && continue
    row_sum += exact_scalar_majorant(real(v)) + exact_scalar_majorant(imag(v))
  end
  return row_sum
end

function exact_matrix_majorant(P::AbstractMatrix{T}, ::Type{R}) where {T,R}
  n = size(P, 1)
  bound = zero(R)
  for i in 1:n
    row_sum = gershgorin_row_sum(P, i, R)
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
  P::AbstractMatrix{T}, D::AbstractMatrix{T}, ::Type{R}, shrink::Bool=true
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
  ::Type{R},
  shrink::Bool=true,
  target_bonus::Union{Nothing,Matrix{T}}=nothing,
) where {T,R}
  d = length(Fa)
  d == 0 && return nothing
  m = size(Pb, 1)
  for (j, Fj) in pairs(Fa)
    for sgn in (one(R), -one(R))
      D = sgn * Fj
      t = exact_lift_along_direction(Pb, D, R, shrink)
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
    row_sum = (R <: Rational ? one(R) : zero(R)) + gershgorin_row_sum(Pb, i, R)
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
    ok, u_dir = exact_particular_solve(M, rhs)
    ok || continue
    D = exact_linear_combination(Fa, u_dir)
    t = exact_lift_along_direction(Pb, D, R, shrink)
    isnothing(t) || return t * u_dir
  end
  return nothing
end

float_matrix(M::AbstractMatrix{Complex{R}}) where {R<:Rational} = Matrix{ComplexF64}(M)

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
  d == 0 && return Int[], Float64[]
  m = size(F[1], 1)
  norms = Vector{Float64}(undef, d)
  V = zeros(Float64, m * m, d)
  for k in 1:d
    v = float_hermitian_vec(F[k])
    nrm = LinearAlgebra.norm(v)
    norms[k] = nrm
    nrm > 1.0e-14 && (V[:, k] = v ./ nrm)
  end
  qrF = LinearAlgebra.qr(V, LinearAlgebra.ColumnNorm())
  r_diag = abs.(LinearAlgebra.diag(qrF.R))
  tol = isempty(r_diag) ? 1.0e-12 : max(1.0e-12, 1.0e-11 * maximum(r_diag))
  rk = count(>(tol), r_diag)
  kept = sort!(Int[qrF.p[i] for i in 1:rk])
  return kept, Float64[norms[i] for i in kept]
end

function float_eval_pencil(
  P::Matrix{ComplexF64}, F::Vector{Matrix{ComplexF64}}, u::AbstractVector{<:Real}
)
  M = copy(P)
  for (k, uk) in pairs(u)
    uk_f = Float64(uk)
    uk_f == 0.0 && continue
    LinearAlgebra.axpy!(uk_f, F[k], M)
  end
  return 0.5 .* (M .+ M')
end

function barrier_solve(
  P::Matrix{ComplexF64},
  F::Vector{Matrix{ComplexF64}},
  c_lin::Vector{Float64},
  Q_quad::Matrix{Float64},
  u_init::Vector{Float64},
  phase1::Bool,
  μ_init::Float64,
  μ_factor::Float64,
  n_outer::Int,
  n_inner::Int,
)
  m = size(P, 1)
  d = length(F)
  u = copy(u_init)
  ev0 = LinearAlgebra.eigmin(LinearAlgebra.Hermitian(float_eval_pencil(P, F, u)))
  s = phase1 ? max(0.25, -ev0 + 0.5) : 0.0
  μ = μ_init
  dim = phase1 ? d + 1 : d
  G_mat = Matrix{Float64}(undef, m * m, dim)
  last_Y = zeros(ComplexF64, m, m)

  function objective(u_try::Vector{Float64}, s_try::Float64, μ_cur::Float64)
    M = float_eval_pencil(P, F, u_try)
    if phase1
      for i in 1:m
        M[i, i] += s_try
      end
    end
    ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
    LinearAlgebra.issuccess(ch) || return Inf, ch
    logdet_M = 2.0 * sum(i -> log(real(ch.U[i, i])), 1:m)
    val = if phase1
      s_try - μ_cur * logdet_M + 1.0e-10 * LinearAlgebra.dot(u_try, u_try)
    else
      LinearAlgebra.dot(c_lin, u_try) + 0.5 * LinearAlgebra.dot(u_try, Q_quad * u_try) -
      μ_cur * logdet_M
    end
    return val, ch
  end

  for outer in 1:n_outer
    val, ch = objective(u, s, μ)
    for _ in 1:n_inner
      isfinite(val) || break
      Linv = inv(ch.L)
      last_Y = μ * (Linv' * Linv)
      g = zeros(Float64, dim)
      for k in 1:d
        W_k = Linv * F[k] * Linv'
        G_mat[:, k] = float_hermitian_vec(W_k)
        tr_k = real(LinearAlgebra.tr(W_k))
        g[k] = if phase1
          -μ * tr_k + 2.0e-10 * u[k]
        else
          c_lin[k] + LinearAlgebra.dot(view(Q_quad, k, :), u) - μ * tr_k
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
        v_try, ch_try = objective(u_try, s_try, μ)
        if v_try <= val - 1.0e-4 * t * dec
          u, s, val, ch = u_try, s_try, v_try, ch_try
          break
        end
        t *= 0.5
      end
      t <= 1.0e-12 && break
      phase1 && s < -1.0e-6 && return :feasible, u, s, last_Y
    end
    if phase1
      s < -1.0e-9 && return :feasible, u, s, last_Y
      s - μ * m > 1.0e-6 && outer >= 4 && return :infeasible, u, s, last_Y
    end
    μ *= μ_factor
    μ < 1.0e-12 && break
  end
  if phase1
    status = s < -1.0e-10 ? :feasible : (s > 1.0e-6 ? :infeasible : :boundary)
    return status, u, s, last_Y
  end
  return :ok, u, 0.0, last_Y
end

function exact_coordinate_polish!(
  u::Vector{R}, Pb::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, strict_pd::Bool
) where {T,R<:Rational}
  d = length(u)
  P_cur = exact_eval_pencil(Pb, Fa, u)
  check_psd = strict_pd ? exact_is_positive_definite : exact_is_psd
  for k in sortperm(1:d; by=k -> denominator(u[k]), rev=true)
    denominator(u[k]) <= 1 && continue
    cur = u[k]
    Fk = Fa[k]
    bounds = R[cur, cur]
    for (idx, sgn) in ((1, -1), (2, 1))
      step = R(1, max(2, denominator(cur)))
      for _ in 1:6
        trial = bounds[idx] + sgn * step
        P_try = hermitian_part(exact_axpy!(copy(P_cur), trial - cur, Fk))
        check_psd(P_try, R) || break
        bounds[idx] = trial
        step *= 2
      end
    end
    cand = simplest_rational(bounds[1], bounds[2])
    if cand != cur
      P_try = hermitian_part(exact_axpy!(copy(P_cur), cand - cur, Fk))
      if check_psd(P_try, R)
        u[k] = cand
        P_cur = P_try
      end
    end
  end
  return u
end

function float_is_pd_margin(
  Pf::Matrix{ComplexF64}, Ff::Vector{Matrix{ComplexF64}}, u_rat::Vector{R}, margin::Float64
) where {R<:Rational}
  M = float_eval_pencil(Pf, Ff, u_rat)
  scaled_margin = margin * max(1.0e-30, LinearAlgebra.norm(Pf))
  for i in axes(M, 1)
    M[i, i] -= scaled_margin
  end
  return LinearAlgebra.issuccess(
    LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M); check=false)
  )
end

function exact_round_and_certify(
  u_num::Vector{Float64},
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  Pf::Matrix{ComplexF64},
  Ff::Vector{Matrix{ComplexF64}},
  ::Type{R},
  strict_pd::Bool=false,
) where {T,R<:Rational}
  all(isfinite, u_num) || return nothing
  I = typeof(numerator(zero(R)))
  check_psd = strict_pd ? exact_is_positive_definite : exact_is_psd
  margin = strict_pd ? 1.0e-12 : -1.0e-11
  for tol in (0.5, 0.1, 0.02, 1.0e-3, 1.0e-5, 1.0e-7, 1.0e-10, 1.0e-13)
    cand = R[rationalize(I, x; tol=tol) for x in u_num]
    (tol >= 1.0e-7 && !float_is_pd_margin(Pf, Ff, cand, margin)) && continue
    if check_psd(exact_eval_pencil(Pb, Fa, cand), R)
      return exact_coordinate_polish!(cand, Pb, Fa, strict_pd)
    end
  end
  return nothing
end

function exact_certify_dual_certificate(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  Y_num::Matrix{ComplexF64},
  ::Type{R},
  strict_negative::Bool=true,
) where {T,R<:Rational}
  stage = strict_negative ? :farkas : :exposing_face
  m = size(Pb, 1)
  d = length(Fa)
  two = one(R) + one(R)
  A = exact_zeros(R, strict_negative ? d : d + 1, m * m)
  for i in 1:d
    pack_hermitian_vector!(view(A, i, :), Fa[i], two)
  end
  strict_negative || pack_hermitian_vector!(view(A, d + 1, :), Pb, two)
  ker = exact_nullspace(A)
  isempty(ker) && return nothing
  W_basis = Matrix{T}[unpack_hermitian_vector(v, m, T) for v in ker]
  B_f = reduce(hcat, Vector{Float64}[float_hermitian_vec(float_matrix(W)) for W in W_basis])
  coords_f = B_f \ float_hermitian_vec(0.5 .* (Y_num .+ Y_num'))
  all(isfinite, coords_f) || return nothing
  I = typeof(numerator(zero(R)))
  for tol in (0.1, 1.0e-2, 1.0e-4, 1.0e-7, 1.0e-11)
    coords = R[rationalize(I, x; tol=tol) for x in coords_f]
    all(iszero, coords) && continue
    W = exact_linear_combination(W_basis, coords)
    status, cols, _, _ = exact_ldl_or_witness(W, R)
    (status === :psd && size(cols, 2) > 0) || continue
    tr_val = real(exact_trace_product(W, Pb))
    if strict_negative
      exact_definitely_negative(tr_val) || continue
    else
      exact_definitely_positive(tr_val) && continue
    end
    return FarkasCertificate{T}(W, cols, stage)
  end
  return nothing
end

function exact_snap_minimal_face(
  P_cur::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, u_cur::Vector{R}, ::Type{R}
) where {T,R<:Rational}
  m = size(P_cur, 1)
  I = typeof(numerator(zero(R)))
  ev = LinearAlgebra.eigen(LinearAlgebra.Hermitian(float_matrix(P_cur)))
  scale = max(1.0, maximum(abs, ev.values))
  for cutoff in (1.0e-4, 1.0e-6, 1.0e-8)
    small = Int[i for i in 1:m if ev.values[i] <= cutoff * scale]
    (isempty(small) || length(small) == m) && continue
    k_small = length(small)
    M_f = Matrix{ComplexF64}(transpose(ev.vectors[:, small]))
    qrF = LinearAlgebra.qr(M_f, LinearAlgebra.ColumnNorm())
    M_rref = M_f[:, qrF.p[1:k_small]] \ M_f
    U_rat = T[
      T(
        rationalize(I, real(M_rref[j, i]); tol=2.0e-4),
        rationalize(I, imag(M_rref[j, i]); tol=2.0e-4),
      ) for i in 1:m, j in 1:k_small
    ]
    A, rhs = exact_null_constraints(P_cur, Fa, U_rat, R)
    isempty(rhs) && continue
    ok, du = exact_particular_solve(A, rhs)
    ok || continue
    exact_is_psd(exact_eval_pencil(P_cur, Fa, du), R) && return u_cur + du
  end
  return u_cur
end

function exact_boundary_face_search(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  Y_num::Matrix{ComplexF64},
  ::Type{R},
  mode::Symbol,
  cover_target::Union{Nothing,Matrix{T}},
) where {T,R<:Rational}
  cert = exact_certify_dual_certificate(Pb, Fa, Y_num, R, false)
  isnothing(cert) && return nothing, nothing
  m = size(Pb, 1)
  A, rhs = exact_null_constraints(Pb, Fa, cert.obstructed, R)
  ok, du, W = exact_rref_solve(A, rhs)
  ok || return nothing, cert
  Pb_sub = exact_eval_pencil(Pb, Fa, du)
  mode === :minimal && exact_is_psd(Pb_sub, R) && return du, nothing
  size(W, 2) == 0 && return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
  Fa_sub = exact_combine_pencil(Fa, W)
  comp = exact_nullspace(Matrix(cert.obstructed'))
  isempty(comp) && return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
  Q = exact_columns(T, m, comp)
  Qt = Matrix(Q')
  Pb_red = hermitian_part(exact_mul(Qt, Pb_sub, Q))
  Fa_red_all = Matrix{T}[hermitian_part(exact_mul(Qt, Fk, Q)) for Fk in Fa_sub]
  nz_idx = Int[i for (i, Fk) in pairs(Fa_red_all) if !all(iszero, Fk)]
  isempty(nz_idx) && return exact_is_psd(Pb_sub, R) ? (du, nothing) : (nothing, cert)
  W_red = isnothing(cover_target) ? nothing : hermitian_part(exact_mul(Qt, cover_target, Q))
  sub_u, sub_cert = exact_numeric_psd_search(
    Pb_red, Matrix{T}[Fa_red_all[i] for i in nz_idx], R, mode, W_red
  )
  if !isnothing(sub_u)
    return du + exact_mul(W, embed_subvector(sub_u, nz_idx, size(W, 2))), nothing
  end
  if !isnothing(sub_cert)
    W_comb = hermitian_part(cert.witness + exact_mul(Q, sub_cert.witness, Qt))
    obs_comb = hcat(cert.obstructed, exact_mul(Q, sub_cert.obstructed))
    return nothing, FarkasCertificate{T}(W_comb, obs_comb, sub_cert.stage)
  end
  return nothing, cert
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  ::Type{R},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {T,R}
  return nothing, nothing
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{Complex{R}},
  Fa::Vector{Matrix{Complex{R}}},
  ::Type{R},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{Complex{R}}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {R<:Rational}
  d = length(Fa)
  d == 0 && return nothing, nothing
  Pf_raw = float_matrix(Pb)
  p_scale = max(1.0, LinearAlgebra.norm(Pf_raw))
  Pf = Pf_raw ./ p_scale
  Ff_raw = Matrix{ComplexF64}[float_matrix(Fk) for Fk in Fa]
  kept, kept_norms = float_normalized_basis(Ff_raw)
  isempty(kept) && return nothing, nothing
  rk = length(kept)
  Q_id = Matrix{Float64}(LinearAlgebra.I, rk, rk)
  Ff = Matrix{ComplexF64}[Ff_raw[idx] ./ nrm for (idx, nrm) in zip(kept, kept_norms)]
  scales = Float64[p_scale / nrm for nrm in kept_norms]

  status, u_n, _, Y_num = barrier_solve(
    Pf, Ff, zeros(Float64, rk), Q_id, zeros(Float64, rk), true, 1.0, 0.25, 14, 10
  )
  if status === :infeasible
    cert = exact_certify_dual_certificate(Pb, Fa, Y_num, R, true)
    !isnothing(cert) && return nothing, cert
    status = :boundary
  end
  if status === :boundary
    return exact_boundary_face_search(Pb, Fa, Y_num, R, mode, cover_target)
  end

  if mode === :cover
    Q_eff = if isnothing(gauge_Q)
      Q_id
    else
      Q_sub = gauge_Q[kept, kept] .* (scales * scales')
      Q_sub ./ max(1.0, LinearAlgebra.norm(Q_sub)) + 1.0e-6 * Q_id
    end
    c_lin = zeros(Float64, rk)
    if !isnothing(cover_target)
      W_f = float_matrix(cover_target)
      tr_w = real(LinearAlgebra.tr(W_f))
      if tr_w > 1.0e-12
        W_hat = W_f ./ tr_w
        c_lin = Float64[-real(LinearAlgebra.dot(W_hat, Ff[k])) for k in 1:rk]
      end
    end
    _, u_n, _, _ = barrier_solve(Pf, Ff, c_lin, Q_eff, u_n, false, 1.0, 1.0, 1, 20)
  else
    c_min = Float64[real(LinearAlgebra.tr(Ff[k])) for k in 1:rk]
    _, u_n, _, _ = barrier_solve(Pf, Ff, c_min, 1.0e-6 * Q_id, u_n, false, 0.25, 0.2, 8, 8)
  end

  u_full = zeros(Float64, d)
  for (j, idx) in pairs(kept)
    u_full[idx] = u_n[j] * scales[j]
  end
  u_rat = exact_round_and_certify(u_full, Pb, Fa, Pf_raw, Ff_raw, R, mode === :cover)
  if isnothing(u_rat) && mode === :cover
    u_rat = exact_round_and_certify(u_full, Pb, Fa, Pf_raw, Ff_raw, R, false)
  end
  isnothing(u_rat) && return nothing, nothing
  if mode === :minimal
    u_rat = exact_snap_minimal_face(exact_eval_pencil(Pb, Fa, u_rat), Fa, u_rat, R)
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
  V_full = exact_zeros(R, m * m, d)
  for (k, Fk) in pairs(F_act)
    pack_hermitian_vector!(view(V_full, :, k), view(Fk, supp, supp))
  end
  nz_rows = Int[r for r in 1:(m * m) if any(!iszero, view(V_full, r, :))]
  isempty(nz_rows) &&
    return Matrix{T}[], exact_zeros(R, size(Z_act, 1), 0), hcat(Z_zero, Z_act)
  V = V_full[nz_rows, :]
  basis_cols = exact_row_basis(Matrix(transpose(V)))
  length(basis_cols) == d && return F_act, Z_act, Z_zero
  ker = exact_nullspace(V)
  isempty(ker) && return F_act, Z_act, Z_zero
  K_mat = exact_columns(R, d, ker)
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
  ::Type{R},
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

  u_alg = exact_algebraic_psd_lift(Pb, Fa, R, mode === :minimal, W_sub)
  if !isnothing(u_alg) && mode === :minimal
    return x_cur + exact_mul(Z_cur, u_alg), nothing
  end

  gauge_Q = if mode === :cover && R <: Rational
    G_red = exact_mul(Matrix(transpose(Z_cur)), gauge_metric, Z_cur)
    Float64[Float64(G_red[i, j]) for i in axes(G_red, 1), j in axes(G_red, 2)]
  else
    nothing
  end
  u_num, cert_sub = exact_numeric_psd_search(Pb, Fa, R, mode, W_sub, gauge_Q)
  if !isnothing(u_num)
    return x_cur + exact_mul(Z_cur, u_num), nothing
  end
  if !isnothing(u_alg)
    return x_cur + exact_mul(Z_cur, u_alg), nothing
  end
  if !isnothing(cert_sub)
    W_full = embed_submatrix(cert_sub.witness, active, n)
    obs_full = embed_subcolumns(cert_sub.obstructed, active, n)
    return nothing, FarkasCertificate{T}(W_full, obs_full, cert_sub.stage)
  end
  return nothing, nothing
end

function exact_select_coordinates(
  P0::AbstractMatrix{T},
  J::Vector{Matrix{T}},
  metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling},
  gauge_metric::AbstractMatrix{R},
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

  function try_certify_candidate(x_cand::Union{Nothing,Vector{R}})
    isnothing(x_cand) && return nothing
    x_proj = exact_reproject_kernel(x_cand, Z_zero, gauge_metric)
    P_cand = exact_eval_pencil(P0, J, x_proj)
    st, nb, wt, _ = exact_ldl_or_witness_safe(P_cand, R)
    return st === :psd ? (x_proj, P_cand, nb, wt) : nothing
  end

  if mode === :cover && !isempty(F_act)
    x_cov, cert = exact_psd_search(
      P_fac, F_act, x_fac, Z_act, gauge_metric, R, :cover, cover_target
    )
    res = try_certify_candidate(x_cov)
    isnothing(res) || return res
    throw(
      NativePositivityError(
        "the gauge family could not expand the dark face to cover the obstruction", cert
      ),
    )
  end

  x_sec, P_sec, _ = exact_affine_section(P_fac, F_act, x_fac, Z_act, metric, gauge_metric)
  x_sec = exact_reproject_kernel(x_sec, Z_zero, gauge_metric)
  st_sec, nb_sec, wt_sec, w_sec = exact_ldl_or_witness_safe(P_sec, R)
  st_sec === :psd && return x_sec, P_sec, nb_sec, wt_sec

  if !isempty(F_act)
    x_psd, cert = exact_psd_search(P_fac, F_act, x_fac, Z_act, gauge_metric, R, :minimal)
    res = try_certify_candidate(x_psd)
    isnothing(res) || return res
    if !isnothing(cert)
      throw(
        NativePositivityError(
          "the gauge family admits no positive semidefinite dark residual", cert
        ),
      )
    end
  end

  st_sec === :sign_error && exact_ldl_or_witness(P_sec, R)
  cert = if st_sec === :indefinite && all(Fk -> iszero(exact_quad_form(w_sec, Fk)), F_act)
    exact_rank1_farkas(w_sec, :indefinite_residual)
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
  gauge_metric::AbstractMatrix{R},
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
  coordinates, dark_residual, newborn, newborn_weights = exact_select_coordinates(
    P0, J, metric, gauge_metric, mode, cover_target
  )

  coefficient = exact_eval_pencil(residual, images, coordinates)
  correction = exact_tangent_lift(
    active, weights, dark, hermitian_part(coefficient - known - dark_residual), metric
  )
  return ExactStaticSolution{T,R}(
    coordinates, coefficient, dark_residual, newborn, newborn_weights, correction
  )
end
