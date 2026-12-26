"""
    FarkasCertificate{T}

Exact dual witness certifying that a [`Spectrahedron`](@ref) has no positive semidefinite
point. Carries `witness` (``W \\succeq 0`` with ``\\operatorname{tr}(W F_k) = 0`` and either
``\\operatorname{tr}(W P) < 0`` for a strict Farkas separation or
``\\operatorname{tr}(W P) = 0`` for a facial-reduction exposing witness whose induced kernel
equations have no solution), factor columns `obstructed` spanning the range of `W`, and the
solver `stage` symbol. See [Spectrahedra and facial reduction](@ref exact-spectrahedra-theory).

See also [`certificate`](@ref), [`solve`](@ref).
"""
struct FarkasCertificate{T}
  witness::Matrix{T}
  obstructed::Matrix{T}
  stage::Symbol
end

struct InfeasibleSpectrahedronError{C} <: Exception
  message::String
  certificate::C
end

function InfeasibleSpectrahedronError(message::String)
  return InfeasibleSpectrahedronError{Nothing}(message, nothing)
end

function Base.showerror(io::IO, error::InfeasibleSpectrahedronError)
  return print(io, error.message)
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
  P = Matrix{T}(Pb)
  for (c, val) in pairs(u)
    exact_axpy!(P, val, Fa[c])
  end
  return hermitian_part(P)
end

function exact_linear_combination(
  Fa::AbstractVector{<:AbstractMatrix{T}}, u::AbstractVector
) where {T}
  isempty(Fa) && throw(ArgumentError("direction list must be nonempty"))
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
        InfeasibleSpectrahedronError(
          "spectrahedron has a negative fixed diagonal entry",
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
  P_sub::AbstractMatrix{T}, lift_vec::F, ::Type{R}, stage::Symbol, message::String
) where {F,T,R}
  status, M_sub, _, w_sub = exact_ldl_or_witness(P_sub, R)
  if status !== :psd
    cert = status === :indefinite ? exact_rank1_farkas(lift_vec(w_sub), stage) : nothing
    throw(InfeasibleSpectrahedronError(message, cert))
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
    B = exact_mul(Matrix{T}(view(Fk, nz_rows, :)), U)
    all(iszero, B) && continue
    ker = exact_nullspace(B)
    isempty(ker) && return exact_zeros(T, n, 0)
    U = exact_mul(U, exact_columns(T, size(U, 2), ker))
  end
  (!any_nz || size(U, 2) == 0) && return exact_zeros(T, n, 0)
  U_final = U
  P_sub = hermitian_part(exact_mul(Matrix(U_final'), P, U_final))
  lifted = exact_subspace_kernel_or_throw(
    P_sub,
    v -> exact_mul(U_final, v),
    R,
    :common_kernel,
    "spectrahedron has an indefinite common-kernel block",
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
  FUs = Matrix{T}[exact_mul(Fk, U) for Fk in F]
  for j in 1:k, i in 1:n
    v0 = PU[i, j]
    re0 = real(v0)
    if !iszero(re0) || any(FU -> !iszero(real(FU[i, j])), FUs)
      push!(rows, R[real(FUs[c][i, j]) for c in 1:d])
      push!(rhs, -re0)
    end
    if !(T <: Real)
      im0 = imag(v0)
      if !iszero(im0) || any(FU -> !iszero(imag(FU[i, j])), FUs)
        push!(rows, R[imag(FUs[c][i, j]) for c in 1:d])
        push!(rhs, -im0)
      end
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
    cert = if isempty(F)
      st, _, _, w = exact_ldl_or_witness_safe(P, R)
      if st === :indefinite
        exact_rank1_farkas(w, stage)
      else
        FarkasCertificate{T}(hermitian_part(exact_mul(U, Matrix(U'))), Matrix{T}(U), stage)
      end
    else
      FarkasCertificate{T}(hermitian_part(exact_mul(U, Matrix(U'))), Matrix{T}(U), stage)
    end
    throw(
      InfeasibleSpectrahedronError(
        "spectrahedron cannot satisfy the vanishing-kernel face equations", cert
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
  P = Matrix{T}(P0)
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
        Matrix{T}(view(P, block, block)),
        v -> embed_subvector(v, block, n),
        R,
        :fixed_block,
        "spectrahedron has an indefinite fixed block",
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
  d == 0 && return copy(x0), hermitian_part(P0), exact_zeros(R, size(Z, 1), 0)
  M, rhs = exact_normal_equations(P0, F, metric, R)
  ok, u0, K = exact_rref_solve(M, rhs)
  ok || throw(ArgumentError("inconsistent normal equations in affine section"))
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

"""
    ExactSpectrahedra.exact_scalar_majorant(a)

Return a nonnegative exact majorant bounding `abs(a)` from above in the custom ordered
scalar field. Defaults to `abs(a)` for `Real` numbers.
"""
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
  bound = try
    exact_matrix_majorant(P, R)
  catch error
    is_sign_error(error) && return nothing
    rethrow()
  end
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
  G_diag = try
    G_tmp = exact_zeros(T, m, m)
    for i in 1:m
      row_sum = (R <: Rational ? one(R) : zero(R)) + gershgorin_row_sum(Pb, i, R)
      iszero(row_sum) && (row_sum = one(R))
      G_tmp[i, i] = T(row_sum)
    end
    G_tmp
  catch error
    is_sign_error(error) || rethrow()
    nothing
  end
  if !isnothing(G_diag)
    push!(targets, G_diag)
    if !isnothing(target_bonus)
      push!(targets, hermitian_part(G_diag + target_bonus))
    end
  elseif !isnothing(target_bonus)
    push!(targets, hermitian_part(Id + target_bonus))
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

float_matrix(M::AbstractMatrix) = Matrix{ComplexF64}(M)

function float_hermitian_vec!(out::AbstractVector{Float64}, M::AbstractMatrix{ComplexF64})
  m = size(M, 1)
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

function float_hermitian_vec(M::AbstractMatrix{ComplexF64})
  m = size(M, 1)
  return float_hermitian_vec!(Vector{Float64}(undef, m * m), M)
end

function float_normalized_basis(F::Vector{Matrix{ComplexF64}})
  d = length(F)
  d == 0 && return Int[], Float64[]
  m = size(F[1], 1)
  norms = Vector{Float64}(undef, d)
  V = zeros(Float64, m * m, d)
  v = Vector{Float64}(undef, m * m)
  for k in 1:d
    float_hermitian_vec!(v, F[k])
    nrm = LinearAlgebra.norm(v)
    norms[k] = nrm
    if nrm > 1.0e-14
      inv_nrm = inv(nrm)
      for i in eachindex(v)
        V[i, k] = v[i] * inv_nrm
      end
    end
  end
  qrF = LinearAlgebra.qr(V, LinearAlgebra.ColumnNorm())
  r_diag = abs.(LinearAlgebra.diag(qrF.R))
  tol = isempty(r_diag) ? 1.0e-12 : max(1.0e-12, 1.0e-11 * maximum(r_diag))
  rk = count(>(tol), r_diag)
  kept = sort!(Int[qrF.p[i] for i in 1:rk])
  return kept, Float64[norms[i] for i in kept]
end

function float_eval_pencil!(
  M::Matrix{ComplexF64},
  P::Matrix{ComplexF64},
  F::Vector{Matrix{ComplexF64}},
  u::AbstractVector{<:Real},
)
  copyto!(M, P)
  for (k, uk) in pairs(u)
    uk_f = Float64(uk)
    uk_f == 0.0 && continue
    LinearAlgebra.axpy!(uk_f, F[k], M)
  end
  m = size(M, 1)
  for j in 1:m
    M[j, j] = ComplexF64(real(M[j, j]), 0.0)
    for i in (j + 1):m
      v = 0.5 * (M[i, j] + conj(M[j, i]))
      M[i, j] = v
      M[j, i] = conj(v)
    end
  end
  return M
end

function float_eval_pencil(
  P::Matrix{ComplexF64}, F::Vector{Matrix{ComplexF64}}, u::AbstractVector{<:Real}
)
  return float_eval_pencil!(similar(P), P, F, u)
end

function barrier_dual_matrix(ch, μ::Float64, m::Int)
  LinearAlgebra.issuccess(ch) || return zeros(ComplexF64, m, m)
  Linv = inv(ch.L)
  return μ * (Linv' * Linv)
end

function barrier_objective(
  M_buf::Matrix{ComplexF64},
  P::Matrix{ComplexF64},
  F::Vector{Matrix{ComplexF64}},
  c_lin::Vector{Float64},
  Q_quad::Matrix{Float64},
  phase1::Bool,
  u_vec::Vector{Float64},
  s_try::Float64,
  μ_cur::Float64,
)
  m = size(P, 1)
  float_eval_pencil!(M_buf, P, F, u_vec)
  if phase1
    for i in 1:m
      M_buf[i, i] += s_try
    end
  end
  ch = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(M_buf); check=false)
  LinearAlgebra.issuccess(ch) || return Inf, ch
  logdet_M = 2.0 * sum(i -> log(real(ch.U[i, i])), 1:m)
  obj_val = if phase1
    s_try - μ_cur * logdet_M + 1.0e-10 * LinearAlgebra.dot(u_vec, u_vec)
  else
    LinearAlgebra.dot(c_lin, u_vec) + 0.5 * LinearAlgebra.dot(u_vec, Q_quad, u_vec) -
    μ_cur * logdet_M
  end
  return obj_val, ch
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
  M_buf = Matrix{ComplexF64}(undef, m, m)
  W_buf = Matrix{ComplexF64}(undef, m, m)
  tmp_buf = Matrix{ComplexF64}(undef, m, m)
  float_eval_pencil!(M_buf, P, F, u)
  ev0 = LinearAlgebra.eigmin(LinearAlgebra.Hermitian(M_buf))
  s = phase1 ? max(0.25, -ev0 + 0.5) : 0.0
  μ = μ_init
  dim = phase1 ? d + 1 : d
  G_mat = Matrix{Float64}(undef, m * m, dim)
  g = Vector{Float64}(undef, dim)
  H = Matrix{Float64}(undef, dim, dim)
  u_try = Vector{Float64}(undef, d)

  val0, ch0 = barrier_objective(M_buf, P, F, c_lin, Q_quad, phase1, u, s, μ)
  last_ch = ch0
  last_μ = μ
  for outer in 1:n_outer
    val, ch = if outer == 1
      (val0, ch0)
    else
      barrier_objective(M_buf, P, F, c_lin, Q_quad, phase1, u, s, μ)
    end
    if isfinite(val)
      last_ch = ch
      last_μ = μ
    end
    for _ in 1:n_inner
      isfinite(val) || break
      Linv = inv(ch.L)
      last_ch = ch
      last_μ = μ
      for k in 1:d
        LinearAlgebra.mul!(tmp_buf, Linv, F[k])
        LinearAlgebra.mul!(W_buf, tmp_buf, Linv')
        float_hermitian_vec!(view(G_mat, :, k), W_buf)
        tr_k = real(LinearAlgebra.tr(W_buf))
        g[k] = if phase1
          -μ * tr_k + 2.0e-10 * u[k]
        else
          c_lin[k] + LinearAlgebra.dot(view(Q_quad, k, :), u) - μ * tr_k
        end
      end
      if phase1
        LinearAlgebra.mul!(W_buf, Linv, Linv')
        float_hermitian_vec!(view(G_mat, :, d + 1), W_buf)
        g[d + 1] = 1.0 - μ * real(LinearAlgebra.tr(W_buf))
      end
      LinearAlgebra.mul!(H, G_mat', G_mat)
      LinearAlgebra.rmul!(H, μ)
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
      ch_H = LinearAlgebra.cholesky(LinearAlgebra.Hermitian(H); check=false)
      step = if LinearAlgebra.issuccess(ch_H)
        -(ch_H \ g)
      else
        for k in 1:dim
          H[k, k] += 1.0e-8
        end
        -(H \ g)
      end
      dec = -LinearAlgebra.dot(g, step)
      dec <= 1.0e-12 && break
      t = 1.0
      while t > 1.0e-12
        for k in 1:d
          u_try[k] = u[k] + t * step[k]
        end
        s_try = phase1 ? s + t * step[d + 1] : 0.0
        v_try, ch_try = barrier_objective(
          M_buf, P, F, c_lin, Q_quad, phase1, u_try, s_try, μ
        )
        if v_try <= val - 1.0e-4 * t * dec
          copyto!(u, u_try)
          s, val, ch = s_try, v_try, ch_try
          last_ch, last_μ = ch_try, μ
          break
        end
        t *= 0.5
      end
      t <= 1.0e-12 && break
      phase1 &&
        s < -1.0e-6 &&
        return :feasible, u, s, barrier_dual_matrix(last_ch, last_μ, m)
    end
    if phase1
      s < -1.0e-9 && return :feasible, u, s, barrier_dual_matrix(last_ch, last_μ, m)
      s - μ * m > 1.0e-6 &&
        outer >= 4 &&
        return :infeasible, u, s, barrier_dual_matrix(last_ch, last_μ, m)
    end
    μ *= μ_factor
    μ < 1.0e-12 && break
  end
  last_Y = barrier_dual_matrix(last_ch, last_μ, m)
  if phase1
    status = s < -1.0e-10 ? :feasible : (s > 1.0e-6 ? :infeasible : :boundary)
    return status, u, s, last_Y
  end
  return :ok, u, 0.0, last_Y
end

function exact_check_psd(M::AbstractMatrix{T}, ::Type{R}, strict_pd::Bool) where {T,R}
  return strict_pd ? exact_is_positive_definite(M, R) : exact_is_psd(M, R)
end

function exact_coordinate_polish!(
  u::Vector{R}, Pb::AbstractMatrix{T}, Fa::Vector{Matrix{T}}, strict_pd::Bool
) where {T,R<:Rational}
  d = length(u)
  P_cur = exact_eval_pencil(Pb, Fa, u)
  for k in sortperm(1:d; by=k -> denominator(u[k]), rev=true)
    denominator(u[k]) <= 1 && continue
    cur = u[k]
    Fk = Fa[k]
    bounds = R[cur, cur]
    for (idx, sgn) in ((1, -1), (2, 1))
      step = R(1, max(2, denominator(cur)))
      for _ in 1:6
        trial = bounds[idx] + sgn * step
        P_try = exact_axpy!(copy(P_cur), trial - cur, Fk)
        exact_check_psd(P_try, R, strict_pd) || break
        bounds[idx] = trial
        step *= 2
      end
    end
    cand = simplest_rational(bounds[1], bounds[2])
    if cand != cur
      P_try = exact_axpy!(copy(P_cur), cand - cur, Fk)
      if exact_check_psd(P_try, R, strict_pd)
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
  margin = strict_pd ? 1.0e-12 : -1.0e-11
  for tol in (0.5, 0.1, 0.02, 1.0e-3, 1.0e-5, 1.0e-7, 1.0e-10, 1.0e-13)
    cand = R[rationalize(I, x; tol) for x in u_num]
    (tol >= 1.0e-7 && !float_is_pd_margin(Pf, Ff, cand, margin)) && continue
    if exact_check_psd(exact_eval_pencil(Pb, Fa, cand), R, strict_pd)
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
  A = exact_zeros(R, strict_negative ? d : d + 1, hermitian_dim(m, T))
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
    coords = R[rationalize(I, x; tol) for x in coords_f]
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

function rational_entry(::Type{R}, z::ComplexF64, tol::Float64) where {R<:Rational}
  I = typeof(numerator(zero(R)))
  return rationalize(I, real(z); tol)
end

function rational_entry(::Type{Complex{R}}, z::ComplexF64, tol::Float64) where {R<:Rational}
  I = typeof(numerator(zero(R)))
  return Complex{R}(rationalize(I, real(z); tol), rationalize(I, imag(z); tol))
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
    k_small = length(small)
    M_f = Matrix{ComplexF64}(transpose(ev.vectors[:, small]))
    qrF = LinearAlgebra.qr(M_f, LinearAlgebra.ColumnNorm())
    M_rref = M_f[:, qrF.p[1:k_small]] \ M_f
    U_rat = T[rational_entry(T, M_rref[j, i], 2.0e-4) for i in 1:m, j in 1:k_small]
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
    if all(Fk -> iszero(exact_trace_product(W_comb, Fk)), Fa) &&
      exact_definitely_negative(real(exact_trace_product(W_comb, Pb)))
      return nothing, FarkasCertificate{T}(W_comb, obs_comb, sub_cert.stage)
    end
    return nothing, cert
  end
  return nothing, nothing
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
  Pb::AbstractMatrix{R},
  Fa::Vector{Matrix{R}},
  ::Type{R},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{R}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {R<:Rational}
  return exact_numeric_psd_search_impl(Pb, Fa, R, mode, cover_target, gauge_Q)
end

function exact_numeric_psd_search(
  Pb::AbstractMatrix{Complex{R}},
  Fa::Vector{Matrix{Complex{R}}},
  ::Type{R},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{Complex{R}}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {R<:Rational}
  return exact_numeric_psd_search_impl(Pb, Fa, R, mode, cover_target, gauge_Q)
end

function exact_numeric_psd_search_impl(
  Pb::AbstractMatrix{T},
  Fa::Vector{Matrix{T}},
  ::Type{R},
  mode::Symbol=:minimal,
  cover_target::Union{Nothing,Matrix{T}}=nothing,
  gauge_Q::Union{Nothing,Matrix{Float64}}=nothing,
) where {T,R<:Rational}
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
  hdim = hermitian_dim(m, T)
  if !(R <: Rational) && d <= max(4, hdim)
    return F_act, Z_act, Z_zero
  end
  V_full = exact_zeros(R, hdim, d)
  for (k, Fk) in pairs(F_act)
    pack_hermitian_vector!(view(V_full, :, k), view(Fk, supp, supp))
  end
  nz_rows = Int[r for r in 1:hdim if any(!iszero, view(V_full, r, :))]
  isempty(nz_rows) &&
    return Matrix{T}[], exact_zeros(R, size(Z_act, 1), 0), hcat(Z_zero, Z_act)
  V = length(nz_rows) == hdim ? V_full : V_full[nz_rows, :]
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
  Pb = Matrix{T}(view(P_cur, active, active))
  Fa = Matrix{T}[Matrix{T}(view(Fk, active, active)) for Fk in F_cur]
  W_sub = isnothing(cover_target) ? nothing : Matrix{T}(view(cover_target, active, active))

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

function try_certify_candidate(
  x_cand::Union{Nothing,Vector{R}},
  P0::AbstractMatrix{T},
  J::Vector{Matrix{T}},
  Z_zero::Matrix{R},
  gauge_metric::AbstractMatrix{R},
  ::Type{R},
) where {T,R}
  isnothing(x_cand) && return nothing
  x_proj = exact_reproject_kernel(x_cand, Z_zero, gauge_metric)
  P_cand = exact_eval_pencil(P0, J, x_proj)
  st, nb, wt, _ = exact_ldl_or_witness_safe(P_cand, R)
  return st === :psd ? (x_proj, P_cand, nb, wt) : nothing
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
  Z_zero_init = isempty(zero_idx) ? exact_zeros(R, p, 0) : Z_fac[:, zero_idx]
  Z_act_init = isempty(nonzero_idx) ? exact_zeros(R, p, 0) : Z_fac[:, nonzero_idx]
  F_act_init = Matrix{T}[F_fac[k] for k in nonzero_idx]
  F_act, Z_act, Z_zero = exact_compress_pencil(
    P_fac, F_act_init, Z_act_init, Z_zero_init, R
  )

  if mode === :cover && !isempty(F_act)
    x_cov, cert = exact_psd_search(
      P_fac, F_act, x_fac, Z_act, gauge_metric, R, :cover, cover_target
    )
    res = try_certify_candidate(x_cov, P0, J, Z_zero, gauge_metric, R)
    isnothing(res) || return res
    if !isnothing(cert)
      throw(
        InfeasibleSpectrahedronError(
          "spectrahedron could not expand to cover the target face", cert
        ),
      )
    end
  end

  x_sec, P_sec, _ = exact_affine_section(P_fac, F_act, x_fac, Z_act, metric, gauge_metric)
  x_sec = exact_reproject_kernel(x_sec, Z_zero, gauge_metric)
  st_sec, nb_sec, wt_sec, w_sec = exact_ldl_or_witness_safe(P_sec, R)
  st_sec === :psd && return x_sec, P_sec, nb_sec, wt_sec

  if !isempty(F_act)
    x_psd, cert = exact_psd_search(P_fac, F_act, x_fac, Z_act, gauge_metric, R, :minimal)
    res = try_certify_candidate(x_psd, P0, J, Z_zero, gauge_metric, R)
    isnothing(res) || return res
    if !isnothing(cert)
      throw(
        InfeasibleSpectrahedronError(
          "spectrahedron admits no positive semidefinite point", cert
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
    InfeasibleSpectrahedronError(
      "spectrahedron admits no positive semidefinite point", cert
    ),
  )
end
