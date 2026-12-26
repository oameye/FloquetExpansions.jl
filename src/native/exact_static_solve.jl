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

ExactSpectrahedra.is_sign_error(::ParameterSignError) = true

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
  gram::Matrix{T}
  pivot_cols::Vector{Int}
  is_identity::Bool
end

function exact_dark_map(
  active::AbstractMatrix{T}, metric::Union{AbstractMatrix{T},LinearAlgebra.UniformScaling}
) where {T}
  n, k = size(active)
  if k == 0
    return ExactDarkMap{T}(
      exact_zeros(T, 0, n), exact_zeros(T, n, 0), exact_zeros(T, 0, 0), Int[], true
    )
  end
  pivot_cols = exact_row_basis(Matrix(transpose(active)))
  if isempty(pivot_cols)
    return ExactDarkMap{T}(
      exact_zeros(T, 0, n), exact_zeros(T, n, 0), exact_zeros(T, 0, 0), Int[], true
    )
  end
  basis =
    length(pivot_cols) == k ? Matrix{T}(active) : Matrix{T}(view(active, :, pivot_cols))
  GA = exact_metric_mul(metric, basis)
  gram = hermitian_part(exact_mul(Matrix(basis'), GA))
  left_inverse = exact_solve(gram, Matrix(GA'))
  return ExactDarkMap{T}(left_inverse, basis, gram, pivot_cols, false)
end

function dark_sandwich(dark::ExactDarkMap{T}, X::AbstractMatrix{T}) where {T}
  dark.is_identity && return Matrix{T}(X)
  all(iszero, X) && return exact_zeros(T, size(X, 1), size(X, 2))
  B = dark.basis
  C = dark.left_inverse
  CX = exact_mul_julia(C, X)
  Ct = Matrix(C')
  W = exact_mul_julia(X, Ct) - exact_mul_julia(B, exact_mul_julia(CX, Ct))
  out = Matrix{T}(X) - exact_mul_julia(B, CX) - exact_mul_julia(W, Matrix(B'))
  return hermitian_part(out)
end

function exact_tangent_lift(
  active::AbstractMatrix{T},
  weights::AbstractVector{R},
  dark::ExactDarkMap{T},
  target::AbstractMatrix{T},
) where {T,R}
  n, k = size(active)
  (k == 0 || isempty(dark.pivot_cols)) && return exact_zeros(T, n, k)
  C_map = dark.left_inverse
  TCt = exact_mul(target, Matrix(C_map'))
  C_TCt = exact_mul(C_map, TCt)
  U = hermitian_part(C_TCt)
  P_TCt = dark.is_identity ? TCt : TCt - exact_mul(dark.basis, C_TCt)
  if length(dark.pivot_cols) == k
    G_mat = dark.gram
    L_lyap = exact_scale_cols(G_mat, weights)
    RHS = hermitian_part(exact_mul(G_mat, U, G_mat))
    A_mat = exact_solve(G_mat, lyapunov(L_lyap, RHS))
    return exact_mul(active, A_mat) + exact_scale_cols(P_TCt, R[inv(w) for w in weights])
  end
  R_mat = exact_mul(C_map, active)
  M_B = hermitian_part(exact_mul(exact_scale_cols(R_mat, weights), Matrix(R_mat')))
  Minv_R = exact_solve(M_B, R_mat)
  half = T(inv(one(R) + one(R)))
  return exact_mul(dark.basis, half * exact_mul(U, Minv_R)) + exact_mul(P_TCt, Minv_R)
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
  S = Spectrahedron(P0, J)
  res = if mode === :cover
    ExactSpectrahedra.solve(S, MaxRank(; target=cover_target, weight=gauge_metric, metric))
  else
    ExactSpectrahedra.solve(S, MinNorm(; weight=gauge_metric, metric))
  end
  if !isfeasible(res)
    msg = if mode === :cover
      "the gauge family could not expand the dark face to cover the obstruction"
    else
      "the gauge family admits no positive semidefinite dark residual"
    end
    throw(NativePositivityError(msg, certificate(res)))
  end
  x = coordinates(res)
  dark_residual = matrix(res)
  fac = ExactSpectrahedra.factorization(res)

  coefficient = exact_eval_pencil(residual, images, x)
  correction = exact_tangent_lift(
    active, weights, dark, hermitian_part(coefficient - known - dark_residual)
  )
  return ExactStaticSolution{T,R}(
    x, coefficient, dark_residual, fac.factors, fac.weights, correction
  )
end
