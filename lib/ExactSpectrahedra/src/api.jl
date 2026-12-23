"""
    Spectrahedron(P, F)

Hermitian affine spectrahedron ``\\{x \\in \\mathbb{R}^d : P + \\sum_k x_k F_k \\succeq 0\\}``
defined by a square base matrix `P` and direction matrices `F`. Calling `S(x)` evaluates
``P + \\sum_k x_k F_k`` exactly. See [Spectrahedra and facial reduction](@ref exact-spectrahedra-theory).

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}}; R = Rational{BigInt};

julia> S = Spectrahedron(Q[0 1; 1 0], [Q[1 0; 0 1]]);

julia> S(R[2]) == Q[2 1; 1 2]
true
```

See also [`solve`](@ref), [`MinNorm`](@ref), [`MaxRank`](@ref).
"""
struct Spectrahedron{T}
  P::Matrix{T}
  F::Vector{Matrix{T}}
  function Spectrahedron(
    P::AbstractMatrix{T}, F::AbstractVector{<:AbstractMatrix{T}}
  ) where {T}
    n = size(P, 1)
    size(P, 2) == n || throw(DimensionMismatch("base matrix P must be square"))
    is_exact_hermitian(P) || throw(ArgumentError("base matrix P must be Hermitian"))
    F_vec = Matrix{T}[Matrix{T}(Fk) for Fk in F]
    for Fk in F_vec
      size(Fk) == (n, n) ||
        throw(DimensionMismatch("every direction matrix F[k] must match size(P)"))
      is_exact_hermitian(Fk) ||
        throw(ArgumentError("every direction matrix F[k] must be Hermitian"))
    end
    return new{T}(Matrix{T}(P), F_vec)
  end
end

function Spectrahedron(P::AbstractMatrix, F::AbstractVector)
  T = isempty(F) ? eltype(P) : promote_type(eltype(P), mapreduce(eltype, promote_type, F))
  return Spectrahedron(Matrix{T}(P), Matrix{T}[Matrix{T}(Fk) for Fk in F])
end

function (S::Spectrahedron{T})(x::AbstractVector{<:Real}) where {T}
  length(x) == length(S.F) ||
    throw(DimensionMismatch("expected $(length(S.F)) coordinates, got $(length(x))"))
  return exact_eval_pencil(S.P, S.F, x)
end

Base.ndims(S::Spectrahedron) = length(S.F)
Base.size(S::Spectrahedron) = size(S.P)
Base.size(S::Spectrahedron, d::Integer) = size(S.P, d)
Base.eltype(::Type{Spectrahedron{T}}) where {T} = T
Base.eltype(S::Spectrahedron) = eltype(typeof(S))
Base.:(==)(a::Spectrahedron, b::Spectrahedron) = a.P == b.P && a.F == b.F

"""
    ExactLDL{T,R}

Exact rate-weighted Hermitian factorization ``A = M \\operatorname{Diag}(w) M^\\dagger``
with column matrix `factors` and strictly positive weights `weights`. Reconstruct `A`
exactly with `Matrix(F)` and query its rank with `LinearAlgebra.rank(F)`.

See also [`exact_ldl`](@ref), [`factorization`](@ref).
"""
struct ExactLDL{T,R}
  factors::Matrix{T}
  weights::Vector{R}
  function ExactLDL{T,R}(factors::Matrix{T}, weights::Vector{R}) where {T,R}
    size(factors, 2) == length(weights) || throw(
      DimensionMismatch(
        "factor column count $(size(factors, 2)) must match weight length $(length(weights))",
      ),
    )
    return new{T,R}(factors, weights)
  end
end

function ExactLDL(factors::Matrix{T}, weights::Vector{R}) where {T,R}
  return ExactLDL{T,R}(factors, weights)
end
Base.:(==)(a::ExactLDL, b::ExactLDL) = a.factors == b.factors && a.weights == b.weights

LinearAlgebra.rank(F::ExactLDL) = size(F.factors, 2)

function Base.Matrix(F::ExactLDL{T}) where {T}
  n = size(F.factors, 1)
  isempty(F.weights) && return exact_zeros(T, n, n)
  return hermitian_part(
    exact_mul(exact_scale_cols(F.factors, F.weights), Matrix(F.factors'))
  )
end

"""
    FeasibilityStrategy

Abstract supertype of strategy selectors passed to [`solve`](@ref). The implemented
strategies are [`MinNorm`](@ref) and [`MaxRank`](@ref).
"""
abstract type FeasibilityStrategy end

"""
    MinNorm(; weight=nothing, metric=LinearAlgebra.I) <: FeasibilityStrategy

Default strategy for [`solve`](@ref). Prefers a minimal-norm, minimal-rank feasible point.
`weight` is an optional real symmetric ``d \\times d`` coordinate weight matrix used when
reprojecting nullspace directions of the pencil, and `metric` is a Hermitian ``n \\times n``
matrix (or positive `UniformScaling`) defining the matrix inner product for the affine
section.
"""
struct MinNorm{W,M} <: FeasibilityStrategy
  weight::W
  metric::M
end

MinNorm(; weight=nothing, metric=LinearAlgebra.I) = MinNorm(weight, metric)

"""
    MaxRank(; target=nothing, weight=nothing, metric=LinearAlgebra.I) <: FeasibilityStrategy

Strategy for [`solve`](@ref) that seeks a maximum-rank interior point of the spectrahedron,
optionally aligned with a Hermitian ``n \\times n`` `target` matrix. Accepts the same
`weight` and `metric` options as [`MinNorm`](@ref).
"""
struct MaxRank{G,W,M} <: FeasibilityStrategy
  target::G
  weight::W
  metric::M
end

function MaxRank(; target=nothing, weight=nothing, metric=LinearAlgebra.I)
  return MaxRank(target, weight, metric)
end

"""
    SpectrahedronResult{T,R}

Result returned by [`solve`](@ref) for a [`Spectrahedron`](@ref).

Query feasibility with [`isfeasible`](@ref). When feasible, read the exact point with
[`coordinates`](@ref), the certified PSD matrix with [`matrix`](@ref), and its exact
[`ExactLDL`](@ref) factorization with [`factorization`](@ref). When infeasible, inspect the
exact dual proof with [`certificate`](@ref).
"""
struct SpectrahedronResult{T,R}
  feasible::Bool
  coordinates::Vector{R}
  matrix::Matrix{T}
  factorization::ExactLDL{T,R}
  has_certificate::Bool
  certificate::FarkasCertificate{T}
  message::String
end

"""
    isfeasible(res::SpectrahedronResult) -> Bool

Return `true` if `res` carries a certified exact feasible point, and `false` if the
spectrahedron was certified infeasible.
"""
isfeasible(res::SpectrahedronResult) = res.feasible

"""
    coordinates(res::SpectrahedronResult) -> Vector

Return the exact feasible coordinate vector `x` of `res`. Throws `ArgumentError` if
`!isfeasible(res)`.
"""
function coordinates(res::SpectrahedronResult)
  res.feasible || throw(ArgumentError(res.message))
  return res.coordinates
end

"""
    matrix(res::SpectrahedronResult) -> Matrix

Return the exact positive semidefinite matrix `S(coordinates(res))`. Throws `ArgumentError`
if `!isfeasible(res)`.
"""
function matrix(res::SpectrahedronResult)
  res.feasible || throw(ArgumentError(res.message))
  return res.matrix
end

"""
    factorization(res::SpectrahedronResult) -> ExactLDL

Return the exact [`ExactLDL`](@ref) factorization of `matrix(res)`. Throws `ArgumentError`
if `!isfeasible(res)`.
"""
function factorization(res::SpectrahedronResult)
  res.feasible || throw(ArgumentError(res.message))
  return res.factorization
end

"""
    certificate(res::SpectrahedronResult) -> Union{Nothing,FarkasCertificate}

Return the exact [`FarkasCertificate`](@ref) certifying infeasibility of `res`, or `nothing`
if `isfeasible(res)` (or no dual certificate was produced).
"""
certificate(res::SpectrahedronResult) = res.has_certificate ? res.certificate : nothing

function strategy_weight(::Type{R}, weight, p::Int) where {R}
  isnothing(weight) && return Matrix{R}(LinearAlgebra.I, p, p)
  if weight isa LinearAlgebra.UniformScaling
    (iszero(imag(weight.λ)) && exact_sign(real(weight.λ)) > 0) ||
      throw(ArgumentError("coordinate weight scaling must be real and positive"))
    return Matrix{R}(R(real(weight.λ)) * LinearAlgebra.I, p, p)
  end
  size(weight) == (p, p) ||
    throw(DimensionMismatch("coordinate weight matrix must have size ($p, $p)"))
  W = Matrix{R}(weight)
  is_exact_hermitian(W) ||
    throw(ArgumentError("coordinate weight matrix must be symmetric"))
  return W
end

function strategy_metric(::Type{T}, metric, n::Int) where {T}
  if metric isa LinearAlgebra.UniformScaling
    (iszero(imag(metric.λ)) && exact_sign(real(metric.λ)) > 0) ||
      throw(ArgumentError("metric scaling must be real and positive"))
    return metric
  end
  size(metric) == (n, n) ||
    throw(DimensionMismatch("metric matrix must have size ($n, $n)"))
  M = Matrix{T}(metric)
  is_exact_hermitian(M) || throw(ArgumentError("metric matrix must be Hermitian"))
  return M
end

function strategy_target(::Type{T}, target, n::Int) where {T}
  isnothing(target) && return nothing
  size(target) == (n, n) ||
    throw(DimensionMismatch("target matrix must have size ($n, $n)"))
  M = Matrix{T}(target)
  is_exact_hermitian(M) || throw(ArgumentError("target matrix must be Hermitian"))
  return M
end

function empty_certificate(::Type{T}) where {T}
  return FarkasCertificate{T}(exact_zeros(T, 0, 0), exact_zeros(T, 0, 0), :none)
end

"""
    solve(S::Spectrahedron, strategy::FeasibilityStrategy=MinNorm()) -> SpectrahedronResult

Decide exact feasibility of `S` under `strategy` ([`MinNorm`](@ref) or [`MaxRank`](@ref)),
returning a non-throwing [`SpectrahedronResult`](@ref). Inspect [`isfeasible`](@ref), then
read [`coordinates`](@ref), [`matrix`](@ref), and [`factorization`](@ref) when feasible, or
[`certificate`](@ref) when infeasible.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> res = solve(Spectrahedron(Q[0 1; 1 0], [Q[1 0; 0 1]]));

julia> isfeasible(res) && ispsd(matrix(res)) && Matrix(factorization(res)) == matrix(res)
true

julia> bad = solve(Spectrahedron(Q[-1 0; 0 -1], [Q[1 0; 0 -1]]));

julia> !isfeasible(bad) && certificate(bad) isa FarkasCertificate && ispsd(certificate(bad).witness)
true
```

See also [`Spectrahedron`](@ref), [`SpectrahedronResult`](@ref), [`FarkasCertificate`](@ref).
"""
function solve(S::Spectrahedron{T}, strategy::FeasibilityStrategy=MinNorm()) where {T}
  R = typeof(real(zero(T)))
  n = size(S.P, 1)
  p = length(S.F)
  W = strategy_weight(R, strategy.weight, p)
  metric = strategy_metric(T, strategy.metric, n)
  mode = strategy isa MaxRank ? :cover : :minimal
  target = strategy isa MaxRank ? strategy_target(T, strategy.target, n) : nothing
  try
    x, M, cols, wts = exact_select_coordinates(S.P, S.F, metric, W, mode, target)
    return SpectrahedronResult{T,R}(
      true, x, M, ExactLDL{T,R}(cols, wts), false, empty_certificate(T), ""
    )
  catch error
    error isa InfeasibleSpectrahedronError || rethrow()
    empty_ldl = ExactLDL{T,R}(exact_zeros(T, n, 0), R[])
    cert = error.certificate
    has_cert = cert isa FarkasCertificate{T}
    cert_val = has_cert ? cert : empty_certificate(T)
    return SpectrahedronResult{T,R}(
      false, R[], exact_zeros(T, n, n), empty_ldl, has_cert, cert_val, error.message
    )
  end
end

"""
    ispsd(A::AbstractMatrix) -> Bool

Test whether the exact matrix `A` is Hermitian positive semidefinite.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> ispsd(Q[2 1im; -1im 1]) && !ispsd(Q[1 2; 2 1])
true
```
"""
function ispsd(A::AbstractMatrix{T}) where {T}
  R = typeof(real(zero(T)))
  return exact_is_psd(A, R)
end

"""
    ispd(A::AbstractMatrix) -> Bool

Test whether the exact matrix `A` is Hermitian and strictly positive definite.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> ispd(Q[2 1im; -1im 1]) && !ispd(Q[1 0; 0 0])
true
```
"""
function ispd(A::AbstractMatrix{T}) where {T}
  R = typeof(real(zero(T)))
  return exact_is_positive_definite(A, R)
end

"""
    exact_ldl(A::AbstractMatrix) -> ExactLDL

Compute an exact rate-weighted ``LDL^\\dagger`` factorization of the Hermitian positive
semidefinite matrix `A`. Throws `ArgumentError` if `A` is not Hermitian positive
semidefinite.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> P = Q[2 1im; -1im 1];

julia> F = exact_ldl(P);

julia> Matrix(F) == P
true
```
"""
function exact_ldl(A::AbstractMatrix{T}) where {T}
  R = typeof(real(zero(T)))
  status, M, weights, _ = exact_ldl_or_witness(A, R)
  status === :psd || throw(ArgumentError("matrix is not Hermitian positive semidefinite"))
  return ExactLDL{T,R}(M, weights)
end

"""
    lyapunov(L::AbstractMatrix, U::AbstractMatrix) -> Matrix

Solve the exact Hermitian Lyapunov equation ``L X + X L^\\dagger = U`` for ``X = X^\\dagger``.
Throws `ArgumentError` if `U` is not Hermitian or the Lyapunov operator is singular.

# Examples

```jldoctest
julia> Q = Complex{Rational{BigInt}};

julia> L = Q[2 1; 1 3]; U = Q[1 1im; -1im 2];

julia> X = lyapunov(L, U);

julia> L * X + X * L' == U
true
```
"""
function lyapunov(L::AbstractMatrix{T}, U::AbstractMatrix{T}) where {T}
  R = typeof(real(zero(T)))
  return exact_hermitian_lyapunov(L, U, R)
end

function lyapunov(L::AbstractMatrix, U::AbstractMatrix)
  T = promote_type(eltype(L), eltype(U))
  return lyapunov(Matrix{T}(L), Matrix{T}(U))
end
