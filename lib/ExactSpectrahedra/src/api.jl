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
    F_vec = Matrix{T}[Matrix{T}(Fk) for Fk in F]
    for Fk in F_vec
      size(Fk) == (n, n) ||
        throw(DimensionMismatch("every direction matrix F[k] must match size(P)"))
    end
    return new{T}(Matrix{T}(P), F_vec)
  end
end

function (S::Spectrahedron{T})(x::AbstractVector) where {T}
  length(x) == length(S.F) ||
    throw(DimensionMismatch("expected $(length(S.F)) coordinates, got $(length(x))"))
  return exact_eval_pencil(S.P, S.F, x)
end

Base.ndims(S::Spectrahedron) = length(S.F)
Base.size(S::Spectrahedron) = size(S.P)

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
end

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

Default strategy for [`solve`](@ref). Prefers a minimal-norm, minimal-rank feasible point
with optional real positive semidefinite coordinate weight matrix `weight` and Hermitian
matrix inner-product `metric`.
"""
struct MinNorm{W,M} <: FeasibilityStrategy
  weight::W
  metric::M
end

MinNorm(; weight=nothing, metric=LinearAlgebra.I) = MinNorm(weight, metric)

"""
    MaxRank(; target=nothing, weight=nothing, metric=LinearAlgebra.I) <: FeasibilityStrategy

Strategy for [`solve`](@ref) that seeks a maximum-rank interior point of the spectrahedron,
optionally aligned with a Hermitian `target` matrix.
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
    SpectrahedronResult{T,R,C}

Result returned by [`solve`](@ref) for a [`Spectrahedron`](@ref).

Query feasibility with [`isfeasible`](@ref). When feasible, read the exact point with
[`coordinates`](@ref), the certified PSD matrix with [`matrix`](@ref), and its exact
[`ExactLDL`](@ref) factorization with [`factorization`](@ref). When infeasible, inspect the
exact dual proof with [`certificate`](@ref).
"""
struct SpectrahedronResult{T,R,C}
  feasible::Bool
  coordinates::Vector{R}
  matrix::Matrix{T}
  factorization::ExactLDL{T,R}
  certificate::C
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
certificate(res::SpectrahedronResult) = res.certificate

function strategy_weight(::Type{R}, weight, p::Int) where {R}
  isnothing(weight) && return Matrix{R}(LinearAlgebra.I, p, p)
  return Matrix{R}(weight)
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
  p = length(S.F)
  W = strategy_weight(R, strategy.weight, p)
  mode = strategy isa MaxRank ? :cover : :minimal
  target = if strategy isa MaxRank && !isnothing(strategy.target)
    Matrix{T}(strategy.target)
  else
    nothing
  end
  try
    x, M, cols, wts = exact_select_coordinates(S.P, S.F, strategy.metric, W, mode, target)
    return SpectrahedronResult{T,R,Nothing}(
      true, x, M, ExactLDL{T,R}(cols, wts), nothing, ""
    )
  catch error
    error isa InfeasibleSpectrahedronError || rethrow()
    n = size(S.P, 1)
    empty_ldl = ExactLDL{T,R}(exact_zeros(T, n, 0), R[])
    return SpectrahedronResult{T,R,typeof(error.certificate)}(
      false, R[], exact_zeros(T, n, n), empty_ldl, error.certificate, error.message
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

Solve the exact Hermitian Lyapunov equation ``L X + X L^\\dagger = U`` for ``X = X^\\dagger``,
decomposing `L` into connected components before solving each block.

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
