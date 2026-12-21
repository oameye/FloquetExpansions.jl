struct NativeFrameError <: Exception
  message::String
end

Base.showerror(io::IO, error::NativeFrameError) = print(io, error.message)

struct AlgebraicLiouvilleRepresentation{T,R} <: NativeRepresentation
  algebra::OperatorAlgebra{T,R}
  frame::Vector{Monomial}
  index::Dict{Monomial,Int}
  right_basis::Matrix{T}
  right_identity::Vector{T}
  metric::Matrix{T}
  gauge_degree::Int
end

function site_monomials(site::AlgebraSite, degree::Int)
  if site.kind == LEVEL_SITE
    N = site.levels
    monomials = [(0, 0)]
    for i in 1:N, j in 1:N
      (i, j) == (N, N) || push!(monomials, (i, j))
    end
    return monomials
  end
  if site.kind == SPIN_SITE
    return [
      (a, b, total - a - b) for total in 0:degree for a in 0:total for b in 0:(total - a)
    ]
  end
  return [(k, total - k) for total in 0:degree for k in 0:total]
end

function algebra_monomials(algebra::OperatorAlgebra, degree::Int)
  monomials = Tuple{Monomial,Int}[(Int[], 0)]
  for site in algebra.sites
    next = Tuple{Monomial,Int}[]
    for (monomial, partial) in monomials, slots in site_monomials(site, degree)
      total = site.kind == LEVEL_SITE ? partial : partial + sum(slots)
      total <= degree && push!(next, (append!(copy(monomial), slots), total))
    end
    monomials = next
  end
  identity = identity_monomial(algebra)
  return sort!(Monomial[m for (m, _) in monomials if m != identity])
end

function AlgebraicLiouvilleRepresentation(
  algebra::OperatorAlgebra{T,R}, degree::Int, gauge_degree::Int
) where {T,R}
  frame = algebra_monomials(algebra, degree)
  index = Dict(m => k for (k, m) in pairs(frame))
  n = length(frame)
  identity = identity_monomial(algebra)
  basis = exact_zeros(T, n + 1, n + 1)
  basis[n + 1, n + 1] = one(T)
  for (ν, F) in pairs(frame)
    for (M, c) in monomial_adjoint(algebra, F)
      row = M == identity ? n + 1 : get(index, M, 0)
      row == 0 &&
        throw(ArgumentError("the algebraic frame is not closed under the adjoint"))
      basis[row, ν] += c
    end
  end
  coordinates = exact_solve(basis, Matrix{T}(LinearAlgebra.I, n + 1, n + 1))
  right_basis = coordinates[1:n, 1:n]
  right_identity = coordinates[n + 1, 1:n]
  metric = Matrix{T}(LinearAlgebra.I, n, n)
  return AlgebraicLiouvilleRepresentation{T,R}(
    algebra, frame, index, right_basis, right_identity, metric, gauge_degree
  )
end

function frame_operator(representation::AlgebraicLiouvilleRepresentation, μ::Int)
  return algebra_operator(representation.algebra, [(representation.frame[μ], 1)])
end

function frame_operator(
  representation::AlgebraicLiouvilleRepresentation, coordinates::AbstractVector
)
  return algebra_operator(
    representation.algebra,
    [(representation.frame[k], c) for (k, c) in pairs(coordinates) if !iszero(c)],
  )
end

function native_kossakowski(
  representation::AlgebraicLiouvilleRepresentation{T}, L::AlgebraSuperoperator
) where {T}
  n = length(representation.frame)
  identity = identity_monomial(representation.algebra)
  C = exact_zeros(T, n, n)
  for ((X, M), c) in L.terms
    (X == identity || M == identity) && continue
    μ = get(representation.index, X, 0)
    k = get(representation.index, M, 0)
    (μ == 0 || k == 0) && throw(
      NativeFrameError("superoperator has a sandwich term outside the algebraic frame")
    )
    for ν in 1:n
      w = representation.right_basis[ν, k]
      iszero(w) || (C[μ, ν] += c * w)
    end
  end
  return C
end

function native_hamiltonian(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L::AlgebraSuperoperator
) where {T,R}
  algebra = representation.algebra
  identity = identity_monomial(algebra)
  K = Dict{Monomial,T}()
  for ((X, M), c) in L.terms
    if M == identity
      accumulate!(K, X, c)
    elseif X != identity
      k = get(representation.index, M, 0)
      k == 0 &&
        throw(NativeFrameError("superoperator has a term outside the algebraic frame"))
      accumulate!(K, X, c * representation.right_identity[k])
    end
  end
  G = AlgebraOperator{T,R}(algebra, K)
  H = (im // 2) * (G - adjoint(G))
  delete!(H.terms, identity)
  return H
end

function native_gksl(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  H::AlgebraOperator,
  C::AbstractMatrix,
) where {T,R}
  result = -im * (left_action(H) - right_action(H))
  n = length(representation.frame)
  for ν in 1:n, μ in 1:n
    iszero(C[μ, ν]) && continue
    F = frame_operator(representation, μ)
    Gd = adjoint(frame_operator(representation, ν))
    norm = Gd * F
    result =
      result +
      T(C[μ, ν]) *
      (sandwich(F, Gd) - (1 // 2) * left_action(norm) - (1 // 2) * right_action(norm))
  end
  return result
end

native_matches(::AlgebraicLiouvilleRepresentation, A, B) = A == B

function native_slot_solve(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  residual,
  known,
  active,
  weights,
  family,
) where {T,R}
  solution = native_exact_static_solve(
    residual,
    known,
    active,
    R[real(weight) for weight in weights],
    family.images,
    representation.metric,
    family.metric,
  )
  return solution
end

function native_gauge_metric(
  ::AlgebraicLiouvilleRepresentation{T,R},
  directions::AbstractVector{<:AlgebraSuperoperator},
) where {T,R}
  n = length(directions)
  metric = exact_zeros(R, n, n)
  inverted = Dict{Tuple{Monomial,Monomial},Vector{Tuple{Int,T}}}()
  for k in 1:n
    for (key, v) in directions[k].terms
      iszero(v) && continue
      bucket = get!(inverted, key) do
        return Tuple{Int,T}[]
      end
      push!(bucket, (k, v))
    end
  end
  for bucket in values(inverted)
    nb = length(bucket)
    for a in 1:nb
      ka, va = bucket[a]
      metric[ka, ka] += real(conj(va) * va)
      cva = conj(va)
      for b in (a + 1):nb
        kb, vb = bucket[b]
        val = real(cva * vb)
        metric[ka, kb] += val
        metric[kb, ka] += val
      end
    end
  end
  return metric
end

function frame_hamiltonian_direction(
  representation::AlgebraicLiouvilleRepresentation{T,R}, h::AlgebraOperator{T,R}
) where {T,R}
  return -im * (left_action(h) - right_action(h))
end

function frame_dissipator_unit(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  F = frame_operator(representation, μ)
  Gd = adjoint(frame_operator(representation, ν))
  norm = Gd * F
  half = T(one(R) / 2)
  return sandwich(F, Gd) - half * left_action(norm) - half * right_action(norm)
end

function frame_dissipator_pair(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  d1 = frame_dissipator_unit(representation, μ, ν)
  d2 = frame_dissipator_unit(representation, ν, μ)
  return d1 + d2, im * (d1 - d2)
end

function hermitian_generators(
  representation::AlgebraicLiouvilleRepresentation{T,R}, selected::AbstractVector{Bool}
) where {T,R}
  generators = AlgebraOperator{T,R}[]
  seen = Set{Monomial}()
  for (μ, F) in pairs(representation.frame)
    (F in seen || !selected[μ]) && continue
    X = frame_operator(representation, μ)
    Xd = adjoint(X)
    for (m, _) in Xd.terms
      push!(seen, m)
    end
    push!(generators, X + Xd)
    isequal(X, Xd) || push!(generators, im * (X - Xd))
  end
  return generators
end

function algebraic_gauge_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R}, gauge_degree::Int
) where {T,R}
  algebra = representation.algebra
  selected = [monomial_degree(algebra, F) <= gauge_degree for F in representation.frame]
  small = findall(selected)
  directions = AlgebraSuperoperator{T,R}[]
  for h in hermitian_generators(representation, selected)
    push!(directions, frame_hamiltonian_direction(representation, h))
  end
  for (i, μ) in pairs(small), ν in small[i:end]
    if μ == ν
      push!(directions, frame_dissipator_unit(representation, μ, μ))
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(directions, re_dir, im_dir)
    end
  end
  return directions
end

function native_gauge_families(representation::AlgebraicLiouvilleRepresentation, L0)
  algebra = representation.algebra
  if is_pure_level_algebra(algebra)
    d = level_hilbert_dimension(algebra)
    d >= 3 && return FiniteSylvesterFamily(representation, L0)
    return [
      native_gauge_family(representation, algebraic_gauge_directions(representation, 1), L0)
    ]
  end
  return [
    native_gauge_family(
      representation, algebraic_gauge_directions(representation, degree), L0
    ) for degree in 1:(representation.gauge_degree)
  ]
end
