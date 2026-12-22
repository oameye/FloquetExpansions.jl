struct AlgebraicLiouvilleRepresentation{T,R} <: NativeRepresentation
  algebra::OperatorAlgebra{T,R}
  frame::Vector{Monomial}
  index::Dict{Monomial,Int}
  gauge_degree::Int
end

function AlgebraicLiouvilleRepresentation(
  algebra::OperatorAlgebra{T,R}, gauge_degree::Int
) where {T,R}
  return AlgebraicLiouvilleRepresentation{T,R}(
    algebra, Monomial[], Dict{Monomial,Int}(), gauge_degree
  )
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
  identity = algebra.identity
  return sort!(Monomial[m for (m, _) in monomials if m != identity])
end

function ensure_monomial!(rep::AlgebraicLiouvilleRepresentation, M::Monomial)
  M == rep.algebra.identity && return 0
  idx = get(rep.index, M, 0)
  idx > 0 && return idx
  queue = Monomial[M]
  head = 1
  while head <= length(queue)
    cur = queue[head]
    head += 1
    (cur == rep.algebra.identity || haskey(rep.index, cur)) && continue
    push!(rep.frame, cur)
    rep.index[cur] = length(rep.frame)
    for (adj_m, _) in monomial_adjoint(rep.algebra, cur)
      (adj_m == rep.algebra.identity || haskey(rep.index, adj_m)) && continue
      push!(queue, adj_m)
    end
  end
  return rep.index[M]
end

function ensure_operator!(rep::AlgebraicLiouvilleRepresentation, op::AlgebraOperator)
  for (M, _) in op.terms
    ensure_monomial!(rep, M)
  end
  return rep
end

function ensure_superoperator!(
  rep::AlgebraicLiouvilleRepresentation, L::AlgebraSuperoperator
)
  for ((X, M), _) in L.terms
    ensure_monomial!(rep, X)
    ensure_monomial!(rep, M)
  end
  return rep
end

function seed_degree_frame!(rep::AlgebraicLiouvilleRepresentation, degree::Int)
  for M in algebra_monomials(rep.algebra, degree)
    ensure_monomial!(rep, M)
  end
  return rep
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
  ensure_superoperator!(representation, L)
  n = length(representation.frame)
  identity = representation.algebra.identity
  C = exact_zeros(T, n, n)
  for ((X, M), c) in L.terms
    (X == identity || M == identity) && continue
    μ = representation.index[X]
    for (M_adj, d) in monomial_adjoint(representation.algebra, M)
      M_adj == identity && continue
      ν = representation.index[M_adj]
      C[μ, ν] += c * conj(d)
    end
  end
  return C
end

function native_hamiltonian(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L::AlgebraSuperoperator
) where {T,R}
  algebra = representation.algebra
  identity = algebra.identity
  K = Dict{Monomial,T}()
  for ((X, M), c) in L.terms
    if M == identity
      accumulate!(K, X, c)
    elseif X != identity
      for (M_adj, d) in monomial_adjoint(algebra, M)
        if M_adj == identity
          accumulate!(K, X, c * conj(d))
          break
        end
      end
    end
  end
  G = AlgebraOperator{T,R}(algebra, K)
  H = (im // 2) * (G - adjoint(G))
  delete!(H.terms, identity)
  return H
end

function frame_hamiltonian_direction(
  representation::AlgebraicLiouvilleRepresentation{T,R}, H::AlgebraOperator{T,R}
) where {T,R}
  return -im * (left_action(H) - right_action(H))
end

function dissipator_unit(F::AlgebraOperator{T,R}, G::AlgebraOperator{T,R}) where {T,R}
  Gd = adjoint(G)
  norm = Gd * F
  half = T(-1 // 2)
  S = sandwich(F, Gd)
  add_scaled_superoperator!(S, half, left_action(norm))
  add_scaled_superoperator!(S, half, right_action(norm))
  return S
end

function dissipator_pair(F::AlgebraOperator{T,R}, G::AlgebraOperator{T,R}) where {T,R}
  D1 = dissipator_unit(F, G)
  D2 = dissipator_unit(G, F)
  re_dir = copy(D1)
  add_scaled_superoperator!(re_dir, one(T), D2)
  im_dir = scale_superoperator(T(zero(R), one(R)), D1)
  add_scaled_superoperator!(im_dir, T(zero(R), -one(R)), D2)
  return re_dir, im_dir
end

function frame_dissipator_unit(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  return dissipator_unit(
    frame_operator(representation, μ), frame_operator(representation, ν)
  )
end

function frame_dissipator_pair(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  return dissipator_pair(
    frame_operator(representation, μ), frame_operator(representation, ν)
  )
end

function native_gksl(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  H::AlgebraOperator,
  C::AbstractMatrix,
) where {T,R}
  result = frame_hamiltonian_direction(representation, H)
  n = size(C, 1)
  half = T(-1 // 2)
  for ν in 1:n
    any(μ -> !iszero(C[μ, ν]), 1:n) || continue
    Gd = adjoint(frame_operator(representation, ν))
    for μ in 1:n
      c = C[μ, ν]
      iszero(c) && continue
      cT = T(c)
      F = frame_operator(representation, μ)
      add_sandwich!(result, F, Gd, cT)
      norm = Gd * F
      c_half = cT * half
      add_scaled_superoperator!(result, c_half, left_action(norm))
      add_scaled_superoperator!(result, c_half, right_action(norm))
    end
  end
  return result
end

native_matches(::AlgebraicLiouvilleRepresentation, A, B) = A == B

function add_scaled(
  S::AlgebraSuperoperator{T,R}, coordinate, G::AlgebraSuperoperator{T,R}
) where {T,R}
  return add_scaled_superoperator!(S, T(coordinate), G)
end

function pad_square(M::AbstractMatrix{T}, n::Int) where {T}
  out = exact_zeros(T, n, n)
  m = size(M, 1)
  out[1:m, 1:m] = M
  return out
end

function pad_rows(M::AbstractMatrix{T}, n::Int) where {T}
  out = exact_zeros(T, n, size(M, 2))
  m = size(M, 1)
  out[1:m, :] = M
  return out
end

function pad_slot_inputs(
  known::AbstractMatrix{T}, active::AbstractMatrix{T}, cover_target, n::Int
) where {T}
  padded_known = size(known, 1) == n ? Matrix{T}(known) : pad_square(known, n)
  padded_active = size(active, 1) == n ? Matrix{T}(active) : pad_rows(active, n)
  padded_cover = if isnothing(cover_target)
    nothing
  elseif size(cover_target, 1) == n
    Matrix{T}(cover_target)
  elseif size(cover_target, 1) < n
    pad_square(cover_target, n)
  else
    Matrix{T}(cover_target[1:n, 1:n])
  end
  return padded_known, padded_active, padded_cover
end

function native_slot_solve(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  residual,
  known,
  active,
  weights,
  family,
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  n = size(residual, 1)
  padded_images = Matrix{T}[
    size(img, 1) == n ? img : pad_square(img, n) for img in family.images
  ]
  padded_known, padded_active, padded_cover = pad_slot_inputs(
    known, active, cover_target, n
  )
  return native_exact_static_solve(
    residual,
    padded_known,
    padded_active,
    R[real(weight) for weight in weights],
    padded_images,
    LinearAlgebra.I,
    family.metric,
    mode,
    padded_cover,
  )
end

function native_gauge_metric(
  ::AlgebraicLiouvilleRepresentation{T,R},
  directions::AbstractVector{<:AlgebraSuperoperator},
) where {T,R}
  n = length(directions)
  metric = exact_zeros(R, n, n)
  buckets = Dict{Tuple{Monomial,Monomial},Vector{Tuple{Int,T}}}()
  for (k, dir) in pairs(directions)
    for (key, v) in dir.terms
      iszero(v) && continue
      push!(get!(Vector{Tuple{Int,T}}, buckets, key), (k, v))
    end
  end
  for entries in values(buckets)
    m = length(entries)
    for a in 1:m
      ka, va = entries[a]
      ca = conj(va)
      metric[ka, ka] += real(ca * va)
      for b in (a + 1):m
        kb, vb = entries[b]
        v = real(ca * vb)
        metric[ka, kb] += v
        metric[kb, ka] += v
      end
    end
  end
  return metric
end

function monomial_top_adjoint(algebra::OperatorAlgebra, M::Monomial)
  out = copy(M)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    if site.kind == BOSON_SITE
      out[off + 1], out[off + 2] = M[off + 2], M[off + 1]
    elseif site.kind == SPIN_SITE
      out[off + 1], out[off + 3] = M[off + 3], M[off + 1]
    elseif site.kind == LEVEL_SITE
      a, b = M[off + 1], M[off + 2]
      (a == 0 && b == 0) || ((out[off + 1], out[off + 2]) = (b, a))
    end
  end
  return out
end

function hermitian_generators(
  representation::AlgebraicLiouvilleRepresentation{T,R}, selected::AbstractVector{Bool}
) where {T,R}
  algebra = representation.algebra
  generators = AlgebraOperator{T,R}[]
  seen = Set{Monomial}()
  for (μ, F) in pairs(representation.frame)
    (F in seen || !selected[μ]) && continue
    X = frame_operator(representation, μ)
    Xd = adjoint(X)
    F_adj = monomial_top_adjoint(algebra, F)
    push!(seen, F)
    push!(seen, F_adj)
    push!(generators, X + Xd)
    (F_adj == F || isequal(X, Xd)) || push!(generators, im * (X - Xd))
  end
  return generators
end

function algebraic_gauge_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R}, gauge_degree::Int
) where {T,R}
  algebra = representation.algebra
  seed_degree_frame!(representation, gauge_degree)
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

const SymmetryKey = Tuple{Vector{Vector{Int}},Vector{Vector{Int}}}

struct LazyPolynomialGaugeFamilies{D,I,M}
  max_degree::Int
  cache::Dict{Tuple{Int,SymmetryKey},NativeGaugeFamily{D,I,M}}
end

function ensure_degree_family!(
  families::LazyPolynomialGaugeFamilies{D,I,M},
  representation::AlgebraicLiouvilleRepresentation,
  L0,
  degree::Int;
  charges::Vector{Vector{Int}}=Vector{Int}[],
  parities::Vector{Vector{Int}}=Vector{Int}[],
) where {D,I,M}
  sym_key = (charges, parities)
  return get!(families.cache, (degree, sym_key)) do
    dirs = algebraic_gauge_directions(
      representation, degree, L0; charges=charges, parities=parities
    )
    prev = degree > 1 ? get(families.cache, (degree - 1, sym_key), nothing) : nothing
    if !isnothing(prev)
      seen = Set{eltype(prev.directions)}(prev.directions)
      kept = copy(prev.directions)
      images = copy(prev.images)
      for G in dirs
        G in seen && continue
        push!(seen, G)
        comm = native_commutator(L0, G)
        iszero(comm) && continue
        push!(kept, G)
        push!(images, native_kossakowski(representation, comm))
      end
      return NativeGaugeFamily{D,I,M}(
        kept, images, native_gauge_metric(representation, kept)
      )
    end
    return native_gauge_family(representation, dirs, L0)
  end
end

function native_static_step(
  representation::AlgebraicLiouvilleRepresentation,
  families::LazyPolynomialGaugeFamilies,
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number};
  mode::Symbol=:minimal,
  cover_target=nothing,
)
  charges, parities = slot_invariant_symmetries(
    representation, L0, residual, known, active, cover_target
  )
  for degree in 1:(families.max_degree - 1)
    family = ensure_degree_family!(
      families, representation, L0, degree; charges=charges, parities=parities
    )
    try
      return native_static_step(
        representation,
        family,
        L0,
        residual,
        known,
        active,
        weights;
        mode=mode,
        cover_target=cover_target,
      )
    catch error
      error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    end
  end
  last_family = ensure_degree_family!(
    families, representation, L0, families.max_degree; charges=charges, parities=parities
  )
  return native_static_step(
    representation,
    last_family,
    L0,
    residual,
    known,
    active,
    weights;
    mode=mode,
    cover_target=cover_target,
  )
end

function native_gauge_families(representation::AlgebraicLiouvilleRepresentation, L0)
  if is_pure_level_algebra(representation.algebra) &&
    level_hilbert_dimension(representation.algebra) >= 3
    return FiniteSylvesterFamily(representation, L0)
  end
  max_deg = is_pure_level_algebra(representation.algebra) ? 1 : representation.gauge_degree
  charges = infer_u1_charges(representation.algebra, L0)
  parities = infer_z2_parities(representation.algebra, L0)
  first_family = native_gauge_family(
    representation, algebraic_gauge_directions(representation, 1, charges, parities), L0
  )
  return LazyPolynomialGaugeFamilies(
    max_deg,
    Dict{Tuple{Int,SymmetryKey},typeof(first_family)}(
      (1, (charges, parities)) => first_family
    ),
  )
end
