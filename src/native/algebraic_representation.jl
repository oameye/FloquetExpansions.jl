struct NativeFrameError <: Exception
  message::String
end

Base.showerror(io::IO, error::NativeFrameError) = print(io, error.message)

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

function AlgebraicLiouvilleRepresentation(
  algebra::OperatorAlgebra{T,R}, degree::Int, gauge_degree::Int
) where {T,R}
  frame = algebra_monomials(algebra, degree)
  index = Dict{Monomial,Int}(m => k for (k, m) in pairs(frame))
  return AlgebraicLiouvilleRepresentation{T,R}(algebra, frame, index, gauge_degree)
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

function frame_dissipator_unit(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  F = frame_operator(representation, μ)
  Gd = adjoint(frame_operator(representation, ν))
  norm = Gd * F
  half = T(-1 // 2)
  S = sandwich(F, Gd)
  add_scaled_superoperator!(S, half, left_action(norm))
  add_scaled_superoperator!(S, half, right_action(norm))
  return S
end

function frame_dissipator_pair(
  representation::AlgebraicLiouvilleRepresentation{T,R}, μ::Int, ν::Int
) where {T,R}
  D1 = frame_dissipator_unit(representation, μ, ν)
  D2 = frame_dissipator_unit(representation, ν, μ)
  re_dir = copy(D1)
  add_scaled_superoperator!(re_dir, one(T), D2)
  im_dir = scale_superoperator(T(zero(R), one(R)), D1)
  add_scaled_superoperator!(im_dir, T(zero(R), -one(R)), D2)
  return re_dir, im_dir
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

function _add_scaled(
  S::AlgebraSuperoperator{T,R}, coordinate, G::AlgebraSuperoperator{T,R}
) where {T,R}
  return add_scaled_superoperator!(S, T(coordinate), G)
end

function monomial_site_weights(algebra::OperatorAlgebra, M::Monomial)
  ns = length(algebra.sites)
  w = Vector{Int}(undef, ns)
  for (s, site) in pairs(algebra.sites)
    off = algebra.offsets[s]
    if site.kind == BOSON_SITE || site.kind == PHASE_SITE
      w[s] = M[off + 1] - M[off + 2]
    elseif site.kind == SPIN_SITE
      w[s] = M[off + 1] - M[off + 3]
    else
      a, b = M[off + 1], M[off + 2]
      w[s] = (a == 0 && b == 0) ? 0 : (a - b)
    end
  end
  return w
end

function infer_u1_charges(algebra::OperatorAlgebra, L0::AlgebraSuperoperator)
  ns = length(algebra.sites)
  ns == 0 && return Vector{Int}[]
  rows = Vector{Rational{Int}}[]
  for ((X, Y), c) in L0.terms
    iszero(c) && continue
    w = monomial_site_weights(algebra, X) .+ monomial_site_weights(algebra, Y)
    any(!iszero, w) && push!(rows, Rational{Int}[Rational{Int}(x) for x in w])
  end
  isempty(rows) && return Vector{Int}[[i == s ? 1 : 0 for i in 1:ns] for s in 1:ns]
  A = exact_zeros(Rational{Int}, length(rows), ns)
  for (i, r) in pairs(rows)
    A[i, :] = r
  end
  ker = exact_nullspace(A)
  charges = Vector{Int}[]
  for v in ker
    den_lcm = 1
    for x in v
      den_lcm = lcm(den_lcm, denominator(x))
    end
    push!(charges, Int[Int(numerator(x * den_lcm)) for x in v])
  end
  return charges
end

function monomial_charge_tuple(
  algebra::OperatorAlgebra, charges::Vector{Vector{Int}}, M::Monomial
)
  w = monomial_site_weights(algebra, M)
  return Int[sum(c[s] * w[s] for s in eachindex(w)) for c in charges]
end

function native_slot_solve(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  residual,
  known,
  active,
  weights,
  family;
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  n = size(residual, 1)
  padded_images = Matrix{T}[
    size(img, 1) == n ? img : _pad_square(img, n) for img in family.images
  ]
  padded_known = size(known, 1) == n ? known : _pad_square(known, n)
  padded_active = size(active, 1) == n ? active : _pad_rows(active, n)
  padded_cover = if isnothing(cover_target) || size(cover_target, 1) == n
    cover_target
  else
    _pad_square(cover_target, n)
  end
  return native_exact_static_solve(
    residual,
    padded_known,
    padded_active,
    R[real(weight) for weight in weights],
    padded_images,
    LinearAlgebra.I,
    family.metric;
    mode=mode,
    cover_target=padded_cover,
  )
end

function _pad_square(M::AbstractMatrix{T}, n::Int) where {T}
  out = exact_zeros(T, n, n)
  m = size(M, 1)
  out[1:m, 1:m] = M
  return out
end

function _pad_rows(M::AbstractMatrix{T}, n::Int) where {T}
  out = exact_zeros(T, n, size(M, 2))
  m = size(M, 1)
  out[1:m, :] = M
  return out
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
  representation::AlgebraicLiouvilleRepresentation{T,R},
  gauge_degree::Int,
  L0::Union{Nothing,AlgebraSuperoperator{T,R}}=nothing,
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

function native_gauge_families(representation::AlgebraicLiouvilleRepresentation, L0)
  return [
    native_gauge_family(
      representation, algebraic_gauge_directions(representation, degree, L0), L0
    ) for degree in 1:(representation.gauge_degree)
  ]
end
