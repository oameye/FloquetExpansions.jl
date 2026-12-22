function operator_pair_directions(
  B::AlgebraOperator{T,R}, C::AlgebraOperator{T,R}
) where {T,R}
  Bd = adjoint(B)
  Cd = adjoint(C)
  half = T(-1 // 2)
  D1 = sandwich(B, Cd)
  n1 = Cd * B
  add_scaled_superoperator!(D1, half, left_action(n1))
  add_scaled_superoperator!(D1, half, right_action(n1))
  D2 = sandwich(C, Bd)
  n2 = Bd * C
  add_scaled_superoperator!(D2, half, left_action(n2))
  add_scaled_superoperator!(D2, half, right_action(n2))
  re_dir = copy(D1)
  add_scaled_superoperator!(re_dir, one(T), D2)
  im_dir = scale_superoperator(T(zero(R), one(R)), D1)
  add_scaled_superoperator!(im_dir, T(zero(R), -one(R)), D2)
  return re_dir, im_dir
end

function universal_commutator_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  active::AbstractMatrix{<:Number},
) where {T,R}
  H0 = native_hamiltonian(representation, L0)
  dirs = AlgebraSuperoperator{T,R}[]
  for j in axes(active, 2)
    B = frame_operator(representation, view(active, :, j))
    iszero(B) && continue
    C = H0 * B - B * H0
    iszero(C) && continue
    ensure_operator!(representation, C)
    re_dir, im_dir = operator_pair_directions(B, C)
    push!(dirs, re_dir, im_dir)
  end
  return dirs
end

function farkas_targeted_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  active::AbstractMatrix{<:Number},
  obstructed::Union{Nothing,AbstractMatrix},
  max_degree::Int,
) where {T,R}
  algebra = representation.algebra
  seed_degree_frame!(representation, min(max_degree, representation.gauge_degree + 1))
  dirs = universal_commutator_directions(representation, L0, active)
  active_ops = AlgebraOperator{T,R}[]
  active_indices = Set{Int}()
  for j in axes(active, 2)
    op = frame_operator(representation, view(active, :, j))
    iszero(op) && continue
    push!(active_ops, op)
    for (mon, _) in op.terms
      idx = get(representation.index, mon, 0)
      idx > 0 && push!(active_indices, idx)
    end
  end
  cand_indices = copy(active_indices)
  if !isnothing(obstructed)
    for col in axes(obstructed, 2)
      V = frame_operator(representation, view(obstructed, :, col))
      iszero(V) && continue
      for (mon, _) in V.terms
        idx = get(representation.index, mon, 0)
        idx > 0 && push!(cand_indices, idx)
      end
      for B in active_ops
        Bd = adjoint(B)
        for prod in (Bd * V, V * Bd, B * V, V * B)
          for (mon, _) in prod.terms
            monomial_degree(algebra, mon) <= max_degree || continue
            idx = ensure_monomial!(representation, mon)
            idx > 0 && push!(cand_indices, idx)
          end
        end
      end
    end
  end
  for (μ, mon) in pairs(representation.frame)
    monomial_degree(algebra, mon) <= min(max_degree, representation.gauge_degree) &&
      push!(cand_indices, μ)
  end
  sorted_act = sort!(collect(active_indices))
  sorted_cand = sort!(collect(cand_indices))
  seen = Set{Tuple{Int,Int}}()
  for μ in sorted_act, ν in sorted_cand
    a, b = μ <= ν ? (μ, ν) : (ν, μ)
    (a, b) in seen && continue
    push!(seen, (a, b))
    if a == b
      push!(dirs, frame_dissipator_unit(representation, a, a))
    else
      re_dir, im_dir = frame_dissipator_pair(representation, a, b)
      push!(dirs, re_dir, im_dir)
    end
  end
  return dirs
end

function active_anchored_gauge_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  active::AbstractMatrix{<:Number},
  degree::Int,
) where {T,R}
  algebra = representation.algebra
  seed_degree_frame!(representation, degree)
  frame = representation.frame
  n = length(frame)
  selected = [monomial_degree(algebra, F) <= degree for F in frame]
  core_small = findall(
    F -> monomial_degree(algebra, F) <= representation.gauge_degree, frame
  )
  all_small = findall(selected)
  active_indices = Set{Int}(
    i for i in 1:n if i <= size(active, 1) && any(!iszero, view(active, i, :))
  )
  directions = AlgebraSuperoperator{T,R}[]
  for h in hermitian_generators(representation, selected)
    push!(directions, frame_hamiltonian_direction(representation, h))
  end
  seen = Set{Tuple{Int,Int}}()
  for (i, μ) in pairs(core_small), ν in core_small[i:end]
    push!(seen, (μ, ν))
    if μ == ν
      push!(directions, frame_dissipator_unit(representation, μ, μ))
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(directions, re_dir, im_dir)
    end
  end
  for μ in all_small, ν in all_small
    μ <= ν || continue
    (μ, ν) in seen && continue
    (
      μ == ν ||
      μ in active_indices ||
      ν in active_indices ||
      monomial_degree(algebra, frame[μ]) <= 1 ||
      monomial_degree(algebra, frame[ν]) <= 1
    ) || continue
    push!(seen, (μ, ν))
    if μ == ν
      push!(directions, frame_dissipator_unit(representation, μ, μ))
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(directions, re_dir, im_dir)
    end
  end
  return directions
end

function try_active_anchored_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  max_degree::Int,
) where {T,R}
  for deg in (representation.gauge_degree + 1):max_degree
    dirs = active_anchored_gauge_directions(representation, active, deg)
    family = native_gauge_family(representation, dirs, L0)
    try
      return native_static_step(
        representation, family, L0, residual, known, active, weights
      )
    catch error
      error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    end
  end
  return nothing
end

function pullback_farkas_witness(
  cert::Union{Nothing,FarkasCertificate{T}}, active::AbstractMatrix{T}, n::Int
) where {T}
  isnothing(cert) && return nothing
  W = size(cert.witness, 1) == n ? cert.witness : _pad_square(cert.witness, n)
  act = size(active, 1) == n ? active : _pad_rows(active, n)
  dark = exact_dark_map(act, LinearAlgebra.I)
  dark.is_identity && return W
  return hermitian_part(exact_mul(Matrix(dark.projector'), W, dark.projector))
end

function combine_witnesses(witnesses::Vector{Matrix{T}}, n::Int) where {T}
  isempty(witnesses) && return nothing
  W_tot = exact_zeros(T, n, n)
  for W in witnesses
    m = min(n, size(W, 1))
    for j in 1:m, i in 1:m
      W_tot[i, j] += W[i, j]
    end
  end
  return hermitian_part(W_tot)
end

function exact_trace_overlap(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
  m = min(size(A, 1), size(B, 1))
  acc = zero(T)
  for j in 1:m, i in 1:m
    a = A[i, j]
    b = B[j, i]
    (iszero(a) || iszero(b)) || (acc += a * b)
  end
  return acc
end

function try_cover_expansion_at_order(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  families,
  L0::AlgebraSuperoperator{T,R},
  Vhat::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  prev_birth_rank::Int,
  prev_covers_target::Bool,
  W_tot::Union{Nothing,Matrix{T}},
  obstructed::Union{Nothing,Matrix{T}},
  augment::Bool,
  max_degree::Int,
) where {T,R}
  if families isa FiniteSylvesterFamily
    augment && return nothing
    family = families
  else
    base_family = if families isa LazyPolynomialGaugeFamilies
      ensure_degree_family!(families, representation, L0, families.max_degree)
    else
      families[end]
    end
    family = if augment
      extra = farkas_targeted_directions(representation, L0, active, obstructed, max_degree)
      all_dirs = AlgebraSuperoperator{T,R}[base_family.directions..., extra...]
      native_gauge_family(representation, all_dirs, L0)
    else
      base_family
    end
  end
  step = try
    native_static_step(
      representation,
      family,
      L0,
      Vhat,
      known,
      active,
      weights;
      mode=:cover,
      cover_target=W_tot,
    )
  catch error
    error isa Union{NativePositivityError,ParameterSignError} && return nothing
    rethrow()
  end
  new_rank = size(step.solution.newborn, 2)
  covers_new = if !isnothing(W_tot) && !prev_covers_target
    exact_definitely_positive(real(exact_trace_overlap(W_tot, step.solution.dark_residual)))
  else
    false
  end
  (new_rank > prev_birth_rank || covers_new) || return nothing
  return NativeStaticStep(step.E, step.S, step.H, step.solution, :convex_backtrack)
end

function native_order_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  families,
  prosen_family,
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  last_order::Int,
  backtracked::Bool,
) where {T,R}
  if families isa FiniteSylvesterFamily
    return native_static_step(
      representation, families, L0, residual, known, active, weights
    )
  end
  try
    return native_static_step(
      representation, families, L0, residual, known, active, weights
    )
  catch error
    error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    if !isnothing(prosen_family)
      step = try_prosen_quadratic_step(
        representation, prosen_family, L0, residual, known, active, weights
      )
      isnothing(step) || return step
    end
    max_deg = min(max(order - 1, representation.gauge_degree + 1), 5)
    if (order >= 5 || backtracked) && max_deg > representation.gauge_degree
      step = try_active_anchored_step(
        representation, L0, residual, known, active, weights, max_deg
      )
      isnothing(step) || return step
    end
    rethrow()
  end
end
