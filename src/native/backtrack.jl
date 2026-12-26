function universal_commutator_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  active::AbstractMatrix{<:Number},
) where {T,R}
  H0 = native_hamiltonian(representation, L0)
  C0 = native_kossakowski(representation, L0)
  status, M0, _, _ = exact_ldl_or_witness(C0, R)
  jump0 = AlgebraOperator{T,R}[]
  if status === :psd
    for j in axes(M0, 2)
      J = frame_operator(representation, view(M0, :, j))
      iszero(J) || push!(jump0, J)
    end
  end
  dirs = AlgebraSuperoperator{T,R}[]
  for j in axes(active, 2)
    B = frame_operator(representation, view(active, :, j))
    iszero(B) && continue
    C = H0 * B - B * H0
    if !iszero(C)
      ensure_operator!(representation, C)
      push!(dirs, dissipator_pair(B, C)...)
    else
      for J in jump0, K in (J, adjoint(J) * J)
        C_d = K * B - B * K
        iszero(C_d) && continue
        ensure_operator!(representation, C_d)
        push!(dirs, dissipator_pair(B, C_d)...)
      end
    end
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
      Vd = adjoint(V)
      for h in (V + Vd, im * (V - Vd))
        iszero(h) || push!(dirs, frame_hamiltonian_direction(representation, h))
      end
      for (mon, _) in V.terms
        idx = get(representation.index, mon, 0)
        idx > 0 && push!(cand_indices, idx)
      end
      for B in active_ops
        Bd = adjoint(B)
        for prod in (Bd * V, V * Bd, B * V, V * B), (mon, _) in prod.terms
          monomial_degree(algebra, mon) <= max_degree || continue
          idx = ensure_monomial!(representation, mon)
          idx > 0 && push!(cand_indices, idx)
        end
      end
    end
  end
  for (μ, mon) in pairs(representation.frame)
    monomial_degree(algebra, mon) <= min(max_degree, representation.gauge_degree) &&
      push!(cand_indices, μ)
  end
  seen = Set{Tuple{Int,Int}}()
  for μ in sort!(collect(active_indices)), ν in sort!(collect(cand_indices))
    a, b = μ <= ν ? (μ, ν) : (ν, μ)
    (a, b) in seen && continue
    push!(seen, (a, b))
    if a == b
      push!(dirs, frame_dissipator_unit(representation, a, a))
    else
      push!(dirs, frame_dissipator_pair(representation, a, b)...)
    end
  end
  return dirs
end

function try_native_static_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  family,
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  try
    return native_static_step(
      representation, family, L0, residual, known, active, weights, mode, cover_target
    )
  catch error
    error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    return nothing
  end
end

function try_extended_family_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  families::LazyPolynomialGaugeFamilies,
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  extra_dirs::Union{Nothing,AbstractVector},
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  charges, parities = slot_invariant_symmetries(
    representation, L0, residual, known, active, cover_target
  )
  base_family = ensure_degree_family!(
    families, representation, L0, families.max_degree, charges, parities
  )
  family = if isnothing(extra_dirs) || isempty(extra_dirs)
    base_family
  else
    extend_gauge_family(representation, base_family, extra_dirs, L0)
  end
  return try_native_static_step(
    representation, family, L0, residual, known, active, weights, mode, cover_target
  )
end

function try_active_anchored_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  families::LazyPolynomialGaugeFamilies,
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  max_degree::Int,
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  charges, parities = slot_invariant_symmetries(
    representation, L0, residual, known, active, cover_target
  )
  family = ensure_degree_family!(
    families, representation, L0, families.max_degree, charges, parities
  )
  for deg in (representation.gauge_degree + 1):max_degree
    dirs = algebraic_gauge_directions(representation, deg, charges, parities, active)
    family = extend_gauge_family(representation, family, dirs, L0)
    step = try_native_static_step(
      representation, family, L0, residual, known, active, weights, mode, cover_target
    )
    isnothing(step) || return step
  end
  return nothing
end

function pullback_farkas_witness(
  cert::Union{Nothing,FarkasCertificate{T}}, active::AbstractMatrix{T}, n::Int
) where {T}
  isnothing(cert) && return nothing
  W = size(cert.witness, 1) == n ? cert.witness : pad_square(cert.witness, n)
  act = size(active, 1) == n ? active : pad_rows(active, n)
  return dark_sandwich(exact_dark_map(act, LinearAlgebra.I), W)
end

function combine_witnesses(witnesses::Vector{Matrix{T}}, n::Int) where {T}
  isempty(witnesses) && return nothing
  W_tot = exact_zeros(T, n, n)
  for W in witnesses
    m = min(n, size(W, 1))
    W_tot[1:m, 1:m] .+= view(W, 1:m, 1:m)
  end
  return W_tot
end

function safe_definitely_positive(x)
  try
    return exact_definitely_positive(x)
  catch error
    error isa ParameterSignError && return false
    rethrow()
  end
end

function try_cover_expansion_at_order(
  slot,
  cp,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  W_tot::Union{Nothing,AbstractMatrix},
  W_latest::Union{Nothing,AbstractMatrix},
  obstructed::Union{Nothing,AbstractMatrix},
  augment::Bool,
  max_degree::Int,
)
  representation = slot.representation
  R = typeof(real(zero(eltype(known))))
  families = slot.families
  L0 = slot.L0
  Vhat = cp.Vhat
  step = if families isa FiniteSylvesterFamily
    augment && return nothing
    try_native_static_step(
      representation, families, L0, Vhat, known, active, weights, :cover, W_tot
    )
  else
    extra = if augment
      farkas_targeted_directions(representation, L0, active, obstructed, max_degree)
    else
      nothing
    end
    s = try_extended_family_step(
      representation, families, L0, Vhat, known, active, weights, extra, :cover, W_tot
    )
    if isnothing(s) && !isnothing(slot.prosen_family)
      s = try_native_static_step(
        representation,
        slot.prosen_family,
        L0,
        Vhat,
        known,
        active,
        weights,
        :cover,
        W_tot,
      )
    end
    s
  end
  isnothing(step) && return nothing
  new_dr = step.solution.dark_residual
  prev_stats = get(slot.accepted_stats, cp.order, nothing)
  prev_birth_rank = isnothing(prev_stats) ? 0 : prev_stats[1]
  prev_dr = isnothing(prev_stats) ? nothing : prev_stats[2]
  improved = size(step.solution.newborn, 2) > prev_birth_rank
  for W in (W_latest, W_tot)
    (improved || isnothing(W)) && continue
    m_new = min(size(W, 1), size(new_dr, 1))
    new_ov = real(
      exact_trace_product(view(W, 1:m_new, 1:m_new), view(new_dr, 1:m_new, 1:m_new))
    )
    prev_ov = if isnothing(prev_dr)
      zero(R)
    else
      m_old = min(size(W, 1), size(prev_dr, 1))
      real(exact_trace_product(view(W, 1:m_old, 1:m_old), view(prev_dr, 1:m_old, 1:m_old)))
    end
    improved = safe_definitely_positive(new_ov - prev_ov)
  end
  improved || return nothing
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
  backtracked::Bool,
  mode::Symbol=:minimal,
  cover_target=nothing,
) where {T,R}
  try
    return native_static_step(
      representation, families, L0, residual, known, active, weights, mode, cover_target
    )
  catch error
    (
      error isa Union{NativePositivityError,ParameterSignError} &&
      families isa LazyPolynomialGaugeFamilies
    ) || rethrow()
    if !isnothing(prosen_family)
      step = try_native_static_step(
        representation,
        prosen_family,
        L0,
        residual,
        known,
        active,
        weights,
        mode,
        cover_target,
      )
      isnothing(step) || return step
    end
    max_deg = min(max(order - 1, representation.gauge_degree + 1), 5)
    if backtracked && max_deg > representation.gauge_degree
      while max_deg > representation.gauge_degree &&
            length(algebra_monomials(representation.algebra, max_deg)) > 35
        max_deg -= 1
      end
      if max_deg > representation.gauge_degree
        step = try_active_anchored_step(
          representation,
          families,
          L0,
          residual,
          known,
          active,
          weights,
          max_deg,
          mode,
          cover_target,
        )
        isnothing(step) || return step
      end
    end
    rethrow()
  end
end
