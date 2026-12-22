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
      re_dir, im_dir = dissipator_pair(B, C)
      push!(dirs, re_dir, im_dir)
    else
      for J in jump0
        for K in (J, adjoint(J) * J)
          C_d = K * B - B * K
          iszero(C_d) && continue
          ensure_operator!(representation, C_d)
          re_dir, im_dir = dissipator_pair(B, C_d)
          push!(dirs, re_dir, im_dir)
        end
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
      h_re = V + Vd
      iszero(h_re) || push!(dirs, frame_hamiltonian_direction(representation, h_re))
      h_im = im * (V - Vd)
      iszero(h_im) || push!(dirs, frame_hamiltonian_direction(representation, h_im))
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
  charges::Vector{Vector{Int}}=Vector{Int}[],
  parities::Vector{Vector{Int}}=Vector{Int}[],
) where {T,R}
  algebra = representation.algebra
  seed_degree_frame!(representation, degree)
  frame = representation.frame
  n = length(frame)
  degs = Int[monomial_degree(algebra, F) for F in frame]
  selected = [d <= degree for d in degs]
  all_small = findall(selected)
  filter_sym = !isempty(charges) || !isempty(parities)
  sym_keys = if filter_sym
    [monomial_symmetry_key(algebra, charges, parities, F) for F in frame]
  else
    nothing
  end
  active_indices = Set{Int}(
    i for i in 1:n if i <= size(active, 1) && any(!iszero, view(active, i, :))
  )
  directions = AlgebraSuperoperator{T,R}[]
  for h in hermitian_generators(representation, selected, charges, parities)
    push!(directions, frame_hamiltonian_direction(representation, h))
  end
  core_deg = representation.gauge_degree
  for (i, μ) in pairs(all_small), ν in all_small[i:end]
    !isnothing(sym_keys) && sym_keys[μ] != sym_keys[ν] && continue
    in_core = degs[μ] <= core_deg && degs[ν] <= core_deg
    anchored =
      in_core ||
      μ == ν ||
      μ in active_indices ||
      ν in active_indices ||
      degs[μ] <= 1 ||
      degs[ν] <= 1
    anchored || continue
    if μ == ν
      push!(directions, frame_dissipator_unit(representation, μ, μ))
    else
      re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
      push!(directions, re_dir, im_dir)
    end
  end
  return directions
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
    dirs = active_anchored_gauge_directions(representation, active, deg, charges, parities)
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
  dark = exact_dark_map(act, LinearAlgebra.I)
  return dark_sandwich(dark, W)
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
  return exact_trace_product(view(A, 1:m, 1:m), view(B, 1:m, 1:m))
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
  W_tot::Union{Nothing,Matrix{T}},
  W_latest::Union{Nothing,Matrix{T}},
  obstructed::Union{Nothing,Matrix{T}},
  augment::Bool,
  max_degree::Int,
) where {T}
  representation = slot.representation
  R = typeof(real(zero(T)))
  families = slot.families
  L0 = slot.L0
  Vhat = cp.Vhat
  step = nothing
  if families isa FiniteSylvesterFamily
    augment && return nothing
    step = try_native_static_step(
      representation, families, L0, Vhat, known, active, weights, :cover, W_tot
    )
  else
    charges, parities = slot_invariant_symmetries(
      representation, L0, Vhat, known, active, W_tot
    )
    base_family = ensure_degree_family!(
      families, representation, L0, families.max_degree, charges, parities
    )
    family = if augment
      extra = farkas_targeted_directions(representation, L0, active, obstructed, max_degree)
      extend_gauge_family(representation, base_family, extra, L0)
    else
      base_family
    end
    step = try_native_static_step(
      representation, family, L0, Vhat, known, active, weights, :cover, W_tot
    )
    if isnothing(step) && !isnothing(slot.prosen_family)
      step = try_prosen_quadratic_step(
        representation, slot.prosen_family, L0, Vhat, known, active, weights, :cover, W_tot
      )
    end
  end
  isnothing(step) && return nothing
  new_dr = step.solution.dark_residual
  prev_birth_rank = get(slot.birth_ranks, cp.order, 0)
  prev_dark_residual = get(slot.dark_residuals, cp.order, nothing)
  improved = size(step.solution.newborn, 2) > prev_birth_rank
  for W in (W_latest, W_tot)
    (improved || isnothing(W)) && continue
    prev_ov = if isnothing(prev_dark_residual)
      zero(R)
    else
      real(exact_trace_overlap(W, prev_dark_residual))
    end
    new_ov = real(exact_trace_overlap(W, new_dr))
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
  if families isa FiniteSylvesterFamily
    return native_static_step(
      representation, families, L0, residual, known, active, weights, mode, cover_target
    )
  end
  try
    return native_static_step(
      representation, families, L0, residual, known, active, weights, mode, cover_target
    )
  catch error
    error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    if !isnothing(prosen_family)
      step = try_prosen_quadratic_step(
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
