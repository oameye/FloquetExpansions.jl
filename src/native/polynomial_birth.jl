struct CatalystRetryError{M} <: Exception
  failed_order::Int
  obstructed::M
end

CatalystRetryError(failed_order::Int) = CatalystRetryError{Nothing}(failed_order, nothing)

function active_anchored_gauge_directions(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  active::AbstractMatrix{<:Number},
  degree::Int,
) where {T,R}
  algebra = representation.algebra
  frame = representation.frame
  n = length(frame)
  selected = [monomial_degree(algebra, F) <= degree for F in frame]
  core_small = findall(
    F -> monomial_degree(algebra, F) <= representation.gauge_degree, frame
  )
  all_small = findall(selected)
  active_indices = Set{Int}(
    i for i in 1:n if any(!iszero(active[i, j]) for j in axes(active, 2))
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

function build_boson_lift_catalyst(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  leading::AbstractMatrix{<:Number},
  α::Rational{BigInt},
) where {T,R}
  algebra = representation.algebra
  sites = algebra.sites
  any(s -> s.kind == BOSON_SITE, sites) || return nothing
  n = length(representation.frame)
  empty_H = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  C_cat = exact_zeros(T, n, n)
  αT = T(R(α))
  added = false
  for j in axes(leading, 2)
    nz = Int[i for i in 1:n if !iszero(leading[i, j])]
    length(nz) == 1 || continue
    μ = nz[1]
    mon = representation.frame[μ]
    for (s, site) in pairs(sites)
      site.kind == BOSON_SITE || continue
      off = algebra.offsets[s]
      mon[off + 1] == mon[off + 2] && continue
      lifted = copy(mon)
      lifted[off + 1] += 1
      lifted[off + 2] += 1
      ν = get(representation.index, lifted, 0)
      ν == 0 && continue
      C_cat[μ, ν] += αT
      C_cat[ν, μ] += αT
      added = true
    end
  end
  added || return nothing
  return native_gksl(representation, empty_H, C_cat)
end

function build_farkas_catalyst(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  leading::AbstractMatrix{<:Number},
  α::Rational{BigInt},
  obstructed::Matrix{T},
) where {T,R}
  n = length(representation.frame)
  size(obstructed, 1) == n && size(obstructed, 2) > 0 || return nothing
  algebra = representation.algebra
  active_mat = Matrix{T}(leading)
  dark = exact_dark_map(active_mat, representation.metric)
  leading_ops = AlgebraOperator{T,R}[]
  leading_indices = Int[]
  for j in axes(leading, 2)
    op = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
    nz = Int[]
    for i in 1:n
      c = leading[i, j]
      iszero(c) && continue
      push!(nz, i)
      op += scale_operator(T(c), frame_operator(representation, i))
    end
    if !iszero(op)
      push!(leading_ops, op)
      if length(nz) == 1
        push!(leading_indices, nz[1])
      end
    end
  end
  isempty(leading_ops) && return nothing

  obs_ops = AlgebraOperator{T,R}[]
  cand_indices = Set{Int}()
  for col in axes(obstructed, 2)
    V = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
    for i in 1:n
      c = obstructed[i, col]
      iszero(c) && continue
      push!(cand_indices, i)
      V += scale_operator(T(c), frame_operator(representation, i))
    end
    iszero(V) || push!(obs_ops, V)
  end
  isempty(obs_ops) && return nothing

  for B in leading_ops, V in obs_ops
    Bd = adjoint(B)
    for prod in (Bd * V, V * Bd, B * V, V * B)
      for (mon, c) in prod.terms
        iszero(c) && continue
        idx = get(representation.index, mon, 0)
        idx == 0 || push!(cand_indices, idx)
      end
    end
  end
  isempty(cand_indices) && return nothing

  obs_proj = exact_mul(obstructed, Matrix(obstructed'))
  obs_entries = exact_nonzeros(obs_proj)
  αT = T(R(α))
  best_S = zero(L0)
  added = false
  for μ in leading_indices, ν in sort!(collect(cand_indices))
    μ == ν && continue
    re_dir, im_dir = frame_dissipator_pair(representation, μ, ν)
    for dir in (re_dir, im_dir)
      comm = native_commutator(L0, dir)
      C_comm = native_kossakowski(representation, comm)
      P_comm = dark_sandwich(dark, C_comm)
      is_zero_dark = iszero(P_comm)
      is_psd_dark = !is_zero_dark && exact_is_psd(P_comm, R)
      (is_zero_dark || is_psd_dark) || continue
      if is_psd_dark
        overlap = exact_trace_product(obs_entries, P_comm)
        exact_definitely_positive(overlap) || continue
        return scale_superoperator(αT, dir)
      end
      best_S += scale_superoperator(αT, dir)
      added = true
    end
  end
  return added ? best_S : nothing
end

function build_active_catalyst(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  leading::AbstractMatrix{<:Number},
  α::Rational{BigInt},
  obstructed=nothing,
) where {T,R}
  boson_cat = build_boson_lift_catalyst(representation, leading, α)
  isnothing(boson_cat) || return boson_cat
  if obstructed isa Matrix{T}
    farkas_cat = build_farkas_catalyst(representation, L0, leading, α, obstructed)
    isnothing(farkas_cat) || return farkas_cat
  end
  return nothing
end

function build_active_catalyst(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  leading::AbstractMatrix{<:Number},
  α::Rational{BigInt},
) where {T,R}
  return build_boson_lift_catalyst(representation, leading, α)
end
