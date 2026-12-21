struct CatalystRetryError <: Exception
  failed_order::Int
end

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
  zero_frame = exact_zeros(T, n, n)
  for h in hermitian_generators(representation, selected)
    push!(directions, native_gksl(representation, h, zero_frame))
  end
  empty_hamiltonian = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  seen = Set{Tuple{Int,Int}}()
  for (i, μ) in pairs(core_small), ν in core_small[i:end]
    push!(seen, (μ, ν))
    if μ == ν
      unit = copy(zero_frame)
      unit[μ, μ] = one(T)
      push!(directions, native_gksl(representation, empty_hamiltonian, unit))
    else
      real_unit = copy(zero_frame)
      real_unit[μ, ν] = one(T)
      real_unit[ν, μ] = one(T)
      imag_unit = copy(zero_frame)
      imag_unit[μ, ν] = im
      imag_unit[ν, μ] = -im
      push!(directions, native_gksl(representation, empty_hamiltonian, real_unit))
      push!(directions, native_gksl(representation, empty_hamiltonian, imag_unit))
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
      unit = copy(zero_frame)
      unit[μ, μ] = one(T)
      push!(directions, native_gksl(representation, empty_hamiltonian, unit))
    else
      real_unit = copy(zero_frame)
      real_unit[μ, ν] = one(T)
      real_unit[ν, μ] = one(T)
      imag_unit = copy(zero_frame)
      imag_unit[μ, ν] = im
      imag_unit[ν, μ] = -im
      push!(directions, native_gksl(representation, empty_hamiltonian, real_unit))
      push!(directions, native_gksl(representation, empty_hamiltonian, imag_unit))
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

function build_active_catalyst(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  leading::AbstractMatrix{<:Number},
  α::Rational{BigInt},
) where {T,R}
  algebra = representation.algebra
  sites = algebra.sites
  (length(sites) == 1 && sites[1].kind == BOSON_SITE) || return nothing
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
    mon[1] == mon[2] && continue
    lifted = Monomial([mon[1] + 1, mon[2] + 1])
    ν = get(representation.index, lifted, 0)
    ν == 0 && continue
    C_cat[μ, ν] += αT
    C_cat[ν, μ] += αT
    added = true
  end
  added || return nothing
  return native_gksl(representation, empty_H, C_cat)
end
