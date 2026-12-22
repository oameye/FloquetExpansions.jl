function dual_subframe_indices(
  CV::AbstractMatrix, known::AbstractMatrix, active::AbstractMatrix
)
  n = size(CV, 1)
  sub = Int[]
  for μ in 1:n
    nonzero =
      any(!iszero, view(CV, μ, :)) ||
      any(!iszero, view(CV, :, μ)) ||
      any(!iszero, view(known, μ, :)) ||
      any(!iszero, view(known, :, μ)) ||
      any(!iszero, view(active, μ, :))
    nonzero && push!(sub, μ)
  end
  return sub
end

function embed_subvector(v::AbstractVector{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n)
  out[sub] = v
  return out
end

function embed_submatrix(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, n)
  out[sub, sub] = M
  return out
end

function embed_subcolumns(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, size(M, 2))
  out[sub, :] = M
  return out
end

function unpack_dual_images(
  null_vecs::Vector{Vector{R}}, cand_C::Vector{Tuple{Int,Int,Bool}}, m::Int, ::Type{T}
) where {T,R}
  images = Matrix{T}[]
  kept_null = Vector{R}[]
  for v in null_vecs
    M = exact_zeros(T, m, m)
    for (k, (i, j, is_im)) in pairs(cand_C)
      i == 0 && continue
      vk = v[k]
      iszero(vk) && continue
      if i == j
        M[i, i] += T(vk)
      elseif !is_im
        M[i, j] += T(vk)
        M[j, i] += T(vk)
      else
        M[i, j] += T(zero(R), vk)
        M[j, i] += T(zero(R), -vk)
      end
    end
    if !all(iszero, M)
      push!(images, M)
      push!(kept_null, v)
    end
  end
  return images, kept_null
end

function prepare_dual_subframe(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  cover_target,
) where {T,R}
  CV = native_kossakowski(representation, residual)
  n = size(CV, 1)
  padded_known, padded_active, padded_cover = pad_slot_inputs(
    Matrix{T}(known), Matrix{T}(active), cover_target, n
  )
  charges, parities = slot_invariant_symmetries(
    representation, L0, residual, padded_known, padded_active, padded_cover
  )
  small = dual_subframe_indices(CV, padded_known, padded_active)
  if !isnothing(padded_cover)
    extra = Int[
      i for i in 1:n if
      any(!iszero, view(padded_cover, i, :)) || any(!iszero, view(padded_cover, :, i))
    ]
    small = sort!(unique!(vcat(small, extra)))
  end
  return CV, padded_known, padded_active, padded_cover, charges, parities, small
end

function solve_dual_defect(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  CV::Matrix{T},
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  sub::Vector{Int},
  cand_H::Vector{AlgebraOperator{T,R}},
  cand_C::Vector{Tuple{Int,Int,Bool}},
  null::Vector{Vector{R}},
  mode::Symbol,
  cover_target,
) where {T,R}
  algebra = representation.algebra
  n = length(representation.frame)
  m = length(sub)
  images, kept_null = unpack_dual_images(null, cand_C, m, T)
  target_sub = Matrix{T}(CV[sub, sub])
  known_sub = Matrix{T}(known[sub, sub])
  active_sub = Matrix{T}(active[sub, :])
  cover_sub = isnothing(cover_target) ? nothing : Matrix{T}(cover_target[sub, sub])
  p = length(images)
  sub_solution = native_exact_static_solve(
    target_sub,
    known_sub,
    active_sub,
    R[real(w) for w in weights],
    images,
    LinearAlgebra.I,
    Matrix{R}(LinearAlgebra.I, p, p),
    mode,
    cover_sub,
  )
  H_defect = AlgebraOperator{T,R}(algebra, Dict{Monomial,T}())
  for (coordinate, x) in zip(sub_solution.coordinates, kept_null), k in eachindex(cand_H)
    (cand_C[k][1] != 0 || iszero(x[k])) && continue
    add_scaled!(H_defect.terms, T(coordinate * x[k]), cand_H[k])
  end
  full_coefficient = embed_submatrix(sub_solution.coefficient, sub, n)
  defect = native_gksl(representation, H_defect, full_coefficient - CV)
  return sub_solution, full_coefficient, defect
end

function finish_dual_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  sub::Vector{Int},
  sub_solution::ExactStaticSolution{T,R},
  full_coefficient::Matrix{T},
  S_lift::AlgebraSuperoperator{T,R},
  label::String,
  method::Symbol,
  comm::Union{Nothing,AlgebraSuperoperator{T,R}}=nothing,
) where {T,R}
  n = length(representation.frame)
  E = residual + (isnothing(comm) ? native_commutator(L0, S_lift) : comm)
  ensure_superoperator!(representation, E)
  n_now = length(representation.frame)
  full_coeff_now =
    n_now == n ? full_coefficient : embed_submatrix(full_coefficient, collect(1:n), n_now)
  H_total = native_hamiltonian(representation, E)
  native_matches(representation, native_kossakowski(representation, E), full_coeff_now) ||
    throw(ArgumentError("$label failed to reconstruct its Kossakowski coefficient"))
  native_matches(representation, E, native_gksl(representation, H_total, full_coeff_now)) ||
    throw(ArgumentError("$label failed its Hamiltonian/Kossakowski reconstruction"))
  full_solution = ExactStaticSolution{T,R}(
    sub_solution.coordinates,
    full_coeff_now,
    embed_submatrix(sub_solution.dark_residual, sub, n_now),
    embed_subcolumns(sub_solution.newborn, sub, n_now),
    sub_solution.newborn_weights,
    embed_subcolumns(sub_solution.correction, sub, n_now),
  )
  return NativeStaticStep(E, S_lift, H_total, full_solution, method)
end
