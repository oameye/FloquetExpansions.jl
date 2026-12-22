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
  for (i, μ) in pairs(sub)
    out[μ] = v[i]
  end
  return out
end

function embed_submatrix(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, n)
  for (j, ν) in pairs(sub), (i, μ) in pairs(sub)
    out[μ, ν] = M[i, j]
  end
  return out
end

function embed_subcolumns(M::AbstractMatrix{T}, sub::Vector{Int}, n::Int) where {T}
  out = exact_zeros(T, n, size(M, 2))
  for j in axes(M, 2), (i, μ) in pairs(sub)
    out[μ, j] = M[i, j]
  end
  return out
end

function active_tangent_enlargement(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  active::AbstractMatrix,
  weights::AbstractVector,
  sub::Vector{Int},
  CV_sub::Matrix{T},
  known_sub::Matrix{T},
) where {T,R}
  n = length(representation.frame)
  m = length(sub)
  sub_index = Dict{Int,Int}(μ => i for (i, μ) in pairs(sub))
  outside_cols = Tuple{Int,T,Vector{T}}[]
  for j in axes(active, 2)
    any(μ -> !iszero(active[μ, j]) && !haskey(sub_index, μ), 1:n) || continue
    push!(outside_cols, (j, T(weights[j]), Vector{T}(active[:, j])))
  end
  isempty(outside_cols) && return sub, Matrix{T}(active[sub, :]), CV_sub, known_sub
  enlarged = copy(sub)
  for (_, _, col) in outside_cols, μ in 1:n
    !iszero(col[μ]) && !(μ in enlarged) && push!(enlarged, μ)
  end
  sort!(enlarged)
  m2 = length(enlarged)
  idx2 = Dict{Int,Int}(μ => i for (i, μ) in pairs(enlarged))
  CV2 = exact_zeros(T, m2, m2)
  known2 = exact_zeros(T, m2, m2)
  for (j, ν) in pairs(sub), (i, μ) in pairs(sub)
    CV2[idx2[μ], idx2[ν]] = CV_sub[i, j]
    known2[idx2[μ], idx2[ν]] = known_sub[i, j]
  end
  return enlarged, Matrix{T}(active[enlarged, :]), CV2, known2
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
) where {T,R}
  n = length(representation.frame)
  E = residual + native_commutator(L0, S_lift)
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
