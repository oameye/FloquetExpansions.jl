function dual_subframe_indices(
  CV::Matrix{T}, known::AbstractMatrix{<:Number}, active::AbstractMatrix{<:Number}
) where {T}
  n = size(CV, 1)
  return Int[
    μ for μ in 1:n if any(!iszero(CV[μ, ν]) || !iszero(known[μ, ν]) for ν in 1:n) ||
      any(!iszero(active[μ, j]) for j in axes(active, 2))
  ]
end

function unpack_dual_images(
  null::Vector{Vector{R}}, cand_C::Vector{Tuple{Int,Int,Bool}}, m::Int, ::Type{T}
) where {T,R}
  images = Matrix{T}[]
  for x in null
    Mat = exact_zeros(T, m, m)
    for k in eachindex(x)
      iszero(x[k]) && continue
      i, j, is_im = cand_C[k]
      i == 0 && continue
      if i == j
        Mat[i, i] += T(x[k])
      elseif !is_im
        Mat[i, j] += T(x[k])
        Mat[j, i] += T(x[k])
      else
        Mat[i, j] += im * T(x[k])
        Mat[j, i] -= im * T(x[k])
      end
    end
    push!(images, Mat)
  end
  return images
end

function dual_step_method(label::String, formal::Bool)
  occursin("Prosen", label) && return :prosen_quadratic
  occursin("Sylvester", label) && return :finite_sylvester
  occursin("Jaynes-Cummings", label) && return :terminal_jaynes_cummings
  return formal ? :terminal_gauge : :dual_oracle
end

function finish_dual_step(
  representation::AlgebraicLiouvilleRepresentation{T,R},
  L0::AlgebraSuperoperator{T,R},
  residual::AlgebraSuperoperator{T,R},
  sub::Vector{Int},
  sub_solution::ExactStaticSolution{T,R},
  full_coefficient::Matrix{T},
  S_lift::AlgebraSuperoperator{T,R},
  defect::AlgebraSuperoperator{T,R},
  formal::Bool,
  label::String,
  method::Symbol=dual_step_method(label, formal),
) where {T,R}
  n = length(representation.frame)
  E = formal ? residual + defect : residual + native_commutator(L0, S_lift)
  H_total = native_hamiltonian(representation, E)
  native_matches(representation, native_kossakowski(representation, E), full_coefficient) ||
    throw(ArgumentError("$label failed to reconstruct its Kossakowski coefficient"))
  native_matches(
    representation, E, native_gksl(representation, H_total, full_coefficient)
  ) || throw(ArgumentError("$label failed its Hamiltonian/Kossakowski reconstruction"))
  full_solution = ExactStaticSolution(
    sub_solution.coordinates,
    embed_subcolumns(T, n, sub, sub_solution.newborn),
    sub_solution.newborn_weights,
    embed_subcolumns(T, n, sub, sub_solution.correction),
    full_coefficient,
    embed_submatrix(T, n, sub, sub_solution.dark_residual),
  )
  return NativeStaticStep(
    E, S_lift, H_total, full_solution, formal, formal ? defect : zero(L0), method
  )
end
