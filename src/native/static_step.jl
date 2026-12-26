abstract type NativeRepresentation end

function native_kossakowski end
function native_hamiltonian end
function native_gksl end

struct NativeStaticStep{X,O,S}
  E::X
  S::X
  H::O
  solution::S
  method::Symbol
end

native_commutator(A, B) = A * B - B * A

struct NativeGaugeFamily{D,I,M}
  directions::D
  images::I
  metric::M
end

native_gauge_metric(::NativeRepresentation, _) = zeros(Float64, 0, 0)

function append_gauge_directions!(
  kept::Vector{D},
  images::Vector,
  seen::Set{D},
  representation::NativeRepresentation,
  directions::AbstractVector,
  L0,
) where {D}
  for G in directions
    G in seen && continue
    push!(seen, G)
    comm = native_commutator(L0, G)
    iszero(comm) && continue
    push!(kept, G)
    push!(images, native_kossakowski(representation, comm))
  end
  return kept, images
end

function native_gauge_family(
  representation::NativeRepresentation, directions::AbstractVector{D}, L0
) where {D}
  kept = D[]
  images = Matrix{eltype(native_kossakowski(representation, L0))}[]
  append_gauge_directions!(kept, images, Set{D}(), representation, directions, L0)
  return NativeGaugeFamily(kept, images, native_gauge_metric(representation, kept))
end

function native_static_step(
  representation::NativeRepresentation,
  family::NativeGaugeFamily,
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  mode::Symbol=:minimal,
  cover_target=nothing,
)
  directions = family.directions
  solution = native_slot_solve(
    representation,
    native_kossakowski(representation, residual),
    known,
    active,
    weights,
    family,
    mode,
    cover_target,
  )

  S = zero(L0)
  for (coordinate, G) in zip(solution.coordinates, directions)
    iszero(coordinate) && continue
    S = add_scaled(S, coordinate, G)
  end
  E = residual + native_commutator(L0, S)

  coefficient = solution.coefficient
  native_matches(representation, native_kossakowski(representation, E), coefficient) ||
    throw(
      ArgumentError("native static step failed to reconstruct its Kossakowski coefficient")
    )
  H = native_hamiltonian(representation, E)
  native_matches(representation, E, native_gksl(representation, H, coefficient)) || throw(
    ArgumentError("native static step failed its Hamiltonian/Kossakowski reconstruction")
  )
  return NativeStaticStep(E, S, H, solution, :primal_polynomial)
end

add_scaled(S, coordinate, G) = S + coordinate * G

function native_static_step(
  representation::NativeRepresentation,
  families::AbstractVector{<:NativeGaugeFamily},
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  mode::Symbol=:minimal,
  cover_target=nothing,
)
  for family in families[1:(end - 1)]
    try
      return native_static_step(
        representation, family, L0, residual, known, active, weights, mode, cover_target
      )
    catch error
      error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    end
  end
  return native_static_step(
    representation, families[end], L0, residual, known, active, weights, mode, cover_target
  )
end

function native_order_step(
  representation::NativeRepresentation,
  families,
  prosen_family,
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  backtracked::Bool,
  mode::Symbol=:minimal,
  cover_target=nothing,
)
  return native_static_step(
    representation, families, L0, residual, known, active, weights, mode, cover_target
  )
end
