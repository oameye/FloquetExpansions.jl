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

function NativeStaticStep(E::X, S::X, H::O, solution::Sol) where {X,O,Sol}
  return NativeStaticStep{X,O,Sol}(E, S, H, solution, :primal_polynomial)
end

native_commutator(A, B) = A * B - B * A

struct NativeGaugeFamily{D,I,M}
  directions::D
  images::I
  metric::M
end

native_gauge_metric(::NativeRepresentation, _) = zeros(Float64, 0, 0)

function native_gauge_family(
  representation::NativeRepresentation, directions::AbstractVector{D}, L0
) where {D}
  kept = D[]
  seen = Set{D}()
  images = nothing
  for G in directions
    G in seen && continue
    push!(seen, G)
    comm = native_commutator(L0, G)
    iszero(comm) && continue
    img = native_kossakowski(representation, comm)
    push!(kept, G)
    if isnothing(images)
      images = typeof(img)[img]
    else
      push!(images, img)
    end
  end
  final_images = if isnothing(images)
    Matrix{eltype(native_kossakowski(representation, L0))}[]
  else
    images
  end
  return NativeGaugeFamily(kept, final_images, native_gauge_metric(representation, kept))
end

function native_static_step(
  representation::NativeRepresentation,
  family::NativeGaugeFamily,
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number};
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
    family;
    mode=mode,
    cover_target=cover_target,
  )

  S = zero(L0)
  for (coordinate, G) in zip(solution.coordinates, directions)
    iszero(coordinate) && continue
    S = _add_scaled(S, coordinate, G)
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

_add_scaled(S, coordinate, G) = S + coordinate * G

function native_static_step(
  representation::NativeRepresentation,
  families::AbstractVector{<:NativeGaugeFamily},
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
)
  for family in families[1:(end - 1)]
    try
      return native_static_step(
        representation, family, L0, residual, known, active, weights
      )
    catch error
      error isa Union{NativePositivityError,ParameterSignError} || rethrow()
    end
  end
  return native_static_step(
    representation, families[end], L0, residual, known, active, weights
  )
end

function native_order_step(
  representation::NativeRepresentation,
  families,
  L0,
  residual,
  known::AbstractMatrix{<:Number},
  active::AbstractMatrix{<:Number},
  weights::AbstractVector{<:Number},
  order::Int,
  last_order::Int,
)
  return native_static_step(representation, families, L0, residual, known, active, weights)
end
