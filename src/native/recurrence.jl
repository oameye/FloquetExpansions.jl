const Harmonics{X} = Dict{Int,X}

struct NativeRecurrence{X,O,T}
  E::Vector{X}
  S::Vector{X}
  H::Vector{O}
  kick::Vector{Harmonics{X}}
  channels::Vector{GradedChannel{T}}
  formal_terminal::Bool
  methods::Vector{Symbol}
end

function NativeRecurrence(E, S, H, kick, channels, formal_terminal::Bool=false)
  return NativeRecurrence(E, S, H, kick, channels, formal_terminal, Symbol[])
end

function harmonic_combine(A::Harmonics{X}, B::Harmonics{X}, α::Number, β::Number) where {X}
  C = Harmonics{X}()
  for (k, value) in A
    C[k] = α == 1 ? value : α * value
  end
  for (k, value) in B
    term = β == 1 ? value : (β == -1 ? -value : β * value)
    C[k] = haskey(C, k) ? C[k] + term : term
  end
  return C
end

function harmonic_product(A::Harmonics{X}, B::Harmonics{X}) where {X}
  C = Harmonics{X}()
  for (ka, a) in A, (kb, b) in B
    k = ka + kb
    C[k] = haskey(C, k) ? C[k] + a * b : a * b
  end
  return C
end

harmonic_average(A::Harmonics{X}, zero_element::X) where {X} = get(A, 0, zero_element)

function harmonic_integral(A::Harmonics{X}) where {X}
  return Harmonics{X}(k => (im // k) * value for (k, value) in A if k != 0)
end

function harmonic_derivative(A::Harmonics{X}) where {X}
  return Harmonics{X}(k => (-im * k) * value for (k, value) in A if k != 0)
end

function harmonic_right(A::Harmonics{X}, B::X) where {X}
  return Harmonics{X}(k => value * B for (k, value) in A)
end

function harmonic_with_static(A::Harmonics{X}, value::X) where {X}
  result = copy(A)
  result[0] = value
  return result
end

kick_zero(::Type{X}, N::Int) where {X} = [Harmonics{X}() for _ in 0:N]

function kick_identity(identity::X, N::Int) where {X}
  result = kick_zero(X, N)
  result[1] = Harmonics{X}(0 => identity)
  return result
end

function kick_add(
  A::Vector{Harmonics{X}}, B::Vector{Harmonics{X}}, N::Int, α::Number, β::Number
) where {X}
  return [harmonic_combine(A[k], B[k], α, β) for k in 1:(N + 1)]
end

function kick_scale(A::Vector{Harmonics{X}}, N::Int, α::Number) where {X}
  return [Harmonics{X}(k => α * value for (k, value) in A[n]) for n in 1:(N + 1)]
end

function kick_mul(A::Vector{Harmonics{X}}, B::Vector{Harmonics{X}}, N::Int) where {X}
  out = kick_zero(X, N)
  for n in 0:N
    coefficient = Harmonics{X}()
    for j in 0:n
      j + 1 <= length(A) || continue
      n - j + 1 <= length(B) || continue
      (isempty(A[j + 1]) || isempty(B[n - j + 1])) && continue
      product = harmonic_product(A[j + 1], B[n - j + 1])
      coefficient = harmonic_combine(coefficient, product, 1, 1)
    end
    out[n + 1] = coefficient
  end
  return out
end

function kick_commutator(A::Vector{Harmonics{X}}, B::Vector{Harmonics{X}}, N::Int) where {X}
  return kick_add(kick_mul(A, B, N), kick_mul(B, A, N), N, 1, -1)
end

function kick_exp(A::Vector{Harmonics{X}}, identity::X, N::Int) where {X}
  result = kick_identity(identity, N)
  power = kick_identity(identity, N)
  for p in 1:N
    power = kick_mul(power, A, N)
    result = kick_add(result, kick_scale(power, N, 1 // factorial(p)), N, 1, 1)
  end
  return result
end

function kick_log(K::Vector{Harmonics{X}}, identity::X, N::Int) where {X}
  A = kick_add(K, kick_identity(identity, N), N, 1, -1)
  result = kick_zero(X, N)
  power = A
  for p in 1:N
    result = kick_add(result, kick_scale(power, N, (-1)^(p + 1) // p), N, 1, 1)
    p == N || (power = kick_mul(power, A, N))
  end
  return result
end

function static_exp(S::Vector{X}, identity::X, N::Int, sign::Int) where {X}
  A = kick_zero(X, N)
  for n in 1:min(N, length(S))
    A[n + 1] = Harmonics{X}(0 => sign * S[n])
  end
  return kick_exp(A, identity, N)
end

function intrinsic_offset(
  kick::Vector{Harmonics{X}}, S::Vector{X}, order::Int, identity::X, zero_element::X
) where {X}
  K = kick_mul(kick, static_exp(S, identity, order, -1), order)
  return harmonic_average(kick_log(K, identity, order)[order + 1], zero_element)
end

function bf_truncated_kick(Y::Vector{Harmonics{X}}, order::Int) where {X}
  truncated = [copy(Y[k]) for k in 1:(order + 1)]
  delete!(truncated[order + 1], 0)
  return truncated
end

function bf_static_residual(
  L::Harmonics{X}, Y::Vector{Harmonics{X}}, E::Vector{X}, order::Int, Yn::Harmonics{X}
) where {X}
  residual = harmonic_product(L, Yn)
  for j in 1:order
    Yj = j == order ? Yn : Y[j + 1]
    residual = harmonic_combine(residual, harmonic_right(Yj, E[order - j + 1]), 1, -1)
  end
  return residual
end

function hd_truncated_generator(G::Vector{Harmonics{X}}, order::Int) where {X}
  truncated = kick_zero(X, order)
  for n in 1:order
    truncated[n + 1] = copy(G[n + 1])
  end
  delete!(truncated[order + 1], 0)
  return truncated
end

function hd_generator_series(L::Harmonics{X}, G::Vector{Harmonics{X}}, N::Int) where {X}
  generator = kick_zero(X, N)
  for n in 1:min(N, length(G) - 1)
    generator[n + 1] = G[n + 1]
  end
  Lseries = kick_zero(X, N)
  Lseries[1] = L

  effective = [copy(value) for value in Lseries]
  term = Lseries
  for k in 1:N
    term = kick_commutator(generator, term, N)
    effective = kick_add(effective, kick_scale(term, N, (-1)^k // factorial(k)), N, 1, 1)
  end

  drift = kick_zero(X, N)
  for n in 0:N
    n + 2 <= length(G) || continue
    drift[n + 1] = harmonic_derivative(G[n + 2])
  end
  term = drift
  effective = kick_add(effective, term, N, 1, -1)
  for k in 1:N
    term = kick_commutator(generator, term, N)
    effective = kick_add(
      effective, kick_scale(term, N, -(-1)^k // factorial(k + 1)), N, 1, 1
    )
  end
  return effective
end

function initial_native_channels(
  leading::AbstractMatrix{T}, weights::AbstractVector
) where {T<:Number}
  length(weights) == size(leading, 2) ||
    throw(DimensionMismatch("one rate weight is required per leading channel"))
  return GradedChannel{T}[
    GradedChannel{T}(0, T(weights[j]), [Vector{T}(leading[:, j])]) for j in axes(leading, 2)
  ]
end

function check_native_coefficient(representation, E, channels, order, dimension)
  reconstructed = gram_coefficient(channels, order, dimension)
  native_matches(representation, native_kossakowski(representation, E), reconstructed) ||
    throw(ArgumentError("graded channel state failed coefficient reconstruction"))
  return true
end

function check_gksl_form(representation, E)
  H = native_hamiltonian(representation, E)
  C = native_kossakowski(representation, E)
  native_matches(representation, E, native_gksl(representation, H, C)) || throw(
    ArgumentError(
      "the averaged generator is not of GKSL form; it is not trace preserving " *
      "or its jump part is not a dissipator",
    ),
  )
  return true
end

function accept_native_step!(channels, indices, step, order)
  solution = step.solution
  store_corrections!(channels, indices, solution.correction, order)
  weights = eltype(solution.newborn).(solution.newborn_weights)
  store_births!(channels, solution.newborn, weights, order)
  return channels
end

function native_recurrence(
  algorithm::Union{BlochFeshbach,HoriDeprit},
  representation::NativeRepresentation,
  L::Harmonics,
  leading::AbstractMatrix{<:Number},
  N::Int,
)
  weights = ones(eltype(leading), size(leading, 2))
  return native_recurrence(algorithm, representation, L, leading, weights, N)
end

struct VanVleckSlot end

static_slot!(::VanVleckSlot, ::Int, Vhat) = (Vhat, zero(Vhat))
check_slot(::VanVleckSlot, average, E) = true

mutable struct GKSLSlot{P<:NativeRepresentation,F,X,O,T}
  representation::P
  families::F
  L0::X
  H::Vector{O}
  channels::Vector{GradedChannel{T}}
  dimension::Int
  last_order::Int
  formal_terminal::Bool
  terminal_defect::X
  catalysts::Dict{Int,X}
  use_catalyst::Bool
  methods::Vector{Symbol}
end

function static_slot!(slot::GKSLSlot, order::Int, Vhat)
  (; representation, channels, dimension) = slot
  known = known_gram(channels, order, dimension)
  indices, active = active_channels(channels, order, dimension)
  rates = active_weights(channels, indices)
  step = native_order_step(
    representation,
    slot.families,
    slot.L0,
    Vhat,
    known,
    active,
    rates,
    order,
    slot.last_order,
    slot.use_catalyst,
    haskey(slot.catalysts, order - 2),
  )
  if haskey(slot.catalysts, order)
    S_cat = slot.catalysts[order]
    E_cat = step.E + native_commutator(slot.L0, S_cat)
    S_total = step.S + S_cat
    empty_family = NativeGaugeFamily(
      typeof(slot.L0)[],
      typeof(known)[],
      exact_zeros(typeof(real(one(eltype(known)))), 0, 0),
    )
    sol = native_slot_solve(
      representation,
      native_kossakowski(representation, E_cat),
      known,
      active,
      rates,
      empty_family,
    )
    step = NativeStaticStep(
      E_cat,
      S_total,
      native_hamiltonian(representation, E_cat),
      sol,
      false,
      zero(E_cat),
      :active_catalyzed,
    )
  end
  if step.formal
    slot.formal_terminal = true
    slot.terminal_defect = step.defect
  end
  push!(slot.methods, step.method)
  push!(slot.H, step.H)
  accept_native_step!(channels, indices, step, order)
  check_native_coefficient(representation, step.E, channels, order, dimension)
  return step.E, step.S
end

function check_slot(slot::GKSLSlot, average, E)
  target = slot.formal_terminal ? average + slot.terminal_defect : average
  native_matches(slot.representation, target, E) || throw(
    ArgumentError("HD accepted static slot does not reproduce the retained coefficient")
  )
  return true
end

initial_kick(::BlochFeshbach, L::Harmonics{X}) where {X} = [Harmonics{X}(0 => one(L[0]))]
function initial_kick(::HoriDeprit, L::Harmonics{X}) where {X}
  return [Harmonics{X}(), harmonic_integral(L)]
end

struct RecurrenceCheckpoint{X,O,T}
  E::Vector{X}
  S::Vector{X}
  H::Vector{O}
  kick::Vector{Harmonics{X}}
  channels::Vector{GradedChannel{T}}
  methods::Vector{Symbol}
end

function snapshot_channels(channels::Vector{GradedChannel{T}}) where {T}
  return GradedChannel{T}[
    GradedChannel{T}(c.onset, c.weight, Vector{T}[copy(v) for v in c.coefficients]) for
    c in channels
  ]
end

function snapshot_state(
  E::Vector{X},
  S::Vector{X},
  H::Vector{O},
  kick::Vector{Harmonics{X}},
  channels::Vector{GradedChannel{T}},
  methods::Vector{Symbol},
) where {X,O,T}
  return RecurrenceCheckpoint{X,O,T}(
    copy(E),
    copy(S),
    copy(H),
    Harmonics{X}[copy(h) for h in kick],
    snapshot_channels(channels),
    copy(methods),
  )
end

function floquet_recurrence(
  algorithm::BlochFeshbach,
  L::Harmonics{X},
  N::Int,
  slot,
  start_order::Int=1,
  state=nothing,
  checkpoints=nothing,
) where {X}
  L0 = L[0]
  identity = one(L0)
  zero_element = zero(L0)
  if isnothing(state)
    E = X[L0]
    S = X[]
    Y = initial_kick(algorithm, L)
    N == 0 && return E, S, Y
    push!(Y, harmonic_integral(L))
  else
    E = copy(state.E)
    S = copy(state.S)
    Y = Harmonics{X}[copy(h) for h in state.kick]
  end

  for order in start_order:N
    if !isnothing(checkpoints)
      checkpoints[order] = snapshot_state(E, S, slot.H, Y, slot.channels, slot.methods)
    end
    offset = intrinsic_offset(bf_truncated_kick(Y, order), S, order, identity, zero_element)
    base = -offset
    trial = harmonic_with_static(Y[order + 1], base)
    res = bf_static_residual(L, Y, E, order, trial)
    Vhat = harmonic_average(res, zero_element)
    En, Sn = static_slot!(slot, order, Vhat)
    push!(S, Sn)
    push!(E, En)
    Y[order + 1] = harmonic_with_static(Y[order + 1], base + Sn)
    if order < N
      if !iszero(Sn)
        for (k, Lk) in L
          k == 0 && continue
          term = Lk * Sn
          res[k] = haskey(res, k) ? res[k] + term : term
        end
      end
      push!(Y, harmonic_integral(res))
    end
  end
  return E, S, Y
end

function floquet_recurrence(
  algorithm::HoriDeprit,
  L::Harmonics{X},
  N::Int,
  slot,
  start_order::Int=1,
  state=nothing,
  checkpoints=nothing,
) where {X}
  L0 = L[0]
  identity = one(L0)
  zero_element = zero(L0)
  if isnothing(state)
    E = X[L0]
    S = X[]
    G = initial_kick(algorithm, L)
    N == 0 && return E, S, G
  else
    E = copy(state.E)
    S = copy(state.S)
    G = Harmonics{X}[copy(h) for h in state.kick]
  end

  for order in start_order:N
    if !isnothing(checkpoints)
      checkpoints[order] = snapshot_state(E, S, slot.H, G, slot.channels, slot.methods)
    end
    truncated = hd_truncated_generator(G, order)
    kick = kick_exp(truncated, identity, order)
    base = -intrinsic_offset(kick, S, order, identity, zero_element)
    G[order + 1] = harmonic_with_static(G[order + 1], base)
    W = hd_generator_series(L, G, order)[order + 1]
    En, Sn = static_slot!(slot, order, harmonic_average(W, zero_element))
    push!(S, Sn)
    push!(E, En)
    if !iszero(Sn)
      G[order + 1] = harmonic_with_static(G[order + 1], base + Sn)
      for (k, Lk) in L
        delta = native_commutator(Lk, Sn)
        W[k] = haskey(W, k) ? W[k] + delta : delta
      end
      if length(G) >= 2
        dG1 = harmonic_derivative(G[2])
        for (k, dk) in dG1
          delta = (1 // 2) * native_commutator(Sn, dk)
          W[k] = haskey(W, k) ? W[k] + delta : delta
        end
      end
    end
    check_slot(slot, harmonic_average(W, zero_element), En)
    order < N && push!(G, harmonic_integral(W))
  end
  return E, S, G
end

function native_recurrence(
  algorithm::Union{BlochFeshbach,HoriDeprit},
  representation::NativeRepresentation,
  L::Harmonics{X},
  leading::AbstractMatrix{T},
  weights::AbstractVector{<:Number},
  N::Int,
  catalyst::Union{Nothing,Rational{BigInt}}=nothing,
) where {X,T<:Number}
  N >= 0 || throw(ArgumentError("retained order must be nonnegative"))
  haskey(L, 0) || throw(ArgumentError("the averaged generator harmonic L_0 is required"))
  L0 = L[0]
  dimension = size(leading, 1)
  channels0 = initial_native_channels(leading, weights)
  check_native_coefficient(representation, L0, channels0, 0, dimension)
  check_gksl_form(representation, L0)

  H0 = native_hamiltonian(representation, L0)
  N == 0 && return NativeRecurrence(X[L0], X[], [H0], initial_kick(algorithm, L), channels0)
  families = native_gauge_families(representation, L0)
  catalysts = Dict{Int,X}()
  use_cat = !isnothing(catalyst)
  checkpoints = use_cat ? Dict{Int,RecurrenceCheckpoint{X,typeof(H0),T}}() : nothing
  start_order = 1
  resume_state = nothing
  while true
    channels = if isnothing(resume_state)
      initial_native_channels(leading, weights)
    else
      snapshot_channels(resume_state.channels)
    end
    H = isnothing(resume_state) ? [H0] : copy(resume_state.H)
    methods = isnothing(resume_state) ? Symbol[] : copy(resume_state.methods)
    slot = GKSLSlot(
      representation,
      families,
      L0,
      H,
      channels,
      dimension,
      N,
      false,
      zero(L0),
      catalysts,
      use_cat,
      methods,
    )
    try
      E, S, kick = floquet_recurrence(
        algorithm, L, N, slot, start_order, resume_state, checkpoints
      )
      return NativeRecurrence(E, S, H, kick, channels, slot.formal_terminal, slot.methods)
    catch error
      error isa CatalystRetryError || rethrow()
      m_cat = error.failed_order - 2
      while m_cat >= 2 && haskey(catalysts, m_cat)
        m_cat -= 2
      end
      if !isnothing(catalyst) &&
        m_cat >= 2 &&
        !haskey(catalysts, m_cat) &&
        representation isa AlgebraicLiouvilleRepresentation
        S_cat = build_active_catalyst(
          representation, L0, leading, catalyst, error.obstructed
        )
        if !isnothing(S_cat)
          catalysts[m_cat] = S_cat
          if !isnothing(checkpoints) && haskey(checkpoints, m_cat)
            start_order = m_cat
            resume_state = checkpoints[m_cat]
          else
            start_order = 1
            resume_state = nothing
          end
          continue
        end
      end
      throw(
        ArgumentError(
          "order $(N + 1) of the GKSL normal form could not be closed polynomially at " *
          "retained order $(error.failed_order) even with active-catalyzed birth",
        ),
      )
    end
  end
end
