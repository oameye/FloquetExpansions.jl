const Harmonics{X} = Dict{Int,X}

struct NativeRecurrence{X,O,T}
  E::Vector{X}
  S::Vector{X}
  H::Vector{O}
  kick::Vector{Harmonics{X}}
  channels::Vector{GradedChannel{T}}
  methods::Vector{Symbol}
end

function harmonic_combine(A::Harmonics{X}, B::Harmonics{X}, α::Number, β::Number) where {X}
  C = Harmonics{X}()
  for (k, value) in A
    v = α * value
    iszero(v) || (C[k] = v)
  end
  for (k, value) in B
    scaled = β * value
    iszero(scaled) && continue
    if haskey(C, k)
      updated = C[k] + scaled
      iszero(updated) ? delete!(C, k) : (C[k] = updated)
    else
      C[k] = scaled
    end
  end
  return C
end

function harmonic_product(A::Harmonics{X}, B::Harmonics{X}) where {X}
  C = Harmonics{X}()
  for (ka, a) in A, (kb, b) in B
    k = ka + kb
    prod = a * b
    iszero(prod) && continue
    if haskey(C, k)
      updated = C[k] + prod
      iszero(updated) ? delete!(C, k) : (C[k] = updated)
    else
      C[k] = prod
    end
  end
  return C
end

function harmonic_commutator(A::Harmonics{X}, B::Harmonics{X}) where {X}
  C = Harmonics{X}()
  for (ka, a) in A, (kb, b) in B
    k = ka + kb
    comm = native_commutator(a, b)
    iszero(comm) && continue
    if haskey(C, k)
      updated = C[k] + comm
      iszero(updated) ? delete!(C, k) : (C[k] = updated)
    else
      C[k] = comm
    end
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
      isempty(A[j + 1]) && continue
      isempty(B[n - j + 1]) && continue
      product = harmonic_product(A[j + 1], B[n - j + 1])
      coefficient = harmonic_combine(coefficient, product, 1, 1)
    end
    out[n + 1] = coefficient
  end
  return out
end

function kick_commutator(A::Vector{Harmonics{X}}, B::Vector{Harmonics{X}}, N::Int) where {X}
  out = kick_zero(X, N)
  for n in 0:N
    coefficient = Harmonics{X}()
    for j in 0:n
      j + 1 <= length(A) || continue
      n - j + 1 <= length(B) || continue
      isempty(A[j + 1]) && continue
      isempty(B[n - j + 1]) && continue
      comm = harmonic_commutator(A[j + 1], B[n - j + 1])
      isempty(comm) || (coefficient = harmonic_combine(coefficient, comm, 1, 1))
    end
    out[n + 1] = coefficient
  end
  return out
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
    iszero(S[n]) && continue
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

representation_dimension(rep::AlgebraicLiouvilleRepresentation, ::Int) = length(rep.frame)
representation_dimension(::NativeRepresentation, fallback::Int) = fallback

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
record_checkpoint!(::VanVleckSlot, ::Int, E, S, kick, Vhat) = nothing

struct RecurrenceCheckpoint{X,O,T}
  order::Int
  E::Vector{X}
  S::Vector{X}
  kick::Vector{Harmonics{X}}
  H::Vector{O}
  channels::Vector{GradedChannel{T}}
  methods::Vector{Symbol}
  Vhat::X
end

mutable struct GKSLSlot{P<:NativeRepresentation,F,Pr,X,O,T,R}
  representation::P
  families::F
  prosen_family::Pr
  L0::X
  H::Vector{O}
  channels::Vector{GradedChannel{T}}
  base_dimension::Int
  methods::Vector{Symbol}
  checkpoints::Dict{Int,RecurrenceCheckpoint{X,O,T}}
  overrides::Dict{Int,NativeStaticStep{X,O,ExactStaticSolution{T,R}}}
  cover_policies::Dict{Int,Matrix{T}}
  birth_ranks::Dict{Int,Int}
  dark_residuals::Dict{Int,Matrix{T}}
  backtracked::Bool
end

function record_checkpoint!(
  slot::GKSLSlot{P,F,Pr,X,O,T,R},
  order::Int,
  E::Vector{X},
  S::Vector{X},
  kick::Vector{Harmonics{X}},
  Vhat::X,
) where {P,F,Pr,X,O,T,R}
  kick_snap = Harmonics{X}[k <= order ? kick[k] : copy(kick[k]) for k in eachindex(kick)]
  slot.checkpoints[order] = RecurrenceCheckpoint{X,O,T}(
    order,
    copy(E),
    copy(S),
    kick_snap,
    copy(slot.H),
    copy_channels(slot.channels),
    copy(slot.methods),
    Vhat,
  )
  return nothing
end

function static_slot!(slot::GKSLSlot, order::Int, Vhat)
  representation = slot.representation
  if representation isa AlgebraicLiouvilleRepresentation
    ensure_superoperator!(representation, Vhat)
  end
  dimension = representation_dimension(representation, slot.base_dimension)
  known = known_gram(slot.channels, order, dimension)
  indices, active = active_channels(slot.channels, order, dimension)
  rates = active_weights(slot.channels, indices)
  step = if haskey(slot.overrides, order)
    slot.overrides[order]
  else
    policy = get(slot.cover_policies, order, nothing)
    try
      native_order_step(
        representation,
        slot.families,
        slot.prosen_family,
        slot.L0,
        Vhat,
        known,
        active,
        rates,
        order,
        slot.last_order,
        slot.backtracked;
        mode=isnothing(policy) ? :minimal : :cover,
        cover_target=policy,
      )
    catch error
      if error isa NativePositivityError && error.failed_order == 0
        throw(NativePositivityError(error.message, error.certificate, order))
      end
      rethrow()
    end
  end
  final_dim = representation_dimension(representation, slot.base_dimension)
  slot.birth_ranks[order] = size(step.solution.newborn, 2)
  slot.dark_residuals[order] = step.solution.dark_residual
  push!(slot.methods, step.method)
  push!(slot.H, step.H)
  accept_native_step!(slot.channels, indices, step, order)
  check_native_coefficient(representation, step.E, slot.channels, order, final_dim)
  return step.E, step.S
end

function check_slot(slot::GKSLSlot, average, E)
  native_matches(slot.representation, average, E) || throw(
    ArgumentError("HD accepted static slot does not reproduce the retained coefficient")
  )
  return true
end

initial_kick(::BlochFeshbach, L::Harmonics{X}) where {X} = [Harmonics{X}(0 => one(L[0]))]
function initial_kick(::HoriDeprit, L::Harmonics{X}) where {X}
  return [Harmonics{X}(), harmonic_integral(L)]
end

function floquet_recurrence(
  algorithm::BlochFeshbach, L::Harmonics{X}, N::Int, slot; resume=nothing
) where {X}
  L0 = L[0]
  identity = one(L0)
  zero_element = zero(L0)
  if isnothing(resume)
    E = X[L0]
    S = X[]
    Y = initial_kick(algorithm, L)
    N == 0 && return E, S, Y
    push!(Y, harmonic_integral(L))
    start_order = 1
  else
    E = copy(resume.E)
    S = copy(resume.S)
    Y = Harmonics{X}[
      k <= resume.order ? resume.kick[k] : copy(resume.kick[k]) for
      k in eachindex(resume.kick)
    ]
    start_order = resume.order
  end

  for order in start_order:N
    offset = intrinsic_offset(bf_truncated_kick(Y, order), S, order, identity, zero_element)
    base = -offset
    trial = harmonic_with_static(Y[order + 1], base)
    res = bf_static_residual(L, Y, E, order, trial)
    Vhat = harmonic_average(res, zero_element)
    record_checkpoint!(slot, order, E, S, Y, Vhat)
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
  algorithm::HoriDeprit, L::Harmonics{X}, N::Int, slot; resume=nothing
) where {X}
  L0 = L[0]
  identity = one(L0)
  zero_element = zero(L0)
  if isnothing(resume)
    E = X[L0]
    S = X[]
    G = initial_kick(algorithm, L)
    N == 0 && return E, S, G
    start_order = 1
  else
    E = copy(resume.E)
    S = copy(resume.S)
    G = Harmonics{X}[
      k <= resume.order ? resume.kick[k] : copy(resume.kick[k]) for
      k in eachindex(resume.kick)
    ]
    start_order = resume.order
  end

  for order in start_order:N
    truncated = hd_truncated_generator(G, order)
    kick = kick_exp(truncated, identity, order)
    base = -intrinsic_offset(kick, S, order, identity, zero_element)
    G[order + 1] = harmonic_with_static(G[order + 1], base)
    W = hd_generator_series(L, G, order)[order + 1]
    Vhat = harmonic_average(W, zero_element)
    record_checkpoint!(slot, order, E, S, G, Vhat)
    En, Sn = static_slot!(slot, order, Vhat)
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

function initial_prosen_family(
  representation::AlgebraicLiouvilleRepresentation, L0::AlgebraSuperoperator
)
  return try_build_prosen_family(representation, L0)
end
initial_prosen_family(::NativeRepresentation, _) = nothing

function backtrack_order_candidates(n::Int, N::Int)
  lo = fld(N, 2) + 1
  hi = min(n - 1, 2 * n - N - 1)
  first_pass = lo <= hi ? collect(hi:-1:lo) : Int[]
  in_first = Set{Int}(first_pass)
  rest = Int[k for k in (n - 1):-1:1 if !(k in in_first)]
  return vcat(first_pass, rest)
end

function restore_slot_checkpoint!(slot::GKSLSlot, cp::RecurrenceCheckpoint, step)
  k = cp.order
  slot.H = copy(cp.H)
  slot.channels = copy_channels(cp.channels)
  slot.methods = copy(cp.methods)
  slot.backtracked = true
  slot.overrides[k] = step
  for j in collect(keys(slot.overrides))
    j > k && delete!(slot.overrides, j)
  end
  for j in collect(keys(slot.checkpoints))
    j > k && delete!(slot.checkpoints, j)
  end
  for j in collect(keys(slot.birth_ranks))
    j > k && delete!(slot.birth_ranks, j)
  end
  for j in collect(keys(slot.dark_residuals))
    j > k && delete!(slot.dark_residuals, j)
  end
  return slot
end

function native_recurrence(
  algorithm::Union{BlochFeshbach,HoriDeprit},
  representation::NativeRepresentation,
  L::Harmonics{X},
  leading::AbstractMatrix{T},
  weights::AbstractVector{<:Number},
  N::Int,
) where {X,T<:Number}
  N >= 0 || throw(ArgumentError("retained order must be nonnegative"))
  haskey(L, 0) || throw(ArgumentError("the averaged generator harmonic L_0 is required"))
  L0 = L[0]
  dimension = representation_dimension(representation, size(leading, 1))
  channels = initial_native_channels(leading, weights)
  check_native_coefficient(representation, L0, channels, 0, dimension)
  check_gksl_form(representation, L0)

  H = [native_hamiltonian(representation, L0)]
  O = eltype(H)
  R = typeof(real(zero(T)))
  N == 0 &&
    return NativeRecurrence(X[L0], X[], H, initial_kick(algorithm, L), channels, Symbol[])
  families = native_gauge_families(representation, L0)
  prosen = initial_prosen_family(representation, L0)
  slot = GKSLSlot(
    representation,
    families,
    prosen,
    L0,
    H,
    channels,
    dimension,
    N,
    Symbol[],
    Dict{Int,RecurrenceCheckpoint{X,O,T}}(),
    Dict{Int,NativeStaticStep{X,O,ExactStaticSolution{T,R}}}(),
    Dict{Int,Matrix{T}}(),
    Dict{Int,Int}(),
    Dict{Int,Matrix{T}}(),
    false,
  )

  if !(representation isa AlgebraicLiouvilleRepresentation)
    E, S, kick = floquet_recurrence(algorithm, L, N, slot)
    return NativeRecurrence(E, S, slot.H, kick, slot.channels, slot.methods)
  end

  obstructions = Dict{Int,Vector{Matrix{T}}}()
  tried_expansions = Set{Tuple{Int,Bool,Int}}()
  tried_same_order = Set{Tuple{Int,Int}}()
  max_attempts = 4 * N * N
  attempts = 0
  resume_cp = nothing

  while true
    try
      E, S, kick = floquet_recurrence(algorithm, L, N, slot; resume=resume_cp)
      return NativeRecurrence(E, S, slot.H, kick, slot.channels, slot.methods)
    catch error
      error isa NativePositivityError || rethrow()
      n = error.failed_order
      (n >= 1 && attempts < max_attempts) || rethrow()
      attempts += 1
      dim = representation_dimension(representation, dimension)
      cert = error.certificate
      _, act_n = active_channels(slot.channels, n, dim)
      W_n = pullback_farkas_witness(cert, act_n, dim)
      if !isnothing(W_n)
        push!(get!(Vector{Matrix{T}}, obstructions, n), W_n)
      end
      obs_list = get(obstructions, n, Matrix{T}[])
      obs_count = length(obs_list)
      W_tot = combine_witnesses(obs_list, dim)
      obstructed = isnothing(cert) ? nothing : cert.obstructed

      expanded = nothing
      candidates = n >= 2 ? backtrack_order_candidates(n, N) : Int[]
      for augment in (false, true)
        if augment &&
          !(slot.families isa FiniteSylvesterFamily) &&
          haskey(slot.checkpoints, n) &&
          !((n, obs_count) in tried_same_order)
          push!(tried_same_order, (n, obs_count))
          cp_n = slot.checkpoints[n]
          known_n = known_gram(cp_n.channels, n, dim)
          idx_n, active_n = active_channels(cp_n.channels, n, dim)
          rates_n = active_weights(cp_n.channels, idx_n)
          extra_n = farkas_targeted_directions(
            representation,
            L0,
            active_n,
            obstructed,
            min(n + 1, representation.gauge_degree + 1),
          )
          if !isempty(extra_n)
            charges_n, parities_n = slot_invariant_symmetries(
              representation, L0, cp_n.Vhat, known_n, active_n
            )
            base_n = if slot.families isa LazyPolynomialGaugeFamilies
              ensure_degree_family!(
                slot.families,
                representation,
                L0,
                slot.families.max_degree;
                charges=charges_n,
                parities=parities_n,
              )
            else
              slot.families[end]
            end
            aug_fam = native_gauge_family(
              representation, X[base_n.directions..., extra_n...], L0
            )
            step_n = try
              native_static_step(
                representation, aug_fam, L0, cp_n.Vhat, known_n, active_n, rates_n
              )
            catch err_n
              err_n isa Union{NativePositivityError,ParameterSignError} || rethrow()
              nothing
            end
            if !isnothing(step_n)
              expanded = (cp_n, step_n)
              break
            end
          end
        end
        for k in candidates
          haskey(slot.checkpoints, k) || continue
          (k, augment, obs_count) in tried_expansions && continue
          push!(tried_expansions, (k, augment, obs_count))
          cp = slot.checkpoints[k]
          dim_k = representation_dimension(representation, dimension)
          known_k = known_gram(cp.channels, k, dim_k)
          idx_k, active_k = active_channels(cp.channels, k, dim_k)
          rates_k = active_weights(cp.channels, idx_k)
          prev_rank = get(slot.birth_ranks, k, 0)
          prev_dr = get(slot.dark_residuals, k, nothing)
          step_k = try_cover_expansion_at_order(
            representation,
            slot.families,
            slot.prosen_family,
            L0,
            cp.Vhat,
            known_k,
            active_k,
            rates_k,
            prev_rank,
            prev_dr,
            W_tot,
            W_n,
            obstructed,
            augment,
            min(k + 2, 5),
          )
          if !isnothing(step_k)
            expanded = (cp, step_k)
            break
          end
        end
        isnothing(expanded) || break
      end
      isnothing(expanded) && rethrow()
      cp_hit, step_hit = expanded
      if !isnothing(W_tot) && cp_hit.order < n
        slot.cover_policies[cp_hit.order] = W_tot
      end
      for entry in collect(tried_expansions)
        entry[1] > cp_hit.order && delete!(tried_expansions, entry)
      end
      for entry in collect(tried_same_order)
        entry[1] > cp_hit.order && delete!(tried_same_order, entry)
      end
      restore_slot_checkpoint!(slot, cp_hit, step_hit)
      resume_cp = cp_hit
    end
  end
end
