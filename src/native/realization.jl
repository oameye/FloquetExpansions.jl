const NATIVE_GAUGE_DEGREE = 3

struct NativeRealization{F<:JumpBasis,X} <: Completion
  basis::F
  retained_kossakowski::Vector{KossakowskiMatrix}
  kossakowski::KossakowskiMatrix
  lindbladian::SQA.Lindbladian{SQA.QAdd}
  positivity_conditions::Vector{SQA.CNum}
  regularity_conditions::Vector{SQA.CNum}
  factorization::X
  hamiltonian::SQA.QAdd
  generator::SQA.SuperOperator
  formal_terminal::Bool
  certificate::GKSLCertificate
end

"""
    certificate(expansion::FloquetExpansion) -> GKSLCertificate

Return the [`GKSLCertificate`](@ref) recording the arithmetic backend, per-order solver
provenance, micromotion coverage, and certified residual bound of a [`GKSLNormalForm`](@ref)
expansion.
"""
function certificate(expansion::FloquetExpansion)
  comp = getfield(expansion, :completion)
  comp isa NativeRealization || throw(
    ArgumentError("certificate is defined only on GKSLNormalForm Liouvillian expansions")
  )
  return comp.certificate
end

"""
    certified_cp_threshold(expansion::FloquetExpansion; truncated=false)

Return a certified lower drive-frequency bound ``\\omega_{\\mathrm{CP}}`` above which the
expansion's Kossakowski matrix is guaranteed positive semidefinite.

For a [`GKSLNormalForm`](@ref) expansion with `truncated=false` (the default), the finite
realization `Lindbladian(expansion)` is of GKSL form for every positive drive frequency, so
the certified threshold is `0 // 1`. With `truncated=true` on a numeric rational
`GKSLNormalForm`, this computes an exact Sturm-certified frequency threshold above which the
raw order-`N` truncated Kossakowski series is positive semidefinite.
"""
function certified_cp_threshold(expansion::FloquetExpansion; truncated::Bool=false)
  comp = getfield(expansion, :completion)
  comp isa NativeRealization || throw(
    ArgumentError(
      "certified_cp_threshold is defined on GKSLNormalForm Liouvillian expansions"
    ),
  )
  truncated || return zero(Rational{BigInt})
  data = comp.factorization
  data isa NativeExpansionData || return nothing
  T = typeof(data.representation.metric[1, 1])
  T <: Complex{<:Rational} || throw(
    ArgumentError(
      "truncated=true certified_cp_threshold requires numeric rational coefficients"
    ),
  )
  rep = data.representation
  C_series = [native_kossakowski(rep, E) for E in data.recurrence.E]
  return polynomial_matrix_psd_threshold(C_series)
end

function lift_harmonics(lift::CoefficientLift, harmonics::Dict, wd::Symbolics.Num)
  components = Dict{Int,SQA.SuperOperator}(
    k => lift_superoperator(lift, X) for (k, X) in harmonics if !iszero(X)
  )
  return PeriodicGenerator(components, wd)
end

function native_micromotion_harmonics(data::NativeExpansionData, ::HoriDeprit, N::Int)
  return [data.recurrence.kick[n + 1] for n in 1:N]
end

function native_micromotion_harmonics(data::NativeExpansionData, ::BlochFeshbach, N::Int)
  L0 = data.recurrence.E[1]
  generator = kick_log(data.recurrence.kick, one(L0), N)
  return [generator[n + 1] for n in 1:N]
end

function native_channel_operator(
  data::NativeExpansionData,
  lift::CoefficientLift,
  channel::GradedChannel,
  wd::Symbolics.Num,
  N::Int,
)
  terms = SQA.QAdd[]
  for (k, coefficients) in pairs(channel.coefficients)
    order = k - 1
    order + channel.onset > N && break
    scale = convert(SQA.CNum, inverse_drive_power(wd, order))
    for (monomial, c) in frame_operator(data.representation, coefficients).terms
      term = lift_coefficient(lift.coefficient, c) * scale
      push!(terms, term * lift_monomial!(lift, monomial))
    end
  end
  return SQA.simplify(sum(terms))
end

function native_channels(
  data::NativeExpansionData, lift::CoefficientLift, wd::Symbolics.Num, N::Int
)
  return Pair{SQA.QAdd,SQA.CNum}[
    native_channel_operator(data, lift, channel, wd, N) =>
      lift_coefficient(lift.coefficient, channel.weight) *
      convert(SQA.CNum, inverse_drive_power(wd, channel.onset)) for
    channel in data.recurrence.channels if channel.onset <= N
  ]
end

function native_support(data::NativeExpansionData)
  support = Int[]
  for channel in data.recurrence.channels, coefficients in channel.coefficients
    for (k, c) in pairs(coefficients)
      iszero(c) || k in support || push!(support, k)
    end
  end
  return sort!(support)
end

function native_basis(
  data::NativeExpansionData, support::Vector{Int}, lift::CoefficientLift
)
  operators = [
    lift_operator(
      lift, algebra_operator(data.lowering.algebra, [(data.representation.frame[k], 1)])
    ) for k in support
  ]
  return SQA.JumpBasis(operators)
end

function retained_amplitudes(channel::GradedChannel, N::Int)
  return [
    (k - 1, c) for (k, c) in pairs(channel.coefficients) if k - 1 + channel.onset <= N
  ]
end

function native_finite_kossakowski(data::NativeExpansionData{T}, N::Int) where {T}
  n = length(data.representation.frame)
  W = T === Complex{Rational{Int128}} ? Complex{Rational{BigInt}} : T
  graded = Dict{Int,Matrix{W}}()
  for channel in data.recurrence.channels
    channel.onset <= N || continue
    amplitudes = retained_amplitudes(channel, N)
    for (k, l) in amplitudes, (q, r) in amplitudes
      C = get!(() -> exact_zeros(W, n, n), graded, channel.onset + k + q)
      add_outer!(C, channel.weight, l, r)
    end
  end
  return graded
end

function graded_coefficient(entries, wd::Symbolics.Num, coefficient)
  result = zero(SQA.CNum)
  for (order, c) in entries
    iszero(c) && continue
    scale = convert(SQA.CNum, inverse_drive_power(wd, order))
    result = result + lift_coefficient(coefficient, c) * scale
  end
  return result
end

function support_matrix(graded, support::Vector{Int}, wd::Symbolics.Num, coefficient)
  m = length(support)
  K = KossakowskiMatrix(undef, m, m)
  for j in 1:m, i in 1:m
    K[i, j] = graded_coefficient(
      ((order, C[support[i], support[j]]) for (order, C) in graded), wd, coefficient
    )
  end
  return K
end

function check_support(C::AbstractMatrix, inside::AbstractVector{Bool})
  for index in CartesianIndices(C)
    μ, ν = Tuple(index)
    iszero(C[index]) ||
      (inside[μ] && inside[ν]) ||
      throw(ArgumentError("a retained Kossakowski component leaves the channel frame"))
  end
  return C
end

function retained_native_kossakowski(
  data::NativeExpansionData, support::Vector{Int}, wd::Symbolics.Num, N::Int, coefficient
)
  inside = falses(length(data.representation.frame))
  inside[support] .= true
  return KossakowskiMatrix[
    support_matrix(
      Dict(
        n => check_support(
          native_kossakowski(data.representation, data.recurrence.E[n + 1]), inside
        ),
      ),
      support,
      wd,
      coefficient,
    ) for n in 0:N
  ]
end

function native_finite_generator(
  data::NativeExpansionData, lift::CoefficientLift, graded, wd::Symbolics.Num, N::Int
)
  representation = data.representation
  terms = SQA.SuperOperator[]
  for order in 0:N
    H = data.recurrence.H[order + 1]
    iszero(H) && continue
    scale = convert(SQA.CNum, inverse_drive_power(wd, order))
    lift_superoperator!(terms, lift, frame_hamiltonian_direction(representation, H), scale)
  end
  n = length(representation.frame)
  for (order, C) in graded
    scale = convert(SQA.CNum, inverse_drive_power(wd, order))
    for ν in 1:n, μ in 1:n
      c = C[μ, ν]
      iszero(c) && continue
      c_scale = lift_coefficient(lift.coefficient, c) * scale
      lift_superoperator!(terms, lift, frame_dissipator_unit(representation, μ, ν), c_scale)
    end
  end
  return isempty(terms) ? zero(SQA.SuperOperator) : SQA.expand_completeness(sum(terms))
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{SQA.SuperOperator},
  gauge::GKSLNormalForm,
  order::Int,
  provenance::R,
) where {R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  if gauge.arithmetic isa CertifiedFloat
    return floquet_expansion_certified_float(generator, gauge, order, provenance)
  end
  coefficients = native_coefficients(generator, gauge.negative, gauge.assumptions)
  data = try
    native_expansion_data(
      coefficients,
      gauge.algorithm,
      generator,
      order - 1,
      NATIVE_GAUGE_DEGREE,
      gauge.catalyst,
    )
  catch error
    error isa NativePositivityError || rethrow()
    throw(
      ArgumentError(
        "order $order of the GKSL normal form could not be closed: $(error.message); " *
        "lower the requested order",
      ),
    )
  end
  return native_floquet_expansion(data, generator, gauge, provenance, coefficients)
end

function native_hamiltonian_series(
  data::NativeExpansionData, lift::CoefficientLift, wd::Symbolics.Num
)
  terms = SQA.QAdd[
    reattach(lift_operator(lift, Hn), wd, n - 1) for (n, Hn) in pairs(data.recurrence.H)
  ]
  return SQA.simplify(sum(terms))
end

function native_floquet_expansion(
  data::NativeExpansionData,
  generator::PeriodicGenerator{SQA.SuperOperator},
  gauge::GKSLNormalForm,
  provenance::R,
  coefficients,
) where {R<:FloquetProvenance}
  order = length(data.recurrence.E)
  N = order - 1
  wd = generator.wd
  lift = CoefficientLift(data.lowering, coefficients)
  effective = SQA.SuperOperator[lift_superoperator(lift, E) for E in data.recurrence.E]
  harmonics = native_micromotion_harmonics(data, gauge.algorithm, N)
  formal_terminal = data.recurrence.formal_terminal
  polynomial_orders = formal_terminal ? (N - 1) : N
  micromotion = [lift_harmonics(lift, harmonics[n], wd) for n in 1:polynomial_orders]
  H = native_hamiltonian_series(data, lift, wd)
  jumps = native_channels(data, lift, wd, N)
  support = native_support(data)
  basis = native_basis(data, support, lift)
  graded = native_finite_kossakowski(data, N)
  finite = native_finite_generator(data, lift, graded, wd, N)
  retained = retained_native_kossakowski(data, support, wd, N, coefficients)
  cert = GKSLCertificate(
    coefficients isa ExactCoefficients ? :exact_rational : :exact_symbolic,
    copy(data.recurrence.methods),
    1:polynomial_orders,
    formal_terminal,
    0.0,
    gauge.catalyst,
    coefficients isa ParameterCoefficients ? copy(coefficients.assumptions) : SQA.CNum[],
  )
  realization = NativeRealization(
    basis,
    retained,
    support_matrix(graded, support, wd, coefficients),
    SQA.liouvillian(H, first.(jumps); rates=last.(jumps)),
    native_positivity_conditions(coefficients, wd),
    native_regularity_conditions(coefficients, data, harmonics[1:polynomial_orders]),
    data,
    H,
    finite,
    formal_terminal,
    cert,
  )
  return FloquetExpansion(
    generator, micromotion, effective, gauge, order, realization, provenance
  )
end

function micromotion(
  expansion::FloquetExpansion{G,P,E,C,R}
) where {G,P<:PeriodicGenerator,E,C<:NativeRealization,R}
  if getfield(expansion, :completion).formal_terminal
    N = expansion.order - 1
    throw(
      ArgumentError(
        "order $N of the GKSL normal form uses a formal terminal static gauge that has " *
        "no polynomial micromotion representation; read lower orders with " *
        "micromotion(expansion, n) for 1 <= n <= $(N - 1)",
      ),
    )
  end
  result = zero(expansion.generator)
  for (order, component) in enumerate(expansion.micromotion_components)
    result = result + reattach(component, order)
  end
  return result
end

function micromotion(
  expansion::FloquetExpansion{G,P,E,C,R}, n::Int
) where {G,P<:PeriodicGenerator,E,C<:NativeRealization,R}
  1 <= n < expansion.order ||
    throw(ArgumentError("order $(n) is outside 1:$(expansion.order - 1)"))
  if getfield(expansion, :completion).formal_terminal && n == expansion.order - 1
    throw(
      ArgumentError(
        "order $n of the GKSL normal form uses a formal terminal static gauge that has " *
        "no polynomial micromotion representation; read lower orders with " *
        "micromotion(expansion, k) for 1 <= k <= $(n - 1)",
      ),
    )
  end
  return SQA.simplify(reattach(expansion.micromotion_components[n], n))
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{SQA.QAdd}, gauge::GKSLNormalForm, order::Int, provenance::R
) where {R<:FloquetProvenance}
  reference = floquet_expansion_impl(
    generator, VanVleck(gauge.algorithm), order, provenance
  )
  return FloquetExpansion(
    generator,
    getfield(reference, :micromotion_components),
    getfield(reference, :effective_components),
    gauge,
    order,
    Uncompleted(),
    provenance,
  )
end
