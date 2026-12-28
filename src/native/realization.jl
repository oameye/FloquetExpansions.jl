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

function widen_superoperator(
  alg::OperatorAlgebra{T2,R2}, S::AlgebraSuperoperator
) where {T2,R2}
  terms = Dict{Tuple{Monomial,Monomial},T2}(k => T2(v) for (k, v) in S.terms)
  return AlgebraSuperoperator{T2,R2}(alg, terms)
end

function widen_superoperator_bigint(
  S::AlgebraSuperoperator{Complex{Rational{Int128}},Rational{Int128}}
)
  T2 = Complex{Rational{BigInt}}
  R2 = Rational{BigInt}
  sites2 = AlgebraSite{R2}[
    AlgebraSite{R2}(s.kind, s.levels, R2[R2(h) for h in s.hilbert]) for s in S.algebra.sites
  ]
  return widen_superoperator(OperatorAlgebra{T2}(sites2), S)
end

function native_micromotion_harmonics(data::NativeExpansionData, ::BlochFeshbach, N::Int)
  L0 = data.recurrence.E[1]
  try
    generator = kick_log(data.recurrence.kick, one(L0), N)
    return [generator[n + 1] for n in 1:N]
  catch error
    (
      error isa Union{OverflowError,InexactError} &&
      L0 isa AlgebraSuperoperator{Complex{Rational{Int128}},Rational{Int128}}
    ) || rethrow()
    L0_big = widen_superoperator_bigint(L0)
    alg_big = L0_big.algebra
    kick_big = [
      Harmonics{typeof(L0_big)}(k => widen_superoperator(alg_big, X) for (k, X) in h) for
      h in data.recurrence.kick
    ]
    generator = kick_log(kick_big, one(L0_big), N)
    return [generator[n + 1] for n in 1:N]
  end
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
  return SQA.simplify(sum(terms; init=zero(SQA.QAdd)))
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
  operators = SQA.QAdd[lift_monomial!(lift, data.representation.frame[k]) for k in support]
  return SQA.JumpBasis(operators)
end

function retained_amplitudes(channel::GradedChannel{T}, N::Int) where {T}
  return Tuple{Int,Vector{T}}[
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
      add_outer!(C, W(channel.weight), l, r)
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

const GKSLAlgorithm = Union{HoriDeprit{<:GKSLNormalForm},BlochFeshbach{<:GKSLNormalForm}}

with_van_vleck(::HoriDeprit) = HoriDeprit(VanVleck())
with_van_vleck(::BlochFeshbach) = BlochFeshbach(VanVleck())

function floquet_expansion_native(
  coefficients,
  generator::PeriodicGenerator{SQA.SuperOperator},
  algorithm::GKSLAlgorithm,
  order::Int,
  provenance::R,
) where {R<:FloquetProvenance}
  data = try
    native_expansion_data(coefficients, algorithm, generator, order - 1, NATIVE_GAUGE_DEGREE)
  catch error
    error isa NativePositivityError || rethrow()
    failed = error.failed_order > 0 ? error.failed_order + 1 : order
    throw(
      ArgumentError(
        "order $failed of the GKSL normal form admits no positive static gauge " *
        "with the available gauge engines; lower the requested order",
      ),
    )
  end
  return native_floquet_expansion(data, generator, algorithm, provenance, coefficients)
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{SQA.SuperOperator},
  algorithm::GKSLAlgorithm,
  order::Int,
  provenance::R,
) where {R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  gauge = algorithm.gauge
  coefficients = native_coefficients(generator, gauge.negative, gauge.assumptions)
  return floquet_expansion_native(coefficients, generator, algorithm, order, provenance)
end

function native_hamiltonian_series(
  data::NativeExpansionData, lift::CoefficientLift, wd::Symbolics.Num
)
  terms = SQA.QAdd[
    reattach(lift_operator(lift, Hn), wd, n - 1) for (n, Hn) in pairs(data.recurrence.H)
  ]
  return SQA.simplify(sum(terms; init=zero(SQA.QAdd)))
end

function native_floquet_expansion(
  data::NativeExpansionData,
  generator::PeriodicGenerator{SQA.SuperOperator},
  algorithm::GKSLAlgorithm,
  provenance::R,
  coefficients,
) where {R<:FloquetProvenance}
  order = length(data.recurrence.E)
  N = order - 1
  wd = generator.wd
  lift = CoefficientLift(data.lowering, coefficients)
  effective = SQA.SuperOperator[lift_superoperator(lift, E) for E in data.recurrence.E]
  harmonics = native_micromotion_harmonics(data, algorithm, N)
  micromotion = PeriodicGenerator{SQA.SuperOperator}[
    lift_harmonics(lift, X, wd) for X in harmonics
  ]
  H = native_hamiltonian_series(data, lift, wd)
  jumps = native_channels(data, lift, wd, N)
  support = native_support(data)
  basis = native_basis(data, support, lift)
  graded = native_finite_kossakowski(data, N)
  finite = native_finite_generator(data, lift, graded, wd, N)
  retained = retained_native_kossakowski(data, support, wd, N, coefficients)
  realization = NativeRealization(
    basis,
    retained,
    support_matrix(graded, support, wd, coefficients),
    SQA.liouvillian(H, first.(jumps); rates=last.(jumps)),
    native_positivity_conditions(coefficients, wd),
    native_regularity_conditions(coefficients, data, harmonics),
    data,
    H,
    finite,
  )
  return FloquetExpansion(
    generator, micromotion, effective, algorithm, order, realization, provenance
  )
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{SQA.QAdd},
  algorithm::GKSLAlgorithm,
  order::Int,
  provenance::R,
) where {R<:FloquetProvenance}
  reference = floquet_expansion_impl(
    generator, with_van_vleck(algorithm), order, provenance
  )
  return FloquetExpansion(
    generator,
    getfield(reference, :micromotion_components),
    getfield(reference, :effective_components),
    algorithm,
    order,
    Uncompleted(),
    provenance,
  )
end
