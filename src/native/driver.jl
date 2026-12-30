struct NativeExpansionData{T,R,X,O}
  lowering::SQALowering{T,R}
  representation::AlgebraicLiouvilleRepresentation{T,R}
  recurrence::NativeRecurrence{X,O,T}
end

function native_leading_channels(
  representation::AlgebraicLiouvilleRepresentation{T,R}, L0
) where {T,R}
  C0 = native_kossakowski(representation, L0)
  status, columns, weights, _ = exact_ldl_or_witness(C0, R)
  status === :psd || throw(
    ArgumentError(
      "the averaged generator is not of GKSL form; its Kossakowski matrix is not " *
      "positive semidefinite",
    ),
  )
  return columns, T[T(w) for w in weights]
end

function native_expansion_data(
  ::Type{T},
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{<:SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
) where {T}
  return native_expansion_data(
    SQALowering{T}(generator), algorithm, generator, N, gauge_degree
  )
end

function native_expansion_data(
  lowering::SQALowering,
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{<:SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
)
  L = lower_generator(lowering, generator)
  haskey(L, 0) || (L[0] = lower_liouvillian(lowering, zero(BuiltinSuperOperator)))
  representation = AlgebraicLiouvilleRepresentation(lowering.algebra, gauge_degree)
  for (_, X) in L
    ensure_superoperator!(representation, X)
  end
  leading, weights = native_leading_channels(representation, L[0])
  recurrence = native_recurrence(algorithm, representation, L, leading, weights, N)
  return NativeExpansionData(lowering, representation, recurrence)
end

function native_expansion_data(
  algorithm::Union{BlochFeshbach,HoriDeprit},
  generator::PeriodicGenerator{<:SQA.SuperOperator},
  N::Int,
  gauge_degree::Int,
)
  try
    return native_expansion_data(
      Complex{Rational{Int128}}, algorithm, generator, N, gauge_degree
    )
  catch error
    error isa Union{OverflowError,InexactError} || rethrow()
    return native_expansion_data(
      Complex{Rational{BigInt}}, algorithm, generator, N, gauge_degree
    )
  end
end

struct ExactCoefficients end

lift_coefficient(::ExactCoefficients, c::Complex{<:Rational}) = convert(SQA.CNum, c)

struct CoefficientLift{L<:SQALowering,F}
  lowering::L
  coefficient::F
  monomials::Dict{Monomial,BuiltinQAdd}
end

function CoefficientLift(lowering::SQALowering, coefficient)
  return CoefficientLift(lowering, coefficient, Dict{Monomial,BuiltinQAdd}())
end

function lift_monomial!(lift::CoefficientLift, X::Monomial)
  return get!(lift.monomials, X) do
    return lift_operator(lift, algebra_operator(lift.lowering.algebra, [(X, 1)]))
  end
end

function lift_operator(lift::CoefficientLift, X::AlgebraOperator)
  return lift_operator(lift.lowering, X, lift.coefficient)
end

function lift_superoperator!(
  target::Vector{BuiltinSuperOperator},
  lift::CoefficientLift,
  S::AlgebraSuperoperator,
  scale::SQA.CNum,
)
  for ((X, Y), c) in S.terms
    coeff = lift_coefficient(lift.coefficient, c) * scale
    iszero(coeff) && continue
    left = lift_monomial!(lift, X)
    right = lift_monomial!(lift, Y)
    push!(target, coeff * SQA.sprepost(left, right))
  end
  return target
end

function lift_scaled_sum(lift::CoefficientLift, pieces)
  return sum(
    BuiltinQAdd[
      (lift_coefficient(lift.coefficient, c) * scale) * lift_monomial!(lift, monomial) for
      (X, scale) in pieces for (monomial, c) in X.terms
    ];
    init=zero(BuiltinQAdd),
  )
end

function lift_superoperator(lift::CoefficientLift, S::AlgebraSuperoperator)
  terms = lift_superoperator!(BuiltinSuperOperator[], lift, S, one(SQA.CNum))
  return isempty(terms) ? zero(BuiltinSuperOperator) : SQA.expand_completeness(sum(terms))
end
