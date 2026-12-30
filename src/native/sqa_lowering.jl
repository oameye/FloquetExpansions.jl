struct LoweredSite
  kind::Int
  space_index::Int
  name::Symbol
  conjugate_name::Symbol
  levels::Int
  ground::Int
  pauli::Bool
end

struct SQALowering{T,R}
  algebra::OperatorAlgebra{T,R}
  sites::Vector{LoweredSite}
  parameters::Vector{Symbolics.Num}
  parameter_values::Vector{T}
end

function lowered_site_kind(op::SQA.Op)
  (SQA.is_destroy(op) || SQA.is_create(op)) && return BOSON_SITE
  (SQA.is_position(op) || SQA.is_momentum(op)) && return PHASE_SITE
  (SQA.is_transition(op) || SQA.is_pauli(op)) && return LEVEL_SITE
  SQA.is_spin(op) && return SPIN_SITE
  return throw(
    ArgumentError(
      "operator kind $(SQA.optype(op)) is not supported by the native expansion"
    ),
  )
end

function collect_lowered_sites!(
  sites::Dict{Int,LoweredSite}, names::Dict{Tuple{Int,Bool},Symbol}, q::SQA.QAdd
)
  for (term, _) in q, op in term.ops
    SQA.has_index(SQA.operator_index(op)) && throw(
      ArgumentError("the native expansion does not support indexed operators, found $op")
    )
    kind = lowered_site_kind(op)
    levels = if SQA.is_transition(op)
      SQA.n_levels(op)
    elseif SQA.is_pauli(op)
      2
    else
      0
    end
    ground = SQA.is_transition(op) ? SQA.ground_state(op) : 0
    space_index = only(SQA.acts_on(op))
    name = SQA.operator_name(op)
    site = LoweredSite(kind, space_index, name, name, levels, ground, SQA.is_pauli(op))
    previous = get(sites, space_index, site)
    slot = (space_index, SQA.is_momentum(op))
    (previous.kind, previous.levels, previous.pauli, previous.ground) ==
    (kind, levels, site.pauli, ground) && get(names, slot, name) == name || throw(
      ArgumentError(
        "one Hilbert subspace carries operators of different kinds or names; " *
        "the native expansion needs a single operator name per subspace, or one per " *
        "quadrature of a phase space",
      ),
    )
    names[slot] = name
    sites[space_index] = previous
  end
  return sites
end

function named_site(site::LoweredSite, names::Dict{Tuple{Int,Bool},Symbol})
  name = get(names, (site.space_index, false), site.name)
  conjugate_name = get(names, (site.space_index, true), name)
  return LoweredSite(
    site.kind, site.space_index, name, conjugate_name, site.levels, site.ground, site.pauli
  )
end

function SQALowering{T}(generator::PeriodicGenerator{<:SQA.SuperOperator}) where {T}
  return SQALowering{T}(generator, Symbolics.Num[], T[])
end

function SQALowering{T}(
  generator::PeriodicGenerator{<:SQA.SuperOperator},
  parameters::Vector{Symbolics.Num},
  parameter_values::Vector{T},
) where {T}
  R = real(T)
  found = Dict{Int,LoweredSite}()
  names = Dict{Tuple{Int,Bool},Symbol}()
  for (_, L) in generator.components
    isempty(SQA.get_sum_indices(L)) ||
      throw(ArgumentError("the native expansion does not support symbolic index sums"))
    for (left, right, _) in sandwiches(L)
      collect_lowered_sites!(found, names, left)
      collect_lowered_sites!(found, names, right)
    end
  end
  sites = sort!(
    [named_site(site, names) for site in values(found)]; by=site -> site.space_index
  )
  algebra_sites = AlgebraSite{R}[
    if site.kind == LEVEL_SITE
      level_site(fill(one(R), site.levels))
    elseif site.kind == PHASE_SITE
      phase_site(R)
    elseif site.kind == SPIN_SITE
      spin_site(R)
    else
      boson_site(R)
    end for site in sites
  ]
  return SQALowering{T,R}(
    OperatorAlgebra{T}(algebra_sites), sites, parameters, parameter_values
  )
end

function site_position(lowering::SQALowering, op::SQA.Op)
  for (position, site) in pairs(lowering.sites)
    site.space_index == only(SQA.acts_on(op)) && return position
  end
  return throw(ArgumentError("operator acts on an unknown subspace"))
end

function site_monomial(lowering::SQALowering, s::Int, exponents::Int...)
  monomial = identity_monomial(lowering.algebra)
  monomial[site_slots(lowering.algebra, s)] .= exponents
  return monomial
end

function level_unit(lowering::SQALowering{T}, s::Int, i::Int, j::Int) where {T}
  site = lowering.algebra.sites[s]
  pairs = [
    (site_monomial(lowering, s, m[1], m[2]), c) for
    (m, c) in site_identity_reduction(site, i, j, T)
  ]
  return algebra_operator(lowering.algebra, pairs)
end

function lower_spin(lowering::SQALowering{T}, s::Int, axis::Int) where {T}
  algebra = lowering.algebra
  axis == 3 && return algebra_operator(algebra, [(site_monomial(lowering, s, 0, 1, 0), 1)])
  raising = site_monomial(lowering, s, 1, 0, 0)
  lowered = site_monomial(lowering, s, 0, 0, 1)
  half = T(1 // 2)
  axis == 1 && return algebra_operator(algebra, [(raising, half), (lowered, half)])
  return algebra_operator(algebra, [(raising, -im * half), (lowered, im * half)])
end

function lower_operator(lowering::SQALowering{T}, op::SQA.Op) where {T}
  s = site_position(lowering, op)
  algebra = lowering.algebra
  SQA.is_destroy(op) &&
    return algebra_operator(algebra, [(site_monomial(lowering, s, 0, 1), 1)])
  SQA.is_create(op) &&
    return algebra_operator(algebra, [(site_monomial(lowering, s, 1, 0), 1)])
  SQA.is_position(op) &&
    return algebra_operator(algebra, [(site_monomial(lowering, s, 1, 0), 1)])
  SQA.is_momentum(op) &&
    return algebra_operator(algebra, [(site_monomial(lowering, s, 0, 1), 1)])
  SQA.is_transition(op) && return level_unit(lowering, s, SQA.transition_levels(op)...)
  SQA.is_spin(op) && return lower_spin(lowering, s, SQA.operator_axis(op))
  up = level_unit(lowering, s, 1, 2)
  down = level_unit(lowering, s, 2, 1)
  axis = SQA.operator_axis(op)
  axis == 1 && return up + down
  axis == 2 && return -im * up + im * down
  return level_unit(lowering, s, 1, 1) - level_unit(lowering, s, 2, 2)
end

exact_real(::Type{R}, x::Integer) where {R} = R(x)
exact_real(::Type{R}, x::Rational) where {R} = R(x)
function exact_real(::Type{R}, x::AbstractFloat) where {R}
  return throw(
    ArgumentError(
      "the native expansion needs exact Integer or Rational coefficients, found the floating-point value $x",
    ),
  )
end
function exact_scalar(::Type{T}, x::Complex) where {T}
  return T(exact_real(real(T), real(x)), exact_real(real(T), imag(x)))
end

function native_coefficient_terms(c::SQA.CNum)
  SQA.has_coefficient_terms(c) || throw(
    ArgumentError("the native expansion supports polynomial coefficients only, got $c")
  )
  return SQA.coefficient_terms(c)
end

function lower_coefficient(lowering::SQALowering{T}, c::SQA.CNum) where {T}
  value = zero(T)
  for term in native_coefficient_terms(c)
    contribution = exact_scalar(T, term.scalar)
    for (symbol, exponent) in term.powers
      contribution *= parameter_value(lowering, symbol)^Int(exponent)
    end
    value += contribution
  end
  return value
end

function parameter_value(lowering::SQALowering, symbol::Symbolics.Num)
  for (parameter, value) in zip(lowering.parameters, lowering.parameter_values)
    isequal(parameter, symbol) && return value
  end
  return throw(ArgumentError("$symbol is not a parameter of the native lowering"))
end

function lower_qadd(lowering::SQALowering{T,R}, q::SQA.QAdd) where {T,R}
  result = AlgebraOperator{T,R}(lowering.algebra, Dict{Monomial,T}())
  for (term, c) in q
    result = result + lower_coefficient(lowering, c) * lower_term(lowering, term)
  end
  return result
end

function lower_term(lowering::SQALowering{T,R}, term::SQA.QTerm) where {T,R}
  product = algebra_identity(lowering.algebra)
  for op in term.ops
    product = product * lower_operator(lowering, op)
  end
  return product
end

function lower_liouvillian(lowering::SQALowering{T,R}, L::SQA.SuperOperator) where {T,R}
  result = AlgebraSuperoperator{T,R}(lowering.algebra, Dict{Tuple{Monomial,Monomial},T}())
  for (left, right, c) in sandwiches(L)
    X = lower_qadd(lowering, left)
    Y = lower_qadd(lowering, right)
    result = result + lower_coefficient(lowering, c) * sandwich(X, Y)
  end
  return result
end

function lower_generator(
  lowering::SQALowering{T,R}, generator::PeriodicGenerator{<:SQA.SuperOperator}
) where {T,R}
  return Dict{Int,AlgebraSuperoperator{T,R}}(
    k => lower_liouvillian(lowering, L) for (k, L) in generator.components
  )
end

function spin_site_operator(site::LoweredSite, a::Int, b::Int, c::Int)
  space = SQA.SpinSpace(site.name)
  x, y, z = (
    qadd(SQA.set_acts_on(SQA.Spin(space, site.name, axis), site.space_index)) for
    axis in 1:3
  )
  return (x + im * y)^a * z^b * (x - im * y)^c
end

function site_operator(lowering::SQALowering, s::Int, p::Int, q::Int, r::Int...)
  site = lowering.sites[s]
  name = site.name
  index = site.space_index
  if site.kind == BOSON_SITE
    a = SQA.set_acts_on(SQA.Destroy(SQA.FockSpace(name), name), index)
    return qadd(adjoint(a))^p * qadd(a)^q
  elseif site.kind == PHASE_SITE
    phase = SQA.PhaseSpace(name)
    x = SQA.set_acts_on(SQA.Position(phase, name), index)
    k = SQA.set_acts_on(SQA.Momentum(phase, site.conjugate_name), index)
    return qadd(x)^p * qadd(k)^q
  elseif site.kind == SPIN_SITE
    return spin_site_operator(site, p, q, r[1])
  end
  (p, q) == (0, 0) && return one(SQA.QAdd)
  if site.pauli
    space = SQA.PauliSpace(name)
    x, y, z = (qadd(SQA.set_acts_on(SQA.Pauli(space, name, axis), index)) for axis in 1:3)
    (p, q) == (1, 1) && return (1 + z) / 2
    (p, q) == (1, 2) && return (x + im * y) / 2
    (p, q) == (2, 1) && return (x - im * y) / 2
    return (1 - z) / 2
  end
  levels = SQA.NLevelSpace(name, site.levels, site.ground)
  return qadd(SQA.set_acts_on(SQA.Transition(levels, name, p, q), index))
end

function lift_operator(lowering::SQALowering, X::AlgebraOperator)
  return lift_operator(lowering, X, ExactCoefficients())
end

function lift_operator(lowering::SQALowering, X::AlgebraOperator, coefficients)
  terms = BuiltinQAdd[
    lift_coefficient(coefficients, c) * prod(
      site_operator(lowering, s, monomial[site_slots(lowering.algebra, s)]...) for
      s in eachindex(lowering.sites);
      init=one(BuiltinQAdd),
    ) for (monomial, c) in X.terms
  ]
  return SQA.simplify(sum(terms; init=zero(BuiltinQAdd)))
end
