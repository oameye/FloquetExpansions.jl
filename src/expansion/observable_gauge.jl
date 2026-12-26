const ObservableAlgorithm = Union{
  HoriDeprit{ObservableGauge},BlochFeshbach{ObservableGauge}
}

with_van_vleck_series(::HoriDeprit) = HoriDeprit(VanVleck())
with_van_vleck_series(::BlochFeshbach) = BlochFeshbach(VanVleck())

const ExactScalar = Union{Integer,Rational,Complex{<:Integer},Complex{<:Rational}}

exact_div(a::ExactScalar, b::ExactScalar) = a // b
exact_div(a, b) = a / b

function cnum_iszero(c::SQA.CNum)
  return iszero(SQA.simplify(c * one(SQA.QAdd)))
end

function dual_apply(L::SQA.SuperOperator, X::SQA.QAdd)
  total = zero(SQA.QAdd)
  for (left, right, c) in sandwiches(L)
    total = total + c * (right * X * left)
  end
  return SQA.simplify(total)
end

function dual_periodic_apply(
  K::PeriodicGenerator{SQA.SuperOperator}, X::PeriodicGenerator{SQA.QAdd}
)
  components = Dict{Int,SQA.QAdd}()
  for (h1, L1) in K.components, (h2, X2) in X.components
    applied = dual_apply(L1, X2)
    iszero(applied) && continue
    h = h1 + h2
    components[h] = haskey(components, h) ? components[h] + applied : applied
  end
  return periodic_generator(components, K.wd)
end

function dressed_observable_average(
  K::Vector{PeriodicGenerator{SQA.QAdd}}, O::SQA.QAdd, wd::Symbolics.Num, N::Int
)
  Obar = SQA.QAdd[zero(SQA.QAdd) for _ in 1:N]
  Obar[1] = O
  N == 1 && return Obar
  prev = Vector{PeriodicGenerator{SQA.QAdd}}(undef, N)
  prev[1] = periodic_generator(Dict(0 => O), wd)
  zero_p = periodic_generator(Dict{Int,SQA.QAdd}(), wd)
  for n in 2:N
    prev[n] = zero_p
  end
  for p in 1:(N - 1)
    next = Vector{PeriodicGenerator{SQA.QAdd}}(undef, N)
    for n in 1:p
      next[n] = zero_p
    end
    weight = im^p * (1 // factorial(p))
    for n in (p + 1):N
      acc = zero_p
      for k in 1:(n - p)
        acc = acc + SQA.commutator(K[k], prev[n - k])
      end
      acc = SQA.simplify(acc)
      next[n] = acc
      Obar[n] = Obar[n] + weight * time_average(acc)
    end
    prev = next
  end
  for n in 1:N
    Obar[n] = SQA.simplify(Obar[n])
  end
  return Obar
end

function dressed_observable_average(
  K::Vector{PeriodicGenerator{SQA.SuperOperator}}, O::SQA.QAdd, wd::Symbolics.Num, N::Int
)
  Obar = SQA.QAdd[zero(SQA.QAdd) for _ in 1:N]
  Obar[1] = O
  N == 1 && return Obar
  prev = Vector{PeriodicGenerator{SQA.QAdd}}(undef, N)
  prev[1] = periodic_generator(Dict(0 => O), wd)
  zero_p = periodic_generator(Dict{Int,SQA.QAdd}(), wd)
  for n in 2:N
    prev[n] = zero_p
  end
  for p in 1:(N - 1)
    next = Vector{PeriodicGenerator{SQA.QAdd}}(undef, N)
    for n in 1:p
      next[n] = zero_p
    end
    weight = 1 // factorial(p)
    for n in (p + 1):N
      acc = zero_p
      for k in 1:(n - p)
        acc = acc + dual_periodic_apply(K[k], prev[n - k])
      end
      acc = SQA.simplify(acc)
      next[n] = acc
      Obar[n] = Obar[n] + weight * time_average(acc)
    end
    prev = next
  end
  for n in 1:N
    Obar[n] = SQA.simplify(Obar[n])
  end
  return Obar
end

function closed_static_residual(S::Vector{SQA.QAdd}, Obar::Vector{SQA.QAdd}, n::Int)
  residual = Obar[n + 1]
  n == 1 && return residual
  prev = Vector{SQA.QAdd}(undef, n + 1)
  for j in 1:(n + 1)
    prev[j] = Obar[j]
  end
  for p in 1:n
    next = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(n + 1)]
    for m in p:n
      acc = zero(SQA.QAdd)
      for k in 1:min(m - p + 1, n - 1)
        iszero(S[k]) && continue
        iszero(prev[m - k + 1]) && continue
        acc = acc + SQA.commutator(S[k], prev[m - k + 1])
      end
      next[m + 1] = SQA.simplify(acc)
    end
    if !iszero(next[n + 1])
      residual = residual + (im^p * (1 // factorial(p))) * next[n + 1]
    end
    prev = next
  end
  return SQA.simplify(residual)
end

function open_static_residual(S::Vector{SQA.SuperOperator}, Obar::Vector{SQA.QAdd}, n::Int)
  residual = Obar[n + 1]
  n == 1 && return residual
  prev = Vector{SQA.QAdd}(undef, n + 1)
  for j in 1:(n + 1)
    prev[j] = Obar[j]
  end
  for p in 1:n
    next = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(n + 1)]
    for m in p:n
      acc = zero(SQA.QAdd)
      for k in 1:min(m - p + 1, n - 1)
        iszero(S[k]) && continue
        iszero(prev[m - k + 1]) && continue
        acc = acc + dual_apply(S[k], prev[m - k + 1])
      end
      next[m + 1] = SQA.simplify(acc)
    end
    if !iszero(next[n + 1])
      residual = residual + (1 // factorial(p)) * next[n + 1]
    end
    prev = next
  end
  return SQA.simplify(residual)
end

function series_ad_transform(S::Vector{T}, X::Vector{T}, phase, N::Int) where {T}
  all(iszero, S) && return copy(X)
  Y = T[X[n] for n in 1:N]
  prev = T[X[n] for n in 1:N]
  for p in 1:(N - 1)
    next = T[zero(X[1]) for _ in 1:N]
    weight = phase^p * (1 // factorial(p))
    for n in p:(N - 1)
      acc = zero(X[1])
      for k in 1:(n - p + 1)
        iszero(S[k]) && continue
        iszero(prev[n - k + 1]) && continue
        acc = acc + SQA.commutator(S[k], prev[n - k + 1])
      end
      acc = SQA.simplify(acc)
      next[n + 1] = acc
      iszero(acc) || (Y[n + 1] = Y[n + 1] + weight * acc)
    end
    prev = next
  end
  for n in 1:N
    Y[n] = SQA.simplify(Y[n])
  end
  return Y
end

function periodic_delta_exp(A::Vector{P}, zero_p::P, M::Int) where {P<:PeriodicGenerator}
  delta = P[zero_p for _ in 1:M]
  power = P[A[k] for k in 1:M]
  for k in 1:M
    delta[k] = power[k]
  end
  for p in 2:M
    next = P[zero_p for _ in 1:M]
    weight = 1 // factorial(p)
    for m in p:M
      acc = zero_p
      for k in 1:(m - p + 1)
        acc = acc + periodic_product(A[k], power[m - k])
      end
      acc = SQA.simplify(acc)
      next[m] = acc
      delta[m] = delta[m] + weight * acc
    end
    power = next
  end
  for k in 1:M
    delta[k] = SQA.simplify(delta[k])
  end
  return delta
end

function static_delta_exp(B::Vector{T}, zero_t::T, M::Int) where {T}
  delta = T[zero_t for _ in 1:M]
  power = T[B[k] for k in 1:M]
  for k in 1:M
    delta[k] = power[k]
  end
  for p in 2:M
    next = T[zero_t for _ in 1:M]
    weight = 1 // factorial(p)
    for m in p:M
      acc = zero_t
      for k in 1:(m - p + 1)
        iszero(B[k]) && continue
        iszero(power[m - k]) && continue
        acc = acc + component_product(B[k], power[m - k])
      end
      acc = SQA.simplify(acc)
      next[m] = acc
      delta[m] = delta[m] + weight * acc
    end
    power = next
  end
  for k in 1:M
    delta[k] = SQA.simplify(delta[k])
  end
  return delta
end

function periodic_static_delta_mul(
  dP::Vector{PeriodicGenerator{T}}, dW::Vector{T}, wd::Symbolics.Num, M::Int
) where {T}
  out = Vector{PeriodicGenerator{T}}(undef, M)
  for m in 1:M
    acc = dP[m]
    if !iszero(dW[m])
      acc = acc + periodic_generator(Dict(0 => dW[m]), wd)
    end
    for j in 1:(m - 1)
      iszero(dW[m - j]) && continue
      acc = acc + periodic_product(dP[j], periodic_generator(Dict(0 => dW[m - j]), wd))
    end
    out[m] = SQA.simplify(acc)
  end
  return out
end

function periodic_delta_log(dP::Vector{P}, zero_p::P, M::Int) where {P<:PeriodicGenerator}
  out = P[dP[k] for k in 1:M]
  power = P[dP[k] for k in 1:M]
  for p in 2:M
    next = P[zero_p for _ in 1:M]
    weight = (-1)^(p - 1) // p
    for m in p:M
      acc = zero_p
      for k in 1:(m - p + 1)
        acc = acc + periodic_product(dP[k], power[m - k])
      end
      acc = SQA.simplify(acc)
      next[m] = acc
      out[m] = out[m] + weight * acc
    end
    power = next
  end
  for k in 1:M
    out[k] = SQA.simplify(out[k])
  end
  return out
end

function transform_micromotion(
  K_vv::Vector{PeriodicGenerator{T}}, S::Vector{T}, phase, wd::Symbolics.Num
) where {T}
  P = PeriodicGenerator{T}
  M = length(K_vv)
  (M == 0 || all(iszero, S)) && return copy(K_vv)
  zero_t = zero(S[1])
  zero_p = periodic_generator(Dict{Int,T}(), wd)
  A = P[SQA.simplify(phase * K_vv[k]) for k in 1:M]
  B = T[SQA.simplify(phase * S[k]) for k in 1:M]
  dP_vv = periodic_delta_exp(A, zero_p, M)
  dW = static_delta_exp(B, zero_t, M)
  dP = periodic_static_delta_mul(dP_vv, dW, wd, M)
  L = periodic_delta_log(dP, zero_p, M)
  inv_phase = inv(phase)
  return P[SQA.simplify(inv_phase * L[k]) for k in 1:M]
end

abstract type AbstractObservableSolver end

struct PhaseQuadratureSolver <: AbstractObservableSolver
  space_index::Int
  is_position::Bool
  coeff::SQA.CNum
  conj_op::SQA.QAdd
end

struct InvolutoryObservableSolver <: AbstractObservableSolver
  centered::SQA.QAdd
  scale::SQA.CNum
end

const GRADING_BOSON = 1
const GRADING_LEVEL = 2
const GRADING_PAULI = 3
const GRADING_SPIN = 4

struct SiteGrading
  kind::Int
  space_index::Int
  name::Symbol
  weight::SQA.CNum
  axis::Int
  levels::Int
  ground::Int
  eigenvalues::Vector{SQA.CNum}
end

struct SemisimpleGradingSolver <: AbstractObservableSolver
  sites::Dict{Int,SiteGrading}
end

function find_conjugate_name(
  generator::PeriodicGenerator{SQA.QAdd}, space_index::Int, want_momentum::Bool
)
  for (_, comp) in generator.components, (term, _) in comp, op in term.ops
    only(SQA.acts_on(op)) == space_index || continue
    if want_momentum && SQA.is_momentum(op)
      return SQA.operator_name(op)
    elseif !want_momentum && SQA.is_position(op)
      return SQA.operator_name(op)
    end
  end
  return want_momentum ? :p : :x
end

function find_conjugate_name(
  generator::PeriodicGenerator{SQA.SuperOperator}, space_index::Int, want_momentum::Bool
)
  for (_, comp) in generator.components, (left, right, _) in sandwiches(comp)
    for q in (left, right), (term, _) in q, op in term.ops
      only(SQA.acts_on(op)) == space_index || continue
      if want_momentum && SQA.is_momentum(op)
        return SQA.operator_name(op)
      elseif !want_momentum && SQA.is_position(op)
        return SQA.operator_name(op)
      end
    end
  end
  return want_momentum ? :p : :x
end

function term_qadd(term::SQA.QTerm)
  result = one(SQA.QAdd)
  for op in term.ops
    result = result * qadd(op)
  end
  return result
end

function strip_scalar_part(O::SQA.QAdd)
  scalar = zero(SQA.CNum)
  nonscalar = zero(SQA.QAdd)
  for (term, c) in O
    if isempty(term.ops)
      scalar = scalar + c
    else
      nonscalar = nonscalar + c * term_qadd(term)
    end
  end
  return scalar, SQA.simplify(nonscalar)
end

function try_phase_quadrature_solver(O::SQA.QAdd, generator::PeriodicGenerator)
  _, nonscalar = strip_scalar_part(O)
  length(nonscalar) == 1 || return nothing
  term, c = first(nonscalar)
  length(term.ops) == 1 || return nothing
  op = only(term.ops)
  (SQA.is_position(op) || SQA.is_momentum(op)) || return nothing
  space_index = only(SQA.acts_on(op))
  is_pos = SQA.is_position(op)
  conj_name = find_conjugate_name(generator, space_index, is_pos)
  space = SQA.PhaseSpace(SQA.operator_name(op))
  conj_raw = is_pos ? SQA.Momentum(space, conj_name) : SQA.Position(space, conj_name)
  conj_op = qadd(SQA.set_acts_on(conj_raw, space_index))
  return PhaseQuadratureSolver(space_index, is_pos, c, conj_op)
end

function try_semisimple_grading_solver(O::SQA.QAdd)
  scalar, nonscalar = strip_scalar_part(O)
  sites = Dict{Int,SiteGrading}()
  level_entries = Dict{Int,Tuple{Symbol,Int,Int,Dict{Int,SQA.CNum}}}()
  for (term, c) in nonscalar
    ops = term.ops
    if length(ops) == 2 && SQA.is_create(ops[1]) && SQA.is_destroy(ops[2])
      s1, s2 = only(SQA.acts_on(ops[1])), only(SQA.acts_on(ops[2]))
      s1 == s2 || return nothing
      haskey(sites, s1) && return nothing
      sites[s1] = SiteGrading(
        GRADING_BOSON, s1, SQA.operator_name(ops[1]), c, 0, 0, 0, SQA.CNum[]
      )
    elseif length(ops) == 1
      op = ops[1]
      s = only(SQA.acts_on(op))
      if SQA.is_pauli(op)
        haskey(sites, s) && return nothing
        sites[s] = SiteGrading(
          GRADING_PAULI,
          s,
          SQA.operator_name(op),
          c,
          SQA.operator_axis(op),
          2,
          0,
          SQA.CNum[],
        )
      elseif SQA.is_spin(op)
        haskey(sites, s) && return nothing
        sites[s] = SiteGrading(
          GRADING_SPIN, s, SQA.operator_name(op), c, SQA.operator_axis(op), 0, 0, SQA.CNum[]
        )
      elseif SQA.is_transition(op)
        i, j = SQA.transition_levels(op)
        i == j || return nothing
        haskey(sites, s) && return nothing
        entry = get!(level_entries, s) do
          return (
            SQA.operator_name(op),
            SQA.n_levels(op),
            SQA.ground_state(op),
            Dict{Int,SQA.CNum}(),
          )
        end
        entry[4][i] = get(entry[4], i, zero(SQA.CNum)) + c
      else
        return nothing
      end
    else
      return nothing
    end
  end
  for (s, (name, nlev, ground, diag_map)) in level_entries
    evals = SQA.CNum[get(diag_map, k, zero(SQA.CNum)) for k in 1:nlev]
    if length(level_entries) == 1 && isempty(sites)
      for k in 1:nlev
        evals[k] = evals[k] + scalar
      end
    end
    sites[s] = SiteGrading(GRADING_LEVEL, s, name, one(SQA.CNum), 0, nlev, ground, evals)
  end
  isempty(sites) && return nothing
  return SemisimpleGradingSolver(sites)
end

function try_involutory_solver(O::SQA.QAdd)
  _, centered = strip_scalar_part(O)
  sq = SQA.simplify(centered * centered)
  length(sq) == 1 || return nothing
  term, alpha = first(sq)
  isempty(term.ops) || return nothing
  cnum_iszero(alpha) && return nothing
  return InvolutoryObservableSolver(centered, alpha)
end

function classify_observable(O::SQA.QAdd, generator::PeriodicGenerator)
  solver = try_phase_quadrature_solver(O, generator)
  isnothing(solver) || return solver
  solver = try_semisimple_grading_solver(O)
  isnothing(solver) || return solver
  solver = try_involutory_solver(O)
  isnothing(solver) || return solver
  return throw(
    ArgumentError(
      "ObservableGauge does not support observable $O; supported observables are " *
      "PhaseSpace quadratures, involutory operators, and linear combinations of " *
      "bosonic number operators, SpinSpace/PauliSpace axis operators, and diagonal " *
      "NLevelSpace operators",
    ),
  )
end

function solve_closed_static(solver::PhaseQuadratureSolver, R::SQA.QAdd)
  iszero(R) && return zero(SQA.QAdd)
  S_raw = zero(SQA.QAdd)
  for (term, c) in R
    other_ops = SQA.Op[]
    x_ops = SQA.Op[]
    p_ops = SQA.Op[]
    for op in term.ops
      if only(SQA.acts_on(op)) == solver.space_index
        if SQA.is_position(op)
          push!(x_ops, op)
        elseif SQA.is_momentum(op)
          push!(p_ops, op)
        else
          push!(other_ops, op)
        end
      else
        push!(other_ops, op)
      end
    end
    prod_other = one(SQA.QAdd)
    for op in other_ops
      prod_other = prod_other * qadd(op)
    end
    prod_x = one(SQA.QAdd)
    for op in x_ops
      prod_x = prod_x * qadd(op)
    end
    prod_p = one(SQA.QAdd)
    for op in p_ops
      prod_p = prod_p * qadd(op)
    end
    if solver.is_position
      deg = length(p_ops) + 1
      coeff = exact_div(-c, solver.coeff * deg)
      S_raw = S_raw + coeff * prod_other * prod_x * (prod_p * solver.conj_op)
    else
      deg = length(x_ops) + 1
      coeff = exact_div(c, solver.coeff * deg)
      S_raw = S_raw + coeff * prod_other * (prod_x * solver.conj_op) * prod_p
    end
  end
  return SQA.simplify((1 // 2) * (S_raw + adjoint(S_raw)))
end

function solve_closed_static(solver::InvolutoryObservableSolver, R::SQA.QAdd)
  iszero(R) && return zero(SQA.QAdd)
  return SQA.simplify(exact_div(-im, 4 * solver.scale) * SQA.commutator(solver.centered, R))
end

function cyclic_axes(axis::Int)
  axis == 3 && return (1, 2)
  axis == 1 && return (2, 3)
  return (3, 1)
end

function ladder_pair(grading::SiteGrading)
  a1, a2 = cyclic_axes(grading.axis)
  if grading.kind == GRADING_PAULI
    space = SQA.PauliSpace(grading.name)
    op1 = qadd(SQA.set_acts_on(SQA.Pauli(space, grading.name, a1), grading.space_index))
    op2 = qadd(SQA.set_acts_on(SQA.Pauli(space, grading.name, a2), grading.space_index))
    return (1 // 2) * (op1 + im * op2), (1 // 2) * (op1 - im * op2)
  end
  space = SQA.SpinSpace(grading.name)
  op1 = qadd(SQA.set_acts_on(SQA.Spin(space, grading.name, a1), grading.space_index))
  op2 = qadd(SQA.set_acts_on(SQA.Spin(space, grading.name, a2), grading.space_index))
  return (1 // 2) * (op1 + im * op2), (1 // 2) * (op1 - im * op2)
end

function op_eigen_branches(op::SQA.Op, sites::Dict{Int,SiteGrading})
  s = only(SQA.acts_on(op))
  grading = get(sites, s, nothing)
  if isnothing(grading)
    return Tuple{SQA.QAdd,SQA.CNum}[(qadd(op), zero(SQA.CNum))]
  end
  if grading.kind == GRADING_BOSON
    eig = SQA.is_create(op) ? grading.weight : -grading.weight
    return Tuple{SQA.QAdd,SQA.CNum}[(qadd(op), eig)]
  elseif grading.kind == GRADING_LEVEL
    i, j = SQA.transition_levels(op)
    eig = grading.eigenvalues[i] - grading.eigenvalues[j]
    return Tuple{SQA.QAdd,SQA.CNum}[(qadd(op), eig)]
  end
  op_axis = SQA.operator_axis(op)
  if op_axis == grading.axis
    return Tuple{SQA.QAdd,SQA.CNum}[(qadd(op), zero(SQA.CNum))]
  end
  a1, _ = cyclic_axes(grading.axis)
  plus_op, minus_op = ladder_pair(grading)
  step = grading.kind == GRADING_PAULI ? 2 * grading.weight : grading.weight
  if op_axis == a1
    return Tuple{SQA.QAdd,SQA.CNum}[(plus_op, step), (minus_op, -step)]
  end
  return Tuple{SQA.QAdd,SQA.CNum}[(-im * plus_op, step), (im * minus_op, -step)]
end

function solve_closed_static(solver::SemisimpleGradingSolver, R::SQA.QAdd)
  iszero(R) && return zero(SQA.QAdd)
  result = zero(SQA.QAdd)
  for (term, c) in R
    branches = Tuple{SQA.QAdd,SQA.CNum}[(one(SQA.QAdd), zero(SQA.CNum))]
    for op in term.ops
      op_branches = op_eigen_branches(op, solver.sites)
      next_branches = Tuple{SQA.QAdd,SQA.CNum}[]
      for (acc_op, acc_eig) in branches, (f_op, f_eig) in op_branches
        push!(next_branches, (acc_op * f_op, acc_eig + f_eig))
      end
      branches = next_branches
    end
    for (op_part, eig) in branches
      cnum_iszero(eig) && continue
      result = result + exact_div(-im * c, eig) * op_part
    end
  end
  return SQA.simplify(result)
end

function solve_open_residual(::PhaseQuadratureSolver, Δ::SQA.QAdd)
  iszero(Δ) && return zero(SQA.SuperOperator)
  return throw(
    ArgumentError("PhaseSpace quadrature residual did not vanish under unitary alignment")
  )
end

function solve_open_residual(::InvolutoryObservableSolver, Δ::SQA.QAdd)
  iszero(Δ) && return zero(SQA.SuperOperator)
  return throw(
    ArgumentError(
      "open-system ObservableGauge dissipative alignment requires a single-site " *
      "PauliSpace, NLevelSpace, FockSpace number, or PhaseSpace quadrature observable",
    ),
  )
end

function solve_open_pauli_residual(grading::SiteGrading, Δ::SQA.QAdd)
  c0 = zero(SQA.CNum)
  cz = zero(SQA.CNum)
  for (term, c) in Δ
    if isempty(term.ops)
      c0 = c0 + c
    elseif length(term.ops) == 1 &&
      only(SQA.acts_on(term.ops[1])) == grading.space_index &&
      SQA.is_pauli(term.ops[1]) &&
      SQA.operator_axis(term.ops[1]) == grading.axis
      cz = cz + c
    else
      throw(
        ArgumentError(
          "open-system ObservableGauge residual $Δ leaves the single-site Pauli sector"
        ),
      )
    end
  end
  plus_op, minus_op = ladder_pair(grading)
  w_plus = exact_div(cz - c0, 2 * grading.weight)
  w_minus = exact_div(cz + c0, 2 * grading.weight)
  return SQA.expand_completeness(
    SQA.SuperOperator(w_plus * SQA.dissipator(plus_op) + w_minus * SQA.dissipator(minus_op))
  )
end

function level_transition(
  space::SQA.NLevelSpace, name::Symbol, space_index::Int, i::Int, j::Int
)
  return qadd(SQA.set_acts_on(SQA.Transition(space, name, i, j), space_index))
end

function solve_open_level_residual(grading::SiteGrading, Δ::SQA.QAdd)
  d = grading.levels
  mat = Matrix{SQA.CNum}(undef, d, d)
  for j in 1:d, i in 1:d
    mat[i, j] = zero(SQA.CNum)
  end
  for (term, c) in Δ
    if isempty(term.ops)
      for k in 1:d
        mat[k, k] = mat[k, k] + c
      end
    elseif length(term.ops) == 1 &&
      only(SQA.acts_on(term.ops[1])) == grading.space_index &&
      SQA.is_transition(term.ops[1])
      i, j = SQA.transition_levels(term.ops[1])
      mat[i, j] = mat[i, j] + c
    else
      throw(
        ArgumentError(
          "open-system ObservableGauge residual $Δ leaves the single-site NLevelSpace sector",
        ),
      )
    end
  end
  space = SQA.NLevelSpace(grading.name, d, grading.ground)
  name = grading.name
  space_index = grading.space_index
  evals = grading.eigenvalues
  out = zero(SQA.SuperOperator)
  for a in 1:d, b in 1:d
    entry = mat[a, b]
    cnum_iszero(entry) && continue
    denom = zero(SQA.CNum)
    for i in 1:d
      diff = evals[i] - evals[a]
      denom = denom + diff * diff
    end
    cnum_iszero(denom) &&
      throw(ArgumentError("ObservableGauge requires a non-scalar observable"))
    Eab = level_transition(space, name, space_index, a, b)
    for i in 1:d
      diff = evals[i] - evals[a]
      cnum_iszero(diff) && continue
      w = exact_div(-(entry * diff), denom)
      Eib = level_transition(space, name, space_index, i, b)
      Eai = level_transition(space, name, space_index, a, i)
      term_map =
        SQA.sprepost(Eib, Eai) - (1 // 2) * SQA.spre(Eab) - (1 // 2) * SQA.spost(Eab)
      out = out + w * term_map
    end
  end
  return SQA.expand_completeness(out)
end

function solve_open_boson_residual(grading::SiteGrading, Δ::SQA.QAdd)
  space = SQA.FockSpace(grading.name)
  a_op = qadd(SQA.set_acts_on(SQA.Destroy(space, grading.name), grading.space_index))
  adag_op = adjoint(a_op)
  out = zero(SQA.SuperOperator)
  for (term, c) in Δ
    if isempty(term.ops)
      w = exact_div(-c, grading.weight)
      out = out + SQA.SuperOperator(w * SQA.dissipator(adag_op) + w * SQA.dissipator(a_op))
    else
      n_create = 0
      n_destroy = 0
      for op in term.ops
        only(SQA.acts_on(op)) == grading.space_index || throw(
          ArgumentError(
            "open-system ObservableGauge residual $Δ leaves the single-mode FockSpace sector",
          ),
        )
        if SQA.is_create(op)
          n_create += 1
        elseif SQA.is_destroy(op)
          n_destroy += 1
        else
          throw(
            ArgumentError(
              "open-system ObservableGauge residual $Δ leaves the single-mode FockSpace sector",
            ),
          )
        end
      end
      n_create == n_destroy || throw(
        ArgumentError(
          "open-system ObservableGauge residual $Δ has off-diagonal bosonic term $term"
        ),
      )
      w = exact_div(c, n_create * grading.weight)
      out = out + SQA.SuperOperator(w * SQA.dissipator(a_op^n_create))
    end
  end
  return SQA.expand_completeness(out)
end

function solve_open_residual(solver::SemisimpleGradingSolver, Δ::SQA.QAdd)
  iszero(Δ) && return zero(SQA.SuperOperator)
  length(solver.sites) == 1 || throw(
    ArgumentError(
      "open-system ObservableGauge dissipative alignment currently supports single-site " *
      "PauliSpace, NLevelSpace, FockSpace number, or PhaseSpace quadrature observables",
    ),
  )
  grading = only(values(solver.sites))
  grading.kind == GRADING_PAULI && return solve_open_pauli_residual(grading, Δ)
  grading.kind == GRADING_LEVEL && return solve_open_level_residual(grading, Δ)
  grading.kind == GRADING_BOSON && return solve_open_boson_residual(grading, Δ)
  return throw(
    ArgumentError(
      "open-system ObservableGauge dissipative alignment does not yet support SpinSpace"
    ),
  )
end

function solve_closed_series(
  solver::S, Obar::Vector{SQA.QAdd}, order::Int
) where {S<:AbstractObservableSolver}
  static = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(order - 1)]
  for n in 1:(order - 1)
    residual = closed_static_residual(static, Obar, n)
    static[n] = solve_closed_static(solver, residual)
  end
  return static
end

function solve_open_series(
  solver::S, O::SQA.QAdd, Obar::Vector{SQA.QAdd}, order::Int
) where {S<:AbstractObservableSolver}
  static = SQA.SuperOperator[zero(SQA.SuperOperator) for _ in 1:(order - 1)]
  for n in 1:(order - 1)
    residual = open_static_residual(static, Obar, n)
    H_n = solve_closed_static(solver, residual)
    S_unit =
      iszero(H_n) ? zero(SQA.SuperOperator) : SQA.SuperOperator(SQA.hamiltonian_action(H_n))
    remaining = SQA.simplify(residual + dual_apply(S_unit, O))
    S_diss = solve_open_residual(solver, remaining)
    static[n] = SQA.expand_completeness(S_unit + S_diss)
  end
  return static
end

function apply_static_gauge(
  gauge::ObservableGauge,
  base::FloquetExpansion{
    <:ExpansionAlgorithm,
    PeriodicGenerator{SQA.QAdd},
    SQA.QAdd,
    <:Completion,
    <:FloquetProvenance,
  },
  final_algorithm::ExpansionAlgorithm,
)
  generator = base.generator
  ord = base.order
  provenance = getfield(base, :provenance)
  O = gauge.observable
  solver = classify_observable(O, generator)
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  Obar = dressed_observable_average(base_kick, O, generator.wd, ord)
  S = solve_closed_series(solver, Obar, ord)
  eff = series_ad_transform(S, base_eff, im, ord)
  kick = transform_micromotion(base_kick, S, -im, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function apply_static_gauge(
  gauge::ObservableGauge,
  base::FloquetExpansion{
    <:ExpansionAlgorithm,
    PeriodicGenerator{SQA.SuperOperator},
    SQA.SuperOperator,
    <:Completion,
    <:FloquetProvenance,
  },
  final_algorithm::ExpansionAlgorithm,
)
  generator = base.generator
  ord = base.order
  provenance = getfield(base, :provenance)
  O = gauge.observable
  solver = classify_observable(O, generator)
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  Obar = dressed_observable_average(base_kick, O, generator.wd, ord)
  S = solve_open_series(solver, O, Obar, ord)
  eff = series_ad_transform(S, base_eff, -1, ord)
  kick = transform_micromotion(base_kick, S, 1, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function observable_gauge_expansion(
  generator::PeriodicGenerator{T}, algorithm::ObservableAlgorithm, order::Int, provenance::R
) where {T<:GeneratorComponent,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  vv = floquet_expansion_impl(
    generator, with_van_vleck_series(algorithm), order, provenance
  )
  return apply_static_gauge(algorithm.gauge, vv, algorithm)
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{T}, algorithm::ObservableAlgorithm, order::Int, provenance::R
) where {T<:GeneratorComponent,R<:FloquetProvenance}
  return observable_gauge_expansion(generator, algorithm, order, provenance)
end
