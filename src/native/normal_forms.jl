const BirkhoffAlgorithm = Union{
  HoriDeprit{<:BirkhoffNormalForm},BlochFeshbach{<:BirkhoffNormalForm}
}
const BlockDiagonalAlgorithm = Union{HoriDeprit{BlockDiagonal},BlochFeshbach{BlockDiagonal}}
const CompositeAlgorithm = Union{
  HoriDeprit{<:CompositeGauge},BlochFeshbach{<:CompositeGauge}
}

with_gauge(::HoriDeprit, gauge::Gauge) = HoriDeprit(gauge)
with_gauge(::BlochFeshbach, gauge::Gauge) = BlochFeshbach(gauge)

function ad_static_residual(S::Vector{T}, E::Vector{T}, phase, n::Int) where {T}
  residual = E[n + 1]
  n == 1 && return residual
  prev = T[E[j] for j in 1:(n + 1)]
  for p in 1:n
    next = T[zero(E[1]) for _ in 1:(n + 1)]
    for m in p:n
      acc = zero(E[1])
      for k in 1:min(m - p + 1, n - 1)
        iszero(S[k]) && continue
        iszero(prev[m - k + 1]) && continue
        acc = acc + SQA.commutator(S[k], prev[m - k + 1])
      end
      next[m + 1] = SQA.simplify(acc)
    end
    if !iszero(next[n + 1])
      residual = residual + (phase^p * (1 // factorial(p))) * next[n + 1]
    end
    prev = next
  end
  return SQA.simplify(residual)
end

function compatible_gradings(
  h0_sites::Dict{Int,SiteGrading}, q_sites::Dict{Int,SiteGrading}
)
  for (s, qg) in q_sites
    haskey(h0_sites, s) || continue
    hg = h0_sites[s]
    (hg.kind == qg.kind && hg.axis == qg.axis) || return false
  end
  return true
end

function op_dual_eigen_branches(
  op::SQA.Op, h0_sites::Dict{Int,SiteGrading}, q_sites::Dict{Int,SiteGrading}
)
  s = only(SQA.acts_on(op))
  hg = get(h0_sites, s, nothing)
  qg = get(q_sites, s, nothing)
  if isnothing(hg) && isnothing(qg)
    return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[(qadd(op), zero(SQA.CNum), zero(SQA.CNum))]
  end
  ref = isnothing(hg) ? qg : hg
  if ref.kind == GRADING_BOSON
    sign = SQA.is_create(op) ? 1 : -1
    eh = isnothing(hg) ? zero(SQA.CNum) : sign * hg.weight
    eq = isnothing(qg) ? zero(SQA.CNum) : sign * qg.weight
    return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[(qadd(op), eh, eq)]
  elseif ref.kind == GRADING_LEVEL
    i, j = SQA.transition_levels(op)
    eh = isnothing(hg) ? zero(SQA.CNum) : hg.eigenvalues[i] - hg.eigenvalues[j]
    eq = isnothing(qg) ? zero(SQA.CNum) : qg.eigenvalues[i] - qg.eigenvalues[j]
    return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[(qadd(op), eh, eq)]
  end
  op_axis = SQA.operator_axis(op)
  if op_axis == ref.axis
    return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[(qadd(op), zero(SQA.CNum), zero(SQA.CNum))]
  end
  a1, _ = cyclic_axes(ref.axis)
  plus_op, minus_op = ladder_pair(ref)
  mult = ref.kind == GRADING_PAULI ? 2 : 1
  step_h = isnothing(hg) ? zero(SQA.CNum) : mult * hg.weight
  step_q = isnothing(qg) ? zero(SQA.CNum) : mult * qg.weight
  if op_axis == a1
    return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[
      (plus_op, step_h, step_q), (minus_op, -step_h, -step_q)
    ]
  end
  return Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[
    (-im * plus_op, step_h, step_q), (im * minus_op, -step_h, -step_q)
  ]
end

function term_dual_branches(
  term::SQA.QTerm, h0_sites::Dict{Int,SiteGrading}, q_sites::Dict{Int,SiteGrading}
)
  branches = Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[(
    one(SQA.QAdd), zero(SQA.CNum), zero(SQA.CNum)
  )]
  for op in term.ops
    op_branches = op_dual_eigen_branches(op, h0_sites, q_sites)
    next_branches = Tuple{SQA.QAdd,SQA.CNum,SQA.CNum}[]
    for (acc_op, acc_h, acc_q) in branches, (f_op, fh, fq) in op_branches
      push!(next_branches, (acc_op * f_op, acc_h + fh, acc_q + fq))
    end
    branches = next_branches
  end
  return branches
end

function solve_birkhoff_closed(
  h0_sites::Dict{Int,SiteGrading}, q_sites::Dict{Int,SiteGrading}, R::SQA.QAdd
)
  iszero(R) && return zero(SQA.QAdd)
  result = zero(SQA.QAdd)
  for (term, c) in R
    for (op_part, eh, eq) in term_dual_branches(term, h0_sites, q_sites)
      cnum_iszero(eq) && continue
      cnum_iszero(eh) && throw(
        ArgumentError(
          "BirkhoffNormalForm encountered a resonant term with vanishing H_0 eigenvalue on $op_part",
        ),
      )
      result = result + exact_div(-im * c, eh) * op_part
    end
  end
  return SQA.simplify(result)
end

function solve_birkhoff_open(
  h0_sites::Dict{Int,SiteGrading}, q_sites::Dict{Int,SiteGrading}, R::SQA.SuperOperator
)
  iszero(R) && return zero(SQA.SuperOperator)
  result = zero(SQA.SuperOperator)
  for (left, right, c) in sandwiches(R)
    for (lterm, lc) in left, (rterm, rc) in right
      coeff = c * lc * rc
      lbranches = term_dual_branches(lterm, h0_sites, q_sites)
      rbranches = term_dual_branches(rterm, h0_sites, q_sites)
      for (lop, leh, leq) in lbranches, (rop, reh, req) in rbranches
        eq = leq + req
        cnum_iszero(eq) && continue
        eh = leh + reh
        cnum_iszero(eh) && throw(
          ArgumentError(
            "BirkhoffNormalForm encountered a resonant Liouvillian term with vanishing L_0 eigenvalue",
          ),
        )
        result = result + exact_div(-im * coeff, eh) * SQA.sprepost(lop, rop)
      end
    end
  end
  return SQA.expand_completeness(result)
end

function birkhoff_gradings(H0::SQA.QAdd, grading::Union{Nothing,SQA.QAdd})
  h0_solver = try_semisimple_grading_solver(H0)
  isnothing(h0_solver) && throw(
    ArgumentError(
      "BirkhoffNormalForm requires a semisimple averaged Hamiltonian H_0 " *
      "(bosonic number, SpinSpace/PauliSpace axis, or diagonal NLevelSpace combination)",
    ),
  )
  if isnothing(grading)
    return h0_solver.sites, h0_solver.sites
  end
  iszero(SQA.simplify(SQA.commutator(grading, H0))) ||
    throw(ArgumentError("BirkhoffNormalForm grading must commute with H_0"))
  q_solver = try_semisimple_grading_solver(grading)
  isnothing(q_solver) &&
    throw(ArgumentError("BirkhoffNormalForm requires a semisimple grading operator"))
  compatible_gradings(h0_solver.sites, q_solver.sites) ||
    throw(ArgumentError("BirkhoffNormalForm grading axes must match H_0 on shared sites"))
  return h0_solver.sites, q_solver.sites
end

function apply_static_gauge(
  gauge::BirkhoffNormalForm,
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
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  h0_sites, q_sites = birkhoff_gradings(base_eff[1], gauge.grading)
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  S = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(ord - 1)]
  for n in 1:(ord - 1)
    residual = ad_static_residual(S, base_eff, im, n)
    S[n] = solve_birkhoff_closed(h0_sites, q_sites, residual)
  end
  eff = series_ad_transform(S, base_eff, im, ord)
  kick = transform_micromotion(base_kick, S, -im, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function apply_static_gauge(
  gauge::BirkhoffNormalForm,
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
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  H0 = try
    SQA.hamiltonian(SQA.Lindbladian(base_eff[1], SQA.JumpBasis()))
  catch
    throw(
      ArgumentError(
        "open-system BirkhoffNormalForm requires a purely coherent averaged Liouvillian L_0",
      ),
    )
  end
  h0_sites, q_sites = birkhoff_gradings(H0, gauge.grading)
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  S = SQA.SuperOperator[zero(SQA.SuperOperator) for _ in 1:(ord - 1)]
  for n in 1:(ord - 1)
    residual = ad_static_residual(S, base_eff, -1, n)
    S[n] = solve_birkhoff_open(h0_sites, q_sites, residual)
  end
  eff = series_ad_transform(S, base_eff, -1, ord)
  kick = transform_micromotion(base_kick, S, 1, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function level_operator_matrix(
  algebra::OperatorAlgebra{T,R}, X::AlgebraOperator{T,R}, d::Int
) where {T,R}
  M = exact_zeros(T, d, d)
  for (mon, c) in X.terms
    iszero(c) && continue
    M .+= c .* level_monomial_matrix(algebra, mon)
  end
  return M
end

function level_unit_operators(lowering::SQALowering)
  sites = lowering.sites
  dims = [site.levels for site in sites]
  d = prod(dims)
  site_units = Vector{Matrix{SQA.QAdd}}(undef, length(sites))
  for (s, site) in pairs(sites)
    ns = site.levels
    mat = Matrix{SQA.QAdd}(undef, ns, ns)
    for j in 1:ns, i in 1:ns
      if site.pauli
        space = SQA.PauliSpace(site.name)
        sx = qadd(SQA.set_acts_on(SQA.Pauli(space, site.name, 1), site.space_index))
        sy = qadd(SQA.set_acts_on(SQA.Pauli(space, site.name, 2), site.space_index))
        sz = qadd(SQA.set_acts_on(SQA.Pauli(space, site.name, 3), site.space_index))
        mat[i, j] = if (i, j) == (1, 1)
          (1 // 2) * (one(SQA.QAdd) + sz)
        elseif (i, j) == (1, 2)
          (1 // 2) * (sx + im * sy)
        elseif (i, j) == (2, 1)
          (1 // 2) * (sx - im * sy)
        else
          (1 // 2) * (one(SQA.QAdd) - sz)
        end
      else
        space = SQA.NLevelSpace(site.name, ns, site.ground)
        mat[i, j] = if i == j && i == site.ground
          acc = one(SQA.QAdd)
          for m in 1:ns
            m == site.ground && continue
            acc =
              acc - qadd(
                SQA.set_acts_on(SQA.Transition(space, site.name, m, m), site.space_index)
              )
          end
          acc
        else
          qadd(SQA.set_acts_on(SQA.Transition(space, site.name, i, j), site.space_index))
        end
      end
    end
    site_units[s] = mat
  end
  units = Matrix{SQA.QAdd}(undef, d, d)
  for j in 1:d, i in 1:d
    rem_i = i - 1
    rem_j = j - 1
    acc = one(SQA.QAdd)
    for s in length(sites):-1:1
      ns = dims[s]
      li = (rem_i % ns) + 1
      lj = (rem_j % ns) + 1
      rem_i ÷= ns
      rem_j ÷= ns
      acc = site_units[s][li, lj] * acc
    end
    units[i, j] = SQA.simplify(acc)
  end
  return units
end

function lift_level_matrix(
  units::Matrix{SQA.QAdd}, M::Matrix{T}, coefficients::ExactCoefficients
) where {T}
  d = size(M, 1)
  out = zero(SQA.QAdd)
  for j in 1:d, i in 1:d
    iszero(M[i, j]) && continue
    out = out + lift_coefficient(coefficients, M[i, j]) * units[i, j]
  end
  return SQA.simplify(out)
end

function lift_level_superoperator_matrix(
  units::Matrix{SQA.QAdd}, S::Matrix{T}, d::Int, coefficients::ExactCoefficients
) where {T}
  out = zero(SQA.SuperOperator)
  for c2 in 1:d, c1 in 1:d
    col = (c2 - 1) * d + c1
    for r2 in 1:d, r1 in 1:d
      row = (r2 - 1) * d + r1
      val = S[row, col]
      iszero(val) && continue
      out =
        out +
        lift_coefficient(coefficients, val) * SQA.sprepost(units[r1, c1], units[c2, r2])
    end
  end
  return SQA.expand_completeness(out)
end

function projector_basis(P::Matrix{T}) where {T}
  pivots = exact_row_basis(Matrix{T}(transpose(P)))
  U = Matrix{T}(P[:, pivots])
  Ut = Matrix{T}(U')
  G = exact_mul(Ut, U)
  U_pinv = exact_solve(G, Ut)
  return U, U_pinv
end

function sylvester_matrix(A::Matrix{T}, B::Matrix{T}) where {T}
  m = size(A, 1)
  n = size(B, 1)
  Im = Matrix{T}(LinearAlgebra.I, m, m)
  In = Matrix{T}(LinearAlgebra.I, n, n)
  M = exact_zeros(T, m * n, m * n)
  add_kron!(M, one(T), In, A)
  add_kron!(M, -one(T), Matrix{T}(transpose(B)), Im)
  return M
end

function solve_sylvester_exact(A::Matrix{T}, B::Matrix{T}, C::Matrix{T}) where {T}
  M = sylvester_matrix(A, B)
  rhs = vec(C)
  sol = try
    exact_solve(M, rhs)
  catch
    throw(
      ArgumentError(
        "BlockDiagonal Sylvester equation is singular: P and Q blocks share an eigenvalue"
      ),
    )
  end
  return reshape(sol, size(A, 1), size(B, 1))
end

function level_qadd_matrix(lowering::SQALowering{T,R}, q::SQA.QAdd, d::Int) where {T,R}
  algebra = lowering.algebra
  M = exact_zeros(T, d, d)
  Id = Matrix{T}(LinearAlgebra.I, d, d)
  for (term, c) in q
    scalar = lower_coefficient(lowering, c)
    iszero(scalar) && continue
    prod_mat = Id
    for op in term.ops
      op_mat = level_operator_matrix(algebra, lower_operator(lowering, op), d)
      prod_mat = exact_mul(prod_mat, op_mat)
    end
    M .+= scalar .* prod_mat
  end
  return M
end

function solve_block_diagonal_closed_sylvester(
  generator::PeriodicGenerator{SQA.QAdd}, P::SQA.QAdd, base_eff::Vector{SQA.QAdd}, ord::Int
)
  T = Complex{Rational{BigInt}}
  super_components = Dict{Int,SQA.SuperOperator}(
    k => SQA.SuperOperator(SQA.hamiltonian_action(H)) for (k, H) in generator.components
  )
  super_components[0] =
    get(super_components, 0, zero(SQA.SuperOperator)) +
    SQA.SuperOperator(SQA.hamiltonian_action(P))
  lowering = SQALowering{T}(PeriodicGenerator(super_components, generator.wd))
  is_pure_level_algebra(lowering.algebra) || throw(
    ArgumentError(
      "BlockDiagonal with a non-semisimple H_0 requires a pure finite-level algebra " *
      "(NLevelSpace or PauliSpace) with exact rational coefficients",
    ),
  )
  d = level_hilbert_dimension(lowering.algebra)
  P_mat = level_qadd_matrix(lowering, P, d)
  Id = Matrix{T}(LinearAlgebra.I, d, d)
  Q_mat = Id - P_mat
  H0_mat = level_qadd_matrix(lowering, base_eff[1], d)
  U_P, U_P_pinv = projector_basis(P_mat)
  U_Q, U_Q_pinv = projector_basis(Q_mat)
  H_PP = exact_mul(exact_mul(U_P_pinv, H0_mat), U_P)
  H_QQ = exact_mul(exact_mul(U_Q_pinv, H0_mat), U_Q)
  M_syl = sylvester_matrix(H_PP, H_QQ)
  rP = size(U_P, 2)
  rQ = size(U_Q, 2)
  units = level_unit_operators(lowering)
  coeffs = ExactCoefficients()

  S = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(ord - 1)]
  for n in 1:(ord - 1)
    residual = ad_static_residual(S, base_eff, im, n)
    R_mat = level_qadd_matrix(lowering, residual, d)
    R_PQ = exact_mul(exact_mul(U_P_pinv, R_mat), U_Q)
    all(iszero, R_PQ) && continue
    rhs = vec((-T(im)) .* R_PQ)
    sol = try
      exact_solve(M_syl, rhs)
    catch
      throw(
        ArgumentError(
          "BlockDiagonal Sylvester equation is singular: P and Q blocks share an eigenvalue",
        ),
      )
    end
    X_PQ = reshape(sol, rP, rQ)
    S_PQ = exact_mul(exact_mul(U_P, X_PQ), U_Q_pinv)
    S_mat = S_PQ + Matrix{T}(S_PQ')
    S[n] = lift_level_matrix(units, S_mat, coeffs)
  end
  return S
end

function apply_static_gauge(
  gauge::BlockDiagonal,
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
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  P = gauge.projector
  Q = SQA.simplify(one(SQA.QAdd) - P)
  H0 = base_eff[1]
  (iszero(SQA.simplify(P * H0 * Q)) && iszero(SQA.simplify(Q * H0 * P))) || throw(
    ArgumentError(
      "BlockDiagonal requires the averaged Hamiltonian H_0 to be block-diagonal"
    ),
  )
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  h0_solver = try_semisimple_grading_solver(H0)
  S = if !isnothing(h0_solver)
    out = SQA.QAdd[zero(SQA.QAdd) for _ in 1:(ord - 1)]
    for n in 1:(ord - 1)
      residual = ad_static_residual(out, base_eff, im, n)
      R_off = SQA.simplify(P * residual * Q + Q * residual * P)
      iszero(R_off) && continue
      Sn = zero(SQA.QAdd)
      for (term, c) in R_off
        for (op_part, eh, _) in term_dual_branches(term, h0_solver.sites, h0_solver.sites)
          cnum_iszero(eh) && throw(
            ArgumentError(
              "BlockDiagonal encountered degenerate eigenvalues between P and Q blocks on $op_part",
            ),
          )
          Sn = Sn + exact_div(-im * c, eh) * op_part
        end
      end
      out[n] = SQA.simplify(P * Sn * Q + Q * Sn * P)
    end
    out
  else
    solve_block_diagonal_closed_sylvester(generator, P, base_eff, ord)
  end
  eff = series_ad_transform(S, base_eff, im, ord)
  kick = transform_micromotion(base_kick, S, -im, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function apply_static_gauge(
  gauge::BlockDiagonal,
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
  base_eff = getfield(base, :effective_components)
  base_kick = getfield(base, :micromotion_components)
  P = gauge.projector

  T = Complex{Rational{BigInt}}
  augmented = copy(generator.components)
  augmented[0] =
    get(augmented, 0, zero(SQA.SuperOperator)) +
    SQA.SuperOperator(SQA.hamiltonian_action(P))
  lowering = SQALowering{T}(PeriodicGenerator(augmented, generator.wd))
  is_pure_level_algebra(lowering.algebra) || throw(
    ArgumentError(
      "open-system BlockDiagonal requires a pure finite-level algebra " *
      "(NLevelSpace or PauliSpace) with exact rational coefficients",
    ),
  )
  d = level_hilbert_dimension(lowering.algebra)
  D = d * d
  P_mat = level_operator_matrix(lowering.algebra, lower_qadd(lowering, P), d)
  Pi_P = exact_zeros(T, D, D)
  add_kron!(Pi_P, one(T), Matrix{T}(transpose(P_mat)), P_mat)
  Id = Matrix{T}(LinearAlgebra.I, D, D)
  Pi_Q = Id - Pi_P
  L0_mat = level_superoperator_matrix(
    lowering.algebra, lower_liouvillian(lowering, base_eff[1]), d
  )
  all(iszero, exact_mul(exact_mul(Pi_Q, L0_mat), Pi_P)) || throw(
    ArgumentError(
      "open-system BlockDiagonal requires the P subspace (P rho P) to be invariant under L_0",
    ),
  )
  ord == 1 && return FloquetExpansion(
    generator, base_kick, base_eff, final_algorithm, ord, Uncompleted(), provenance
  )

  U_P, U_P_pinv = projector_basis(Pi_P)
  U_Q, U_Q_pinv = projector_basis(Pi_Q)
  L_PP = exact_mul(exact_mul(U_P_pinv, L0_mat), U_P)
  L_PQ = exact_mul(exact_mul(U_P_pinv, L0_mat), U_Q)
  L_QQ = exact_mul(exact_mul(U_Q_pinv, L0_mat), U_Q)
  X0 = if all(iszero, L_PQ)
    exact_zeros(T, size(U_P, 2), size(U_Q, 2))
  else
    solve_sylvester_exact(L_PP, L_QQ, L_PQ)
  end

  V_slow = U_P
  W_slow = U_P_pinv + exact_mul(X0, U_Q_pinv)
  V_fast = U_Q - exact_mul(U_P, X0)
  W_fast = U_Q_pinv

  M_sf = sylvester_matrix(L_PP, L_QQ)
  M_fs = sylvester_matrix(L_QQ, L_PP)
  r_slow = size(V_slow, 2)
  r_fast = size(V_fast, 2)
  units = level_unit_operators(lowering)
  coeffs = ExactCoefficients()

  S = SQA.SuperOperator[zero(SQA.SuperOperator) for _ in 1:(ord - 1)]
  for n in 1:(ord - 1)
    residual = ad_static_residual(S, base_eff, -1, n)
    R_mat = level_superoperator_matrix(
      lowering.algebra, lower_liouvillian(lowering, residual), d
    )
    R_sf = exact_mul(exact_mul(W_slow, R_mat), V_fast)
    R_fs = exact_mul(exact_mul(W_fast, R_mat), V_slow)
    S_sf = if all(iszero, R_sf)
      exact_zeros(T, r_slow, r_fast)
    else
      reshape(
        try
          exact_solve(M_sf, vec(-R_sf))
        catch
          throw(
            ArgumentError(
              "open-system BlockDiagonal Sylvester equation is singular: slow and fast spectra overlap",
            ),
          )
        end,
        r_slow,
        r_fast,
      )
    end
    S_fs = if all(iszero, R_fs)
      exact_zeros(T, r_fast, r_slow)
    else
      reshape(
        try
          exact_solve(M_fs, vec(-R_fs))
        catch
          throw(
            ArgumentError(
              "open-system BlockDiagonal Sylvester equation is singular: slow and fast spectra overlap",
            ),
          )
        end,
        r_fast,
        r_slow,
      )
    end
    S_mat =
      exact_mul(exact_mul(V_slow, S_sf), W_fast) +
      exact_mul(exact_mul(V_fast, S_fs), W_slow)
    S[n] = lift_level_superoperator_matrix(units, S_mat, d, coeffs)
  end
  eff = series_ad_transform(S, base_eff, -1, ord)
  kick = transform_micromotion(base_kick, S, 1, generator.wd)
  return FloquetExpansion(
    generator, kick, eff, final_algorithm, ord, Uncompleted(), provenance
  )
end

function apply_static_gauge(
  gauge::CompositeGauge, base::FloquetExpansion, final_algorithm::ExpansionAlgorithm
)
  mid = apply_static_gauge(gauge.inner, base, with_gauge(final_algorithm, gauge.inner))
  return apply_static_gauge(gauge.outer, mid, final_algorithm)
end

function apply_static_gauge(gauge::Gauge, ::FloquetExpansion, ::ExpansionAlgorithm)
  return throw(
    ArgumentError(
      "$(typeof(gauge)) cannot be used as the outer static gauge in CompositeGauge"
    ),
  )
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{T}, algorithm::A, order::Int, provenance::R
) where {T<:GeneratorComponent,A<:BirkhoffAlgorithm,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  vv = floquet_expansion_impl(
    generator, with_van_vleck_series(algorithm), order, provenance
  )
  return apply_static_gauge(algorithm.gauge, vv, algorithm)
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{T}, algorithm::A, order::Int, provenance::R
) where {T<:GeneratorComponent,A<:BlockDiagonalAlgorithm,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  vv = floquet_expansion_impl(
    generator, with_van_vleck_series(algorithm), order, provenance
  )
  return apply_static_gauge(algorithm.gauge, vv, algorithm)
end

function floquet_expansion_impl(
  generator::PeriodicGenerator{T}, algorithm::A, order::Int, provenance::R
) where {T<:GeneratorComponent,A<:CompositeAlgorithm,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  inner_alg = with_gauge(algorithm, algorithm.gauge.inner)
  inner_exp = floquet_expansion_impl(generator, inner_alg, order, provenance)
  return apply_static_gauge(algorithm.gauge.outer, inner_exp, algorithm)
end
