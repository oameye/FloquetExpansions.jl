const CompositeAlgorithm = Union{
  HoriDeprit{<:CompositeGauge},BlochFeshbach{<:CompositeGauge}
}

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
  ord = base.order
  base_eff = getfield(base, :effective_components)
  h0_sites, q_sites = birkhoff_gradings(base_eff[1], gauge.grading)
  ord == 1 && return FloquetExpansion(
    base.generator,
    getfield(base, :micromotion_components),
    base_eff,
    final_algorithm,
    ord,
    Uncompleted(),
    getfield(base, :provenance),
  )

  S, eff = solve_static_series(
    residual -> solve_birkhoff_closed(h0_sites, q_sites, residual),
    SQA.commutator,
    SQA.simplify,
    base_eff,
    zero(SQA.QAdd),
    im,
    ord,
  )
  return finalize_static_gauge(base, S, eff, final_algorithm)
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
  ord = base.order
  base_eff = getfield(base, :effective_components)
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
    base.generator,
    getfield(base, :micromotion_components),
    base_eff,
    final_algorithm,
    ord,
    Uncompleted(),
    getfield(base, :provenance),
  )

  S, eff = solve_static_series(
    residual -> solve_birkhoff_open(h0_sites, q_sites, residual),
    SQA.commutator,
    SQA.simplify,
    base_eff,
    zero(SQA.SuperOperator),
    -1,
    ord,
  )
  return finalize_static_gauge(base, S, eff, final_algorithm)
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

exact_commutator(A::Matrix{T}, B::Matrix{T}) where {T} = exact_mul(A, B) - exact_mul(B, A)

function invert_sylvester_exact(M::Matrix{T}, message::String) where {T}
  n = size(M, 1)
  return try
    exact_solve(M, Matrix{T}(LinearAlgebra.I, n, n))
  catch
    throw(ArgumentError(message))
  end
end

function solve_precomputed_sylvester(
  M::Matrix{T}, rhs::Matrix{T}, message::String
) where {T}
  all(iszero, rhs) && return exact_zeros(T, size(rhs, 1), size(rhs, 2))
  sol = try
    exact_solve(M, vec(rhs))
  catch
    throw(ArgumentError(message))
  end
  return reshape(sol, size(rhs, 1), size(rhs, 2))
end

function level_qadd_matrix(lowering::SQALowering{T,R}, q::SQA.QAdd, d::Int) where {T,R}
  algebra = lowering.algebra
  M = exact_zeros(T, d, d)
  Id = Matrix{T}(LinearAlgebra.I, d, d)
  for (term, c) in q
    scalar = lower_coefficient(lowering, c)
    iszero(scalar) && continue
    prod_mat = Id
    for (idx, op) in enumerate(term.ops)
      op_mat = level_operator_matrix(algebra, lower_operator(lowering, op), d)
      prod_mat = idx == 1 ? op_mat : exact_mul(prod_mat, op_mat)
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
  E_mats = Matrix{T}[level_qadd_matrix(lowering, E, d) for E in base_eff]
  H0_mat = E_mats[1]
  U_P, U_P_pinv = projector_basis(P_mat)
  U_Q, U_Q_pinv = projector_basis(Q_mat)
  H_PP = exact_mul(exact_mul(U_P_pinv, H0_mat), U_P)
  H_QQ = exact_mul(exact_mul(U_Q_pinv, H0_mat), U_Q)
  M_syl = sylvester_matrix(H_PP, H_QQ)
  rP = size(U_P, 2)
  rQ = size(U_Q, 2)
  msg = "BlockDiagonal Sylvester equation is singular: P and Q blocks share an eigenvalue"
  M_syl_inv = Ref{Union{Nothing,Matrix{T}}}(nothing)
  zero_mat = exact_zeros(T, d, d)

  S_mats, eff_mats = solve_static_series(
    R_mat -> begin
      R_PQ = exact_mul(exact_mul(U_P_pinv, R_mat), U_Q)
      all(iszero, R_PQ) && return zero_mat
      rhs = (-T(im)) .* R_PQ
      X_PQ = if ord <= 2
        solve_precomputed_sylvester(M_syl, rhs, msg)
      else
        inv_mat = M_syl_inv[]
        if isnothing(inv_mat)
          inv_mat = invert_sylvester_exact(M_syl, msg)
          M_syl_inv[] = inv_mat
        end
        reshape(exact_mul(inv_mat, reshape(rhs, :, 1)), rP, rQ)
      end
      S_PQ = exact_mul(exact_mul(U_P, X_PQ), U_Q_pinv)
      S_PQ + Matrix{T}(S_PQ')
    end,
    exact_commutator,
    identity,
    E_mats,
    zero_mat,
    T(im),
    ord,
  )
  units = level_unit_operators(lowering)
  coeffs = ExactCoefficients()
  S = SQA.QAdd[lift_level_matrix(units, M, coeffs) for M in S_mats]
  eff = if all(iszero, S)
    copy(base_eff)
  else
    SQA.QAdd[lift_level_matrix(units, M, coeffs) for M in eff_mats]
  end
  return S, eff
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
  base_eff = getfield(base, :effective_components)
  P = gauge.projector
  Q = SQA.simplify(one(SQA.QAdd) - P)
  H0 = base_eff[1]
  (iszero(SQA.simplify(P * H0 * Q)) && iszero(SQA.simplify(Q * H0 * P))) || throw(
    ArgumentError(
      "BlockDiagonal requires the averaged Hamiltonian H_0 to be block-diagonal"
    ),
  )
  ord == 1 && return FloquetExpansion(
    generator,
    getfield(base, :micromotion_components),
    base_eff,
    final_algorithm,
    ord,
    Uncompleted(),
    getfield(base, :provenance),
  )

  h0_solver = try_semisimple_grading_solver(H0)
  S, eff = if !isnothing(h0_solver)
    solve_static_series(
      residual -> begin
        R_off = SQA.simplify(P * residual * Q + Q * residual * P)
        iszero(R_off) && return zero(SQA.QAdd)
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
        SQA.simplify(P * Sn * Q + Q * Sn * P)
      end,
      SQA.commutator,
      SQA.simplify,
      base_eff,
      zero(SQA.QAdd),
      im,
      ord,
    )
  else
    solve_block_diagonal_closed_sylvester(generator, P, base_eff, ord)
  end
  return finalize_static_gauge(base, S, eff, final_algorithm)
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
  base_eff = getfield(base, :effective_components)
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
  E_mats = Matrix{T}[
    level_superoperator_matrix(lowering.algebra, lower_liouvillian(lowering, E), d) for
    E in base_eff
  ]
  L0_mat = E_mats[1]
  all(iszero, exact_mul(exact_mul(Pi_Q, L0_mat), Pi_P)) || throw(
    ArgumentError(
      "open-system BlockDiagonal requires the P subspace (P rho P) to be invariant under L_0",
    ),
  )
  ord == 1 && return FloquetExpansion(
    generator,
    getfield(base, :micromotion_components),
    base_eff,
    final_algorithm,
    ord,
    Uncompleted(),
    getfield(base, :provenance),
  )

  U_P, U_P_pinv = projector_basis(Pi_P)
  U_Q, U_Q_pinv = projector_basis(Pi_Q)
  L_PP = exact_mul(exact_mul(U_P_pinv, L0_mat), U_P)
  L_PQ = exact_mul(exact_mul(U_P_pinv, L0_mat), U_Q)
  L_QQ = exact_mul(exact_mul(U_Q_pinv, L0_mat), U_Q)
  M_sf = sylvester_matrix(L_PP, L_QQ)
  r_slow = size(U_P, 2)
  r_fast = size(U_Q, 2)
  msg = "open-system BlockDiagonal Sylvester equation is singular: slow and fast spectra overlap"
  M_sf_inv = Ref{Union{Nothing,Matrix{T}}}(nothing)
  get_sf_inv() = begin
    inv_mat = M_sf_inv[]
    if isnothing(inv_mat)
      inv_mat = invert_sylvester_exact(M_sf, msg)
      M_sf_inv[] = inv_mat
    end
    inv_mat
  end
  X0 = if all(iszero, L_PQ)
    exact_zeros(T, r_slow, r_fast)
  else
    reshape(exact_mul(get_sf_inv(), reshape(L_PQ, :, 1)), r_slow, r_fast)
  end

  V_slow = U_P
  W_slow = U_P_pinv + exact_mul(X0, U_Q_pinv)
  V_fast = U_Q - exact_mul(U_P, X0)
  W_fast = U_Q_pinv
  zero_mat = exact_zeros(T, D, D)

  S_mats, eff_mats = solve_static_series(
    R_mat -> begin
      R_sf = exact_mul(exact_mul(W_slow, R_mat), V_fast)
      R_fs = exact_mul(exact_mul(W_fast, R_mat), V_slow)
      S_sf = if all(iszero, R_sf)
        exact_zeros(T, r_slow, r_fast)
      else
        reshape(exact_mul(get_sf_inv(), reshape(-R_sf, :, 1)), r_slow, r_fast)
      end
      S_fs = if all(iszero, R_fs)
        exact_zeros(T, r_fast, r_slow)
      else
        inv_T = Matrix{T}(transpose(get_sf_inv()))
        rhs_T = Matrix{T}(transpose(R_fs))
        Matrix{T}(
          transpose(reshape(exact_mul(inv_T, reshape(rhs_T, :, 1)), r_slow, r_fast))
        )
      end
      exact_mul(exact_mul(V_slow, S_sf), W_fast) +
      exact_mul(exact_mul(V_fast, S_fs), W_slow)
    end,
    exact_commutator,
    identity,
    E_mats,
    zero_mat,
    -one(T),
    ord,
  )
  units = level_unit_operators(lowering)
  coeffs = ExactCoefficients()
  S = SQA.SuperOperator[
    lift_level_superoperator_matrix(units, M, d, coeffs) for M in S_mats
  ]
  eff = if all(iszero, S)
    copy(base_eff)
  else
    SQA.SuperOperator[lift_level_superoperator_matrix(units, M, d, coeffs) for M in eff_mats]
  end
  return finalize_static_gauge(base, S, eff, final_algorithm)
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
) where {T<:GeneratorComponent,A<:CompositeAlgorithm,R<:FloquetProvenance}
  order >= 1 || throw(ArgumentError("order must be >= 1"))
  inner_alg = with_gauge(algorithm, algorithm.gauge.inner)
  inner_exp = floquet_expansion_impl(generator, inner_alg, order, provenance)
  return apply_static_gauge(algorithm.gauge.outer, inner_exp, algorithm)
end
