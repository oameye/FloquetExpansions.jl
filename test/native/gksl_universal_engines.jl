using Test
using LinearAlgebra: Hermitian, eigvals
using Symbolics: @variables
using FloquetExpansions
using FloquetExpansions: FloquetExpansions
using SecondQuantizedAlgebra: SecondQuantizedAlgebra

const FE = FloquetExpansions
const SQA = SecondQuantizedAlgebra

@variables ω::Real t::Real

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

function check_gksl_realization(expansion, freqs=(3.0, 10.0, 50.0))
  @test same(effective_generator(expansion), SQA.SuperOperator(Lindbladian(expansion)))
  C = kossakowski(expansion)
  for val in freqs
    numeric = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => val)))) for c in C]
    ev = eigvals(Hermitian(numeric))
    @test ev[1] >= -1e-12 * max(1.0, abs(ev[end]))
  end
end

function graded_product(A, B)
  C = [Dict{Int,SQA.SuperOperator}() for _ in A]
  for i in eachindex(A), j in 1:(length(A) - i), (k, a) in A[i], (l, b) in B[j]
    C[i + j][k + l] = get(C[i + j], k + l, zero(a)) + SQA.compose(a, b)
  end
  return C
end

graded_sum(A, B) = [mergewith(+, a, b) for (a, b) in zip(A, B)]

function graded_exp_minus_one(K)
  result = K
  power = K
  for p in 2:length(K)
    power = graded_product(power, K)
    scaled = [Dict(k => (1 // factorial(p)) * v for (k, v) in d) for d in power]
    result = graded_sum(result, scaled)
  end
  return result
end

function check_static_similarity(native, reference)
  N = native.order
  K_ref = [
    Dict(k => -v for (k, v) in micromotion(reference, n).components) for n in 1:(N - 1)
  ]
  K_nat = [Dict(k => v for (k, v) in micromotion(native, n).components) for n in 1:(N - 1)]
  A = graded_exp_minus_one(K_ref)
  B = graded_exp_minus_one(K_nat)
  W = graded_sum(graded_sum(A, B), graded_product(A, B))
  for n in 1:(N - 1), (k, value) in W[n]
    k == 0 || @test same(value, zero(value))
  end
  S = [get(W[n], 0, zero(SQA.SuperOperator)) for n in 1:(N - 1)]
  E(x, n) = effective_component(x, n)
  for n in 1:(N - 1)
    @test same(
      E(native, n) + sum(SQA.compose(S[j], E(native, n - j)) for j in 1:n),
      E(reference, n) + sum(SQA.compose(E(reference, n - j), S[j]) for j in 1:n),
    )
  end
end

@testset "Universal convex backtracking closes driven Kerr at order 7 with full micromotion" begin
  h = FockSpace(:kerr7)
  a = Destroy(h, :a)
  H = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (4 // 5) * dissipator(a)
  hd = floquet_expansion(L, ω, t, GKSLNormalForm(), 7)
  @test :convex_backtrack in hd.completion.factorization.recurrence.methods
  @test !isempty(micromotion(hd, 6).components)
  check_gksl_realization(hd)
end

@testset "Non-textbook multi-mode and hybrid algebras" begin
  h2 = FockSpace(:m1) ⊗ FockSpace(:m2)
  a1 = Destroy(h2, :a, 1)
  a2 = Destroy(h2, :b, 2)
  H_ck =
    (1 // 2) * a1' * a1 +
    (1 // 3) * a2' * a2 +
    (1 // 4) * a1' * a1 * a2' * a2 +
    (1 // 5) * (a1 + a1' + a2 + a2') * cos(ω * t)
  L_ck = hamiltonian_action(H_ck) + (1 // 2) * dissipator(a1) + (1 // 3) * dissipator(a2)
  ck = floquet_expansion(L_ck, ω, t, GKSLNormalForm(), 5)
  check_gksl_realization(ck)

  hr = FockSpace(:cav) ⊗ NLevelSpace(:qb, 2)
  ar = Destroy(hr, :a, 1)
  σ(i, j) = Transition(hr, :σ, i, j, 2)
  H_rabi =
    (1 // 2) * ar' * ar +
    (1 // 3) * (σ(1, 1) - σ(2, 2)) +
    (1 // 4) * (ar + ar') * (σ(1, 2) + σ(2, 1)) +
    (1 // 5) * (ar + ar') * cos(ω * t)
  L_rabi =
    hamiltonian_action(H_rabi) + (1 // 2) * dissipator(ar) + (1 // 5) * dissipator(σ(1, 2))
  rabi = floquet_expansion(L_rabi, ω, t, GKSLNormalForm(), 5)
  check_gksl_realization(rabi)

  hb = FockSpace(:s1) ⊗ FockSpace(:s2)
  b1 = Destroy(hb, :b1, 1)
  b2 = Destroy(hb, :b2, 2)
  H_bh =
    (1 // 2) * b1' * b1 +
    (1 // 2) * b2' * b2 +
    (1 // 4) * (b1' * b2 + b2' * b1) +
    (1 // 3) * b1' * b1' * b1 * b1 +
    (1 // 5) * (b1 + b1') * cos(ω * t)
  L_bh = hamiltonian_action(H_bh) + (1 // 2) * dissipator(b1)
  bh = floquet_expansion(L_bh, ω, t, GKSLNormalForm(), 5)
  check_gksl_realization(bh)
end

@testset "Prosen third-quantization engine on BOSON_SITE and PHASE_SITE" begin
  h1 = FockSpace(:ho4)
  a = Destroy(h1, :a)
  H_ho4 = (1 // 2) * a' * a + (1 // 5) * (a^4 + (a')^4) * cos(ω * t)
  L_ho4 = hamiltonian_action(H_ho4) + (1 // 2) * dissipator(a)
  res_ho4 = floquet_expansion(L_ho4, ω, t, GKSLNormalForm(), 5)
  @test :prosen_quadratic in res_ho4.completion.factorization.recurrence.methods
  @test !isempty(micromotion(res_ho4, 4).components)
  check_gksl_realization(res_ho4)

  ph = PhaseSpace(:q4)
  x = Position(ph, :x)
  p = Momentum(ph, :p)
  H_ph4 = (1 // 2) * p * p + (1 // 2) * x * x + (1 // 5) * x * x * x * x * cos(ω * t)
  L_ph4 = hamiltonian_action(H_ph4) + (1 // 2) * dissipator(x + im * p)
  res_ph4 = floquet_expansion(L_ph4, ω, t, GKSLNormalForm(), 5)
  @test :prosen_quadratic in res_ph4.completion.factorization.recurrence.methods
  @test !isempty(micromotion(res_ph4, 4).components)
  check_gksl_realization(res_ph4)
end

@testset "Frobenius RCF finite Sylvester engine on Jordan blocks and multi-level systems" begin
  R = Rational{Int128}
  Q = Complex{R}
  J = Q[2 1 0 0; 0 2 1 0; 0 0 2 0; 0 0 0 5]
  rcf = FE.exact_frobenius_rcf(J)
  comm = FE.rcf_exact_commutant(rcf)
  @test length(comm) == 4
  @test all(C -> J * C == C * J, comm)
  X_ref = Q[1 2 3 4; 0 1 -1 2; 2 0 1 -3; 5 -1 2 0]
  ΔM = J * X_ref - X_ref * J
  S = FE.sylvester_solve_rcf(rcf, ΔM)
  @test !isnothing(S)
  @test J * S - S * J == ΔM

  q2 = NLevelSpace(:q1, 2) ⊗ NLevelSpace(:q2, 2)
  s1(i, j) = Transition(q2, :s1, i, j, 1)
  s2(i, j) = Transition(q2, :s2, i, j, 2)
  H_q2 =
    (1 // 2) * (s1(1, 1) - s1(2, 2)) +
    (1 // 3) * (s2(1, 1) - s2(2, 2)) +
    (1 // 4) * (s1(1, 2) + s1(2, 1)) * (s2(1, 2) + s2(2, 1)) +
    (1 // 2) * (s1(1, 2) + s1(2, 1)) * cos(ω * t)
  L_q2 =
    hamiltonian_action(H_q2) +
    (1 // 5) * dissipator(s1(1, 2)) +
    (1 // 7) * dissipator(s2(1, 2))
  res_q2 = floquet_expansion(L_q2, ω, t, GKSLNormalForm(), 5)
  @test all(==(:finite_sylvester), res_q2.completion.factorization.recurrence.methods)
  check_gksl_realization(res_q2)

  lv3 = NLevelSpace(:dfs3, 3)
  t3(i, j) = Transition(lv3, :t, i, j)
  H_dfs =
    (1 // 2) * (t3(1, 1) - t3(3, 3)) +
    (1 // 3) * (t3(1, 2) + t3(2, 1) + t3(2, 3) + t3(3, 2)) * cos(ω * t)
  L_dfs = hamiltonian_action(H_dfs) + (1 // 5) * dissipator(t3(1, 1) - t3(2, 2))
  res_dfs = floquet_expansion(L_dfs, ω, t, GKSLNormalForm(), 4)
  @test all(==(:finite_sylvester), res_dfs.completion.factorization.recurrence.methods)
  check_gksl_realization(res_dfs)
  check_static_similarity(res_dfs, floquet_expansion(L_dfs, ω, t, VanVleck(), 4))

  hw = R[1, 2, 3]
  alg_w = FE.OperatorAlgebra{Q}([FE.level_site(hw)])
  rep_w = FE.AlgebraicLiouvilleRepresentation(alg_w, 1)
  FE.seed_degree_frame!(rep_w, 1)
  e12 = FE.algebra_operator(alg_w, [([1, 2], one(Q))])
  e11 = FE.algebra_operator(alg_w, [([1, 1], one(Q))])
  L0_w =
    -im * (FE.left_action(e11) - FE.right_action(e11)) + FE.sandwich(e12, e12') -
    (1 // 2) * FE.left_action(e12' * e12) - (1 // 2) * FE.right_action(e12' * e12)
  fam_w = FE.FiniteSylvesterFamily(rep_w, L0_w)
  D_mat = FE.level_dissipator_matrix(fam_w.frame_mats[1], fam_w.frame_mats[2], hw)
  D_op = FE.frame_dissipator_unit(rep_w, 1, 2)
  @test D_mat == FE.level_superoperator_matrix(alg_w, D_op, 3)
  M0_hp = FE.sylvester_hp_symmetrize(fam_w.M0, fam_w)
  @test M0_hp == fam_w.M0
end

@testset "Shift-free graded Prosen, SpinSpace order 4, and time-dependent dissipator" begin
  h_th = FockSpace(:thermal)
  a_th = Destroy(h_th, :a)
  H_th = (1 // 2) * a_th' * a_th + (1 // 5) * (a_th^4 + (a_th')^4) * cos(ω * t)
  L_th =
    hamiltonian_action(H_th) + (1 // 2) * dissipator(a_th) + (1 // 2) * dissipator(a_th')
  data_th = FE.native_expansion_data(HoriDeprit(), harmonics(L_th, ω, t), 4, 1)
  @test :prosen_quadratic in data_th.recurrence.methods

  ph_h = PhaseSpace(:herm_jump)
  xh = Position(ph_h, :x)
  ph = Momentum(ph_h, :p)
  H_hh = (1 // 2) * ph * ph + (1 // 2) * xh * xh + (1 // 5) * xh * xh * xh * xh * cos(ω * t)
  L_hh = hamiltonian_action(H_hh) + (1 // 2) * dissipator(xh)
  G_hh = harmonics(L_hh, ω, t)
  low_hh = FE.SQALowering{Complex{Rational{BigInt}}}(G_hh)
  L0_hh = FE.lower_liouvillian(low_hh, G_hh.components[0])
  rep_hh = FE.AlgebraicLiouvilleRepresentation(low_hh.algebra, 1)
  fam_hh = FE.try_build_prosen_family(rep_hh, L0_hh)
  @test !isnothing(fam_hh)
  @test !fam_hh.shifted
  res_hh = floquet_expansion(L_hh, ω, t, GKSLNormalForm(), 5)
  check_gksl_realization(res_hh)

  sp = SpinSpace(:top)
  jx = Spin(sp, :J, 1)
  jz = Spin(sp, :J, 3)
  H_top = (1 // 2) * jz + (1 // 3) * jz * jz + (1 // 4) * jx * cos(ω * t)
  L_top = hamiltonian_action(H_top) + (1 // 5) * dissipator(jz)
  res_top = floquet_expansion(L_top, ω, t, GKSLNormalForm(), 4)
  check_gksl_realization(res_top)

  h_td = FockSpace(:td_kerr)
  a_td = Destroy(h_td, :a)
  H_td =
    (1 // 2) * a_td' * a_td +
    (3 // 10) * a_td' * a_td * a_td' * a_td +
    (2 // 5) * (a_td + a_td') * cos(ω * t)
  L_td = hamiltonian_action(H_td) + (4 // 5 + (1 // 5) * cos(ω * t)) * dissipator(a_td)
  res_td = floquet_expansion(L_td, ω, t, GKSLNormalForm(), 5)
  res_td_bf = floquet_expansion(L_td, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 5)
  @test all(
    same(effective_component(res_td, n), effective_component(res_td_bf, n)) for n in 0:4
  )
  check_gksl_realization(res_td)
  check_gksl_realization(res_td_bf)
  check_static_similarity(res_td, floquet_expansion(L_td, ω, t, VanVleck(), 5))
end

@testset "Symmetry inference and dual-oracle helpers" begin
  R = Rational{BigInt}
  Q = Complex{R}
  alg_2 = FE.OperatorAlgebra{Q}([FE.boson_site(R), FE.boson_site(R)])
  rep_2 = FE.AlgebraicLiouvilleRepresentation(alg_2, 2)
  a1 = FE.algebra_operator(alg_2, [([0, 1, 0, 0], one(Q))])
  a2 = FE.algebra_operator(alg_2, [([0, 0, 0, 1], one(Q))])
  L0_2 = -im * (FE.left_action(a1' * a1 + a2' * a2) - FE.right_action(a1' * a1 + a2' * a2))
  V_bs = -im * (FE.left_action(a1' * a2 + a2' * a1) - FE.right_action(a1' * a2 + a2' * a1))
  FE.ensure_superoperator!(rep_2, L0_2)
  FE.ensure_superoperator!(rep_2, V_bs)
  @test length(FE.infer_u1_charges(alg_2, L0_2)) == 2
  charges, parities = FE.slot_invariant_symmetries(
    rep_2, L0_2, V_bs, zeros(Q, 0, 0), zeros(Q, 0, 0)
  )
  @test length(charges) == 1 && charges[1][1] == charges[1][2]
  @test length(parities) == 1 && parities[1] == [1, 1]

  known_2 = zeros(Q, length(rep_2.frame), length(rep_2.frame))
  known_2[1, 1] = one(Q)
  active_2 = zeros(Q, length(rep_2.frame), 1)
  active_2[1, 1] = one(Q)
  active_2[2, 1] = one(Q)
  c2, p2 = FE.slot_invariant_symmetries(rep_2, L0_2, V_bs, known_2, active_2, known_2)
  @test !isempty(p2) && !isempty(FE.infer_z2_parities(alg_2, L0_2))
  dirs_sym = FE.algebraic_gauge_directions(rep_2, 1, c2, p2)
  @test !isempty(dirs_sym)
  @test FE.native_gauge_metric(rep_2, dirs_sym) ==
    transpose(FE.native_gauge_metric(rep_2, dirs_sym))

  alg = FE.OperatorAlgebra{Q}([FE.boson_site(R)])
  rep = FE.AlgebraicLiouvilleRepresentation(alg, 2)
  a = FE.algebra_operator(alg, [([0, 1], one(Q))])
  L0 =
    -im * (FE.left_action(a' * a) - FE.right_action(a' * a)) + FE.sandwich(a, a') -
    (1 // 2) * FE.left_action(a' * a) - (1 // 2) * FE.right_action(a' * a)
  FE.seed_degree_frame!(rep, 1)
  n = length(rep.frame)
  CV = zeros(Q, n, n)
  CV[1, 1] = one(Q)
  sub = FE.dual_subframe_indices(CV, zeros(Q, n, n), reshape(CV[:, 1], n, 1))
  @test sub == [1]

  imgs, kept = FE.unpack_dual_images(
    [R[1, 2, 3], R[0, 0, 0]], [(1, 1, false), (1, 2, false), (1, 2, true)], 2, Q
  )
  @test length(imgs) == 1 && length(kept) == 1
  @test imgs[1] == Q[1 2 + 3im; 2 - 3im 0]

  sol_sub = FE.ExactStaticSolution{Q,R}(
    R[], reshape(Q[1], 1, 1), reshape(Q[1], 1, 1), reshape(Q[1], 1, 1), R[1], zeros(Q, 1, 0)
  )
  E_res = FE.frame_dissipator_unit(rep, 1, 1)
  step = FE.finish_dual_step(
    rep, L0, E_res, [1], sol_sub, CV, zero(L0), "unit-test", :unit_dual
  )
  @test step.method === :unit_dual && step.E == E_res
end
