using Test
using LinearAlgebra: Hermitian, I, eigmin
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions
using FloquetExpansions: FloquetExpansions

const FE = FloquetExpansions
const SQA = SecondQuantizedAlgebra

@variables ω::Real t::Real

function same_map(A::SQA.SuperOperator, B::SQA.SuperOperator)
  return iszero(SQA.expand_completeness(SQA.simplify(A - B)))
end

function check_psd_at(expansion, freqs=(3.0, 10.0))
  C = kossakowski(expansion)
  for value in freqs
    num = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C]
    @test eigmin(Hermitian(num)) >= -1.0e-12
  end
end

@testset "Prosen third-quantization engine closes quadratic bosonic systems with explicit micromotion" begin
  mode = FockSpace(:prosen_sq)
  a = Destroy(mode, :a)
  H_sq =
    (1 // 2) * a' * a +
    (1 // 5) * (a * a + a' * a') +
    (1 // 4) * (a' * a * a' * a) * cos(ω * t)
  L_sq = hamiltonian_action(H_sq) + (4 // 5) * dissipator(a) + (1 // 5) * dissipator(a')
  bf_sq = floquet_expansion(L_sq, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 4)
  hd_sq = floquet_expansion(L_sq, ω, t, GKSLNormalForm(; algorithm=HoriDeprit()), 4)
  @test !factorization(bf_sq).recurrence.formal_terminal
  @test !isempty(micromotion(bf_sq).components)
  @test same_map(effective_generator(bf_sq), SQA.SuperOperator(Lindbladian(bf_sq)))
  for n in 0:3
    @test same_map(effective_component(bf_sq, n), effective_component(hd_sq, n))
  end
  check_psd_at(bf_sq)

  H_th = (1 // 2) * a' * a + (2 // 5) * (a' * a * a' * a) * cos(ω * t)
  L_th = hamiltonian_action(H_th) + (4 // 5) * dissipator(a) + (1 // 5) * dissipator(a')
  bf_th = floquet_expansion(L_th, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 5)
  @test !factorization(bf_th).recurrence.formal_terminal
  @test same_map(effective_generator(bf_th), SQA.SuperOperator(Lindbladian(bf_th)))
  check_psd_at(bf_th)

  m1 = FockSpace(:prosen_bs1)
  m2 = FockSpace(:prosen_bs2)
  h = m1 ⊗ m2
  a1 = Destroy(h, :a1, 1)
  a2 = Destroy(h, :a2, 2)
  H_bs =
    (1 // 2) * a1' * a1 +
    (7 // 10) * a2' * a2 +
    (1 // 5) * (a1' * a2 + a2' * a1) +
    (1 // 4) * (a1' * a1 * a2' * a2) * cos(ω * t)
  L_bs = hamiltonian_action(H_bs) + (3 // 5) * dissipator(a1) + (2 // 5) * dissipator(a2)
  bf_bs = floquet_expansion(L_bs, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 4)
  @test !factorization(bf_bs).recurrence.formal_terminal
  @test same_map(effective_generator(bf_bs), SQA.SuperOperator(Lindbladian(bf_bs)))
  check_psd_at(bf_bs)
end

@testset "Frobenius RCF and Bezout Sylvester handle non-triangular, thermal, and Jordan-block systems" begin
  Q = Complex{Rational{BigInt}}
  J_mat = Q[
    2 1 0 0
    0 2 0 0
    0 0 2 0
    0 0 0 5
  ]
  rcf = FE.exact_frobenius_rcf(J_mat)
  @test length(rcf.factors) == 2
  comm = FE.rcf_exact_commutant(rcf)
  @test length(comm) == 6
  for C in comm
    @test J_mat * C == C * J_mat
  end
  S_true = Q[
    0 1 2 3
    4 0 5 6
    7 8 0 9
    1 2 3 0
  ]
  ΔM = J_mat * S_true - S_true * J_mat
  S_sol = FE.sylvester_solve_rcf(rcf, ΔM)
  @test !isnothing(S_sol)
  @test J_mat * S_sol - S_sol * J_mat == ΔM

  q1 = PauliSpace(:rcf_q1)
  q2 = PauliSpace(:rcf_q2)
  h = q1 ⊗ q2
  σx1, σy1, σz1 = Pauli(h, :σ1, 1, 1), Pauli(h, :σ1, 2, 1), Pauli(h, :σ1, 3, 1)
  σx2, σy2, σz2 = Pauli(h, :σ2, 1, 2), Pauli(h, :σ2, 2, 2), Pauli(h, :σ2, 3, 2)
  σm1 = (1 // 2) * (σx1 - im * σy1)
  σp1 = (1 // 2) * (σx1 + im * σy1)
  σm2 = (1 // 2) * (σx2 - im * σy2)
  σp2 = (1 // 2) * (σx2 + im * σy2)

  H_coh =
    (1 // 2) * σz1 +
    (7 // 10) * σz2 +
    (1 // 5) * σx1 * σx2 +
    (1 // 4) * (σx1 + σz2) * cos(ω * t)
  L_coh =
    hamiltonian_action(H_coh) +
    (3 // 5) * dissipator(σm1) +
    (1 // 5) * dissipator(σp1) +
    (2 // 5) * dissipator(σm2) +
    (1 // 10) * dissipator(σp2)
  bf_coh = floquet_expansion(L_coh, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 4)
  hd_coh = floquet_expansion(L_coh, ω, t, GKSLNormalForm(; algorithm=HoriDeprit()), 4)
  @test !factorization(bf_coh).recurrence.formal_terminal
  @test same_map(effective_generator(bf_coh), SQA.SuperOperator(Lindbladian(bf_coh)))
  for n in 0:3
    @test same_map(effective_component(bf_coh, n), effective_component(hd_coh, n))
  end
  check_psd_at(bf_coh)

  H_dfs = (1 // 2) * σz1 + (1 // 2) * σz2 + (1 // 4) * (σx1 + σx2) * cos(ω * t)
  L_dfs = hamiltonian_action(H_dfs) + (3 // 5) * dissipator(σz1 + σz2)
  bf_dfs = floquet_expansion(L_dfs, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 3)
  @test !factorization(bf_dfs).recurrence.formal_terminal
  @test same_map(effective_generator(bf_dfs), SQA.SuperOperator(Lindbladian(bf_dfs)))
  check_psd_at(bf_dfs)
end

@testset "thermal Kerr dephasing, cyclic dispersive, Jaynes-Cummings, and resonant Kerr oracles" begin
  mode = FockSpace(:ext_deph)
  a = Destroy(mode, :a)
  H_dk = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (1 // 4) * (a' * a) * cos(ω * t)
  L_dk =
    hamiltonian_action(H_dk) +
    (4 // 5) * dissipator(a) +
    (1 // 5) * dissipator(a') +
    (1 // 4) * dissipator(a' * a)
  bf_dk = floquet_expansion(L_dk, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 5)
  @test same_map(effective_generator(bf_dk), SQA.SuperOperator(Lindbladian(bf_dk)))
  check_psd_at(bf_dk)
  data_dk = factorization(bf_dk)
  rep_dk = data_dk.representation
  L0_dk = data_dk.recurrence.E[1]
  ladder_dk = FE.extract_thermal_ladder(rep_dk, L0_dk)
  @test ladder_dk.γ_phi == 1 // 4
  S_test_dk = FE.frame_dissipator_unit(
    rep_dk, rep_dk.index[FE.Monomial([1, 1])], rep_dk.index[FE.Monomial([1, 1])]
  )
  @test FE.thermal_invariant_vanishes(ladder_dk, FE.native_commutator(L0_dk, S_test_dk))

  H_res =
    -(3 // 10) * a' * a + (3 // 10) * a' * a * a' * a + (1 // 5) * (a' * a) * cos(ω * t)
  L_res = hamiltonian_action(H_res) + (4 // 5) * dissipator(a)
  bf_res = floquet_expansion(L_res, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 5)
  @test same_map(effective_generator(bf_res), SQA.SuperOperator(Lindbladian(bf_res)))
  check_psd_at(bf_res)

  cav = FockSpace(:cyc_cav)
  qb = PauliSpace(:cyc_qb)
  h = cav ⊗ qb
  ac = Destroy(h, :a, 1)
  σx = Pauli(h, :σ, 1, 2)
  σy = Pauli(h, :σ, 2, 2)
  σz = Pauli(h, :σ, 3, 2)
  σm = (1 // 2) * (σx - im * σy)
  σp = (1 // 2) * (σx + im * σy)

  H_cyc =
    (1 // 2) * ac' * ac +
    (7 // 10) * σz +
    (1 // 5) * ac' * ac * σz +
    (1 // 4) * (ac + ac') * cos(ω * t)
  L_cyc =
    hamiltonian_action(H_cyc) +
    (4 // 5) * dissipator(ac) +
    (3 // 10) * dissipator(σm) +
    (1 // 10) * dissipator(σp)
  bf_cyc = floquet_expansion(L_cyc, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 3)
  @test same_map(effective_generator(bf_cyc), SQA.SuperOperator(Lindbladian(bf_cyc)))
  check_psd_at(bf_cyc)
  data_cyc = factorization(bf_cyc)
  rep_cyc = data_cyc.representation
  L0_cyc = data_cyc.recurrence.E[1]
  ladder_cyc = FE.extract_dispersive_ladder(rep_cyc, L0_cyc)
  @test ladder_cyc.cyclic
  S_test_cyc = FE.frame_dissipator_unit(
    rep_cyc,
    rep_cyc.index[FE.Monomial([1, 1, 0, 0])],
    rep_cyc.index[FE.Monomial([0, 0, 1, 1])],
  )
  comm_cyc = FE.native_commutator(L0_cyc, S_test_cyc)
  @test FE.dispersive_invariant_vanishes(ladder_cyc, comm_cyc, rep_cyc.algebra)

  H_jc =
    (1 // 2) * ac' * ac +
    (7 // 10) * σz +
    (1 // 5) * (ac * σp + ac' * σm) +
    (1 // 4) * (ac' * ac) * cos(ω * t)
  L_jc = hamiltonian_action(H_jc) + (4 // 5) * dissipator(ac) + (1 // 5) * dissipator(σm)
  bf_jc = floquet_expansion(L_jc, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 3)
  @test same_map(effective_generator(bf_jc), SQA.SuperOperator(Lindbladian(bf_jc)))
  check_psd_at(bf_jc)
  data_jc = factorization(bf_jc)
  rep_jc = data_jc.representation
  L0_jc = data_jc.recurrence.E[1]
  ladder_jc = FE.extract_jaynes_cummings_ladder(rep_jc, L0_jc)
  @test ladder_jc.κ == 4 // 5
  @test ladder_jc.γ == 1 // 5
  S_test_jc = FE.frame_dissipator_unit(
    rep_jc, rep_jc.index[FE.Monomial([1, 1, 0, 0])], rep_jc.index[FE.Monomial([0, 0, 1, 1])]
  )
  comm_jc = FE.native_commutator(L0_jc, S_test_jc)
  inv_jc = only(FE.jc_superoperator_invariants(ladder_jc, [comm_jc.terms], rep_jc.algebra))
  @test all(FE.jc_iszero, inv_jc)
  non_comm_jc = FE.frame_dissipator_unit(
    rep_jc, rep_jc.index[FE.Monomial([1, 1, 0, 0])], rep_jc.index[FE.Monomial([1, 1, 0, 0])]
  )
  inv_nonzero = only(
    FE.jc_superoperator_invariants(ladder_jc, [non_comm_jc.terms], rep_jc.algebra)
  )
  @test any(!FE.jc_iszero, inv_nonzero)
end
