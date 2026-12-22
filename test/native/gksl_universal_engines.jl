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

@testset "Universal convex backtracking closes driven Kerr at order 7 with full micromotion" begin
  h = FockSpace(:kerr7)
  a = Destroy(h, :a)
  H = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (4 // 5) * dissipator(a)
  hd = floquet_expansion(L, ω, t, GKSLNormalForm(), 7)
  bf = floquet_expansion(L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 7)
  @test :convex_backtrack in hd.completion.factorization.recurrence.methods
  @test :convex_backtrack in bf.completion.factorization.recurrence.methods
  @test !isempty(micromotion(hd, 6).components)
  @test !isempty(micromotion(bf, 6).components)
  @test all(same(effective_component(hd, n), effective_component(bf, n)) for n in 0:6)
  check_gksl_realization(hd)
  check_gksl_realization(bf)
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
end
