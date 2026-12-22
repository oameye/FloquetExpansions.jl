using Test
using Symbolics: Symbolics, @variables
using FloquetExpansions
using FloquetExpansions: FloquetExpansions

const FE = FloquetExpansions
const SQA = FE.SQA

@variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real γ::Real κd::Real κu::Real

function evaluated_map(L::SQA.SuperOperator, rules)
  return Dict(
    (string(SQA.left_operator(term)), string(SQA.right_operator(term))) =>
      SQA.substitute(c, rules) for (term, c) in L
  )
end

function maps_agree(symbolic::SQA.SuperOperator, numeric::SQA.SuperOperator, rules)
  x = evaluated_map(symbolic, rules)
  y = evaluated_map(numeric, Dict(ω => rules[ω]))
  vanishing = zero(SQA.CNum)
  return all(
    iszero(SQA.simplify(get(x, k, vanishing) - get(y, k, vanishing))) for
    k in union(keys(x), keys(y))
  )
end

@testset "Tiered exact positivity on the positive orthant" begin
  p1 = FE.parameter_variable(1)
  p2 = FE.parameter_variable(2)
  p3 = FE.parameter_variable(3)

  @test FE.exact_sign(p1^2 - 2 * p1 + 2) == 1
  @test FE.exact_sign(-(p1^2 - 2 * p1 + 2)) == -1
  @test_throws FE.ParameterSignError FE.exact_sign(p1^2 - 3 * p1 + 2)

  @test FE.exact_sign(p1^2 - p1 * p2 + p2^2) == 1
  @test FE.exact_sign(3 * p1^2 - 2 * p1 * p2 + 3 * p2^2) == 1
  @test FE.exact_sign(p1^3 + p2^3 + p3^3 - p1 * p2 * p3) == 1
  @test_throws FE.ParameterSignError FE.exact_sign(p1 - p2)
  @test_throws FE.ParameterSignError FE.exact_sign(p1^2 - 3 * p1 * p2 + p2^2)

  maj = FE.exact_scalar_majorant(p1 - 2 * p2)
  @test FE.exact_sign(maj) == 1
  @test maj == p1 + 2 * p2

  @test_throws DivideError FE.ParameterScalar(0) / FE.ParameterScalar(0)
  @test FE.exact_sign(p1^2 - p1 * p2 + p2^2 + p1 + p2) == 1
  @test FE.exact_sign((1 // 10^15) * (p1^2 - p1 * p2 + p2^2)) == 1
  @test FE.exact_sign(p1^2 - p1 * p2 + p2^2 + p1^3 + p2^3) == 1
end

@testset "Symbolic 3-level FiniteSylvester order 4 via tight-ring Bareiss" begin
  lv3 = NLevelSpace(:sym3, 3)
  t3(i, j) = Transition(lv3, :t, i, j)
  H3 =
    Δ * (t3(1, 1) - t3(3, 3)) + F * (t3(1, 2) + t3(2, 1) + t3(2, 3) + t3(3, 2)) * cos(ω * t)
  L3 = hamiltonian_action(H3) + κ * dissipator(t3(1, 1) - t3(2, 2))
  sym3 = floquet_expansion(L3, ω, t, GKSLNormalForm(), 4)
  point3 = Dict(Δ => 1 // 2, F => 1 // 3, κ => 1 // 5, ω => 7)
  H3_n =
    point3[Δ] * (t3(1, 1) - t3(3, 3)) +
    point3[F] * (t3(1, 2) + t3(2, 1) + t3(2, 3) + t3(3, 2)) * cos(ω * t)
  L3_n = hamiltonian_action(H3_n) + point3[κ] * dissipator(t3(1, 1) - t3(2, 2))
  num3 = floquet_expansion(L3_n, ω, t, GKSLNormalForm(), 4)
  for n in 0:3
    @test maps_agree(effective_component(sym3, n), effective_component(num3, n), point3)
  end
end

@testset "Simplicial linear cone assumptions in symbolic GKSLNormalForm" begin
  h = FockSpace(:cone_cavity)
  a = Destroy(h, :a)
  H = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (κ - γ) * dissipator(a)

  gauge = GKSLNormalForm(; assumptions=(κ - γ,))
  @test gauge == GKSLNormalForm(; assumptions=(κ - γ,))
  sym = floquet_expansion(L, ω, t, gauge, 5)

  point = Dict(Δ => 3 // 7, χ => 2 // 9, F => 5 // 11, κ => 7 // 5, γ => 2 // 5, ω => 13)
  H_num = point[Δ] * a' * a + point[χ] * a' * a * a' * a + point[F] * (a + a') * cos(ω * t)
  L_num = hamiltonian_action(H_num) + (point[κ] - point[γ]) * dissipator(a)
  num = floquet_expansion(L_num, ω, t, GKSLNormalForm(), 5)

  for n in 0:4
    @test maps_agree(effective_component(sym, n), effective_component(num, n), point)
  end
  conds = positivity_conditions(sym)
  @test any(c -> iszero(SQA.simplify(c - convert(SQA.CNum, κ - γ))), conds)

  L_thermal = hamiltonian_action(H) + κd * dissipator(a) + κu * dissipator(a')
  sym_th = floquet_expansion(L_thermal, ω, t, GKSLNormalForm(; assumptions=(κd - κu,)), 4)
  @test any(
    c -> iszero(SQA.simplify(c - convert(SQA.CNum, κd - κu))), positivity_conditions(sym_th)
  )

  L_red = hamiltonian_action(H) + κ * dissipator(a)
  sym_red = floquet_expansion(
    L_red, ω, t, GKSLNormalForm(; negative=(Δ,), assumptions=(-Δ - 2 * χ,)), 4
  )
  @test any(
    c -> iszero(SQA.simplify(c - convert(SQA.CNum, -Δ - 2 * χ))),
    positivity_conditions(sym_red),
  )
end

@testset "Simplicial cone assumption validation" begin
  h = FockSpace(:cone_err)
  a = Destroy(h, :a)
  H = Δ * a' * a + F * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (κ - γ) * dissipator(a)

  @test_throws "linear in the parameters" floquet_expansion(
    L, ω, t, GKSLNormalForm(; assumptions=(κ^2 - γ,)), 3
  )
  @test_throws "homogeneous linear combination" floquet_expansion(
    L, ω, t, GKSLNormalForm(; assumptions=(κ - 1,)), 3
  )
  @test_throws "does not occur in the generator" floquet_expansion(
    L, ω, t, GKSLNormalForm(; assumptions=(κ - κd,)), 3
  )
  @test_throws "drive frequency" floquet_expansion(
    L, ω, t, GKSLNormalForm(; assumptions=(κ - ω,)), 3
  )
  @test_throws "linearly independent" floquet_expansion(
    L, ω, t, GKSLNormalForm(; assumptions=(κ - γ, γ - κ)), 3
  )
end
