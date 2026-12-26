using Test
using LinearAlgebra: I, exp, norm, opnorm
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions

const SQA = SecondQuantizedAlgebra

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

@variables ω_nh::Real t_nh::Real

const nh_qubit = NLevelSpace(:nh_qubit, 2)
nh_σ(i, j) = Transition(nh_qubit, :σ, i, j)
const nh_σz = nh_σ(1, 1) - nh_σ(2, 2)
const nh_σx = nh_σ(1, 2) + nh_σ(2, 1)
const nh_σy = -im * nh_σ(1, 2) + im * nh_σ(2, 1)

function eval_k_nh(expansion, d::Int, ω_val::Float64, phase::Float64)
  K = micromotion(expansion)
  subs = Dict(ω_nh => ω_val)
  M = zeros(ComplexF64, d, d)
  for m in keys(K)
    M .+= cis(-m * phase) .* tomatrix(K[m], d, subs)
  end
  return M
end

function eval_dk_nh(expansion, d::Int, ω_val::Float64, phase::Float64)
  K = micromotion(expansion)
  subs = Dict(ω_nh => ω_val)
  M = zeros(ComplexF64, d, d)
  for m in keys(K)
    M .+= (-im * m * ω_val) * cis(-m * phase) .* tomatrix(K[m], d, subs)
  end
  return M
end

@testset "PT-symmetric drive preserves PT symmetry across all (L, f) gauges" begin
  H_pt =
    (im // 2) * nh_σz + cos(ω_nh * t_nh) * nh_σx + (1 // 3) * cos(2 * ω_nh * t_nh) * nh_σy
  P_mat = ComplexF64[0 1; 1 0]
  subs = Dict(ω_nh => 7.0)
  for gauge in (VanVleck(), FloquetMagnus(), BrillouinWigner(), DesCloizeaux(), Cayley())
    hd = floquet_expansion(H_pt, ω_nh, t_nh, HoriDeprit(gauge), 4)
    bf = floquet_expansion(H_pt, ω_nh, t_nh, BlochFeshbach(gauge), 4)
    @test iszero(SQA.simplify(effective_generator(hd) - effective_generator(bf)))
    Heff = tomatrix(effective_generator(hd), 2, subs)
    @test norm(P_mat * conj(Heff) * P_mat - Heff) < 1e-12
  end
end

@testset "eta-pseudo-Hermitian drive is preserved by odd real gauges and broken by BrillouinWigner" begin
  H_eta =
    (1 // 2) * nh_σz +
    cos(ω_nh * t_nh) * (nh_σ(1, 1) + (1 // 2) * nh_σ(1, 2) + 2 * nh_σ(2, 1)) +
    (1 // 3) * cos(2 * ω_nh * t_nh) * ((-im // 2) * nh_σ(1, 2) + 2im * nh_σ(2, 1))
  η = ComplexF64[4 0; 0 1]
  subs = Dict(ω_nh => 5.0)

  for gauge in (VanVleck(), FloquetMagnus(), DesCloizeaux(), Cayley())
    hd = floquet_expansion(H_eta, ω_nh, t_nh, HoriDeprit(gauge), 4)
    bf = floquet_expansion(H_eta, ω_nh, t_nh, BlochFeshbach(gauge), 4)
    @test iszero(SQA.simplify(effective_generator(hd) - effective_generator(bf)))
    Heff = tomatrix(effective_generator(hd), 2, subs)
    @test norm(η * Heff - Heff' * η) < 1e-12
  end

  bw = floquet_expansion(H_eta, ω_nh, t_nh, BlochFeshbach(BrillouinWigner()), 4)
  Heff_bw = tomatrix(effective_generator(bw), 2, subs)
  @test norm(η * Heff_bw - Heff_bw' * η) > 1e-3
end

@testset "biorthogonal DesCloizeaux and Cayley satisfy gauge conditions and Floquet residual on non-Hermitian 3x3 drive" begin
  qutrit = NLevelSpace(:nh_qutrit, 3)
  E(i, j) = Transition(qutrit, :E, i, j)
  H0 = (1 // 2) * E(1, 1) + (im // 3) * E(2, 2) - (1 // 4) * E(3, 3) + (1 // 5) * E(1, 3)
  H1 = E(1, 2) + (1 // 2) * E(2, 3) + (im // 3) * E(3, 1)
  Hm1 = (1 // 3) * E(2, 1) + E(3, 2) - (1 // 4) * E(1, 3)
  H2 = (1 // 2) * E(1, 3) - (im // 2) * E(2, 1)
  Hm2 = (1 // 4) * E(3, 1) + (1 // 3) * E(1, 2)
  G = PeriodicGenerator(Dict(0 => H0, 1 => H1, -1 => Hm1, 2 => H2, -2 => Hm2), ω_nh)

  dc_hd = floquet_expansion(G, HoriDeprit(DesCloizeaux()), 4)
  dc_bf = floquet_expansion(G, BlochFeshbach(DesCloizeaux()), 4)
  cy_hd = floquet_expansion(G, HoriDeprit(Cayley()), 4)
  cy_bf = floquet_expansion(G, BlochFeshbach(Cayley()), 4)
  @test iszero(SQA.simplify(effective_generator(dc_hd) - effective_generator(dc_bf)))
  @test iszero(SQA.simplify(effective_generator(cy_hd) - effective_generator(cy_bf)))

  phases = [2π * k / 17 for k in 0:16]
  H_mats = [(m, tomatrix(G[m], 3, Dict())) for m in keys(G)]

  function floquet_residual(expansion, ω_val)
    Heff = tomatrix(effective_generator(expansion), 3, Dict(ω_nh => ω_val))
    worst = 0.0
    for φ in phases
      Ht = sum(M .* cis(-m * φ) for (m, M) in H_mats)
      K = eval_k_nh(expansion, 3, ω_val, φ)
      P = exp(-im * K)
      h = 1e-6
      dP =
        (
          exp(-im * eval_k_nh(expansion, 3, ω_val, φ + ω_val * h)) -
          exp(-im * eval_k_nh(expansion, 3, ω_val, φ - ω_val * h))
        ) / (2h)
      res = opnorm(im * dP + P * Heff - Ht * P)
      worst = max(worst, res)
    end
    return worst
  end

  for (expansion, cond_fn) in (
    (dc_bf, X -> (exp(X) - exp(-X)) / 2), (cy_bf, X -> 2 * (exp(X) - I) * inv(exp(X) + I))
  )
    r1 = floquet_residual(expansion, 40.0)
    r2 = floquet_residual(expansion, 80.0)
    @test 7.5 < r1 / r2 < 8.5
    avg_cond =
      sum(cond_fn(-im * eval_k_nh(expansion, 3, 40.0, φ)) for φ in phases) / length(phases)
    @test opnorm(avg_cond) < 1e-6
  end
end

@testset "non-Hermitian no-jump Hamiltonian matches PeriodMap no_jump_frame" begin
  H_drive = (1 // 2) * nh_σz + cos(ω_nh * t_nh) * nh_σx
  J = nh_σ(1, 2)
  γ_rate = 1 // 5
  H_nojump = H_drive - (im * γ_rate / 2) * (J' * J)
  Φ = period_map(hamiltonian_action(H_drive) + γ_rate * dissipator(J), ω_nh, t_nh)
  lowering = first(
    FloquetExpansions.period_map_scalars(Φ.generator, Complex{Rational{BigInt}})
  )
  zero_el = zero(FloquetExpansions.algebra_identity(lowering.algebra))
  Q = FloquetExpansions.no_jump_generator(
    FloquetExpansions.lower_harmonics(lowering, Φ.hamiltonian),
    FloquetExpansions.lowered_channels(lowering, Φ),
    zero_el,
  )
  subs = Dict(ω_nh => 7.0)
  for gauge in (VanVleck(), FloquetMagnus(), BrillouinWigner(), DesCloizeaux(), Cayley())
    ex = floquet_expansion(H_nojump, ω_nh, t_nh, BlochFeshbach(gauge), 4)
    frame = FloquetExpansions.no_jump_frame(BlochFeshbach(gauge), Q, 3)
    lift = FloquetExpansions.CoefficientLift(
      lowering, FloquetExpansions.ExactCoefficients()
    )
    Q_eff_sqa = sum(
      FloquetExpansions.reattach(
        FloquetExpansions.lift_operator(lift, frame.effective[n + 1]), ω_nh, n
      ) for n in 0:3
    )
    M_ex = -im * tomatrix(effective_generator(ex), 2, subs)
    M_frame = tomatrix(Q_eff_sqa, 2, subs)
    @test norm(M_ex - M_frame) < 1e-12
  end
end

@testset "exceptional point Jordan block expands cleanly and Lindbladian still requires Hermitian H" begin
  H_ep = nh_σ(1, 2) + cos(ω_nh * t_nh) * nh_σz
  for gauge in (VanVleck(), FloquetMagnus(), BrillouinWigner(), DesCloizeaux(), Cayley())
    hd = floquet_expansion(H_ep, ω_nh, t_nh, HoriDeprit(gauge), 3)
    bf = floquet_expansion(H_ep, ω_nh, t_nh, BlochFeshbach(gauge), 3)
    @test iszero(SQA.simplify(effective_generator(hd) - effective_generator(bf)))
    @test iszero(SQA.simplify(effective_component(hd, 0) - nh_σ(1, 2)))
  end

  bad_H = (im // 2) * nh_σz + cos(ω_nh * t_nh) * nh_σx
  @test_throws ArgumentError floquet_expansion(
    hamiltonian_action(bad_H) + (1 // 5) * dissipator(nh_σ(1, 2)), ω_nh, t_nh, VanVleck(), 2
  )
  @test_throws ArgumentError period_map(
    hamiltonian_action(bad_H) + (1 // 5) * dissipator(nh_σ(1, 2)), ω_nh, t_nh
  )
end
