using Test
using FloquetExpansions
using LinearAlgebra: eigvals, exp, ishermitian, norm, opnorm
using Random: MersenneTwister
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

const SQA_FM = SecondQuantizedAlgebra

fm_coherent(H) = SQA_FM.SuperOperator(hamiltonian_action(H))
fm_damping(J) = SQA_FM.SuperOperator(dissipator(J))

fm_vanishes(x) = iszero(SQA_FM.simplify(x))
function fm_vanishes(x::SQA_FM.SuperOperator)
  return iszero(SQA_FM.simplify(SQA_FM.expand_completeness(x)))
end
fm_vanishes(G::PeriodicGenerator) = iszero(SQA_FM.simplify(G))

function fm_tomatrices(X::PeriodicGenerator, d::Int, substitutions::AbstractDict)
  return Dict{Int,Matrix{ComplexF64}}(
    l => tomatrix(X[l], d, substitutions) for l in keys(X)
  )
end

function fm_frechet_exp(A::Matrix{ComplexF64}, E::Matrix{ComplexF64})
  d = size(A, 1)
  B = zeros(ComplexF64, 2d, 2d)
  B[1:d, 1:d] = A
  B[1:d, (d + 1):(2d)] = E
  B[(d + 1):(2d), (d + 1):(2d)] = A
  X = exp(B)
  return X[1:d, 1:d], X[1:d, (d + 1):(2d)]
end

function fm_residual(expansion, H, wd_sym, wd_val, d; nt=24)
  substitutions = Dict(wd_sym => wd_val)
  Heff = tomatrix(effective_generator(expansion), d, substitutions)
  Ks = fm_tomatrices(micromotion(expansion), d, substitutions)
  Hs = fm_tomatrices(H, d, substitutions)
  worst = 0.0
  for k in 0:(nt - 1)
    t = 2π * k / (nt * wd_val)
    Kt = zeros(ComplexF64, d, d)
    Kdt = zeros(ComplexF64, d, d)
    Ht = zeros(ComplexF64, d, d)
    for (l, Kl) in Ks
      ph = cis(-l * wd_val * t)
      Kt .+= Kl .* ph
      Kdt .+= Kl .* (-im * l * wd_val * ph)
    end
    for (m, Hm) in Hs
      Ht .+= Hm .* cis(-m * wd_val * t)
    end
    A = -im .* Kt
    expA, L = fm_frechet_exp(A, -im .* Kdt)
    expmA = exp(-A)
    worst = max(worst, opnorm(expmA * Ht * expA .- im .* (expmA * L) .- Heff))
  end
  return worst
end

function fm_fitslope(xs, ys)
  lx, ly = log.(xs), log.(ys)
  mx, my = sum(lx) / length(lx), sum(ly) / length(ly)
  return sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
end

@testset "FloquetMagnus antiderivative fixes K(t0) = 0" begin
  space = FockSpace(:fm_antideriv)
  a = Destroy(space, :a)
  @variables ω_fm_ad::Real t0_fm_ad::Real

  X = PeriodicGenerator(Dict(1 => a, -1 => a', 2 => a * a, -2 => a' * a'), ω_fm_ad)
  for t0 in (0, 1 // 4, t0_fm_ad)
    F = antiderivative(X, FloquetMagnus(t0))
    @test fm_vanishes(derivative(F) - X)
    @test fm_vanishes(F(t0))
  end

  with_avg = X + (a' * a)
  @test_throws ArgumentError antiderivative(with_avg, FloquetMagnus())
end

@testset "FloquetMagnus closed forms orders 0 to 2 and initial-phase dependence" begin
  space = FockSpace(:fm_closed)
  a = Destroy(space, :a)
  @variables ω_fm_cf::Real g_fm_cf::Real ξ_fm_cf::Real t0_fm_cf::Real
  comm = SQA_FM.commutator

  H = PeriodicGenerator(
    Dict(
      0 => 1 * (a' * a),
      1 => g_fm_cf * a,
      -1 => g_fm_cf * a',
      2 => ξ_fm_cf * (a' * a'),
      -2 => ξ_fm_cf * (a * a),
    ),
    ω_fm_cf,
  )
  Ms = [-2, -1, 1, 2]

  vv = floquet_expansion(H, VanVleck(), 3)
  for t0 in (0, t0_fm_cf)
    fm = floquet_expansion(H, FloquetMagnus(t0), 3)
    @test fm_vanishes(effective_component(fm, 0) - H[0])

    phase(m) = iszero(t0) ? 1 : expim(-m * ω_fm_cf * t0)
    expected_H1 =
      sum((1 // m) * comm(H[-m], H[m]) for m in (1, 2)) +
      sum((1 // m) * phase(m) * comm(H[m], H[0]) for m in Ms)
    @test fm_vanishes(effective_component(fm, 1) - ω_fm_cf^(-1) * expected_H1)

    K1_vv_t0 = micromotion(vv, 1)(t0)
    K2_vv_t0 = micromotion(vv, 2)(t0)
    H0 = effective_component(vv, 0)
    H1_vv = effective_component(vv, 1)
    H2_vv = effective_component(vv, 2)
    expected_H2 =
      H2_vv - im * comm(K1_vv_t0, H1_vv) - im * comm(K2_vv_t0, H0) -
      (1 // 2) * comm(K1_vv_t0, comm(K1_vv_t0, H0))
    @test fm_vanishes(effective_component(fm, 2) - expected_H2)

    @test fm_vanishes(micromotion(fm)(t0))
    for n in 1:2
      @test fm_vanishes(micromotion(fm, n)(t0))
    end
  end

  fm0 = floquet_expansion(H, FloquetMagnus(0), 3)
  fm_sym = floquet_expansion(H, FloquetMagnus(t0_fm_cf), 3)
  @test !fm_vanishes(effective_component(fm0, 1) - effective_component(vv, 1))
  @test !fm_vanishes(effective_component(fm_sym, 1) - effective_component(fm0, 1))
end

@testset "HoriDeprit and BlochFeshbach agree for FloquetMagnus Hamiltonians and Liouvillians" begin
  space = PauliSpace(:fm_algorithms)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  @variables ω_fm_alg::Real t0_fm_alg::Real

  H1 = σx + im * σy
  H2 = 2 * σx - im * σz
  H = PeriodicGenerator(Dict(0 => 1 * σz, 1 => H1, -1 => H1', 2 => H2, -2 => H2'), ω_fm_alg)

  @test FloquetMagnus() == FloquetMagnus(0)
  @test typeof(floquet_expansion(H, FloquetMagnus(), 1)) ==
    typeof(floquet_expansion(H, HoriDeprit(FloquetMagnus()), 1))

  for (gauge, ord) in
      ((FloquetMagnus(), 5), (FloquetMagnus(1 // 4), 4), (FloquetMagnus(t0_fm_alg), 4))
    hd = floquet_expansion(H, HoriDeprit(gauge), ord)
    bf = floquet_expansion(H, BlochFeshbach(gauge), ord)
    for n in 0:(ord - 1)
      @test fm_vanishes(effective_component(bf, n) - effective_component(hd, n))
    end
    for n in 1:(ord - 1)
      @test fm_vanishes(micromotion(bf, n) - micromotion(hd, n))
      @test fm_vanishes(micromotion(bf, n)(gauge.t0))
      @test fm_vanishes(micromotion(hd, n)(gauge.t0))
    end
  end

  L = PeriodicGenerator(
    Dict(
      0 => fm_coherent(σz) + fm_damping(σx),
      1 => fm_coherent(σx + σy),
      -1 => fm_damping(σy + σz),
    ),
    ω_fm_alg,
  )
  for gauge in (FloquetMagnus(), FloquetMagnus(t0_fm_alg))
    hd = floquet_expansion(L, HoriDeprit(gauge), 4)
    bf = floquet_expansion(L, BlochFeshbach(gauge), 4)
    for n in 0:3
      @test fm_vanishes(effective_component(bf, n) - effective_component(hd, n))
    end
    for n in 1:3
      @test fm_vanishes(micromotion(bf, n) - micromotion(hd, n))
      @test fm_vanishes(micromotion(bf, n)(gauge.t0))
    end
  end

  leading = floquet_expansion(H, BlochFeshbach(FloquetMagnus()), 1)
  @test fm_vanishes(effective_component(leading, 0) - H[0])
  @test iszero(micromotion(leading))

  nonherm = PeriodicGenerator(Dict(1 => σx, -1 => σy), ω_fm_alg)
  @test fm_vanishes(
    effective_component(floquet_expansion(nonherm, HoriDeprit(FloquetMagnus()), 2), 1) -
    effective_component(floquet_expansion(nonherm, BlochFeshbach(FloquetMagnus()), 2), 1),
  )
  @test_throws ArgumentError floquet_expansion(H, FloquetMagnus(), 0)
end

@testset "FloquetMagnus residual scaling, isospectrality, and static similarity at order 4" begin
  d = 3
  atom = NLevelSpace(:fm_numeric, d)
  @variables ω_fm_num::Real
  H = random_drive(MersenneTwister(0xFA10), atom, d, 2, ω_fm_num)
  wds = [20.0, 40.0, 80.0, 160.0]

  for (gauge, t0_at) in
      ((FloquetMagnus(0), _ -> 0.0), (FloquetMagnus(0.37 / ω_fm_num), wd -> 0.37 / wd))
    for algorithm in (HoriDeprit(gauge), BlochFeshbach(gauge)), N in 2:4
      errs = [
        fm_residual(floquet_expansion(H, algorithm, N), H, ω_fm_num, wd, d) for wd in wds
      ]
      @test fm_fitslope(wds, errs) ≈ -(N - 1) atol = 0.12
      @test issorted(errs; rev=true)
    end

    N = 4
    vv = floquet_expansion(H, HoriDeprit(VanVleck()), N)
    fm = floquet_expansion(H, HoriDeprit(gauge), N)

    similarity_errs = Float64[]
    spectral_errs = Float64[]
    micromotion_errs = Float64[]
    for wd in wds
      subs = Dict(ω_fm_num => wd)
      t0_val = t0_at(wd)
      H_vv = tomatrix(effective_generator(vv), d, subs)
      H_fm = tomatrix(effective_generator(fm), d, subs)
      @test ishermitian(round.(H_fm; digits=12))
      @test opnorm(H_fm - H_vv) > 1e-3 / wd

      K_vv_t0 = tomatrix(micromotion(vv)(t0_val), d, subs)
      U_static = exp(-im .* K_vv_t0)
      push!(similarity_errs, opnorm(H_fm - U_static * H_vv * U_static'))

      ev_vv = sort(real.(eigvals(H_vv)))
      ev_fm = sort(real.(eigvals(H_fm)))
      push!(spectral_errs, norm(ev_fm - ev_vv))

      t_probe = t0_val + 0.23 / wd
      K_vv_t = tomatrix(micromotion(vv)(t_probe), d, subs)
      K_fm_t = tomatrix(micromotion(fm)(t_probe), d, subs)
      push!(micromotion_errs, opnorm(exp(-im .* K_fm_t) - exp(-im .* K_vv_t) * U_static'))
    end
    @test fm_fitslope(wds, similarity_errs) ≈ -N atol = 0.15
    @test fm_fitslope(wds, spectral_errs) <= -(N - 0.2)
    @test fm_fitslope(wds, micromotion_errs) ≈ -N atol = 0.15
  end
end

@testset "FloquetMagnus Liouvillian lifts coherently and completes with Gram" begin
  space = PauliSpace(:fm_open)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  σminus = (1 // 2) * (σx - im * σy)
  @variables ω_fm_open::Real t_fm_open::Real E_fm_open::Real γ_fm_open::Real

  H_sym = (1 // 2) * σz + E_fm_open * cos(ω_fm_open * t_fm_open) * σx
  H_gen = harmonics(H_sym, ω_fm_open, t_fm_open)
  L_coh = PeriodicGenerator(
    Dict(m => fm_coherent(H_gen[m]) for m in keys(H_gen)), ω_fm_open
  )

  for algorithm in (HoriDeprit(FloquetMagnus()), BlochFeshbach(FloquetMagnus()))
    ex_h = floquet_expansion(H_gen, algorithm, 4)
    ex_l = floquet_expansion(L_coh, algorithm, 4)
    for n in 0:3
      @test fm_vanishes(
        effective_component(ex_l, n) - fm_coherent(effective_component(ex_h, n))
      )
    end
  end

  L_open = hamiltonian_action(H_sym) + γ_fm_open * dissipator(σminus)
  frame = JumpBasis(σx, σy, σz)
  hd_cp = positive_completion(
    floquet_expansion(L_open, ω_fm_open, t_fm_open, HoriDeprit(FloquetMagnus()), 2),
    Gram(),
    frame,
  )
  bf_cp = positive_completion(
    floquet_expansion(L_open, ω_fm_open, t_fm_open, BlochFeshbach(FloquetMagnus()), 2),
    Gram(),
    frame,
  )
  @test fm_vanishes(effective_generator(bf_cp) - effective_generator(hd_cp))
end
