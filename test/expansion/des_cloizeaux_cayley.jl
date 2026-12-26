using Test
using FloquetExpansions
using LinearAlgebra: I, eigvals, exp, ishermitian, norm, opnorm, sqrt
using Random: MersenneTwister
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

const SQA_DC = SecondQuantizedAlgebra

dc_coherent(H) = SQA_DC.SuperOperator(hamiltonian_action(H))
dc_damping(J) = SQA_DC.SuperOperator(dissipator(J))

dc_vanishes(x) = iszero(SQA_DC.simplify(x))
function dc_vanishes(x::SQA_DC.SuperOperator)
  return iszero(SQA_DC.simplify(SQA_DC.expand_completeness(x)))
end
dc_vanishes(G::PeriodicGenerator) = iszero(SQA_DC.simplify(G))

function dc_tomatrices(X::PeriodicGenerator, d::Int, substitutions::AbstractDict)
  return Dict{Int,Matrix{ComplexF64}}(
    l => tomatrix(X[l], d, substitutions) for l in keys(X)
  )
end

function dc_frechet_exp(A::Matrix{ComplexF64}, E::Matrix{ComplexF64})
  d = size(A, 1)
  B = zeros(ComplexF64, 2d, 2d)
  B[1:d, 1:d] = A
  B[1:d, (d + 1):(2d)] = E
  B[(d + 1):(2d), (d + 1):(2d)] = A
  X = exp(B)
  return X[1:d, 1:d], X[1:d, (d + 1):(2d)]
end

function dc_residual(expansion, H, wd_sym, wd_val, d; nt=24)
  substitutions = Dict(wd_sym => wd_val)
  Heff = tomatrix(effective_generator(expansion), d, substitutions)
  Ks = dc_tomatrices(micromotion(expansion), d, substitutions)
  Hs = dc_tomatrices(H, d, substitutions)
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
    expA, L = dc_frechet_exp(A, -im .* Kdt)
    expmA = exp(-A)
    worst = max(worst, opnorm(expmA * Ht * expA .- im .* (expmA * L) .- Heff))
  end
  return worst
end

function dc_fitslope(xs, ys)
  lx, ly = log.(xs), log.(ys)
  mx, my = sum(lx) / length(lx), sum(ly) / length(ly)
  return sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
end

function dc_numeric(coefficient, substitutions)
  value = Symbolics.substitute(SQA_DC.to_num(coefficient), substitutions)
  return complex(
    Float64(Symbolics.value(real(value))), Float64(Symbolics.value(imag(value)))
  )
end

function dc_superoperator(L::SQA_DC.SuperOperator, d::Int, substitutions)
  S = zeros(ComplexF64, d^2, d^2)
  for (term, coefficient) in L
    left_matrix = tomatrix(SQA_DC.left_operator(term), d, substitutions)
    right_matrix = tomatrix(SQA_DC.right_operator(term), d, substitutions)
    S .+=
      dc_numeric(coefficient, substitutions) .* kron(transpose(right_matrix), left_matrix)
  end
  return S
end

struct MidpointTestGauge <: Gauge end
function FloquetExpansions.gauge_series_kind(::MidpointTestGauge)
  return FloquetExpansions.LieSeriesGauge()
end
function FloquetExpansions.gauge_harmonic_weight(::MidpointTestGauge, m::Int)
  return iseven(m) ? 1 // 1 : 0 // 1
end

@testset "DesCloizeaux and Cayley match VanVleck through order 2 and diverge with exact order-3 shifts" begin
  space = PauliSpace(:dc_exact)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  @variables ω_dc::Real

  H = PeriodicGenerator(
    Dict(0 => 1 * σz, 1 => 1 * σx, -1 => 1 * σx, 2 => im * σy, -2 => -im * σy), ω_dc
  )

  vv = floquet_expansion(H, BlochFeshbach(VanVleck()), 4)
  dc_bf = floquet_expansion(H, BlochFeshbach(DesCloizeaux()), 4)
  dc_hd = floquet_expansion(H, HoriDeprit(DesCloizeaux()), 4)
  cy_bf = floquet_expansion(H, BlochFeshbach(Cayley()), 4)
  cy_hd = floquet_expansion(H, HoriDeprit(Cayley()), 4)

  for n in 0:2
    @test dc_vanishes(effective_component(dc_bf, n) - effective_component(vv, n))
    @test dc_vanishes(effective_component(cy_bf, n) - effective_component(vv, n))
  end

  @test dc_vanishes(
    effective_component(dc_bf, 3) - effective_component(vv, 3) + (1 // 3) * ω_dc^(-3) * σx
  )
  @test dc_vanishes(
    effective_component(cy_bf, 3) - effective_component(vv, 3) - (1 // 6) * ω_dc^(-3) * σx
  )

  for n in 0:3
    @test dc_vanishes(effective_component(dc_bf, n) - effective_component(dc_hd, n))
    @test dc_vanishes(effective_component(cy_bf, n) - effective_component(cy_hd, n))
  end
  for n in 1:3
    @test dc_vanishes(micromotion(dc_bf, n) - micromotion(dc_hd, n))
    @test dc_vanishes(micromotion(cy_bf, n) - micromotion(cy_hd, n))
  end

  @test typeof(floquet_expansion(H, DesCloizeaux(), 1)) ==
    typeof(floquet_expansion(H, HoriDeprit(DesCloizeaux()), 1))
  @test typeof(floquet_expansion(H, Cayley(), 1)) ==
    typeof(floquet_expansion(H, HoriDeprit(Cayley()), 1))

  X_osc = PeriodicGenerator(Dict(1 => 1 * σx, -1 => 1 * σx), ω_dc)
  @test_throws ArgumentError antiderivative(X_osc, BrillouinWigner())
  @test_throws ArgumentError antiderivative(X_osc, DesCloizeaux())
  @test_throws ArgumentError antiderivative(X_osc, Cayley())
end

@testset "DesCloizeaux and Cayley HD == BF for order-5 Hamiltonians and order-4 Liouvillians" begin
  space = PauliSpace(:dc_alg)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  @variables ω_dc_alg::Real

  H1 = σx + im * σy
  H2 = 2 * σx - im * σz
  H = PeriodicGenerator(Dict(0 => 1 * σz, 1 => H1, -1 => H1', 2 => H2, -2 => H2'), ω_dc_alg)

  for gauge in (DesCloizeaux(), Cayley())
    hd = floquet_expansion(H, HoriDeprit(gauge), 5)
    bf = floquet_expansion(H, BlochFeshbach(gauge), 5)
    for n in 0:4
      @test dc_vanishes(effective_component(bf, n) - effective_component(hd, n))
      @test dc_vanishes(effective_component(bf, n) - adjoint(effective_component(bf, n)))
    end
    for n in 1:4
      @test dc_vanishes(micromotion(bf, n) - micromotion(hd, n))
    end
  end

  L = PeriodicGenerator(
    Dict(
      0 => dc_coherent(σz) + dc_damping(σx),
      1 => dc_coherent(σx + σy),
      -1 => dc_damping(σy + σz),
      2 => dc_coherent(σy),
      -2 => dc_damping(σz),
    ),
    ω_dc_alg,
  )
  for gauge in (DesCloizeaux(), Cayley())
    hd = floquet_expansion(L, HoriDeprit(gauge), 4)
    bf = floquet_expansion(L, BlochFeshbach(gauge), 4)
    for n in 0:3
      @test dc_vanishes(effective_component(bf, n) - effective_component(hd, n))
    end
    for n in 1:3
      @test dc_vanishes(micromotion(bf, n) - micromotion(hd, n))
    end
  end

  # Custom linear (L, f) gauge via trait protocol alone
  hd_mid = floquet_expansion(H, HoriDeprit(MidpointTestGauge()), 4)
  bf_mid = floquet_expansion(H, BlochFeshbach(MidpointTestGauge()), 4)
  for n in 0:3
    @test dc_vanishes(effective_component(bf_mid, n) - effective_component(hd_mid, n))
  end
  for n in 1:3
    @test dc_vanishes(micromotion(bf_mid, n) - micromotion(hd_mid, n))
    K_n = micromotion(bf_mid, n)
    @test dc_vanishes(sum(K_n[m] for m in keys(K_n) if iseven(m)))
    @test maxcoeff(SQA_DC.simplify(K_n(0) + K_n(π / ω_dc_alg)), Dict(ω_dc_alg => 1.0)) <
      1e-13
  end
end

@testset "DesCloizeaux and Cayley finite-dimensional gauge conditions, Hermiticity, and polar identity" begin
  d = 3
  atom = NLevelSpace(:dc_numeric, d)
  @variables ω_dc_num::Real
  H = random_drive(MersenneTwister(0xDC01), atom, d, 2, ω_dc_num)
  wds = [20.0, 40.0, 80.0, 160.0]

  for gauge in (DesCloizeaux(), Cayley()),
    algorithm in (HoriDeprit(gauge), BlochFeshbach(gauge)),
    N in 2:4

    errs = [
      dc_residual(floquet_expansion(H, algorithm, N), H, ω_dc_num, wd, d) for wd in wds
    ]
    @test dc_fitslope(wds, errs) ≈ -(N - 1) atol = 0.12
    @test issorted(errs; rev=true)
  end

  N = 4
  vv = floquet_expansion(H, BlochFeshbach(VanVleck()), N)
  bw = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), N)
  dc = floquet_expansion(H, BlochFeshbach(DesCloizeaux()), N)
  cy = floquet_expansion(H, BlochFeshbach(Cayley()), N)

  sinh_errs = Float64[]
  polar_errs = Float64[]
  cayley_errs = Float64[]
  dc_spec_errs = Float64[]
  cy_spec_errs = Float64[]
  for wd in wds
    subs = Dict(ω_dc_num => wd)
    H_vv = tomatrix(effective_generator(vv), d, subs)
    H_bw = tomatrix(effective_generator(bw), d, subs)
    H_dc = tomatrix(effective_generator(dc), d, subs)
    H_cy = tomatrix(effective_generator(cy), d, subs)

    @test ishermitian(round.(H_dc; digits=12))
    @test ishermitian(round.(H_cy; digits=12))
    @test opnorm(H_dc - H_vv) > 1e-4 / wd^3
    @test opnorm(H_cy - H_vv) > 1e-4 / wd^3

    Ks_bw = dc_tomatrices(micromotion(bw), d, subs)
    Ks_dc = dc_tomatrices(micromotion(dc), d, subs)
    Ks_cy = dc_tomatrices(micromotion(cy), d, subs)
    nt = 32
    S = zeros(ComplexF64, d, d)
    avg_sinh = zeros(ComplexF64, d, d)
    avg_cayley = zeros(ComplexF64, d, d)
    Id = Matrix{ComplexF64}(I, d, d)
    for k in 0:(nt - 1)
      t = 2π * k / (nt * wd)
      K_bw = sum(Kl .* cis(-l * wd * t) for (l, Kl) in Ks_bw; init=zeros(ComplexF64, d, d))
      K_dc = sum(Kl .* cis(-l * wd * t) for (l, Kl) in Ks_dc; init=zeros(ComplexF64, d, d))
      K_cy = sum(Kl .* cis(-l * wd * t) for (l, Kl) in Ks_cy; init=zeros(ComplexF64, d, d))
      Ω = exp(-im .* K_bw)
      S .+= Ω' * Ω
      M_dc = exp(-im .* K_dc)
      avg_sinh .+= (M_dc - inv(M_dc)) ./ 2
      M_cy = exp(-im .* K_cy)
      avg_cayley .+= 2 .* (M_cy - Id) * inv(M_cy + Id)
    end
    S ./= nt
    avg_sinh ./= nt
    avg_cayley ./= nt

    S_half = sqrt(S)
    push!(polar_errs, opnorm(H_dc - S_half * H_bw * inv(S_half)))
    push!(sinh_errs, opnorm(avg_sinh))
    push!(cayley_errs, opnorm(avg_cayley))

    ev_vv = sort(real.(eigvals(H_vv)))
    push!(dc_spec_errs, norm(sort(real.(eigvals(H_dc))) - ev_vv))
    push!(cy_spec_errs, norm(sort(real.(eigvals(H_cy))) - ev_vv))
  end

  @test dc_fitslope(wds, polar_errs) ≈ -N atol = 0.15
  @test dc_fitslope(wds, sinh_errs) ≈ -N atol = 0.15
  @test dc_fitslope(wds, cayley_errs) ≈ -N atol = 0.15
  @test dc_fitslope(wds, dc_spec_errs) <= -(N - 0.2)
  @test dc_fitslope(wds, cy_spec_errs) <= -(N - 0.2)
end

@testset "DesCloizeaux and Cayley Liouvillians preserve TP, HP, spectrum, and gauge conditions" begin
  atom = NLevelSpace(:dc_open, 2)
  σm = SQA_DC.Transition(atom, :σ, 1, 2)
  σp = SQA_DC.Transition(atom, :σ, 2, 1)
  σz = SQA_DC.Transition(atom, :σ, 2, 2) - SQA_DC.Transition(atom, :σ, 1, 1)
  σx = σm + σp
  @variables ω_dc_o::Real t_dc_o::Real

  L_open =
    hamiltonian_action(
      (1 // 2) * σz +
      (3 // 5) * cos(ω_dc_o * t_dc_o) * σx +
      (2 // 5) * sin(2 * ω_dc_o * t_dc_o) * σz,
    ) + (2 // 5) * dissipator(σm)

  vv = floquet_expansion(L_open, ω_dc_o, t_dc_o, BlochFeshbach(VanVleck()), 4)
  subs = Dict(ω_dc_o => 30.0)
  S_vv = dc_superoperator(effective_generator(vv), 2, subs)
  ev_vv = sort(eigvals(S_vv); by=z -> (round(real(z); digits=6), imag(z)))
  tr_vec = vec(Matrix{ComplexF64}(I, 2, 2))'
  rng = MersenneTwister(0xDC02)
  M = randn(rng, ComplexF64, 2, 2)
  Id4 = Matrix{ComplexF64}(I, 4, 4)

  for gauge in (DesCloizeaux(), Cayley())
    ex = floquet_expansion(L_open, ω_dc_o, t_dc_o, BlochFeshbach(gauge), 4)
    S_g = dc_superoperator(effective_generator(ex), 2, subs)

    @test norm(tr_vec * S_g) < 1e-12
    @test opnorm(reshape(S_g * vec(M'), 2, 2) - reshape(S_g * vec(M), 2, 2)') < 1e-12

    ev_g = sort(eigvals(S_g); by=z -> (round(real(z); digits=6), imag(z)))
    @test norm(ev_g - ev_vv) < 1e-6

    Ks_l = Dict(
      l => dc_superoperator(micromotion(ex)[l], 2, subs) for l in keys(micromotion(ex))
    )
    nt = 32
    avg_cond = zeros(ComplexF64, 4, 4)
    for k in 0:(nt - 1)
      t = 2π * k / (nt * 30.0)
      Kt = sum(Kl .* cis(-l * 30.0 * t) for (l, Kl) in Ks_l; init=zeros(ComplexF64, 4, 4))
      Mt = exp(Kt)
      if gauge isa DesCloizeaux
        avg_cond .+= (Mt - inv(Mt)) ./ 2
      else
        avg_cond .+= 2 .* (Mt - Id4) * inv(Mt + Id4)
      end
    end
    avg_cond ./= nt
    @test opnorm(avg_cond) < 1e-5
  end
end
