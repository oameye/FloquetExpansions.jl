using Test
using FloquetExpansions
using LinearAlgebra: I, eigvals, exp, ishermitian, norm, opnorm, tr
using Random: MersenneTwister
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

const SQA_BW = SecondQuantizedAlgebra

bw_coherent(H) = SQA_BW.SuperOperator(hamiltonian_action(H))
bw_damping(J) = SQA_BW.SuperOperator(dissipator(J))

bw_vanishes(x) = iszero(SQA_BW.simplify(x))
function bw_vanishes(x::SQA_BW.SuperOperator)
  return iszero(SQA_BW.simplify(SQA_BW.expand_completeness(x)))
end
bw_vanishes(G::PeriodicGenerator) = iszero(SQA_BW.simplify(G))

function bw_tomatrices(X::PeriodicGenerator, d::Int, substitutions::AbstractDict)
  return Dict{Int,Matrix{ComplexF64}}(
    l => tomatrix(X[l], d, substitutions) for l in keys(X)
  )
end

function bw_frechet_exp(A::Matrix{ComplexF64}, E::Matrix{ComplexF64})
  d = size(A, 1)
  B = zeros(ComplexF64, 2d, 2d)
  B[1:d, 1:d] = A
  B[1:d, (d + 1):(2d)] = E
  B[(d + 1):(2d), (d + 1):(2d)] = A
  X = exp(B)
  return X[1:d, 1:d], X[1:d, (d + 1):(2d)]
end

function bw_residual(expansion, H, wd_sym, wd_val, d; nt=24)
  substitutions = Dict(wd_sym => wd_val)
  Heff = tomatrix(effective_generator(expansion), d, substitutions)
  Ks = bw_tomatrices(micromotion(expansion), d, substitutions)
  Hs = bw_tomatrices(H, d, substitutions)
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
    expA, L = bw_frechet_exp(A, -im .* Kdt)
    expmA = exp(-A)
    worst = max(worst, opnorm(expmA * Ht * expA .- im .* (expmA * L) .- Heff))
  end
  return worst
end

function bw_time_average_exp(Ks, wd_val, d; nt=32, phase=-im)
  avg = zeros(ComplexF64, d, d)
  for k in 0:(nt - 1)
    t = 2π * k / (nt * wd_val)
    Kt = zeros(ComplexF64, d, d)
    for (l, Kl) in Ks
      Kt .+= Kl .* cis(-l * wd_val * t)
    end
    avg .+= exp(phase .* Kt)
  end
  return avg ./ nt
end

function bw_fitslope(xs, ys)
  lx, ly = log.(xs), log.(ys)
  mx, my = sum(lx) / length(lx), sum(ly) / length(ly)
  return sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
end

function bw_numeric(coefficient, substitutions)
  value = Symbolics.substitute(SQA_BW.to_num(coefficient), substitutions)
  return complex(
    Float64(Symbolics.value(real(value))), Float64(Symbolics.value(imag(value)))
  )
end

function bw_superoperator(L::SQA_BW.SuperOperator, d::Int, substitutions)
  S = zeros(ComplexF64, d^2, d^2)
  for (term, coefficient) in L
    left_matrix = tomatrix(SQA_BW.left_operator(term), d, substitutions)
    right_matrix = tomatrix(SQA_BW.right_operator(term), d, substitutions)
    S .+=
      bw_numeric(coefficient, substitutions) .* kron(transpose(right_matrix), left_matrix)
  end
  return S
end

@testset "BrillouinWigner matches Mikami Eq. (23) through order 3 and is non-Hermitian at order 2" begin
  space = FockSpace(:bw_mikami)
  a = Destroy(space, :a)
  @variables ω_bw::Real

  H1 = a + a' * a'
  H2 = a * a
  H = PeriodicGenerator(Dict(0 => a' * a, 1 => H1, -1 => H1', 2 => H2, -2 => H2'), ω_bw)
  nonzero_harmonics = filter(!iszero, collect(keys(H)))
  all_n2 = [m for m in -4:4 if m != 0]

  expected_1 = sum((1 // m) * H[-m] * H[m] for m in nonzero_harmonics)
  expected_2 =
    sum(
      (1 // (m * n)) * H[-m] * H[m - n] * H[n] for
      m in nonzero_harmonics, n in nonzero_harmonics
    ) - sum((1 // m^2) * H[-m] * H[m] * H[0] for m in nonzero_harmonics)
  expected_3 =
    sum(
      (1 // (n1 * n2 * n3)) * H[-n1] * H[n1 - n2] * H[n2 - n3] * H[n3] for
      n1 in nonzero_harmonics, n2 in all_n2, n3 in nonzero_harmonics
    ) + sum((1 // n1^3) * H[-n1] * H[n1] * H[0] * H[0] for n1 in nonzero_harmonics) - sum(
      (1 // (n1^2 * n2)) * H[-n1] * H[n1] * H[-n2] * H[n2] for
      n1 in nonzero_harmonics, n2 in nonzero_harmonics
    ) - sum(
      ((1 // n1) + (1 // n2)) * (1 // (n1 * n2)) * H[-n1] * H[n1 - n2] * H[n2] * H[0] for
      n1 in nonzero_harmonics, n2 in nonzero_harmonics
    )

  for algorithm in (BlochFeshbach(BrillouinWigner()), HoriDeprit(BrillouinWigner()))
    bw = floquet_expansion(H, algorithm, 4)
    @test bw_vanishes(effective_component(bw, 0) - H[0])
    @test bw_vanishes(effective_component(bw, 1) - ω_bw^(-1) * expected_1)
    @test bw_vanishes(effective_component(bw, 2) - ω_bw^(-2) * expected_2)
    @test bw_vanishes(effective_component(bw, 3) - ω_bw^(-3) * expected_3)
  end

  bw = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), 3)
  vv = floquet_expansion(H, BlochFeshbach(VanVleck()), 3)
  H2_bw = effective_component(bw, 2)
  @test !bw_vanishes(H2_bw - adjoint(H2_bw))
  @test bw_vanishes((1 // 2) * (H2_bw + adjoint(H2_bw)) - effective_component(vv, 2))
  S2 = sum((1 // m^2) * H[-m] * H[m] for m in nonzero_harmonics)
  @test bw_vanishes(
    (1 // 2) * (H2_bw - adjoint(H2_bw)) - (1 // 2) * ω_bw^(-2) * SQA_BW.commutator(H[0], S2)
  )
end

@testset "BlochFeshbach and HoriDeprit agree for BrillouinWigner Hamiltonians and Liouvillians" begin
  space = PauliSpace(:bw_algorithms)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  @variables ω_bw_alg::Real

  H1 = σx + im * σy
  H2 = 2 * σx - im * σz
  H = PeriodicGenerator(Dict(0 => 1 * σz, 1 => H1, -1 => H1', 2 => H2, -2 => H2'), ω_bw_alg)

  @test typeof(floquet_expansion(H, BrillouinWigner(), 1)) ==
    typeof(floquet_expansion(H, HoriDeprit(BrillouinWigner()), 1))

  hd = floquet_expansion(H, HoriDeprit(BrillouinWigner()), 5)
  bf = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), 5)
  for n in 0:4
    @test bw_vanishes(effective_component(bf, n) - effective_component(hd, n))
  end
  for n in 1:4
    @test bw_vanishes(micromotion(bf, n) - micromotion(hd, n))
  end

  L = PeriodicGenerator(
    Dict(
      0 => bw_coherent(σz) + bw_damping(σx),
      1 => bw_coherent(σx + σy),
      -1 => bw_damping(σy + σz),
    ),
    ω_bw_alg,
  )
  hd_l = floquet_expansion(L, HoriDeprit(BrillouinWigner()), 4)
  bf_l = floquet_expansion(L, BlochFeshbach(BrillouinWigner()), 4)
  for n in 0:3
    @test bw_vanishes(effective_component(bf_l, n) - effective_component(hd_l, n))
  end
  for n in 1:3
    @test bw_vanishes(micromotion(bf_l, n) - micromotion(hd_l, n))
  end

  leading = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), 1)
  @test bw_vanishes(effective_component(leading, 0) - H[0])
  @test iszero(micromotion(leading))

  nonherm = PeriodicGenerator(Dict(1 => σx, -1 => σy), ω_bw_alg)
  @test bw_vanishes(
    effective_component(floquet_expansion(nonherm, HoriDeprit(BrillouinWigner()), 2), 1) -
    effective_component(floquet_expansion(nonherm, BlochFeshbach(BrillouinWigner()), 2), 1),
  )
  @test_throws ArgumentError floquet_expansion(H, BrillouinWigner(), 0)
end

@testset "BrillouinWigner gauge condition, residual scaling, isospectrality, and pseudo-Hermiticity" begin
  d = 3
  atom = NLevelSpace(:bw_numeric, d)
  @variables ω_bw_num::Real
  H = random_drive(MersenneTwister(0xB10C), atom, d, 2, ω_bw_num)
  wds = [20.0, 40.0, 80.0, 160.0]

  for algorithm in (HoriDeprit(BrillouinWigner()), BlochFeshbach(BrillouinWigner())),
    N in 2:4

    errs = [
      bw_residual(floquet_expansion(H, algorithm, N), H, ω_bw_num, wd, d) for wd in wds
    ]
    @test bw_fitslope(wds, errs) ≈ -(N - 1) atol = 0.12
    @test issorted(errs; rev=true)
  end

  N = 4
  vv = floquet_expansion(H, BlochFeshbach(VanVleck()), N)
  bw = floquet_expansion(H, BlochFeshbach(BrillouinWigner()), N)

  gauge_errs = Float64[]
  similarity_errs = Float64[]
  spectral_errs = Float64[]
  pseudo_herm_errs = Float64[]
  for wd in wds
    subs = Dict(ω_bw_num => wd)
    H_vv = tomatrix(effective_generator(vv), d, subs)
    H_bw = tomatrix(effective_generator(bw), d, subs)
    @test opnorm(H_bw - H_bw') > 1e-3 / wd^2

    Ks_bw = bw_tomatrices(micromotion(bw), d, subs)
    Ks_vv = bw_tomatrices(micromotion(vv), d, subs)
    omega_avg = bw_time_average_exp(Ks_bw, wd, d)
    push!(gauge_errs, opnorm(omega_avg - Matrix{ComplexF64}(I, d, d)))

    N_static = bw_time_average_exp(Ks_vv, wd, d)
    push!(similarity_errs, opnorm(H_bw - N_static * H_vv * inv(N_static)))

    S = zeros(ComplexF64, d, d)
    nt = 32
    for k in 0:(nt - 1)
      t = 2π * k / (nt * wd)
      Kt = zeros(ComplexF64, d, d)
      for (l, Kl) in Ks_bw
        Kt .+= Kl .* cis(-l * wd * t)
      end
      Ω = exp(-im .* Kt)
      S .+= Ω' * Ω
    end
    S ./= nt
    push!(pseudo_herm_errs, opnorm(S * H_bw - H_bw' * S))

    ev_vv = sort(real.(eigvals(H_vv)))
    ev_bw = sort(real.(eigvals(H_bw)))
    push!(spectral_errs, norm(ev_bw - ev_vv))
  end

  @test bw_fitslope(wds, gauge_errs) ≈ -N atol = 0.15
  @test bw_fitslope(wds, similarity_errs) ≈ -N atol = 0.15
  @test bw_fitslope(wds, pseudo_herm_errs) ≈ -N atol = 0.15
  @test bw_fitslope(wds, spectral_errs) <= -(N - 0.2)

  # Phase independence: shifting drive time leaves H_BW invariant
  @variables φ_bw::Real
  H_shifted = PeriodicGenerator(
    Dict(m => (iszero(m) ? H[m] : expim(-m * φ_bw) * H[m]) for m in keys(H)), ω_bw_num
  )
  bw_shifted = floquet_expansion(H_shifted, BlochFeshbach(BrillouinWigner()), N)
  subs_phase = Dict(ω_bw_num => 40.0, φ_bw => 0.73)
  @test opnorm(
    tomatrix(effective_generator(bw_shifted), d, subs_phase) -
    tomatrix(effective_generator(bw), d, Dict(ω_bw_num => 40.0)),
  ) < 1e-12
end

@testset "BrillouinWigner open-system properties: TP, HP, non-GKSL unitary drive, and NESS" begin
  space = PauliSpace(:bw_open)
  σx = Pauli(space, :σ, 1)
  σy = Pauli(space, :σ, 2)
  σz = Pauli(space, :σ, 3)
  @variables ω_bw_o::Real t_bw_o::Real Δ_bw::Real g_bw::Real

  H_sym = (Δ_bw / 2) * σz + g_bw * cos(ω_bw_o * t_bw_o) * σx
  L_unitary = hamiltonian_action(H_sym)
  bw_l = floquet_expansion(L_unitary, ω_bw_o, t_bw_o, BlochFeshbach(BrillouinWigner()), 3)
  vv_l = floquet_expansion(L_unitary, ω_bw_o, t_bw_o, BlochFeshbach(VanVleck()), 3)

  frame = JumpBasis(σx, σy, σz)
  @test bw_vanishes(hamiltonian(bw_l) - hamiltonian(vv_l))
  K2 = kossakowski_component(bw_l, frame, 2)
  subs_q = Dict(ω_bw_o => 1.0, Δ_bw => 2.0, g_bw => 1.0)
  K2_num = [bw_numeric(K2[i, j], subs_q) for i in 1:3, j in 1:3]
  @test ishermitian(round.(K2_num; digits=12))
  @test sort(real.(eigvals(K2_num))) ≈ [-1.0, 0.0, 1.0] atol = 1e-12

  # Dissipative 2-level system: TP, HP, isospectral to VanVleck, and ⟨e^K_BW⟩ = I
  atom = NLevelSpace(:bw_dissipative, 2)
  σm = SQA_BW.Transition(atom, :σ, 1, 2)
  σp = SQA_BW.Transition(atom, :σ, 2, 1)
  σz2 = SQA_BW.Transition(atom, :σ, 2, 2) - SQA_BW.Transition(atom, :σ, 1, 1)
  σx2 = σm + σp
  @variables ω_bw_d::Real t_bw_d::Real
  L_open =
    hamiltonian_action((1 // 2) * σz2 + (3 // 5) * cos(ω_bw_d * t_bw_d) * σx2) +
    (2 // 5) * dissipator(σm)

  bw_open = floquet_expansion(L_open, ω_bw_d, t_bw_d, BlochFeshbach(BrillouinWigner()), 4)
  vv_open = floquet_expansion(L_open, ω_bw_d, t_bw_d, BlochFeshbach(VanVleck()), 4)

  subs_d = Dict(ω_bw_d => 30.0)
  S_bw = bw_superoperator(effective_generator(bw_open), 2, subs_d)
  S_vv = bw_superoperator(effective_generator(vv_open), 2, subs_d)

  # Trace annihilation: vec(I)' * S_bw == 0
  tr_vec = vec(Matrix{ComplexF64}(I, 2, 2))'
  @test norm(tr_vec * S_bw) < 1e-12

  # Hermiticity preservation: S_bw(ρ†) == S_bw(ρ)†
  rng = MersenneTwister(0xD155)
  M = randn(rng, ComplexF64, 2, 2)
  @test opnorm(reshape(S_bw * vec(M'), 2, 2) - reshape(S_bw * vec(M), 2, 2)') < 1e-12

  # Isospectrality to VanVleck
  ev_bw = sort(eigvals(S_bw); by=z -> (round(real(z); digits=6), imag(z)))
  ev_vv = sort(eigvals(S_vv); by=z -> (round(real(z); digits=6), imag(z)))
  @test norm(ev_bw - ev_vv) < 1e-6

  # Intermediate normalization ⟨e^{K_BW(t)}⟩ = I + O(ω^{-4})
  Ks_l = Dict(
    l => bw_superoperator(micromotion(bw_open)[l], 2, subs_d) for
    l in keys(micromotion(bw_open))
  )
  omega_l_avg = bw_time_average_exp(Ks_l, 30.0, 4; phase=1)
  @test opnorm(omega_l_avg - Matrix{ComplexF64}(I, 4, 4)) < 1e-5
end
