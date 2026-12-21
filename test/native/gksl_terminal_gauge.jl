using Test
using LinearAlgebra: Hermitian, I, eigmin, eigvals
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions
using FloquetExpansions: FloquetExpansions

const FE = FloquetExpansions
const SQA = SecondQuantizedAlgebra

@variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real

function same_map(A::SQA.SuperOperator, B::SQA.SuperOperator)
  return iszero(SQA.expand_completeness(SQA.simplify(A - B)))
end

same_op(A, B) = iszero(SQA.simplify(FE.qadd(A) - FE.qadd(B)))

function evaluated_map(L::SQA.SuperOperator, rules)
  return Dict(
    (string(SQA.left_operator(term)), string(SQA.right_operator(term))) =>
      SQA.substitute(c, rules) for (term, c) in L
  )
end

function maps_agree_at(symbolic::SQA.SuperOperator, numeric::SQA.SuperOperator, rules)
  x = evaluated_map(symbolic, rules)
  y = evaluated_map(numeric, Dict(ω => rules[ω]))
  vanishing = zero(SQA.CNum)
  return all(
    iszero(SQA.simplify(get(x, k, vanishing) - get(y, k, vanishing))) for
    k in union(keys(x), keys(y))
  )
end

function channel_superop(entry)
  return SQA.SuperOperator(last(entry) * dissipator(SQA.jump(first(entry))))
end

const MODE = FockSpace(:terminal_gauge)
const A = Destroy(MODE, :a)
const LOSS = (4 // 5) * dissipator(A)

function kerr(c1=1 // 2, extra=0)
  return c1 * A' * A +
         (3 // 10) * A' * A * A' * A +
         (2 // 5) * (A + A') * cos(ω * t) +
         extra
end

function kerr_expansion(order, algorithm=BlochFeshbach(); H=kerr(), dissipators=LOSS)
  return floquet_expansion(
    hamiltonian_action(H) + dissipators, ω, t, GKSLNormalForm(; algorithm), order
  )
end

const BF7 = kerr_expansion(7)
const HD7 = kerr_expansion(7, HoriDeprit())

function ladder_matrix(d::Int)
  M = zeros(ComplexF64, d, d)
  for n in 1:(d - 1)
    M[n, n + 1] = sqrt(n)
  end
  return M
end

function dense_operator(q, d::Int, value::Real)
  lowering = ladder_matrix(d)
  M = zeros(ComplexF64, d, d)
  for (term, coeff) in SQA.substitute(q, Dict(ω => value))
    z = SQA.to_num(coeff)
    c = complex(Float64(Symbolics.value(real(z))), Float64(Symbolics.value(imag(z))))
    T = Matrix{ComplexF64}(I, d, d)
    for o in term.ops
      T = T * (isequal(o, A) ? lowering : lowering')
    end
    M .+= c .* T
  end
  return M
end

function hamiltonian_superoperator(H::AbstractMatrix)
  Id = Matrix{ComplexF64}(I, size(H)...)
  return -im * (kron(Id, H) - kron(transpose(H), Id))
end

function dissipator_superoperator(L::AbstractMatrix)
  Id = Matrix{ComplexF64}(I, size(L)...)
  LL = L' * L
  return kron(conj(L), L) - kron(Id, LL) / 2 - kron(transpose(LL), Id) / 2
end

function effective_superoperator(expansion, d::Int, value::Real)
  S = hamiltonian_superoperator(dense_operator(hamiltonian(expansion), d, value))
  for (channel, raw_rate) in channels(expansion)
    rate = real(ComplexF64(SQA.to_complex(SQA.substitute(raw_rate, Dict(ω => value)))))
    S += rate * dissipator_superoperator(dense_operator(SQA.jump(channel), d, value))
  end
  return S
end

function sambe_floquet_exponents(d::Int, value::Real, n_harmonics::Int; κ2::Float64=0.0)
  lowering = ladder_matrix(d)
  number = lowering' * lowering
  static =
    hamiltonian_superoperator(number / 2 + 3 * number * number / 10) +
    4 * dissipator_superoperator(lowering) / 5
  if κ2 > 0.0
    static += κ2 * dissipator_superoperator(lowering * lowering)
  end
  drive = hamiltonian_superoperator(2 * (lowering + lowering') / 5)
  D = d^2
  Q = zeros(ComplexF64, D * (2 * n_harmonics + 1), D * (2 * n_harmonics + 1))
  for (b, k) in enumerate((-n_harmonics):n_harmonics)
    block = ((b - 1) * D + 1):(b * D)
    Q[block, block] = static - im * k * value * I
    if b <= 2 * n_harmonics
      Q[block, block .+ D] = drive / 2
      Q[block .+ D, block] = drive / 2
    end
  end
  return eigvals(Q)
end

function slow_distance(exact, approximate)
  return maximum(
    minimum(abs.(exact .- λ)) for λ in approximate if real(λ) > -3 // 2; init=0.0
  )
end

function loglog_slope(values, errors)
  return -(log(errors[end]) - log(errors[1])) / (log(values[end]) - log(values[1]))
end

@testset "driven Kerr reaches order seven through the exact terminal isospectral gauge" begin
  for expansion in (BF7, HD7)
    @test length(channels(expansion)) == 4
    @test same_map(
      effective_generator(expansion), SQA.SuperOperator(Lindbladian(expansion))
    )
    for n in 1:5
      @test !isempty(micromotion(expansion, n).components)
    end
    @test_throws "formal terminal static gauge" micromotion(expansion)
    @test_throws "formal terminal static gauge" micromotion(expansion, 6)
  end
  polynomial = kerr_expansion(5)
  @test !isempty(micromotion(polynomial).components)
  @test !isempty(micromotion(polynomial, 4).components)
end

@testset "Bloch-Feshbach and Hori-Deprit agree at the terminal order" begin
  for n in 0:6
    @test same_map(effective_component(BF7, n), effective_component(HD7, n))
  end
  @test same_op(hamiltonian(BF7), hamiltonian(HD7))
  for ((ch1, r1), (ch2, r2)) in zip(channels(BF7), channels(HD7))
    @test same_op(SQA.jump(ch1), SQA.jump(ch2))
    @test iszero(SQA.simplify(r1 - r2))
  end
end

@testset "the terminal order keeps the Kossakowski matrix positive semidefinite" begin
  C = kossakowski(BF7)
  for value in (3.0, 10.0, 100.0)
    numeric = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C]
    @test eigmin(Hermitian(numeric)) >= -1.0e-12
  end
end

@testset "symbolic driven Kerr reaches order seven with exact closed-form channels" begin
  H_sym = Δ * A' * A + χ * A' * A * A' * A + F * (A + A') * cos(ω * t)
  L_sym = hamiltonian_action(H_sym) + κ * dissipator(A)
  sym7 = floquet_expansion(L_sym, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 7)
  @test length(channels(sym7)) == 4
  @test same_map(effective_generator(sym7), SQA.SuperOperator(Lindbladian(sym7)))
  @test_throws "formal terminal static gauge" micromotion(sym7)
  @test_throws "formal terminal static gauge" micromotion(sym7, 6)
  @test !isempty(micromotion(sym7, 5).components)

  expected_heating = ((1 // 8) * F^4 * κ * χ^2 / ω^6) * dissipator(A')
  expected_dephasing = (72 * F^2 * κ * χ^4 / ω^6) * dissipator(A' * A' * A * A)
  @test count(
    c -> same_map(channel_superop(c), SQA.SuperOperator(expected_heating)), channels(sym7)
  ) == 1
  @test count(
    c -> same_map(channel_superop(c), SQA.SuperOperator(expected_dephasing)), channels(sym7)
  ) == 1

  point = Dict(
    Δ => big(1) // 2, χ => big(3) // 10, F => big(2) // 5, κ => big(4) // 5, ω => big(13)
  )
  for n in 0:6
    @test maps_agree_at(effective_component(sym7, n), effective_component(BF7, n), point)
  end
  for c in channels(sym7)
    @test count(
      d -> maps_agree_at(channel_superop(c), channel_superop(d), point), channels(BF7)
    ) == 1
  end
end

@testset "driven Kerr with combined one- and two-photon loss reaches order seven" begin
  two_photon = kerr_expansion(
    7; dissipators=(4 // 5) * dissipator(A) + (1 // 5) * dissipator(A * A)
  )
  @test same_map(
    effective_generator(two_photon), SQA.SuperOperator(Lindbladian(two_photon))
  )
  C = kossakowski(two_photon)
  for value in (3.0, 10.0, 100.0)
    numeric = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C]
    @test eigmin(Hermitian(numeric)) >= -1.0e-12
  end
  d, n_harmonics = 6, 3
  frequencies = [10.0, 14.0, 20.0, 28.0]
  exact = Dict(
    value => sambe_floquet_exponents(d, value, n_harmonics; κ2=0.2) for value in frequencies
  )
  errors = [
    slow_distance(exact[value], eigvals(effective_superoperator(two_photon, d, value))) for
    value in frequencies
  ]
  @test issorted(errors; rev=true)
  @test loglog_slope(frequencies, errors) >= 6.9
end

@testset "the terminal order reproduces exact Floquet exponents through order six" begin
  d, n_harmonics = 6, 3
  frequencies = [10.0, 14.0, 20.0, 28.0]
  exact = Dict(
    value => sambe_floquet_exponents(d, value, n_harmonics) for value in frequencies
  )
  function errors(expansion)
    return [
      slow_distance(exact[value], eigvals(effective_superoperator(expansion, d, value))) for
      value in frequencies
    ]
  end
  before, after = errors(kerr_expansion(6)), errors(BF7)
  @test issorted(after; rev=true)
  @test loglog_slope(frequencies, before) >= 5.9
  @test loglog_slope(frequencies, after) >= 6.9
  @test all(after .<= before ./ 5)
end

@testset "exact bivariate polynomial invariants vanish on the range of the averaged generator" begin
  data = factorization(BF7)
  representation = data.representation
  L0 = data.recurrence.E[1]
  ladder = FE.extract_boson_ladder(representation, L0)
  T = eltype(representation.metric)
  none = zeros(T, size(representation.metric))
  hamiltonian_shift = FE.native_gksl(
    representation, FE.algebra_operator(representation.algebra, [([2, 2], one(T))]), none
  )
  charged_shift = FE.native_gksl(
    representation, FE.algebra_operator(representation.algebra, [([2, 1], one(T))]), none
  )
  for Z in (hamiltonian_shift, charged_shift)
    @test FE.exact_invariant_vanishes(ladder, FE.native_commutator(L0, Z))
  end
  @test !FE.exact_invariant_vanishes(ladder, hamiltonian_shift)
end

@testset "the terminal gauge certifies global non-resonance and refuses uncertified models" begin
  @test_throws "last retained order 7" kerr_expansion(8)
  for c1 in (-3 // 10, -6 // 5, -18)
    @test_throws "resonant on the Fock lattice" kerr_expansion(7; H=kerr(c1))
  end
  H_sym = Δ * A' * A + χ * A' * A * A' * A + F * (A + A') * cos(ω * t)
  @test_throws "do not have the same sign" floquet_expansion(
    hamiltonian_action(H_sym) + κ * dissipator(A),
    ω,
    t,
    GKSLNormalForm(; algorithm=BlochFeshbach(), negative=(Δ,)),
    7,
  )
  squeezed = kerr(1 // 2, (1 // 20) * (A * A + A' * A'))
  @test_throws "number-diagonal averaged generator" kerr_expansion(7; H=squeezed)
  @test_throws "no static gauge of polynomial degree" kerr_expansion(7; H=squeezed)

  site = FE.boson_site(Rational{Int128})
  algebra = FE.OperatorAlgebra{Complex{Rational{Int128}}}([site, site])
  representation = FE.AlgebraicLiouvilleRepresentation(algebra, 1, 1)
  L0 = FE.AlgebraSuperoperator(
    algebra, Dict{Tuple{Vector{Int},Vector{Int}},eltype(representation.metric)}()
  )
  @test_throws "single bosonic site" FE.extract_boson_ladder(representation, L0)

  single_algebra = FE.OperatorAlgebra{Complex{Rational{Int128}}}([site])
  single_rep = FE.AlgebraicLiouvilleRepresentation(single_algebra, 3, 1)
  pure_two_photon = FE.native_gksl(
    single_rep,
    FE.algebra_operator(single_algebra, [([1, 1], 1), ([2, 2], 1)]),
    let C = FE.exact_zeros(
        Complex{Rational{Int128}}, length(single_rep.frame), length(single_rep.frame)
      )
      C[single_rep.index[[0, 2]], single_rep.index[[0, 2]]] = 1
      C
    end,
  )
  ladder_2ph = FE.extract_boson_ladder(single_rep, pure_two_photon)
  @test FE.certify_intra_sector_nonresonance(ladder_2ph)
  @test FE.certify_two_photon_kerr_nonresonant(1 // 1, 1 // 1, 2 // 1, 1 // 1, Set([1, 2]))
  odd_zero_defect = FE.native_gksl(
    single_rep,
    FE.AlgebraOperator{Complex{Rational{Int128}},Rational{Int128}}(single_algebra, Dict()),
    let C = FE.exact_zeros(
        Complex{Rational{Int128}}, length(single_rep.frame), length(single_rep.frame)
      )
      C[single_rep.index[[0, 1]], single_rep.index[[0, 1]]] = 1
      C
    end,
  )
  @test FE.has_odd_zero_charge_term(odd_zero_defect)
  @test !FE.has_odd_zero_charge_term(pure_two_photon)
  @test_throws "odd-parity charge-zero defect" FE.certify_terminal_defect_nonresonance(
    ladder_2ph, odd_zero_defect, Rational{Int128}
  )
  @test FE.certify_terminal_defect_nonresonance(
    ladder_2ph, pure_two_photon, Rational{Int128}
  )
  @test_throws "congruence period" FE.certify_dephasing_kerr_nonresonant(
    1 // (2^32 - 1), 1 // 1, 1 // 1, 1 // (2^32 + 1), Set([1])
  )

  pure_three_photon = FE.native_gksl(
    single_rep,
    FE.algebra_operator(single_algebra, [([1, 1], 1), ([2, 2], 1)]),
    let C = FE.exact_zeros(
        Complex{Rational{Int128}}, length(single_rep.frame), length(single_rep.frame)
      )
      C[single_rep.index[[0, 3]], single_rep.index[[0, 3]]] = 1
      C
    end,
  )
  ladder_3ph = FE.extract_boson_ladder(single_rep, pure_three_photon)
  @test_throws "multi-dimensional steady-state manifold" FE.certify_intra_sector_nonresonance(
    ladder_3ph
  )

  pure_kerr_sym = floquet_expansion(
    hamiltonian_action(χ * A' * A * A' * A + F * (A + A') * cos(ω * t)) + κ * dissipator(A),
    ω,
    t,
    GKSLNormalForm(; algorithm=BlochFeshbach()),
    7,
  )
  @test same_map(
    effective_generator(pure_kerr_sym), SQA.SuperOperator(Lindbladian(pure_kerr_sym))
  )

  T_r = Complex{Rational{Int128}}
  enlarge_rep = FE.AlgebraicLiouvilleRepresentation(single_algebra, 3, 1)
  n_e = length(enlarge_rep.frame)
  L0_e = FE.native_gksl(
    enlarge_rep,
    FE.algebra_operator(single_algebra, [([1, 1], T_r(1 // 2)), ([2, 2], T_r(3 // 10))]),
    let C = FE.exact_zeros(T_r, n_e, n_e)
      C[enlarge_rep.index[[0, 1]], enlarge_rep.index[[0, 1]]] = T_r(4 // 5)
      C
    end,
  )
  C_neg = FE.exact_zeros(T_r, n_e, n_e)
  C_neg[enlarge_rep.index[[0, 2]], enlarge_rep.index[[0, 2]]] = -one(T_r)
  residual_e = FE.native_gksl(
    enlarge_rep, FE.AlgebraOperator{T_r,Rational{Int128}}(single_algebra, Dict()), C_neg
  )
  active_e = FE.exact_zeros(T_r, n_e, 1)
  active_e[enlarge_rep.index[[0, 1]], 1] = one(T_r)
  step_e = FE.native_terminal_static_step(
    enlarge_rep, L0_e, residual_e, FE.exact_zeros(T_r, n_e, n_e), active_e, [4 // 5]
  )
  @test isempty(step_e.solution.newborn_weights)
  @test FE.exact_is_psd(step_e.solution.dark_residual, Rational{Int128})
end
