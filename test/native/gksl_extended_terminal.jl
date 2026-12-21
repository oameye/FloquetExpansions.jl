using Test
using LinearAlgebra: Hermitian, I, eigmin, eigvals
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions
using FloquetExpansions: FloquetExpansions

const FE = FloquetExpansions
const SQA = SecondQuantizedAlgebra

@variables ω::Real t::Real Δ::Real χ::Real F::Real κd::Real κu::Real

function same_map(A::SQA.SuperOperator, B::SQA.SuperOperator)
  return iszero(SQA.expand_completeness(SQA.simplify(A - B)))
end

function ladder_matrix(d::Int)
  M = zeros(ComplexF64, d, d)
  for n in 1:(d - 1)
    M[n, n + 1] = sqrt(n)
  end
  return M
end

function dense_operator(q, A, d::Int, value::Real)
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

function effective_superoperator(expansion, A, d::Int, value::Real)
  S = hamiltonian_superoperator(dense_operator(hamiltonian(expansion), A, d, value))
  for (channel, raw_rate) in channels(expansion)
    rate = real(ComplexF64(SQA.to_complex(SQA.substitute(raw_rate, Dict(ω => value)))))
    S += rate * dissipator_superoperator(dense_operator(SQA.jump(channel), A, d, value))
  end
  return S
end

function sambe_thermal_kerr(d::Int, value::Real, n_harmonics::Int)
  lowering = ladder_matrix(d)
  number = lowering' * lowering
  static =
    hamiltonian_superoperator(number / 2 + 3 * number * number / 10) +
    4 * dissipator_superoperator(lowering) / 5 +
    dissipator_superoperator(lowering') / 20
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

const MODE_TH = FockSpace(:thermal_kerr_gauge)
const A_TH = Destroy(MODE_TH, :a)

@testset "thermal Kerr exact su(1,1) invariants vanish on ad_L0" begin
  R = Rational{Int128}
  T = Complex{R}
  site = FE.boson_site(R)
  algebra = FE.OperatorAlgebra{T}([site])
  rep = FE.AlgebraicLiouvilleRepresentation(algebra, 3, 1)
  n = length(rep.frame)
  H0 = FE.algebra_operator(algebra, [([1, 1], T(4 // 5)), ([2, 2], T(3 // 10))])
  C0 = FE.exact_zeros(T, n, n)
  C0[rep.index[[0, 1]], rep.index[[0, 1]]] = T(4 // 5)
  C0[rep.index[[1, 0]], rep.index[[1, 0]]] = T(1 // 5)
  L0 = FE.native_gksl(rep, H0, C0)
  ladder = FE.extract_thermal_ladder(rep, L0)
  @test ladder.Δ == 1 // 2
  @test ladder.χ == 3 // 10
  @test ladder.κ_down == 4 // 5
  @test ladder.κ_up == 1 // 5
  none = FE.exact_zeros(T, n, n)
  Z1 = FE.native_gksl(rep, FE.algebra_operator(algebra, [([2, 2], one(T))]), none)
  Z2 = FE.native_gksl(rep, FE.algebra_operator(algebra, [([2, 1], one(T))]), none)
  C_z = FE.exact_zeros(T, n, n)
  C_z[rep.index[[0, 2]], rep.index[[0, 2]]] = one(T)
  Z3 = FE.native_gksl(rep, FE.AlgebraOperator{T,R}(algebra, Dict()), C_z)
  for Z in (Z1, Z2, Z3)
    @test FE.thermal_invariant_vanishes(ladder, FE.native_commutator(L0, Z))
  end
  @test !FE.thermal_invariant_vanishes(ladder, Z1)
  @test !FE.thermal_invariant_vanishes(ladder, Z3)
end

@testset "driven thermal Kerr reaches order seven with exact Floquet exponents" begin
  H =
    (1 // 2) * A_TH' * A_TH +
    (3 // 10) * A_TH' * A_TH * A_TH' * A_TH +
    (2 // 5) * (A_TH + A_TH') * cos(ω * t)
  L = hamiltonian_action(H) + (4 // 5) * dissipator(A_TH) + (1 // 20) * dissipator(A_TH')
  bf6 = floquet_expansion(L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 6)
  bf7 = floquet_expansion(L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 7)
  hd7 = floquet_expansion(L, ω, t, GKSLNormalForm(; algorithm=HoriDeprit()), 7)
  @test same_map(effective_generator(bf7), SQA.SuperOperator(Lindbladian(bf7)))
  for n in 0:6
    @test same_map(effective_component(bf7, n), effective_component(hd7, n))
  end
  @test_throws "formal terminal static gauge" micromotion(bf7)
  C = kossakowski(bf7)
  for value in (3.0, 10.0, 100.0)
    numeric = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C]
    @test eigmin(Hermitian(numeric)) >= -1.0e-12
  end
  d, n_harmonics = 9, 3
  frequencies = [5.0, 6.5, 8.5, 11.0]
  exact = Dict(value => sambe_thermal_kerr(d, value, n_harmonics) for value in frequencies)
  errors6 = [
    slow_distance(exact[value], eigvals(effective_superoperator(bf6, A_TH, d, value))) for
    value in frequencies
  ]
  errors7 = [
    slow_distance(exact[value], eigvals(effective_superoperator(bf7, A_TH, d, value))) for
    value in frequencies
  ]
  @test issorted(errors7; rev=true)
  @test loglog_slope(frequencies, errors6) >= 5.8
  @test loglog_slope(frequencies, errors7) >= 6.8
  @test all(errors7 .< errors6)
  @test errors7[end] <= errors6[end] / 3
end

@testset "multi-mode bosonic ladder invariants vanish on ad_L0 and repair terminal defects" begin
  R = Rational{Int128}
  T = Complex{R}
  s1 = FE.boson_site(R)
  s2 = FE.boson_site(R)
  algebra = FE.OperatorAlgebra{T}([s1, s2])
  rep = FE.AlgebraicLiouvilleRepresentation(algebra, 2, 1)
  n = length(rep.frame)
  H0 = FE.algebra_operator(
    algebra,
    [
      ([1, 1, 0, 0], T(1 // 2)),
      ([0, 0, 1, 1], T(7 // 10)),
      ([2, 2, 0, 0], T(3 // 10)),
      ([1, 1, 1, 1], T(1 // 5)),
    ],
  )
  C0 = FE.exact_zeros(T, n, n)
  C0[rep.index[[0, 1, 0, 0]], rep.index[[0, 1, 0, 0]]] = T(4 // 5)
  C0[rep.index[[0, 0, 0, 1]], rep.index[[0, 0, 0, 1]]] = T(3 // 5)
  L0 = FE.native_gksl(rep, H0, C0)
  ladder = FE.extract_multimode_ladder(rep, L0)
  @test ladder.nmodes == 2
  none = FE.exact_zeros(T, n, n)
  Z1 = FE.native_gksl(rep, FE.algebra_operator(algebra, [([1, 1, 1, 1], one(T))]), none)
  C_z = FE.exact_zeros(T, n, n)
  C_z[rep.index[[0, 1, 0, 1]], rep.index[[0, 1, 0, 1]]] = one(T)
  Z2 = FE.native_gksl(rep, FE.AlgebraOperator{T,R}(algebra, Dict()), C_z)
  for Z in (Z1, Z2)
    @test FE.multimode_invariant_vanishes(ladder, FE.native_commutator(L0, Z))
  end
  @test !FE.multimode_invariant_vanishes(ladder, Z1)
  @test !FE.multimode_invariant_vanishes(ladder, Z2)

  rep3 = FE.AlgebraicLiouvilleRepresentation(algebra, 3, 1)
  n3 = length(rep3.frame)
  H03 = FE.algebra_operator(
    algebra,
    [
      ([1, 1, 0, 0], T(1 // 2)),
      ([0, 0, 1, 1], T(7 // 10)),
      ([2, 2, 0, 0], T(3 // 10)),
      ([1, 1, 1, 1], T(1 // 5)),
    ],
  )
  C03 = FE.exact_zeros(T, n3, n3)
  C03[rep3.index[[0, 1, 0, 0]], rep3.index[[0, 1, 0, 0]]] = T(4 // 5)
  C03[rep3.index[[0, 0, 0, 1]], rep3.index[[0, 0, 0, 1]]] = T(3 // 5)
  L03 = FE.native_gksl(rep3, H03, C03)
  C_res = FE.exact_zeros(T, n3, n3)
  C_res[rep3.index[[0, 2, 0, 0]], rep3.index[[0, 2, 0, 0]]] = -one(T)
  C_res[rep3.index[[1, 2, 0, 0]], rep3.index[[0, 1, 0, 0]]] = T(1 // 10)
  C_res[rep3.index[[0, 1, 0, 0]], rep3.index[[1, 2, 0, 0]]] = T(1 // 10)
  residual = FE.native_gksl(rep3, FE.AlgebraOperator{T,R}(algebra, Dict()), C_res)
  active = FE.exact_zeros(T, n3, 2)
  active[rep3.index[[0, 1, 0, 0]], 1] = one(T)
  active[rep3.index[[0, 0, 0, 1]], 2] = one(T)
  step = FE.native_terminal_static_step(
    rep3, L03, residual, FE.exact_zeros(T, n3, n3), active, R[4 // 5, 3 // 5]
  )
  @test step.formal
  @test FE.exact_is_psd(step.solution.dark_residual, R)
  @test FE.multimode_invariant_vanishes(FE.extract_multimode_ladder(rep3, L03), step.defect)
end

@testset "dispersive cavity-qubit invariants vanish on ad_L0 and repair terminal defects" begin
  R = Rational{Int128}
  T = Complex{R}
  boson = FE.boson_site(R)
  qubit = FE.level_site(R[1, 1])
  algebra = FE.OperatorAlgebra{T}([boson, qubit])
  rep = FE.AlgebraicLiouvilleRepresentation(algebra, 2, 1)
  n = length(rep.frame)
  H0 = FE.algebra_operator(
    algebra,
    [([1, 1, 0, 0], T(1 // 2)), ([0, 0, 1, 1], T(3 // 7)), ([1, 1, 1, 1], T(1 // 5))],
  )
  C0 = FE.exact_zeros(T, n, n)
  C0[rep.index[[0, 1, 0, 0]], rep.index[[0, 1, 0, 0]]] = T(4 // 5)
  C0[rep.index[[0, 0, 2, 1]], rep.index[[0, 0, 2, 1]]] = T(3 // 10)
  L0 = FE.native_gksl(rep, H0, C0)
  ladder = FE.extract_dispersive_ladder(rep, L0)
  @test ladder.levels == 2
  none = FE.exact_zeros(T, n, n)
  Z1 = FE.native_gksl(rep, FE.algebra_operator(algebra, [([1, 1, 1, 1], one(T))]), none)
  C_z = FE.exact_zeros(T, n, n)
  C_z[rep.index[[0, 1, 1, 1]], rep.index[[0, 1, 1, 1]]] = one(T)
  Z2 = FE.native_gksl(rep, FE.AlgebraOperator{T,R}(algebra, Dict()), C_z)
  C_z2 = FE.exact_zeros(T, n, n)
  C_z2[rep.index[[0, 0, 2, 1]], rep.index[[0, 0, 2, 1]]] = one(T)
  Z3 = FE.native_gksl(rep, FE.AlgebraOperator{T,R}(algebra, Dict()), C_z2)
  for Z in (Z1, Z2, Z3)
    @test FE.dispersive_invariant_vanishes(ladder, FE.native_commutator(L0, Z), algebra)
  end
  @test !FE.dispersive_invariant_vanishes(ladder, Z1, algebra)
  @test !FE.dispersive_invariant_vanishes(ladder, Z2, algebra)

  rep3 = FE.AlgebraicLiouvilleRepresentation(algebra, 3, 1)
  n3 = length(rep3.frame)
  H03 = FE.algebra_operator(
    algebra,
    [([1, 1, 0, 0], T(1 // 2)), ([0, 0, 1, 1], T(3 // 7)), ([1, 1, 1, 1], T(1 // 5))],
  )
  C03 = FE.exact_zeros(T, n3, n3)
  C03[rep3.index[[0, 1, 0, 0]], rep3.index[[0, 1, 0, 0]]] = T(4 // 5)
  C03[rep3.index[[0, 0, 2, 1]], rep3.index[[0, 0, 2, 1]]] = T(3 // 10)
  L03 = FE.native_gksl(rep3, H03, C03)
  C_res = FE.exact_zeros(T, n3, n3)
  C_res[rep3.index[[0, 2, 0, 0]], rep3.index[[0, 2, 0, 0]]] = -one(T)
  C_res[rep3.index[[1, 2, 0, 0]], rep3.index[[0, 1, 0, 0]]] = T(1 // 10)
  C_res[rep3.index[[0, 1, 0, 0]], rep3.index[[1, 2, 0, 0]]] = T(1 // 10)
  residual = FE.native_gksl(rep3, FE.AlgebraOperator{T,R}(algebra, Dict()), C_res)
  active = FE.exact_zeros(T, n3, 2)
  active[rep3.index[[0, 1, 0, 0]], 1] = one(T)
  active[rep3.index[[0, 0, 2, 1]], 2] = one(T)
  step = FE.native_terminal_static_step(
    rep3, L03, residual, FE.exact_zeros(T, n3, n3), active, R[4 // 5, 3 // 10]
  )
  @test step.formal
  @test FE.exact_is_psd(step.solution.dark_residual, R)
  @test FE.dispersive_invariant_vanishes(
    FE.extract_dispersive_ladder(rep3, L03), step.defect, algebra
  )
end
