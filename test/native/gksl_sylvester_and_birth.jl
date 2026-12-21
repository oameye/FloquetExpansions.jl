using Test
using LinearAlgebra: Hermitian, I, eigmin, eigvals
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

function sambe_kerr(d::Int, value::Real, n_harmonics::Int)
  lowering = ladder_matrix(d)
  number = lowering' * lowering
  static =
    hamiltonian_superoperator(number / 2 + 3 * number * number / 10) +
    4 * dissipator_superoperator(lowering) / 5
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

@testset "finite Sylvester solver handles qutrits and two-qubit systems with explicit micromotion" begin
  qutrit = NLevelSpace(:sylvester_qutrit, 3)
  σ12 = Transition(qutrit, :σ, 1, 2)
  σ21 = Transition(qutrit, :σ, 2, 1)
  σ23 = Transition(qutrit, :σ, 2, 3)
  σ32 = Transition(qutrit, :σ, 3, 2)
  σ22 = Transition(qutrit, :σ, 2, 2)
  σ33 = Transition(qutrit, :σ, 3, 3)

  H_qutrit =
    (1 // 2) * σ22 + (13 // 10) * σ33 + (2 // 5) * (σ12 + σ21 + σ23 + σ32) * cos(ω * t)
  L_qutrit =
    hamiltonian_action(H_qutrit) + (3 // 5) * dissipator(σ12) + (2 // 5) * dissipator(σ23)
  bf_qutrit = floquet_expansion(
    L_qutrit, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 5
  )
  hd_qutrit = floquet_expansion(L_qutrit, ω, t, GKSLNormalForm(; algorithm=HoriDeprit()), 5)
  @test same_map(effective_generator(bf_qutrit), SQA.SuperOperator(Lindbladian(bf_qutrit)))
  for n in 0:4
    @test same_map(effective_component(bf_qutrit, n), effective_component(hd_qutrit, n))
  end
  @test !isempty(micromotion(bf_qutrit).components)
  @test !factorization(bf_qutrit).recurrence.formal_terminal
  C_qutrit = kossakowski(bf_qutrit)
  for value in (3.0, 10.0)
    num = [
      ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C_qutrit
    ]
    @test eigmin(Hermitian(num)) >= -1.0e-12
  end

  H_nontri =
    (1 // 2) * σ22 +
    (13 // 10) * σ33 +
    (1 // 5) * (σ12 + σ21) +
    (1 // 4) * (σ23 + σ32) * cos(ω * t)
  L_nontri =
    hamiltonian_action(H_nontri) + (3 // 5) * dissipator(σ12) + (2 // 5) * dissipator(σ23)
  bf_nontri = floquet_expansion(
    L_nontri, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 4
  )
  @test same_map(effective_generator(bf_nontri), SQA.SuperOperator(Lindbladian(bf_nontri)))
  @test !isempty(micromotion(bf_nontri).components)

  q1 = PauliSpace(:sylvester_q1)
  q2 = PauliSpace(:sylvester_q2)
  h = q1 ⊗ q2
  σx1, σy1, σz1 = Pauli(h, :σ1, 1, 1), Pauli(h, :σ1, 2, 1), Pauli(h, :σ1, 3, 1)
  σx2, σy2, σz2 = Pauli(h, :σ2, 1, 2), Pauli(h, :σ2, 2, 2), Pauli(h, :σ2, 3, 2)
  σm1 = (1 // 2) * (σx1 - im * σy1)
  σm2 = (1 // 2) * (σx2 - im * σy2)
  H_2q =
    (1 // 2) * σz1 +
    (7 // 10) * σz2 +
    (1 // 5) * σz1 * σz2 +
    (1 // 4) * (σx1 + σx2) * cos(ω * t)
  L_2q = hamiltonian_action(H_2q) + (3 // 5) * dissipator(σm1) + (2 // 5) * dissipator(σm2)
  bf_2q = floquet_expansion(L_2q, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach()), 4)
  hd_2q = floquet_expansion(L_2q, ω, t, GKSLNormalForm(; algorithm=HoriDeprit()), 4)
  @test same_map(effective_generator(bf_2q), SQA.SuperOperator(Lindbladian(bf_2q)))
  for n in 0:3
    @test same_map(effective_component(bf_2q, n), effective_component(hd_2q, n))
  end
  @test !isempty(micromotion(bf_2q).components)
  C_2q = kossakowski(bf_2q)
  for value in (3.0, 10.0)
    num = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C_2q]
    @test eigmin(Hermitian(num)) >= -1.0e-12
  end
end

@testset "active-catalyzed polynomial birth reaches driven Kerr order eight with explicit micromotion" begin
  @test_throws "strictly positive" GKSLNormalForm(; catalyst=0 // 1)
  @test_throws "strictly positive" GKSLNormalForm(; catalyst=-1 // 10)

  mode = FockSpace(:birth_kerr)
  a = Destroy(mode, :a)
  H = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
  L = hamiltonian_action(H) + (4 // 5) * dissipator(a)

  bf7 = floquet_expansion(
    L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach(), catalyst=1 // 100), 7
  )
  hd7 = floquet_expansion(
    L, ω, t, GKSLNormalForm(; algorithm=HoriDeprit(), catalyst=1 // 100), 7
  )
  @test !factorization(bf7).recurrence.formal_terminal
  @test !factorization(hd7).recurrence.formal_terminal
  @test same_map(effective_generator(bf7), SQA.SuperOperator(Lindbladian(bf7)))
  for n in 0:6
    @test same_map(effective_component(bf7, n), effective_component(hd7, n))
  end

  bf8 = floquet_expansion(
    L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach(), catalyst=1 // 100), 8
  )
  @test !factorization(bf8).recurrence.formal_terminal
  @test same_map(effective_generator(bf8), SQA.SuperOperator(Lindbladian(bf8)))
  for n in 0:6
    @test same_map(effective_component(bf8, n), effective_component(bf7, n))
  end
  @test !isempty(micromotion(bf8).components)
  for n in 1:7
    @test !isempty(micromotion(bf8, n).components)
  end
  C = kossakowski(bf8)
  for value in (3.0, 10.0, 100.0)
    num = [ComplexF64(SQA.to_complex(SQA.substitute(c, Dict(ω => value)))) for c in C]
    @test eigmin(Hermitian(num)) >= -1.0e-12
  end

  alt7 = floquet_expansion(
    L, ω, t, GKSLNormalForm(; algorithm=BlochFeshbach(), catalyst=1 // 50), 7
  )
  d, n_harmonics = 6, 3
  frequencies = [10.0, 14.0, 20.0, 28.0]
  exact = Dict(value => sambe_kerr(d, value, n_harmonics) for value in frequencies)
  err_bf8 = [
    slow_distance(exact[value], eigvals(effective_superoperator(bf8, a, d, value))) for
    value in frequencies
  ]
  err_alt7 = [
    slow_distance(exact[value], eigvals(effective_superoperator(alt7, a, d, value))) for
    value in frequencies
  ]
  @test issorted(err_bf8; rev=true)
  @test loglog_slope(frequencies, err_bf8) >= 6.8
  @test loglog_slope(frequencies, err_alt7) >= 6.8
end
