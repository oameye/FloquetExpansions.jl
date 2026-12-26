using Test
using LinearAlgebra: I, eigvals, exp, norm, opnorm, tr
using SecondQuantizedAlgebra: SecondQuantizedAlgebra
using Symbolics: Symbolics, @variables
using FloquetExpansions

const SQA = SecondQuantizedAlgebra

include(joinpath(@__DIR__, "..", "helpers", "shared.jl"))

@variables ω_og::Real t_og::Real

function closed_dressed_average(expansion, O)
  kick = getfield(expansion, :micromotion_components)
  return FloquetExpansions.dressed_observable_average(
    kick, FloquetExpansions.qadd(O), expansion.generator.wd, order(expansion)
  )
end

function open_dressed_average(expansion, O)
  kick = getfield(expansion, :micromotion_components)
  return FloquetExpansions.dressed_observable_average(
    kick, FloquetExpansions.qadd(O), expansion.generator.wd, order(expansion)
  )
end

@testset "ObservableGauge validation rejects invalid observables" begin
  fock = FockSpace(:og_val)
  a = Destroy(fock, :a)
  @test_throws ArgumentError ObservableGauge(a)
  @test_throws ArgumentError ObservableGauge(zero(a' * a))
  @test_throws ArgumentError ObservableGauge(one(a' * a))
end

@testset "closed qubit ObservableGauge aligns σz and tilted involutory observables through order 4" begin
  pauli = PauliSpace(:og_qubit)
  σx = Pauli(pauli, :σ, 1)
  σy = Pauli(pauli, :σ, 2)
  σz = Pauli(pauli, :σ, 3)

  H =
    (1 // 2) * σz +
    (1 // 3) * σx +
    cos(ω_og * t_og) * (σx + (1 // 2) * σz) +
    sin(ω_og * t_og) * ((1 // 4) * σy)

  vv = floquet_expansion(H, ω_og, t_og, VanVleck(), 5)
  og_hd = floquet_expansion(H, ω_og, t_og, HoriDeprit(ObservableGauge(σz)), 5)
  og_bf = floquet_expansion(H, ω_og, t_og, BlochFeshbach(ObservableGauge(σz)), 5)

  @test iszero(SQA.simplify(effective_generator(og_hd) - effective_generator(og_bf)))
  @test iszero(
    SQA.simplify(effective_generator(og_hd) - adjoint(effective_generator(og_hd)))
  )

  Obar_vv = closed_dressed_average(vv, σz)
  Obar_og = closed_dressed_average(og_hd, σz)
  @test !iszero(SQA.simplify(SQA.commutator(FloquetExpansions.qadd(σz), Obar_vv[3])))
  for n in 1:5
    @test maxcoeff(
      SQA.simplify(SQA.commutator(FloquetExpansions.qadd(σz), Obar_og[n])), Dict()
    ) < 1e-12
  end

  @test !iszero(SQA.simplify(effective_generator(og_hd) - effective_generator(vv)))

  O_tilt = (3 // 5) * σz + (4 // 5) * σx
  og_tilt = floquet_expansion(H, ω_og, t_og, ObservableGauge(O_tilt), 4)
  @test maxcoeff(
    SQA.simplify(effective_generator(og_tilt) - adjoint(effective_generator(og_tilt))),
    Dict(ω_og => 3.0),
  ) < 1e-12
  Obar_tilt = closed_dressed_average(og_tilt, O_tilt)
  for n in 1:4
    @test maxcoeff(
      SQA.simplify(SQA.commutator(FloquetExpansions.qadd(O_tilt), Obar_tilt[n])), Dict()
    ) < 1e-12
  end
end

@testset "cutoff-free SpinSpace, FockSpace, and hybrid tensor-product ObservableGauge" begin
  sp = SpinSpace(:og_spin)
  Jx = Spin(sp, :J, 1)
  Jz = Spin(sp, :J, 3)
  H_spin = (1 // 2) * Jz + (1 // 3) * Jx + cos(ω_og * t_og) * (Jx + (1 // 2) * Jz)
  sp_hd = floquet_expansion(H_spin, ω_og, t_og, HoriDeprit(ObservableGauge(Jz)), 4)
  sp_bf = floquet_expansion(H_spin, ω_og, t_og, BlochFeshbach(ObservableGauge(Jz)), 4)
  @test iszero(SQA.simplify(effective_generator(sp_hd) - effective_generator(sp_bf)))
  Obar_sp = closed_dressed_average(sp_hd, Jz)
  for n in 1:4
    @test iszero(SQA.simplify(SQA.commutator(FloquetExpansions.qadd(Jz), Obar_sp[n])))
  end

  fock = FockSpace(:og_boson)
  a = Destroy(fock, :a)
  n_op = a' * a
  H_kerr =
    (1 // 2) * n_op + (1 // 5) * n_op * n_op + cos(ω_og * t_og) * (a + a' + (1 // 2) * n_op)
  b_hd = floquet_expansion(H_kerr, ω_og, t_og, HoriDeprit(ObservableGauge(n_op)), 4)
  b_bf = floquet_expansion(H_kerr, ω_og, t_og, BlochFeshbach(ObservableGauge(n_op)), 4)
  @test iszero(SQA.simplify(effective_generator(b_hd) - effective_generator(b_bf)))
  Obar_b = closed_dressed_average(b_hd, n_op)
  for n in 1:4
    @test iszero(SQA.simplify(SQA.commutator(FloquetExpansions.qadd(n_op), Obar_b[n])))
  end

  pauli = PauliSpace(:og_hybrid_q)
  hb = FockSpace(:og_hybrid_b)
  h_all = hb ⊗ pauli
  ah = Destroy(h_all, :a, 1)
  sz = Pauli(h_all, :σ, 3, 2)
  sx = Pauli(h_all, :σ, 1, 2)
  O_hyb = ah' * ah + 2 * sz
  H_hyb = O_hyb + cos(ω_og * t_og) * (ah * sx + ah' * sx + (1 // 2) * sz)
  hyb_ex = floquet_expansion(H_hyb, ω_og, t_og, ObservableGauge(O_hyb), 3)
  Obar_hyb = closed_dressed_average(hyb_ex, O_hyb)
  for n in 1:3
    @test iszero(SQA.simplify(SQA.commutator(FloquetExpansions.qadd(O_hyb), Obar_hyb[n])))
  end
end

@testset "PhaseSpace ObservableGauge reproduces exact Rahav condition <D(x)> = x through order 4" begin
  ps = PhaseSpace(:og_particle)
  x = Position(ps, :x)
  p = Momentum(ps, :p)

  H_rahav = (1 // 2) * p * p + (1 // 2) * x * x + cos(ω_og * t_og) * (x * x * x)
  vv = floquet_expansion(H_rahav, ω_og, t_og, VanVleck(), 5)
  rh_hd = floquet_expansion(H_rahav, ω_og, t_og, HoriDeprit(ObservableGauge(x)), 5)
  rh_bf = floquet_expansion(H_rahav, ω_og, t_og, BlochFeshbach(ObservableGauge(x)), 5)

  @test iszero(SQA.simplify(effective_generator(rh_hd) - effective_generator(rh_bf)))
  @test iszero(
    SQA.simplify(effective_generator(rh_hd) - adjoint(effective_generator(rh_hd)))
  )

  Obar_vv = closed_dressed_average(vv, x)
  Obar_rh = closed_dressed_average(rh_hd, x)
  @test !iszero(Obar_vv[5])
  @test iszero(SQA.simplify(Obar_rh[1] - x))
  for n in 2:5
    @test iszero(Obar_rh[n])
  end
  @test iszero(SQA.simplify(effective_component(rh_hd, 2) - effective_component(vv, 2)))
  @test !iszero(SQA.simplify(effective_component(rh_hd, 4) - effective_component(vv, 4)))

  rh_p = floquet_expansion(
    (1 // 2) * p * p + (1 // 2) * x * x + cos(ω_og * t_og) * (p * p * p),
    ω_og,
    t_og,
    ObservableGauge(p),
    5,
  )
  Obar_p = closed_dressed_average(rh_p, p)
  @test iszero(SQA.simplify(Obar_p[1] - p))
  for n in 2:5
    @test iszero(Obar_p[n])
  end
end

@testset "open-system ObservableGauge enforces exact <D^dagger(O)> = O on qubit, qutrit, and boson" begin
  q = NLevelSpace(:og_open_qubit, 2)
  σ(i, j) = Transition(q, :σ, i, j)
  σz = σ(1, 1) - σ(2, 2)
  σx = σ(1, 2) + σ(2, 1)
  H_q = (1 // 2) * σz + (1 // 4) * σx + cos(ω_og * t_og) * σx
  L_q = hamiltonian_action(H_q) + (1 // 5) * dissipator(σ(1, 2))

  vv_q = floquet_expansion(L_q, ω_og, t_og, VanVleck(), 4)
  og_hd = floquet_expansion(L_q, ω_og, t_og, HoriDeprit(ObservableGauge(σz)), 4)
  og_bf = floquet_expansion(L_q, ω_og, t_og, BlochFeshbach(ObservableGauge(σz)), 4)

  @test iszero(SQA.simplify(effective_generator(og_hd) - effective_generator(og_bf)))
  Obar_vv = open_dressed_average(vv_q, σz)
  Obar_og = open_dressed_average(og_hd, σz)
  @test !iszero(Obar_vv[3])
  @test iszero(SQA.simplify(Obar_og[1] - σz))
  for n in 2:4
    @test iszero(Obar_og[n])
  end

  @test iszero(FloquetExpansions.dual_apply(effective_generator(og_hd), one(SQA.QAdd)))

  function superop_matrix_2(L::SQA.SuperOperator, subs)
    M = zeros(ComplexF64, 4, 4)
    for (term, c) in L
      l = tomatrix(SQA.left_operator(term), 2, subs)
      r = tomatrix(SQA.right_operator(term), 2, subs)
      M .+= numeric(c, subs) .* kron(transpose(r), l)
    end
    return M
  end
  subs = Dict(ω_og => 10.0)
  M_vv = superop_matrix_2(effective_generator(vv_q), subs)
  M_og = superop_matrix_2(effective_generator(og_hd), subs)
  ev_vv = sort(eigvals(M_vv); by=z -> (round(real(z); digits=6), round(imag(z); digits=6)))
  ev_og = sort(eigvals(M_og); by=z -> (round(real(z); digits=6), round(imag(z); digits=6)))
  @test norm(ev_vv - ev_og) < 1e-3

  q3 = NLevelSpace(:og_open_qutrit, 3)
  E(i, j) = Transition(q3, :E, i, j)
  O3 = E(1, 1) - E(3, 3)
  H3 = (1 // 2) * O3 + cos(ω_og * t_og) * (E(1, 2) + E(2, 1) + E(2, 3) + E(3, 2))
  L3 = hamiltonian_action(H3) + (1 // 4) * dissipator(E(1, 2))
  og3 = floquet_expansion(L3, ω_og, t_og, ObservableGauge(O3), 3)
  Obar3 = open_dressed_average(og3, O3)
  @test iszero(SQA.simplify(Obar3[1] - O3))
  for n in 2:3
    @test iszero(Obar3[n])
  end
  @test iszero(FloquetExpansions.dual_apply(effective_generator(og3), one(SQA.QAdd)))

  fock = FockSpace(:og_open_boson)
  a = Destroy(fock, :a)
  n_op = a' * a
  H_b = (1 // 2) * n_op + cos(ω_og * t_og) * (a + a')
  L_b = hamiltonian_action(H_b) + (1 // 4) * dissipator(a)
  og_b = floquet_expansion(L_b, ω_og, t_og, ObservableGauge(n_op), 3)
  Obar_b = open_dressed_average(og_b, n_op)
  @test iszero(SQA.simplify(Obar_b[1] - n_op))
  for n in 2:3
    @test iszero(Obar_b[n])
  end
  @test iszero(FloquetExpansions.dual_apply(effective_generator(og_b), one(SQA.QAdd)))
end
