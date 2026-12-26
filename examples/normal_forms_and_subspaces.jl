# # [Reducing a driven three-level ``\Lambda`` system](@id normal-forms-subspaces-examples)
#
# High-frequency averaging removes fast oscillations, but the resulting static effective
# generator still couples low-energy states to far-detuned or rapidly decaying levels.
# [`BlockDiagonal`](@ref) combines Floquet averaging with subspace elimination in one step, and
# [`CompositeGauge`](@ref) lets you refine the reduced subspace further without breaking its
# decoupling.
#
# Here we follow a single driven three-level ``\Lambda`` system through three stages: closed
# Floquet Schrieffer–Wolff decoupling [Brion2007, Wang2024Floquet](@cite), composed
# intra-subspace diagonalization, and open-system Floquet adiabatic elimination
# [Kessler2012, Reiter2012, Macieszczak2016](@cite).

# ## The three-level ``\Lambda`` Hamiltonian
#
# Levels ``|1\rangle`` and ``|2\rangle`` form a slow ground-state doublet projected by
# ``P = |1\rangle\langle 1| + |2\rangle\langle 2|``, while the excited level ``|3\rangle``
# (projected by ``Q = I - P``) is driven periodically from both ground states:
#
# ```math
# H(t) = \frac{1}{3}\bigl(E_{11} - E_{22}\bigr) + 3 E_{33}
# + \cos(\omega t)\bigl(E_{13} + E_{31} + E_{23} + E_{32}\bigr)
# + \cos(2\omega t)\bigl(E_{13} + E_{31}\bigr).
# ```

using FloquetExpansions
using LinearAlgebra
using Plots
using SecondQuantizedAlgebra:
  SuperOperator, is_transition, left_operator, right_operator, substitute, to_complex
using Symbolics: @variables

q3 = NLevelSpace(:lambda_story, 3)
E(i, j) = Transition(q3, :E, i, j)
P = E(1, 1) + E(2, 2)
Q = one(P) - P

@variables ω::Real t::Real
H =
  (1 // 3) * (E(1, 1) - E(2, 2)) +
  3 * E(3, 3) +
  cos(ω * t) * (E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2)) +
  cos(2 * ω * t) * (E(1, 3) + E(3, 1))

# ## Closed Floquet Schrieffer–Wolff decoupling
#
# Expanding to `order = 3` in [`VanVleck`](@ref) removes the time dependence, but leaves a
# static ``\mathcal{O}(\omega^{-2})`` leakage coupling between the ground doublet ``P`` and the
# excited state ``Q``:

vv = floquet_expansion(H, ω, t, VanVleck(), 3)
simplify(P * effective_generator(vv) * Q)

# Switching to [`BlockDiagonal`](@ref) solves the block-off-diagonal Sylvester equation inside
# the Floquet recurrence, eliminating the ``P``–``Q`` coupling identically:

bd = floquet_expansion(H, ω, t, BlockDiagonal(P), 3)
simplify(P * effective_generator(bd) * Q)

# Projecting `effective_generator(bd)` onto ``P`` exposes the effective two-level Raman
# Hamiltonian directly: differential AC Stark shifts on ``|1\rangle`` and ``|2\rangle``
# together with a drive-induced two-photon Raman coupling ``\frac{3}{2\omega^2}(E_{12} + E_{21})``:

simplify(P * effective_generator(bd) * P)

# ## Diagonalizing inside the decoupled subspace
#
# Suppose we also want to eliminate the residual intra-doublet Raman mixing using
# ``O_{\mathrm{diff}} = E_{11} - E_{22}`` as a grading. Because ``[O_{\mathrm{diff}}, P] = 0``,
# chaining [`BirkhoffNormalForm`](@ref) outside [`BlockDiagonal`](@ref) via
# [`CompositeGauge`](@ref) diagonalizes the ground doublet without re-introducing ``P``–``Q``
# leakage:

O_diff = E(1, 1) - E(2, 2)
comp = floquet_expansion(
  H, ω, t, CompositeGauge(BirkhoffNormalForm(O_diff), BlockDiagonal(P)), 3
)

simplify(P * effective_generator(comp) * Q)

# The reduced ground-doublet generator is now strictly diagonal in the dressed basis:

simplify(P * effective_generator(comp) * P)

# ## Adding excited-state decay: Floquet adiabatic elimination
#
# Now add fast spontaneous emission from the excited state ``|3\rangle`` back into both ground
# levels of the exact same ``\Lambda`` Hamiltonian,
#
# ```math
# \mathcal{L}(t) = -i[H(t), \,\cdot\,] + 2\,\mathcal{D}[E_{13}] + \frac{3}{2}\,\mathcal{D}[E_{23}].
# ```
#
# Under ``\mathcal{L}_0``, the slow manifold ``P\rho P`` is invariant (no population escapes
# from ``P`` into ``Q``) and spectrally separated from the rapidly decaying excited coherences
# and population. [`BlockDiagonal`](@ref) now performs Floquet adiabatic elimination
# [Kessler2012, Reiter2012, Macieszczak2016](@cite).

L = hamiltonian_action(H) + 2 * dissipator(E(1, 3)) + (3 // 2) * dissipator(E(2, 3))

vv_open = floquet_expansion(L, ω, t, VanVleck(), 3)
bd_open = floquet_expansion(L, ω, t, BlockDiagonal(P), 3)

# Let us evaluate both effective Liouvillians at ``\omega = 12`` and compare the reduced
# 2-level slow-manifold dynamics against exact 3-level time-dependent Lindblad evolution.

eval_coeff(c, subs) = ComplexF64(to_complex(substitute(c, subs)))

function level_matrix(expr, dim::Int, subs)
  Id = Matrix{ComplexF64}(I, dim, dim)
  acc = zeros(ComplexF64, dim, dim)
  for (term, c) in expr
    val = eval_coeff(c, subs)
    mat = copy(Id)
    for op in term.ops
      is_transition(op) || error("Expected Transition operator, got $(op)")
      step = zeros(ComplexF64, dim, dim)
      step[op.l1, op.l2] = 1.0
      mat = mat * step
    end
    acc .+= val .* mat
  end
  return acc
end

function level_superop_matrix(L_op::SuperOperator, dim::Int, subs)
  M = zeros(ComplexF64, dim^2, dim^2)
  for (term, c) in L_op
    l = level_matrix(left_operator(term), dim, subs)
    r = level_matrix(right_operator(term), dim, subs)
    M .+= eval_coeff(c, subs) .* kron(transpose(r), l)
  end
  return M
end

ω_ae = 12.0
M_vv = level_superop_matrix(effective_generator(vv_open), 3, Dict(ω => ω_ae))
M_bd = level_superop_matrix(effective_generator(bd_open), 3, Dict(ω => ω_ae))

P_mat = level_matrix(P, 3, Dict())
Π_P = kron(transpose(P_mat), P_mat)
Π_Q = Matrix{ComplexF64}(I, 9, 9) - Π_P

# The slow-to-fast leakage norm drops from ``\sim 2.5 \times 10^{-3}`` in `VanVleck()` to
# exact zero in `BlockDiagonal(P)`:

norm(Π_Q * M_vv * Π_P), norm(Π_Q * M_bd * Π_P)

# Because ``P\rho P`` is decoupled, its ``4 \times 4`` block `M_slow` evolves an initial ground
# state ``\rho(0) = |1\rangle\langle 1|`` on its own. Comparing stroboscopic populations over
# 40 drive periods confirms close agreement with the full 9-dimensional driven Lindblad
# evolution:

slow_idx = [1, 2, 4, 5]
M_slow = M_bd[slow_idx, slow_idx]

L0 = level_superop_matrix(
  SuperOperator(
    hamiltonian_action((1 // 3) * (E(1, 1) - E(2, 2)) + 3 * E(3, 3)) +
    2 * dissipator(E(1, 3)) +
    (3 // 2) * dissipator(E(2, 3)),
  ),
  3,
  Dict(),
)
L1 = level_superop_matrix(
  SuperOperator(hamiltonian_action(E(1, 3) + E(3, 1) + E(2, 3) + E(3, 2))), 3, Dict()
)
L2 = level_superop_matrix(SuperOperator(hamiltonian_action(E(1, 3) + E(3, 1))), 3, Dict())

function exact_lambda_period_propagator(L0, L1, L2, ω_val::Float64; nsteps::Int=40)
  T = 2π / ω_val
  dt = T / nsteps
  U = Matrix{ComplexF64}(I, 9, 9)
  for j in 1:nsteps
    tm = (j - 0.5) * dt
    U = exp(dt .* (L0 .+ cos(ω_val * tm) .* L1 .+ cos(2 * ω_val * tm) .* L2)) * U
  end
  return U
end

function stroboscopic_populations(U_exact, U_slow, nperiods::Int)
  v_exact = zeros(ComplexF64, 9)
  v_exact[1] = 1.0
  v_slow = ComplexF64[1.0, 0.0, 0.0, 0.0]
  p1_exact = Float64[]
  p2_exact = Float64[]
  p1_slow = Float64[]
  p2_slow = Float64[]
  for _ in 0:nperiods
    push!(p1_exact, real(v_exact[1]))
    push!(p2_exact, real(v_exact[5]))
    push!(p1_slow, real(v_slow[1]))
    push!(p2_slow, real(v_slow[4]))
    v_exact = U_exact * v_exact
    v_slow = U_slow * v_slow
  end
  return p1_exact, p2_exact, p1_slow, p2_slow
end

T_ae = 2π / ω_ae
nperiods = 40
U_exact = exact_lambda_period_propagator(L0, L1, L2, ω_ae)
U_slow = exp(T_ae .* M_slow)
ts = [k * T_ae for k in 0:nperiods]
p1_exact, p2_exact, p1_slow, p2_slow = stroboscopic_populations(U_exact, U_slow, nperiods)

plot(
  ts,
  [p1_exact p1_slow p2_exact p2_slow];
  lw=2,
  linestyle=[:solid :dash :solid :dash],
  label=[
    "ρ₁₁ exact (3-level)"
    "ρ₁₁ BlockDiagonal (2-level)"
    "ρ₂₂ exact (3-level)"
    "ρ₂₂ BlockDiagonal (2-level)"
  ],
  xlabel="Stroboscopic time t = n T",
  ylabel="Slow-manifold population",
  title="Floquet adiabatic elimination via BlockDiagonal(P) (ω = 12)",
  legend=:right,
)

# ## References
#
# ```@bibliography
# Pages = ["normal_forms_and_subspaces.md"]
# Canonical = false
# ```
