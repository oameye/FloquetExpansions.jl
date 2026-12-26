# # [Driven oscillators: Birkhoff normal forms and the Rahav gauge](@id driven-oscillator-gauges-examples)
#
# Driven bosonic modes and continuous-variable particles expose two gauge constructions that
# work directly in infinite-dimensional operator algebras without a Fock truncation:
#
# 1. [`BirkhoffNormalForm`](@ref) removes non-resonant photon-number-changing processes to
#    isolate diagonal frequency shifts [Gustavson1966, Venkatraman2022, Xiao2025](@cite) and
#    flags exact multiphoton resonances immediately [Shillito2022](@cite).
# 2. [`ObservableGauge`](@ref) on canonical phase-space coordinates recovers the Rahav gauge
#    ``\langle \mathcal{D}(x) \rangle = x`` while illustrating Rahav, Gilary, and Fishman's
#    irreducible ``\omega^{-4}`` position-dependent kinetic term [Grozdanov1988, Rahav2003,
#    Rahav2003PRL](@cite).

using FloquetExpansions
using LinearAlgebra
using SecondQuantizedAlgebra: is_destroy, substitute, to_complex
using Symbolics: @variables

# ## Isolating number-conserving shifts with `BirkhoffNormalForm`
#
# Consider a bosonic mode driven by both linear and two-photon parametric terms at ``\omega``
# and ``2\omega``,
#
# ```math
# H(t) = \frac{1}{2} a^\dagger a
# + \cos(\omega t)\bigl(a + a^\dagger + a^2 + (a^\dagger)^2\bigr)
# + \cos(2\omega t)\bigl(a^2 + (a^\dagger)^2\bigr).
# ```

fb = FockSpace(:osc_story)
a = Destroy(fb, :a)
n = a' * a
@variables ω::Real t::Real

H_osc =
  (1 // 2) * n +
  cos(ω * t) * (a + a' + a * a + a' * a') +
  cos(2 * ω * t) * (a * a + a' * a')

# Plain [`VanVleck`](@ref) eliminates the explicit time dependence, yet leaves static
# photon-number-changing squeezing and displacement terms inside ``H_{\mathrm{eff}}``:

vv_osc = floquet_expansion(H_osc, ω, t, VanVleck(), 3)
effective_generator(vv_osc)

# Switching to [`BirkhoffNormalForm`](@ref) graded by ``n = a^\dagger a`` eliminates all
# non-resonant terms outside ``\ker(\operatorname{ad}_n)`` cutoff-free, collapsing the
# effective Hamiltonian to a pure function of the photon number:

bnf_osc = floquet_expansion(H_osc, ω, t, BirkhoffNormalForm(n), 3)
effective_generator(bnf_osc)

# Let us check on a truncated Fock space at ``\omega = 10`` that `bnf_osc` is strictly diagonal
# in the Fock basis while reproducing the low-lying eigenvalues of `vv_osc` through
# ``\mathcal{O}(\omega^{-2})``:

function fock_eval(expr, ω_val::Float64; dim::Int=10)
  amat = diagm(1 => sqrt.(1.0:(dim - 1)))
  adag = copy(amat')
  Id = Matrix{ComplexF64}(I, dim, dim)
  acc = zeros(ComplexF64, dim, dim)
  for (term, c) in expr
    val = ComplexF64(to_complex(substitute(c, Dict(ω => ω_val))))
    mat = copy(Id)
    for op in term.ops
      mat = mat * (is_destroy(op) ? amat : adag)
    end
    acc .+= val .* mat
  end
  return acc
end

H_vv_mat = fock_eval(effective_generator(vv_osc), 10.0)
H_bnf_mat = fock_eval(effective_generator(bnf_osc), 10.0)

off_diagonal_bnf = norm(H_bnf_mat - Diagonal(diag(H_bnf_mat)))
low_level_diff = norm(
  eigvals(Hermitian(H_vv_mat))[1:5] - eigvals(Hermitian(H_bnf_mat))[1:5]
)
off_diagonal_bnf, low_level_diff

# When a grading-changing process sits on an exact resonance with ``H_0``, the homological
# divisor vanishes and `BirkhoffNormalForm` reports the resonance rather than producing a
# silent small-denominator blow-up [Shillito2022](@cite). For two modes with
# ``H_0 = n_1 - n_2``, the pairing term ``a_1 a_2`` commutes with ``H_0`` while changing the
# total excitation ``Q = n_1 + n_2`` by ``-2``:

f1 = FockSpace(:res_mode_1)
f2 = FockSpace(:res_mode_2)
h12 = f1 ⊗ f2
a1 = Destroy(h12, :a, 1)
a2 = Destroy(h12, :b, 2)
Q_tot = a1' * a1 + a2' * a2

H_res =
  a1' * a1 - a2' * a2 +
  expim(-ω * t) * (a1' * a1 + a1 * a2) +
  expim(ω * t) * (a1' * a1 + a1' * a2')

try
  floquet_expansion(H_res, ω, t, BirkhoffNormalForm(Q_tot), 2)
catch err
  err
end

# ## The Rahav gauge on a driven anharmonic particle
#
# Turn now to a 1D particle in a harmonic trap driven by a spatially inhomogeneous cubic
# potential on `PhaseSpace`,
#
# ```math
# H(t) = \frac{1}{2} p^2 + \frac{1}{2} x^2 + \cos(\omega t)\, x^3.
# ```
#
# Grozdanov and Raković proved that aligning both ``x`` and ``p`` simultaneously is
# overdetermined at ``\omega^{-4}`` whenever ``\partial_x^2 V(x) \neq 0``
# [Grozdanov1988](@cite). Rahav, Gilary, and Fishman resolved this by aligning only the
# position coordinate, ``\langle \mathcal{D}(x) \rangle = x``, so that the effective coordinate
# tracks the cycle-averaged physical position [Rahav2003, Rahav2003PRL](@cite).

ps = PhaseSpace(:rahav_story)
x = Position(ps, :x)
p = Momentum(ps, :p)
H_rahav = (1 // 2) * p * p + (1 // 2) * x * x + cos(ω * t) * (x * x * x)

vv_r = floquet_expansion(H_rahav, ω, t, VanVleck(), 5)
rh_r = floquet_expansion(H_rahav, ω, t, ObservableGauge(x), 5)

# Through ``\omega^{-3}`` both gauges coincide, generating the familiar Kapitza ponderomotive
# potential ``\propto x^4 / \omega^2`` at second order:

effective_component(rh_r, 2)

# At ``\omega^{-4}``, `ObservableGauge(x)` shifts `VanVleck()` by a static coordinate
# transformation to cancel the ``\omega^{-4}`` position dressing defect:

simplify(effective_component(rh_r, 4) - effective_component(vv_r, 4))

# Inspecting the full fourth-order Rahav Hamiltonian reveals a classic subtlety emphasized by
# Rahav et al. [Rahav2003PRL](@cite): enforcing ``\langle \mathcal{D}(x) \rangle = x`` does not
# eliminate all momentum dependence; an irreducible position-dependent kinetic term
# ``\propto x^2 p^2 / \omega^4`` persists alongside the quantum potential correction:

effective_component(rh_r, 4)

# ## References
#
# ```@bibliography
# Canonical = false
# ```
