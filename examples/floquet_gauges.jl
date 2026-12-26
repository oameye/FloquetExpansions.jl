# # [Choosing a Floquet gauge on a driven qubit](@id floquet-gauges-examples)
#
# Every Floquet gauge represents the same driven evolution up to a time-independent similarity
# ``W = e^{\mathcal{S}}``, so all gauges share the same quasienergy spectrum through the
# retained order. They differ in what can be read directly from the effective generator without
# applying micromotion dressing.
#
# In this example we follow a single two-harmonic driven qubit from closed stroboscopic
# dynamics to open steady-state readout, seeing where each free-algebra gauge
# ([`VanVleck`](@ref), [`FloquetMagnus`](@ref), [`BrillouinWigner`](@ref),
# [`DesCloizeaux`](@ref), [`Cayley`](@ref)) and [`ObservableGauge`](@ref) earns its place
# [Bukov2015, Eckardt2015, Mikami2016Brillouin, Ikeda2021](@cite).

# ## The driven qubit
#
# Consider a qubit driven at both the fundamental frequency ``\omega`` and its second harmonic
# ``2\omega``,
#
# ```math
# H(t) = \frac{1}{2}\sigma_z + \frac{2}{5}\cos(\omega t)\sigma_x + \frac{3}{10}\sin(2\omega t)\sigma_y.
# ```
#
# Including the second harmonic allows three nonzero harmonics to sum to zero
# (``1 + 1 - 2 = 0``), which activates the cubic splitting between odd wave-operator gauges
# already at order ``\omega^{-3}``.

using FloquetExpansions
using LinearAlgebra
using Plots
using SecondQuantizedAlgebra:
  SuperOperator, is_pauli, left_operator, right_operator, substitute, to_complex
using Symbolics: @variables

pauli = PauliSpace(:qubit_story)
σx = Pauli(pauli, :σ, 1)
σy = Pauli(pauli, :σ, 2)
σz = Pauli(pauli, :σ, 3)

@variables ω::Real t::Real t0::Real
H = (1 // 2) * σz + (2 // 5) * cos(ω * t) * σx + (3 // 10) * sin(2 * ω * t) * σy

# ## Phase independence versus stroboscopic anchoring
#
# Expand ``H(t)`` to `order = 4` (through ``\omega^{-3}``) in [`VanVleck`](@ref) and
# [`FloquetMagnus`](@ref) anchored at a symbolic initial time ``t_0``.

vv = floquet_expansion(H, ω, t, VanVleck(), 4)
fm = floquet_expansion(H, ω, t, FloquetMagnus(t0), 4)

# At order ``\omega^{-1}``, [`VanVleck`](@ref) is completely independent of ``t_0`` (here it
# vanishes identically because the two drive harmonics have different frequencies):

effective_component(vv, 1)

# By contrast, [`FloquetMagnus`](@ref) pulls the initial-time micromotion kick into the
# effective generator so that ``K_{\mathrm{FM}}(t_0) = 0``:

effective_component(fm, 1)

# This trade-off works both ways. If you truncate `FloquetMagnus(t0)` at order ``\omega^{-1}``,
# those ``t_0``-dependent terms induce a spurious ``\mathcal{O}(\omega^{-2})`` phase dependence
# in the approximate quasienergies [Eckardt2015](@cite), which is absent in `VanVleck()`. On
# the other hand, if you prepare a state at ``t_0`` and measure stroboscopically at
# ``t_0 + nT``, bare ``\exp(-i H_{\mathrm{FM}}(t_0) T)`` reproduces the exact one-period
# propagator ``U(t_0 + T, t_0)`` directly, whereas bare ``\exp(-i H_{\mathrm{VV}} T)`` omits
# the kick ``e^{\pm iK_{\mathrm{VV}}(t_0)}`` and suffers an ``\mathcal{O}(\omega^{-1})``
# phase-dependent error until dressed [Bukov2015](@cite).
#
# Let us verify this against midpoint time-sliced evolution of ``H(t)`` at ``\omega = 8``.

const PAULI_MATS = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])

eval_coeff(c, subs) = ComplexF64(to_complex(substitute(c, subs)))

function pauli_matrix(expr, subs)
  Id = Matrix{ComplexF64}(I, 2, 2)
  acc = zeros(ComplexF64, 2, 2)
  for (term, c) in expr
    val = eval_coeff(c, subs)
    mat = copy(Id)
    for op in term.ops
      is_pauli(op) || error("Expected Pauli operator, got $(op)")
      mat = mat * PAULI_MATS[op.l1]
    end
    acc .+= val .* mat
  end
  return acc
end

function exact_period_propagator(ω_val::Float64, t0_val::Float64; nsteps::Int=240)
  T = 2π / ω_val
  dt = T / nsteps
  H0 = 0.5 * PAULI_MATS[3]
  Hx = 0.4 * PAULI_MATS[1]
  Hy = 0.3 * PAULI_MATS[2]
  U = Matrix{ComplexF64}(I, 2, 2)
  for j in 1:nsteps
    tm = t0_val + (j - 0.5) * dt
    Ht = H0 .+ cos(ω_val * tm) .* Hx .+ sin(2 * ω_val * tm) .* Hy
    U = exp((-im * dt) .* Ht) * U
  end
  return U
end

ω_test = 8.0
T_test = 2π / ω_test
phases = range(0.0, 2π; length=41)

U_vv_bare = exp((-im * T_test) .* pauli_matrix(effective_generator(vv), Dict(ω => ω_test)))
K_vv_expr = micromotion(vv)(t0)
H_fm_expr = effective_generator(fm)

err_vv_bare = Float64[]
err_vv_dressed = Float64[]
err_fm_bare = Float64[]

for φ in phases
  t0_val = φ / ω_test
  subs = Dict(ω => ω_test, t0 => t0_val)
  U_exact = exact_period_propagator(ω_test, t0_val)
  U_fm_bare = exp((-im * T_test) .* pauli_matrix(H_fm_expr, subs))
  K_vv_mat = pauli_matrix(K_vv_expr, subs)
  U_vv_dressed = exp((-im) .* K_vv_mat) * U_vv_bare * exp(im .* K_vv_mat)

  push!(err_vv_bare, opnorm(U_vv_bare - U_exact))
  push!(err_vv_dressed, opnorm(U_vv_dressed - U_exact))
  push!(err_fm_bare, opnorm(U_fm_bare - U_exact))
end

plot(
  phases ./ π,
  [err_vv_bare err_fm_bare err_vv_dressed];
  yscale=:log10,
  lw=2,
  linestyle=[:solid :solid :dash],
  label=["VanVleck (bare)" "FloquetMagnus(t₀) (bare)" "VanVleck (kick-dressed)"],
  xlabel="Initial phase ω t₀ / π",
  ylabel="‖U_approx − U(t₀ + T, t₀)‖₂",
  title="Stroboscopic one-period error versus initial phase (ω = 8)",
  legend=:right,
)

# Bare `FloquetMagnus(t0)` matches kick-dressed `VanVleck()` across the entire cycle
# (``\sim 7 \times 10^{-5}``), nearly three orders of magnitude below bare `VanVleck()`.

# ## Wave-operator gauges: Hermiticity, scalar shifts, and cubic splitting
#
# Now expand the same qubit in the three wave-operator gauges: [`BrillouinWigner`](@ref),
# [`DesCloizeaux`](@ref), and [`Cayley`](@ref).

bw = floquet_expansion(H, ω, t, BrillouinWigner(), 4)
dc = floquet_expansion(H, ω, t, DesCloizeaux(), 4)
cy = floquet_expansion(H, ω, t, Cayley(), 4)

# Because `BrillouinWigner()` uses the non-odd series ``f(x) = e^x - 1``, its effective
# Hamiltonian acquires a non-Hermitian part starting at ``\omega^{-2}``:

simplify((effective_component(bw, 2) - adjoint(effective_component(bw, 2))) / 2)

# A striking consequence of non-Lie associative series is sensitivity to a pure global phase
# [Mikami2016Brillouin](@cite). Adding a c-number drive ``\mu\cos(\omega t)I`` to ``H(t)``
# leaves `VanVleck()` identically unchanged, whereas `BrillouinWigner()` absorbs ``\mu`` into
# a non-Hermitian ``\omega^{-2}`` operator term:

@variables μ::Real
H_shifted = H + μ * cos(ω * t) * one(σz)
bw_scalar_artifact = simplify(
  effective_component(floquet_expansion(H_shifted, ω, t, BrillouinWigner(), 3), 2) -
  effective_component(bw, 2),
)

# Replacing ``e^x - 1`` by a real odd function restores Hermiticity. Both
# [`DesCloizeaux`](@ref) (``\sinh x``, ``f_3 = +1/6``) and [`Cayley`](@ref)
# (``2\tanh(x/2)``, ``f_3 = -1/12``) coincide identically with `VanVleck()` through
# ``\omega^{-2}`` and split with opposite signs (ratio ``-2``) at ``\omega^{-3}``:

δ_dc = simplify(effective_component(dc, 3) - effective_component(vv, 3))

#

δ_cy = simplify(effective_component(cy, 3) - effective_component(vv, 3))

# ## Adding dissipation: bare steady-state readout without dressing
#
# Finally, couple the very same driven qubit to spontaneous emission at rate ``\gamma = 2/5``,
#
# ```math
# \mathcal{L}(t) = -i[H(t), \,\cdot\,] + \frac{2}{5}\mathcal{D}[\sigma_-],
# ```
#
# and suppose an experiment measures the period-averaged steady-state polarization
# ``\langle \operatorname{Tr}(\sigma_z \rho_{\mathrm{NESS}}(t)) \rangle``. Compare the bare
# steady-state expectation value ``\operatorname{Tr}(\sigma_z \rho_{\mathrm{eff}})`` (without
# micromotion dressing) across [`VanVleck`](@ref), [`ObservableGauge`](@ref), and
# [`BrillouinWigner`](@ref) at `order = 3`.

σminus = (1 // 2) * (σx - im * σy)
L = hamiltonian_action(H) + (2 // 5) * dissipator(σminus)

vv_open = floquet_expansion(L, ω, t, VanVleck(), 3)
og_open = floquet_expansion(L, ω, t, ObservableGauge(σz), 3)
bw_open = floquet_expansion(L, ω, t, BrillouinWigner(), 3)

function pauli_superop_matrix(L_op::SuperOperator, subs)
  M = zeros(ComplexF64, 4, 4)
  for (term, c) in L_op
    l = pauli_matrix(left_operator(term), subs)
    r = pauli_matrix(right_operator(term), subs)
    M .+= eval_coeff(c, subs) .* kron(transpose(r), l)
  end
  return M
end

function exact_period_avg_sz(ω_val::Float64; nsteps::Int=200)
  T = 2π / ω_val
  dt = T / nsteps
  L0 = pauli_superop_matrix(
    SuperOperator(hamiltonian_action((1 // 2) * σz) + (2 // 5) * dissipator(σminus)), Dict()
  )
  L1 = pauli_superop_matrix(SuperOperator(hamiltonian_action((2 // 5) * σx)), Dict())
  L2 = pauli_superop_matrix(SuperOperator(hamiltonian_action((3 // 10) * σy)), Dict())
  steps = [
    exp(
      dt .*
      (L0 .+ cos(ω_val * (j - 0.5) * dt) .* L1 .+ sin(2 * ω_val * (j - 0.5) * dt) .* L2),
    ) for j in 1:nsteps
  ]
  U = Matrix{ComplexF64}(I, 4, 4)
  for S in steps
    U = S * U
  end
  F = eigen(U)
  ρ0 = reshape(F.vectors[:, argmin(abs.(F.values .- 1.0))], 2, 2)
  ρ0 ./= tr(ρ0)
  v = vec(ρ0)
  acc = 0.0
  for S in steps
    v = S * v
    acc += real(tr(PAULI_MATS[3] * reshape(v, 2, 2)))
  end
  return acc / nsteps
end

function bare_steady_sz(expansion, ω_val::Float64)
  M = pauli_superop_matrix(effective_generator(expansion), Dict(ω => ω_val))
  F = eigen(M)
  ρ = reshape(F.vectors[:, argmin(abs.(F.values))], 2, 2)
  ρ ./= tr(ρ)
  return real(tr(PAULI_MATS[3] * ρ))
end

ω_grid = [6.0, 8.0, 12.0, 16.0, 24.0]
exact_sz = [exact_period_avg_sz(w) for w in ω_grid]
err_vv_sz = [abs(bare_steady_sz(vv_open, w) - ex) for (w, ex) in zip(ω_grid, exact_sz)]
err_og_sz = [abs(bare_steady_sz(og_open, w) - ex) for (w, ex) in zip(ω_grid, exact_sz)]
err_bw_sz = [abs(bare_steady_sz(bw_open, w) - ex) for (w, ex) in zip(ω_grid, exact_sz)]

plot(
  ω_grid,
  [err_vv_sz err_og_sz err_bw_sz];
  xscale=:log10,
  yscale=:log10,
  marker=[:circle :diamond :square],
  lw=2,
  linestyle=[:solid :solid :dash],
  label=["VanVleck (bare)" "ObservableGauge(σz) (bare)" "BrillouinWigner (bare)"],
  xlabel="Drive frequency ω",
  ylabel="|Tr(σz ρ_eff) − ⟨Tr(σz ρ_NESS(t))⟩|",
  title="Period-averaged σz readout error without dressing",
  legend=:bottomleft,
)

# Without dressing, `VanVleck()` retains an ``\mathcal{O}(\omega^{-2})`` readout bias because
# ``\langle \mathcal{D}_{\mathrm{VV}}^\dagger(\sigma_z) \rangle \neq \sigma_z``
# [Ikeda2021](@cite). Both `ObservableGauge(σz)` (which enforces
# ``\langle \mathcal{D}^\dagger(\sigma_z) \rangle = \sigma_z`` directly) and
# `BrillouinWigner()` (whose zero eigenmode equals ``\langle \rho_{\mathrm{NESS}}(t) \rangle``)
# cancel the ``\omega^{-2}`` bias completely and converge at ``\mathcal{O}(\omega^{-4})``.

# ## References
#
# ```@bibliography
# Pages = ["floquet_gauges.md"]
# Canonical = false
# ```
