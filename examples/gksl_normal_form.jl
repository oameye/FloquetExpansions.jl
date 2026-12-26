# # [GKSL normal form](@id gksl-normal-form-examples)
#
# A truncated van Vleck expansion of a driven Lindblad generator can leave the GKSL cone even
# when the microscopic evolution is completely positive. Rather than completing the truncated
# generator afterwards, [`GKSLNormalForm`](@ref) chooses an exact static similarity order by
# order so that every truncation is already of GKSL form while keeping the van Vleck Floquet
# spectrum through the retained order.
#
# Here we work through a driven Kerr oscillator with single-photon loss, inspect its symbolic
# drive-induced dissipation, compare it against raw [`VanVleck`](@ref) and exact one-period
# Floquet exponents on a Fock truncation, and declare a symbolic parameter regime with
# `assumptions`.

using FloquetExpansions
using LinearAlgebra
using Plots
using SecondQuantizedAlgebra: is_destroy, substitute, to_complex
using Symbolics: @variables

# ## Symbolic driven Kerr oscillator with loss
#
# Consider a single bosonic mode with detuning ``\Delta``, Kerr nonlinearity ``\chi``, coherent
# drive ``F \cos(\omega t)``, and single-photon loss at rate ``\kappa``.

h = FockSpace(:gksl_ex_kerr)
a = Destroy(h, :a)
@variables ω::Real t::Real Δ::Real χ::Real F::Real κ::Real

H = Δ * a' * a + χ * a' * a * a' * a + F * (a + a') * cos(ω * t)
L = hamiltonian_action(H) + κ * dissipator(a)

# Expanding to `order = 5` (retaining through ``\omega^{-4}``) in [`GKSLNormalForm`](@ref)
# keeps all four system parameters symbolic and yields exact rational-function rates:

normal_sym = floquet_expansion(L, ω, t, GKSLNormalForm(), 5)
channels(normal_sym)

# Alongside the dressed single-photon decay channel, the drive induces a second exact jump
# channel ``a^2 - 2 a^\dagger a`` born at fourth order with rate ``2 F^2 \kappa \chi^2 / \omega^4``.
# The declared sign cone and nonzero denominators are reported directly:

positivity_conditions(normal_sym), regularity_conditions(normal_sym)

# ## Comparing with the raw van Vleck gauge
#
# Evaluate at exact rational parameters and compare [`GKSLNormalForm`](@ref) with
# [`VanVleck`](@ref) at `order = 5`. Through ``\omega^{-3}`` the two gauges coincide; at
# ``\omega^{-4}`` a nonzero static similarity shifts the effective coefficients and restores
# positivity.

H_num = (1 // 2) * a' * a + (3 // 10) * a' * a * a' * a + (2 // 5) * (a + a') * cos(ω * t)
L_num = hamiltonian_action(H_num) + (4 // 5) * dissipator(a)

normal_num = floquet_expansion(L_num, ω, t, GKSLNormalForm(), 5)
vv_num = floquet_expansion(L_num, ω, t, VanVleck(), 5)

# In the jump basis of the normal form, the raw van Vleck Kossakowski matrix acquires a
# negative eigenvalue at finite ``\omega``, whereas the `GKSLNormalForm` Kossakowski matrix is
# positive semidefinite for every ``\omega > 0``:

B = jump_basis(normal_num)
C_normal = kossakowski(normal_num)
C_vv = kossakowski(vv_num, B)

eval_matrix(C, ω_val) = [ComplexF64(to_complex(substitute(c, Dict(ω => ω_val)))) for c in C]

ω_grid = [4.0, 6.0, 8.0, 12.0, 20.0]
min_eig_normal = [eigmin(Hermitian(eval_matrix(C_normal, w))) for w in ω_grid]
min_eig_vv = [eigmin(Hermitian(eval_matrix(C_vv, w))) for w in ω_grid]

hcat(ω_grid, min_eig_vv, min_eig_normal)

# ## Verifying the Floquet spectrum on a Fock truncation
#
# Because the static similarity preserves the Floquet spectrum order by order, the slowest
# eigenvalues of `effective_generator(normal)` approach the exact Floquet exponents
# ``T^{-1} \log \mathcal{U}(T)`` with error scaling as ``\mathcal{O}(\omega^{-N})`` for
# `order = N`. For a pure ``\cos(\omega t)`` drive, odd orders vanish so `order = 1, 3, 5`
# scale as ``\omega^{-2}, \omega^{-4}, \omega^{-6}``. Let us verify this on an 8-level Fock
# truncation.

function fock_matrices(dim::Int)
  amat = zeros(ComplexF64, dim, dim)
  for n in 1:(dim - 1)
    amat[n, n + 1] = sqrt(n)
  end
  return amat
end

function superop_matrix(Hmat::Matrix{ComplexF64}, jumps, rates)
  d = size(Hmat, 1)
  Id = Matrix{ComplexF64}(I, d, d)
  Lmat = -im * (kron(Id, Hmat) - kron(transpose(Hmat), Id))
  for (J, γ) in zip(jumps, rates)
    JdJ = J' * J
    Lmat .+= γ .* (kron(conj(J), J) .- 0.5 .* (kron(Id, JdJ) .+ kron(transpose(JdJ), Id)))
  end
  return Lmat
end

function exact_low_exponents(ω_val::Float64; dim::Int=8, nsteps::Int=200, k::Int=3)
  amat = fock_matrices(dim)
  nmat = amat' * amat
  L0 = superop_matrix(0.5 * nmat + 0.3 * nmat * nmat, (amat,), (0.8,))
  Ld = superop_matrix(0.4 * (amat + amat'), (), ())
  T = 2π / ω_val
  dt = T / nsteps
  U = Matrix{ComplexF64}(I, dim^2, dim^2)
  for j in 1:nsteps
    tm = (j - 0.5) * dt
    U = exp(dt .* (L0 .+ cos(ω_val * tm) .* Ld)) * U
  end
  eigs = sort(eigvals(U); by=abs, rev=true)[1:k]
  return log.(eigs) ./ T
end

function eval_qadd_fock(expr, amat::Matrix{ComplexF64}, ω_val::Float64)
  d = size(amat, 1)
  Id = Matrix{ComplexF64}(I, d, d)
  adag = copy(amat')
  acc = zeros(ComplexF64, d, d)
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

function normal_exponent_error(expansion, ω_val::Float64, exact_eigs; dim::Int=8)
  amat = fock_matrices(dim)
  H_eff = eval_qadd_fock(hamiltonian(expansion), amat, ω_val)
  chs = channels(expansion)
  jumps = [eval_qadd_fock(first(ch).jump, amat, ω_val) for ch in chs]
  rates = [
    real(ComplexF64(to_complex(substitute(last(ch), Dict(ω => ω_val))))) for ch in chs
  ]
  approx_eigs = eigvals(superop_matrix(H_eff, jumps, rates))
  return maximum(minimum(abs(λ - μ) for μ in approx_eigs) for λ in exact_eigs)
end

ω_scan = [6.0, 8.0, 12.0, 16.0, 24.0]
exact_by_ω = [exact_low_exponents(w) for w in ω_scan]
orders = (1, 3, 5)
expansions = [floquet_expansion(L_num, ω, t, GKSLNormalForm(), n) for n in orders]

errors = [
  [normal_exponent_error(expn, w, ex) for (w, ex) in zip(ω_scan, exact_by_ω)] for
  expn in expansions
]

p = plot(;
  xlabel="Drive frequency ω",
  ylabel="Max low-excitation exponent error",
  xscale=:log10,
  yscale=:log10,
  legend=:bottomleft,
  title="GKSLNormalForm Floquet-exponent convergence (driven Kerr)",
)
for (n, err) in zip(orders, errors)
  plot!(p, ω_scan, err; marker=:circle, lw=2, label="order = $n")
end
p

# ## Declaring a symbolic parameter regime with `assumptions`
#
# When a symbolic coefficient does not have a fixed sign on the positive orthant, pass linear
# homogeneous positivity constraints through `assumptions`. For a Kerr oscillator with net loss
# ``\kappa - \gamma > 0``:

@variables γ::Real
L_net = hamiltonian_action(H) + (κ - γ) * dissipator(a)
normal_net = floquet_expansion(L_net, ω, t, GKSLNormalForm(; assumptions=(κ - γ,)), 5)
channels(normal_net)

# Both the active cone inequality and the irreducible denominators are recorded on the result:

positivity_conditions(normal_net), regularity_conditions(normal_net)
