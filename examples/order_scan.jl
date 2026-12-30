# # [Choosing the order: a driven qubit](@id order-scan-example)
#
# A high-frequency expansion does not always improve with the order. Here we scan the order for a
# driven qubit and compare each truncation with the exact quasienergy, obtained independently by
# propagating the qubit over one period. The background is on the
# [validity page](@ref validity-theory).

using FloquetExpansions
using LinearAlgebra
using Plots
using SecondQuantizedAlgebra: substitute, to_complex
using Symbolics: @variables

# ## Expansion
#
# The qubit has level splitting ``1`` and is driven with unit amplitude,
# ``H(t) = \sigma_z/2 + \cos(\omega t)\,\sigma_x``.

space = NLevelSpace(:qubit, 2)
σ(i, j) = Transition(space, :σ, i, j)
σz = σ(1, 1) - σ(2, 2)
σx = σ(1, 2) + σ(2, 1)
@variables ω::Real t::Real

H = σz / 2 + cos(ω * t) * σx
expansion = floquet_expansion(H, ω, t, BlochFeshbach(), 11)
effective_component(expansion, 2)

# One expansion contains all lower orders, because raising the order leaves the lower coefficients
# unchanged. The drive is symmetric in time, so every odd power of ``1/\omega`` vanishes:

[iszero(effective_component(expansion, n)) for n in 0:10]

# ## Exact quasienergy
#
# The one-period propagator ``U(T)`` has eigenvalues ``e^{\pm i\varepsilon T}``, so its trace gives
# the quasienergy ``\varepsilon`` modulo ``\omega``.

Sz = ComplexF64[1 0; 0 -1]
Sx = ComplexF64[0 1; 1 0]

function exact_quasienergy(frequency; steps=20000)
  T = 2π / frequency
  dt = T / steps
  U = Matrix{ComplexF64}(I, 2, 2)
  for j in 1:steps
    U = exp(-im * dt * (Sz / 2 + cos(frequency * (j - 0.5) * dt) * Sx)) * U
  end
  return acos(clamp(real(tr(U)) / 2, -1, 1)) / T
end

# The truncated effective Hamiltonian gives the same quantity from its eigenvalues.

function component_matrix(n, frequency)
  M = zeros(ComplexF64, 2, 2)
  for (term, coefficient) in effective_component(expansion, n)
    product = Matrix{ComplexF64}(I, 2, 2)
    for op in term.ops
      E = zeros(ComplexF64, 2, 2)
      E[op.l1, op.l2] = 1
      product *= E
    end
    M .+= ComplexF64(to_complex(substitute(coefficient, Dict(ω => frequency)))) .* product
  end
  return M
end

function truncated_quasienergy(order, frequency)
  T = 2π / frequency
  effective = sum(component_matrix(n, frequency) for n in 0:(order - 1))
  U = exp(-im * T * effective)
  return acos(clamp(real(tr(U)) / 2, -1, 1)) / T
end

# ## Order scan
#
# We scan the orders that add a nonzero term.

orders = 1:2:11
frequencies = [1.0, 2.0, 3.0, 5.0]
errors = [
  abs(truncated_quasienergy(order, w) - exact_quasienergy(w)) for
  order in orders, w in frequencies
]

plot(
  orders,
  errors;
  yscale=:log10,
  marker=:circle,
  xticks=orders,
  label=permutedims(["ω = $w" for w in frequencies]),
  xlabel="order",
  ylabel="quasienergy error",
  legend=:bottomleft,
)

# At ``\omega = 5`` the error falls at every step. At ``\omega = 1`` the drive is resonant with the
# level splitting, and raising the order does not help: order 5 is far worse than order 3. In
# between, at ``\omega = 2`` and ``\omega = 3``, the error falls overall but is slightly larger at order 11
# than at order 9. A single step up or down is therefore not conclusive.
#
# ## Judging without the exact result
#
# The size of the added terms separates these cases when no exact result is available.

term_sizes = [opnorm(component_matrix(n, w)) for n in 0:2:10, w in frequencies]

plot(
  orders,
  term_sizes;
  yscale=:log10,
  marker=:circle,
  xticks=orders,
  label=permutedims(["ω = $w" for w in frequencies]),
  xlabel="order that adds the term",
  ylabel="size of the added term",
  legend=:bottomleft,
)

# At ``\omega = 1`` the terms do not shrink, so raising the order cannot be trusted to help. At the
# larger frequencies the term added at order 11 is still far smaller than the first ones. The rise in
# the error at ``\omega = 2`` and ``\omega = 3`` is a fluctuation: at order 13 it falls again.
