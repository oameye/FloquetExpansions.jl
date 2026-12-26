struct NoJumpFrame{X}
  effective::Vector{X}
  kick::Vector{Harmonics{X}}
  inverse::Vector{Harmonics{X}}
end

function kick_inverse(K::Vector{Harmonics{X}}, identity::X, N::Int) where {X}
  A = kick_add(kick_identity(identity, N), K, N, 1, -1)
  result = kick_identity(identity, N)
  power = kick_identity(identity, N)
  for _ in 1:N
    power = kick_mul(power, A, N)
    result = kick_add(result, power, N, 1, 1)
  end
  return result
end

function frame_kicks(::HoriDeprit, G::Vector{<:Harmonics}, identity, N::Int)
  return kick_exp(G, identity, N), kick_exp(kick_scale(G, N, -1), identity, N)
end

function frame_kicks(::BlochFeshbach, Y::Vector{<:Harmonics}, identity, N::Int)
  return Y, kick_inverse(Y, identity, N)
end

function native_apply_functional(
  H::Harmonics{X}, gauge::G, zero_element::X
) where {G<:Gauge,X}
  total = zero_element
  for (k, value) in H
    weight = gauge_harmonic_weight(gauge, k)
    iszero(weight) && continue
    total = total + weight * value
  end
  return total
end

no_jump_gauge_coeff(algorithm::BlochFeshbach, p::Int) = gauge_g_coeff(algorithm.gauge, p)
no_jump_gauge_coeff(algorithm::HoriDeprit, p::Int) = gauge_f_coeff(algorithm.gauge, p)

function needs_no_jump_power(algorithm::ExpansionAlgorithm, p::Int, order::Int, N::Int)
  for q in p:(p + N - order)
    iszero(no_jump_gauge_coeff(algorithm, q)) || return true
  end
  return false
end

function native_gauge_offset!(
  powers::Dict{Tuple{Int,Int},Harmonics{X}},
  algorithm::A,
  series::Vector{Harmonics{X}},
  order::Int,
  N::Int,
  zero_element::X,
) where {A<:Union{BlochFeshbach,HoriDeprit},X}
  gauge = algorithm.gauge
  offset = native_apply_functional(series[order + 1], gauge, zero_element)
  for p in 2:order
    needs_no_jump_power(algorithm, p, order, N) || continue
    power_po = Harmonics{X}()
    for k in 1:(order - p + 1)
      term_prod = harmonic_product(powers[(1, k)], powers[(p - 1, order - k)])
      isempty(term_prod) && continue
      power_po = harmonic_combine(power_po, term_prod, 1, 1)
    end
    order < N && (powers[(p, order)] = power_po)
    c = no_jump_gauge_coeff(algorithm, p)
    iszero(c) && continue
    term = native_apply_functional(power_po, gauge, zero_element)
    iszero(term) || (offset = offset + c * term)
  end
  return offset
end

function no_jump_recurrence(
  algorithm::BlochFeshbach{G}, Q::Harmonics{X}, N::Int
) where {G<:Gauge,X}
  Q0 = Q[0]
  zero_element = zero(Q0)
  E = X[Q0]
  Y = initial_kick(algorithm, Q)
  N == 0 && return E, Y
  push!(Y, harmonic_integral(Q))
  powers = Dict{Tuple{Int,Int},Harmonics{X}}()
  for order in 1:N
    base = -native_gauge_offset!(powers, algorithm, Y, order, N, zero_element)
    trial = iszero(base) ? Y[order + 1] : harmonic_with_static(Y[order + 1], base)
    res = bf_static_residual(Q, Y, E, order, trial)
    En = harmonic_average(res, zero_element)
    push!(E, En)
    Y[order + 1] = trial
    order < N && (powers[(1, order)] = trial)
    order < N && push!(Y, harmonic_integral(res))
  end
  return E, Y
end

function no_jump_recurrence(
  algorithm::HoriDeprit{G}, Q::Harmonics{X}, N::Int
) where {G<:Gauge,X}
  Q0 = Q[0]
  zero_element = zero(Q0)
  E = X[Q0]
  G_series = initial_kick(algorithm, Q)
  N == 0 && return E, G_series
  powers = Dict{Tuple{Int,Int},Harmonics{X}}()
  for order in 1:N
    base = -native_gauge_offset!(powers, algorithm, G_series, order, N, zero_element)
    if !iszero(base)
      G_series[order + 1] = harmonic_with_static(G_series[order + 1], base)
    end
    order < N && (powers[(1, order)] = G_series[order + 1])
    W = hd_generator_series(Q, G_series, order)[order + 1]
    En = harmonic_average(W, zero_element)
    push!(E, En)
    order < N && push!(G_series, harmonic_integral(W))
  end
  return E, G_series
end

function no_jump_frame(
  algorithm::A, Q::Harmonics{X}, N::Int
) where {A<:Union{BlochFeshbach,HoriDeprit},X}
  effective, kick = no_jump_recurrence(algorithm, Q, N)
  return NoJumpFrame{X}(effective, frame_kicks(algorithm, kick, one(Q[0]), N)...)
end

function endpoint_value(series::Vector{Harmonics{X}}, zero_element::X) where {X}
  return X[sum(values(harmonics); init=zero_element) for harmonics in series]
end

function transported_jump(frame::NoJumpFrame{X}, J::Harmonics{X}, N::Int) where {X}
  series = kick_zero(X, N)
  series[1] = J
  return kick_mul(kick_mul(frame.inverse, series, N), frame.kick, N)
end

function series_product(A::Vector{X}, B::Vector{X}, N::Int, zero_element::X) where {X}
  result = X[zero_element for _ in 0:N]
  for (i, a) in pairs(A), (j, b) in pairs(B)
    i + j - 2 <= N || continue
    result[i + j - 1] += a * b
  end
  return result
end

function effective_powers(frame::NoJumpFrame{X}, N::Int) where {X}
  identity = one(frame.effective[1])
  zero_element = zero(identity)
  power = X[n == 0 ? identity : zero_element for n in 0:N]
  powers = [power]
  for p in 1:N
    power = series_product(power, frame.effective, N - p, zero_element)
    push!(powers, power)
  end
  return powers
end
