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

function max_bf_gauge_power(gauge::G, order::Int) where {G<:Gauge}
  highest = 1
  for p in 2:order
    iszero(gauge_g_coeff(gauge, p)) || (highest = p)
  end
  return highest
end

function max_hd_gauge_power(gauge::G, order::Int) where {G<:Gauge}
  highest = 1
  for p in 2:order
    iszero(gauge_f_coeff(gauge, p)) || (highest = p)
  end
  return highest
end

function native_bf_gauge_offset(
  gauge::G, Y::Vector{Harmonics{X}}, order::Int, zero_element::X
) where {G<:Gauge,X}
  offset = native_apply_functional(Y[order + 1], gauge, zero_element)
  max_p = max_bf_gauge_power(gauge, order)
  max_p == 1 && return offset
  A = kick_zero(X, order)
  for n in 1:(order - 1)
    A[n + 1] = Y[n + 1]
  end
  power = A
  for p in 2:max_p
    power = kick_mul(power, A, order)
    c = gauge_g_coeff(gauge, p)
    iszero(c) && continue
    term = native_apply_functional(power[order + 1], gauge, zero_element)
    iszero(term) || (offset = offset + c * term)
  end
  return offset
end

function native_hd_gauge_offset(
  gauge::G, G_series::Vector{Harmonics{X}}, order::Int, zero_element::X
) where {G<:Gauge,X}
  offset = native_apply_functional(G_series[order + 1], gauge, zero_element)
  max_p = max_hd_gauge_power(gauge, order)
  max_p == 1 && return offset
  A = kick_zero(X, order)
  for n in 1:(order - 1)
    A[n + 1] = G_series[n + 1]
  end
  power = A
  for p in 2:max_p
    power = kick_mul(power, A, order)
    c = gauge_f_coeff(gauge, p)
    iszero(c) && continue
    term = native_apply_functional(power[order + 1], gauge, zero_element)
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
  gauge = algorithm.gauge
  for order in 1:N
    base = -native_bf_gauge_offset(gauge, Y, order, zero_element)
    trial = iszero(base) ? Y[order + 1] : harmonic_with_static(Y[order + 1], base)
    res = bf_static_residual(Q, Y, E, order, trial)
    En = harmonic_average(res, zero_element)
    push!(E, En)
    Y[order + 1] = trial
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
  gauge = algorithm.gauge
  for order in 1:N
    base = -native_hd_gauge_offset(gauge, G_series, order, zero_element)
    if !iszero(base)
      G_series[order + 1] = harmonic_with_static(G_series[order + 1], base)
    end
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
