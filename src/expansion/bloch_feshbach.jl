struct SeriesNode
  left::Int
  right::Int
end

struct SeriesTerm{C}
  node::Int
  coefficient::C
end

struct SeriesPlan{K<:GaugeSeriesKind,H,C}
  letters::Vector{H}
  nodes::Vector{SeriesNode}
  connected_log::Vector{Dict{H,Vector{SeriesTerm{C}}}}
  effective::Vector{Vector{SeriesTerm{C}}}
end

struct LyndonBracketTable{H,C}
  letter_ids::Dict{H,Int}
  word_ids::Dict{Vector{H},Int}
  nodes::Vector{SeriesNode}
  expansions::Dict{Vector{H},WordPolynomial{H,C}}
end

struct AssociativeWordTable{H}
  letter_ids::Dict{H,Int}
  word_ids::Dict{Vector{H},Int}
  nodes::Vector{SeriesNode}
end

function LyndonBracketTable(letters::Vector{H}, ::Type{WordPolynomial{H,C}}) where {H,C}
  letter_ids = Dict{H,Int}(letter => index for (index, letter) in enumerate(letters))
  return LyndonBracketTable(
    letter_ids, Dict{Vector{H},Int}(), SeriesNode[], Dict{Vector{H},WordPolynomial{H,C}}()
  )
end

function AssociativeWordTable(letters::Vector{H}) where {H}
  letter_ids = Dict{H,Int}(letter => index for (index, letter) in enumerate(letters))
  return AssociativeWordTable(letter_ids, Dict{Vector{H},Int}(), SeriesNode[])
end

function lyndon_node!(table::LyndonBracketTable{H}, word::Vector{H}) where {H}
  length(word) == 1 && return table.letter_ids[only(word)]
  haskey(table.word_ids, word) && return table.word_ids[word]
  prefix, suffix = lyndon_standard_factorization(word)
  left = lyndon_node!(table, prefix)
  right = lyndon_node!(table, suffix)
  push!(table.nodes, SeriesNode(left, right))
  node = length(table.letter_ids) + length(table.nodes)
  table.word_ids[word] = node
  return node
end

function word_product_node!(table::AssociativeWordTable{H}, word::Vector{H}) where {H}
  length(word) == 1 && return table.letter_ids[only(word)]
  haskey(table.word_ids, word) && return table.word_ids[word]
  left = word_product_node!(table, word[1:(end - 1)])
  right = table.letter_ids[word[end]]
  push!(table.nodes, SeriesNode(left, right))
  node = length(table.letter_ids) + length(table.nodes)
  table.word_ids[word] = node
  return node
end

function compile_terms!(
  table::LyndonBracketTable{H,C}, polynomial::WordPolynomial{H,C}
) where {H,C}
  return SeriesTerm{C}[
    SeriesTerm(lyndon_node!(table, word), coefficient) for
    (word, coefficient) in lyndon_coordinates(polynomial, table.expansions)
  ]
end

function compile_terms!(
  table::AssociativeWordTable{H}, polynomial::WordPolynomial{H,C}
) where {H,C}
  return SeriesTerm{C}[
    SeriesTerm(word_product_node!(table, word), coefficient) for
    (word, coefficient) in polynomial.terms
  ]
end

function compile_series_terms!(table, series::Dict{H,WordPolynomial{H,C}}) where {H,C}
  compiled = Dict{H,Vector{SeriesTerm{C}}}()
  for (harmonic, polynomial) in series
    iszero(polynomial) || (compiled[harmonic] = compile_terms!(table, polynomial))
  end
  return compiled
end

struct GaugeWordFunctional{G<:Gauge}
  gauge::G
end

function (functional::GaugeWordFunctional)(series::Dict{Int,P}) where {P}
  total = zero(P)
  for (harmonic, polynomial) in series
    weight = gauge_harmonic_weight(functional.gauge, harmonic)
    iszero(weight) && continue
    add_scaled!(total, polynomial, weight)
  end
  return total
end

struct GaugeGCoeff{G<:Gauge}
  gauge::G
end

(coeff::GaugeGCoeff)(p::Int) = gauge_g_coeff(coeff.gauge, p)

function series_table(::LieSeriesGauge, letters::Vector{Int}, ::Type{P}) where {P}
  return LyndonBracketTable(letters, P)
end

function series_table(::AssociativeSeriesGauge, letters::Vector{Int}, ::Type)
  return AssociativeWordTable(letters)
end

function compile_series_plan(
  kind::K, support::Vector{Int}, order::Int, gauge::Gauge
) where {K<:Union{LieSeriesGauge,AssociativeSeriesGauge}}
  letters = sort!(unique(support))
  words = bloch_gauge_words(letters, order, GaugeWordFunctional(gauge), GaugeGCoeff(gauge))
  table = series_table(kind, letters, eltype(words.effective))
  connected_log = [compile_series_terms!(table, series) for series in words.connected_log]
  effective = [compile_terms!(table, polynomial) for polynomial in words.effective]
  return SeriesPlan{K,Int,Rational{Int}}(letters, table.nodes, connected_log, effective)
end

combine_series_node(::Type{LieSeriesGauge}, left, right) = component_commutator(left, right)
function combine_series_node(::Type{AssociativeSeriesGauge}, left, right)
  return component_product(left, right)
end

function evaluate_series_nodes(
  plan::SeriesPlan{K,H}, components::AbstractDict{H,T}
) where {K<:GaugeSeriesKind,H,T}
  nletters = length(plan.letters)
  values = Vector{T}(undef, nletters + length(plan.nodes))
  for (index, letter) in enumerate(plan.letters)
    values[index] = components[letter]
  end
  for (index, node) in enumerate(plan.nodes)
    left = values[node.left]
    right = values[node.right]
    values[nletters + index] = SQA.simplify(combine_series_node(K, left, right))
  end
  return values
end

function lie_combination(
  terms::Vector{SeriesTerm{C}}, node_values::Vector{T}, scale::Number
) where {C,T}
  value = zero(T)
  for term in terms
    value += (scale * term.coefficient) * node_values[term.node]
  end
  return SQA.simplify(value)
end

function lie_series_component(
  output::Dict{H,Vector{SeriesTerm{C}}}, node_values::Vector{T}, scale::Number
) where {H,C,T}
  series = Dict{H,T}()
  for (harmonic, terms) in output
    component = lie_combination(terms, node_values, scale)
    iszero(component) || (series[harmonic] = component)
  end
  return series
end

function evaluate_series(
  plan::SeriesPlan{K,H}, components::AbstractDict{H,T}, phase::Number
) where {K<:GaugeSeriesKind,H,T}
  node_values = evaluate_series_nodes(plan, components)
  order_phase = im * phase
  micromotion_phase = conj(phase)
  effective = T[
    lie_combination(terms, node_values, order_phase^(n - 1)) for
    (n, terms) in enumerate(plan.effective)
  ]
  micromotion_series = [
    lie_series_component(output, node_values, micromotion_phase * order_phase^n) for
    (n, output) in enumerate(plan.connected_log)
  ]
  return (; micromotion_series, effective)
end

function shift_components(
  components::Dict{Int,T}, wd::Symbolics.Num, t0::Union{Real,Symbolics.Num}
) where {T}
  iszero(t0) && return components
  return Dict{Int,T}(
    harmonic => harmonic_phase(wd, harmonic, t0) * component for
    (harmonic, component) in components
  )
end

function unshift_micromotion(
  series::Dict{Int,T}, wd::Symbolics.Num, t0::Union{Real,Symbolics.Num}
) where {T}
  iszero(t0) && return series
  out = Dict{Int,T}()
  for (harmonic, component) in series
    shifted = SQA.simplify(harmonic_phase(wd, -harmonic, t0) * component)
    iszero(shifted) || (out[harmonic] = shifted)
  end
  return out
end

function lie_transform_expansion(
  generator::P, algorithm::BlochFeshbach{G}, order::Int, provenance::R
) where {G<:Gauge,P<:PeriodicGenerator,R<:FloquetProvenance}
  (; components, wd) = generator
  t0 = gauge_time_origin(algorithm.gauge)
  plan = compile_series_plan(
    gauge_series_kind(algorithm.gauge), collect(keys(generator)), order, algorithm.gauge
  )
  shifted = shift_components(components, wd, t0)
  (; micromotion_series, effective) = evaluate_series(
    plan, shifted, generator_phase(generator)
  )
  micromotion_components = P[
    periodic_generator(unshift_micromotion(series, wd, t0), wd) for
    series in micromotion_series
  ]

  return FloquetExpansion(
    generator,
    micromotion_components,
    effective,
    algorithm,
    order,
    Uncompleted(),
    provenance,
  )
end
