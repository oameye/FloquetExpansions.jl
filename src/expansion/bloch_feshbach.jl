struct LyndonBracketNode
  left::Int
  right::Int
end

struct WordProductNode
  left::Int
  right::Int
end

struct LyndonTerm{C}
  node::Int
  coefficient::C
end

struct LieSeriesPlan{H,C}
  letters::Vector{H}
  brackets::Vector{LyndonBracketNode}
  connected_log::Vector{Dict{H,Vector{LyndonTerm{C}}}}
  effective::Vector{Vector{LyndonTerm{C}}}
end

struct WordSeriesPlan{H,C}
  letters::Vector{H}
  products::Vector{WordProductNode}
  connected_log::Vector{Dict{H,Vector{LyndonTerm{C}}}}
  effective::Vector{Vector{LyndonTerm{C}}}
end

struct LyndonBracketTable{H,C}
  letter_ids::Dict{H,Int}
  word_ids::Dict{Vector{H},Int}
  brackets::Vector{LyndonBracketNode}
  expansions::Dict{Vector{H},WordPolynomial{H,C}}
end

struct AssociativeWordTable{H}
  letter_ids::Dict{H,Int}
  word_ids::Dict{Vector{H},Int}
  products::Vector{WordProductNode}
end

function LyndonBracketTable(letters::Vector{H}, ::Type{WordPolynomial{H,C}}) where {H,C}
  letter_ids = Dict{H,Int}(letter => index for (index, letter) in enumerate(letters))
  return LyndonBracketTable(
    letter_ids,
    Dict{Vector{H},Int}(),
    LyndonBracketNode[],
    Dict{Vector{H},WordPolynomial{H,C}}(),
  )
end

function AssociativeWordTable(letters::Vector{H}) where {H}
  letter_ids = Dict{H,Int}(letter => index for (index, letter) in enumerate(letters))
  return AssociativeWordTable(letter_ids, Dict{Vector{H},Int}(), WordProductNode[])
end

function lyndon_node!(table::LyndonBracketTable{H}, word::Vector{H}) where {H}
  length(word) == 1 && return table.letter_ids[only(word)]
  haskey(table.word_ids, word) && return table.word_ids[word]
  prefix, suffix = lyndon_standard_factorization(word)
  left = lyndon_node!(table, prefix)
  right = lyndon_node!(table, suffix)
  push!(table.brackets, LyndonBracketNode(left, right))
  node = length(table.letter_ids) + length(table.brackets)
  table.word_ids[word] = node
  return node
end

function word_product_node!(table::AssociativeWordTable{H}, word::Vector{H}) where {H}
  length(word) == 1 && return table.letter_ids[only(word)]
  haskey(table.word_ids, word) && return table.word_ids[word]
  left = word_product_node!(table, word[1:(end - 1)])
  right = table.letter_ids[word[end]]
  push!(table.products, WordProductNode(left, right))
  node = length(table.letter_ids) + length(table.products)
  table.word_ids[word] = node
  return node
end

function lyndon_terms!(
  table::LyndonBracketTable{H,C}, polynomial::WordPolynomial{H,C}
) where {H,C}
  return LyndonTerm{C}[
    LyndonTerm(lyndon_node!(table, word), coefficient) for
    (word, coefficient) in lyndon_coordinates(polynomial, table.expansions)
  ]
end

function word_product_terms!(
  table::AssociativeWordTable{H}, polynomial::WordPolynomial{H,C}
) where {H,C}
  return LyndonTerm{C}[
    LyndonTerm(word_product_node!(table, word), coefficient) for
    (word, coefficient) in polynomial.terms
  ]
end

function lyndon_series_terms!(
  table::LyndonBracketTable{H,C}, series::Dict{H,WordPolynomial{H,C}}
) where {H,C}
  compiled = Dict{H,Vector{LyndonTerm{C}}}()
  for (harmonic, polynomial) in series
    iszero(polynomial) || (compiled[harmonic] = lyndon_terms!(table, polynomial))
  end
  return compiled
end

function word_product_series_terms!(
  table::AssociativeWordTable{H}, series::Dict{H,WordPolynomial{H,C}}
) where {H,C}
  compiled = Dict{H,Vector{LyndonTerm{C}}}()
  for (harmonic, polynomial) in series
    iszero(polynomial) || (compiled[harmonic] = word_product_terms!(table, polynomial))
  end
  return compiled
end

gauge_words(letters::Vector{Int}, order::Int, ::VanVleck) = van_vleck_words(letters, order)
function gauge_words(letters::Vector{Int}, order::Int, ::FloquetMagnus)
  return floquet_magnus_words(letters, order)
end
function gauge_words(letters::Vector{Int}, order::Int, ::BrillouinWigner)
  return brillouin_wigner_words(letters, order)
end

gauge_time_origin(::VanVleck) = 0
gauge_time_origin(gauge::FloquetMagnus) = gauge.t0

function compile_lie_series_plan(support::Vector{Int}, order::Int, gauge::LieTransformGauge)
  letters = sort!(unique(support))
  words = gauge_words(letters, order, gauge)
  table = LyndonBracketTable(letters, eltype(words.effective))
  connected_log = [lyndon_series_terms!(table, series) for series in words.connected_log]
  effective = [lyndon_terms!(table, polynomial) for polynomial in words.effective]
  return LieSeriesPlan(letters, table.brackets, connected_log, effective)
end

function compile_word_series_plan(support::Vector{Int}, order::Int, gauge::BrillouinWigner)
  letters = sort!(unique(support))
  words = gauge_words(letters, order, gauge)
  table = AssociativeWordTable(letters)
  connected_log = [
    word_product_series_terms!(table, series) for series in words.connected_log
  ]
  effective = [word_product_terms!(table, polynomial) for polynomial in words.effective]
  return WordSeriesPlan(letters, table.products, connected_log, effective)
end

function evaluate_lyndon_brackets(
  plan::LieSeriesPlan{H}, components::AbstractDict{H,T}
) where {H,T}
  nletters = length(plan.letters)
  bracket_values = Vector{T}(undef, nletters + length(plan.brackets))
  for (index, letter) in enumerate(plan.letters)
    bracket_values[index] = components[letter]
  end
  for (index, bracket) in enumerate(plan.brackets)
    left = bracket_values[bracket.left]
    right = bracket_values[bracket.right]
    bracket_values[nletters + index] = SQA.simplify(component_commutator(left, right))
  end
  return bracket_values
end

function evaluate_word_products(
  plan::WordSeriesPlan{H}, components::AbstractDict{H,T}
) where {H,T}
  nletters = length(plan.letters)
  product_values = Vector{T}(undef, nletters + length(plan.products))
  for (index, letter) in enumerate(plan.letters)
    product_values[index] = components[letter]
  end
  for (index, product) in enumerate(plan.products)
    left = product_values[product.left]
    right = product_values[product.right]
    product_values[nletters + index] = SQA.simplify(component_product(left, right))
  end
  return product_values
end

function lie_combination(
  terms::Vector{LyndonTerm{C}}, node_values::Vector{T}, scale::Number
) where {C,T}
  value = zero(T)
  for term in terms
    value += (scale * term.coefficient) * node_values[term.node]
  end
  return SQA.simplify(value)
end

function lie_series_component(
  output::Dict{H,Vector{LyndonTerm{C}}}, node_values::Vector{T}, scale::Number
) where {H,C,T}
  series = Dict{H,T}()
  for (harmonic, terms) in output
    component = lie_combination(terms, node_values, scale)
    iszero(component) || (series[harmonic] = component)
  end
  return series
end

function assemble_evaluated_series(
  connected_log::Vector{Dict{H,Vector{LyndonTerm{C}}}},
  effective_terms::Vector{Vector{LyndonTerm{C}}},
  node_values::Vector{T},
  phase::Number,
) where {H,C,T}
  order_phase = im * phase
  micromotion_phase = conj(phase)
  effective = T[
    lie_combination(terms, node_values, order_phase^(n - 1)) for
    (n, terms) in enumerate(effective_terms)
  ]
  micromotion_series = [
    lie_series_component(output, node_values, micromotion_phase * order_phase^n) for
    (n, output) in enumerate(connected_log)
  ]
  return (; micromotion_series, effective)
end

function evaluate_lie_series(
  plan::LieSeriesPlan{H}, components::AbstractDict{H,T}, phase::Number
) where {H,T}
  bracket_values = evaluate_lyndon_brackets(plan, components)
  return assemble_evaluated_series(
    plan.connected_log, plan.effective, bracket_values, phase
  )
end

function evaluate_word_series(
  plan::WordSeriesPlan{H}, components::AbstractDict{H,T}, phase::Number
) where {H,T}
  product_values = evaluate_word_products(plan, components)
  return assemble_evaluated_series(
    plan.connected_log, plan.effective, product_values, phase
  )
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
  generator::P, algorithm::BlochFeshbach{<:LieTransformGauge}, order::Int, provenance::R
) where {P<:PeriodicGenerator,R<:FloquetProvenance}
  (; components, wd) = generator
  t0 = gauge_time_origin(algorithm.gauge)
  plan = compile_lie_series_plan(collect(keys(generator)), order, algorithm.gauge)
  shifted = shift_components(components, wd, t0)
  (; micromotion_series, effective) = evaluate_lie_series(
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

function lie_transform_expansion(
  generator::P, algorithm::BlochFeshbach{BrillouinWigner}, order::Int, provenance::R
) where {P<:PeriodicGenerator,R<:FloquetProvenance}
  (; components, wd) = generator
  plan = compile_word_series_plan(collect(keys(generator)), order, algorithm.gauge)
  (; micromotion_series, effective) = evaluate_word_series(
    plan, components, generator_phase(generator)
  )
  micromotion_components = P[
    periodic_generator(series, wd) for series in micromotion_series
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
