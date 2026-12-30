basis_seeds(::Type{A}, ::NoProvenance) where {A} = SQA.QAdd{A}[]
basis_seeds(::Type, provenance::MicroscopicProvenance) = provenance.basis_seeds

function automatic_jump_basis(expansion::FloquetExpansion{G,P,E}) where {G,P,E}
  candidates = copy(basis_seeds(algebra_type(E), getfield(expansion, :provenance)))
  for component in getfield(expansion, :effective_components)
    append!(candidates, SQA.support_basis(component))
  end
  return SQA.independent_basis(candidates)
end
