using Documenter: DocMeta, doctest
using ExactSpectrahedra

Core.eval(Main, :(import ExactSpectrahedra))

DocMeta.setdocmeta!(
  ExactSpectrahedra, :DocTestSetup, :(using ExactSpectrahedra); recursive=true
)

doctest(ExactSpectrahedra; manual=false)
