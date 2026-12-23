using Documenter
using ExactSpectrahedra

DocMeta.setdocmeta!(
  ExactSpectrahedra, :DocTestSetup, :(using ExactSpectrahedra); recursive=true
)

makedocs(;
  sitename="ExactSpectrahedra.jl",
  authors="Orjan Ameye",
  modules=[ExactSpectrahedra],
  pages=[
    "Home" => "index.md",
    "Manual" => [
      "Spectrahedra" => "manual/spectrahedra.md",
      "Hermitian matrices" => "manual/hermitian_matrices.md",
      "Custom scalar fields" => "manual/custom_scalars.md",
    ],
    "Theory" => ["Spectrahedra and facial reduction" => "theory/spectrahedra.md"],
  ],
  doctest=false,
  checkdocs=:exports,
)
