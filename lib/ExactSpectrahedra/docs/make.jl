CI = get(ENV, "CI", nothing) == "true" || get(ENV, "GITHUB_TOKEN", nothing) !== nothing

using Documenter
using ExactSpectrahedra

DocMeta.setdocmeta!(
  ExactSpectrahedra, :DocTestSetup, :(using ExactSpectrahedra); recursive=true
)

makedocs(;
  sitename="ExactSpectrahedra.jl",
  authors="Orjan Ameye",
  modules=[ExactSpectrahedra],
  format=Documenter.HTML(;
    canonical="https://oameye.github.io/FloquetExpansions.jl/ExactSpectrahedra"
  ),
  pages=[
    "Home" => "index.md",
    "Manual" => [
      "Spectrahedra" => "manual/spectrahedra.md",
      "Hermitian matrices" => "manual/hermitian_matrices.md",
      "Custom scalar fields" => "manual/custom_scalars.md",
    ],
    "Theory" => ["Spectrahedra and facial reduction" => "theory/spectrahedra.md"],
  ],
  clean=true,
  doctest=false,
  checkdocs=:public,
)

if CI
  deploydocs(;
    repo="github.com/oameye/FloquetExpansions.jl",
    dirname="ExactSpectrahedra",
    tag_prefix="ExactSpectrahedra-",
    devbranch="main",
    target="build",
    branch="gh-pages",
    push_preview=true,
  )
end
