# Benchmark suite entry point for AirspeedVelocity.jl and local runs.

using BenchmarkTools: BenchmarkGroup

const SUITE = BenchmarkGroup()

include("workflows.jl")
benchmark_fourier_expansion!(SUITE)
benchmark_floquet_expansion!(SUITE)
benchmark_expansion_algorithms!(SUITE)
benchmark_positive_completion!(SUITE)
