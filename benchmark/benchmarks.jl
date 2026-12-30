# Benchmark suite entry point for AirspeedVelocity.jl and local runs.

using BenchmarkTools: BenchmarkGroup

const SUITE = BenchmarkGroup()

include("workflows.jl")
benchmark_fourier_expansion!(SUITE)
benchmark_floquet_expansion!(SUITE)
benchmark_expansion_algorithms!(SUITE)
benchmark_gksl_normal_form!(SUITE)
benchmark_period_map!(SUITE)
benchmark_positive_completion!(SUITE)
