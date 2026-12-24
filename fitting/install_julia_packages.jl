# Installs the Julia packages of the fit (mle_telegraph_batch.jl) and of the synthetic-data simulation
# (synthetic_validation/generate_telegraph_synthetic_thinned.jl, which also needs Distributions) at the
# versions used for the paper (Julia 1.10.9).
# Run once, from fitting/:   julia install_julia_packages.jl
# The packages go into your default Julia environment, which the fit jobs use.
using Pkg
for (name, version) in [("CSV", "0.10.16"), ("DataFrames", "1.8.2"), ("Distributions", "0.25.126"),
                        ("MatrixMarket", "0.5.2"), ("Optim", "2.1.0"), ("SpecialFunctions", "2.8.0"),
                        ("StatsBase", "0.34.11")]
    Pkg.add(name = name, version = version)
end
