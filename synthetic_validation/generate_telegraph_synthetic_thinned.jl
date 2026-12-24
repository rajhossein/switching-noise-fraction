############################################################
# Synthetic telegraph data WITH binomial capture thinning, in the input
# format of mle_telegraph_batch.jl.
#
#   x_j      ~ Beta(k_on, k_off)                  promoter activity
#   m_j      ~ Poisson(k * s_j * x_j)             latent mRNA (s_j = library size factor)
#   y_j      ~ Binomial(m_j, p)                   captured UMIs (what the MLE sees)
#
# Thinning is exact:  y_j ~ Poisson(p*k * s_j * x_j), so the MLE estimates
#   k_on, k_off unchanged,   k_eff = p * k.
#
# Regimes (latent parameters; observed mean kept >= ~2.5 so genes pass MIN_MEAN = 2):
#   bursty    : k_on in (0.1,0.3,0.6), k_off in (10,50), latent burst size k/k_off in (150,400)
#   nonbursty : k_on, k_off in (10,50),                  k in (75,200)
#   control   : k_on, k_off in (0.5,2),                  k in (75,250)
#   (with p = 0.2: observed burst sizes 30/80, observed k_eff 15-50)
#
# Writes, per regime:
#   <TG_DATA_ROOT>/synthetic_<regime>/synthetic_<regime>_umi_counts.mtx
#   <TG_DATA_ROOT>/synthetic_<regime>/synthetic_<regime>_genes.csv
#   <TG_ESTIMATE_DIR>/true_parameters_synthetic_<regime>.csv
#       columns: Gene, k_on_True, k_off_True, k_True, p_capture
#   (every other true quantity is derived from these in the plot script)
#
# Background genes (observed mean <= 1.5, so never fitted) make the empirical
# size factors behave like real data.
#
# Run:   julia generate_telegraph_synthetic_thinned.jl
# Env (optional): TG_SIM_REGIMES ("bursty,nonbursty,control"), TG_SIM_NCELLS (5000),
#   TG_SIM_NREP (20), TG_SIM_PCAPTURE (0.2), TG_SIM_SFCV (0.4), TG_SIM_NBG (5000),
#   TG_SIM_SEED (1), TG_DATA_ROOT ("data/mtx_csv"), TG_ESTIMATE_DIR ("estimate")
############################################################

using DataFrames, CSV
using Random, Distributions
using SparseArrays, MatrixMarket
using Statistics

const REGIMES  = String.(strip.(split(get(ENV, "TG_SIM_REGIMES", "bursty,nonbursty,control"), ",")))
const NCELLS   = parse(Int,     get(ENV, "TG_SIM_NCELLS",   "5000"))
const NREP     = parse(Int,     get(ENV, "TG_SIM_NREP",     "20"))
const PCAPTURE = parse(Float64, get(ENV, "TG_SIM_PCAPTURE", "0.2"))
const SFCV     = parse(Float64, get(ENV, "TG_SIM_SFCV",     "0.4"))
const NBG      = parse(Int,     get(ENV, "TG_SIM_NBG",      "5000"))
const SEED     = parse(Int,     get(ENV, "TG_SIM_SEED",     "1"))
const BG_MAX_MEAN = 1.5
const MIN_MEAN    = 2.0     # threshold used by the MLE script (warning only)

const DATA_ROOT    = get(ENV, "TG_DATA_ROOT",    "data/mtx_csv")
const ESTIMATE_DIR = get(ENV, "TG_ESTIMATE_DIR", "estimate")

# ---------------------------------------------------------
# Latent parameter sets (k = latent transcription rate, before capture)
# ---------------------------------------------------------
function param_sets_for(regime::String)
    ps = NamedTuple{(:k_on, :k_off, :k), NTuple{3, Float64}}[]
    if regime == "bursty"          # k_on << 1 << k_off  (rare, short bursts; ~NegBin)
        for kon in (0.1, 0.3, 0.6), koff in (10.0, 50.0), B in (150.0, 400.0)
            push!(ps, (k_on = kon, k_off = koff, k = B * koff))
        end
    elseif regime == "nonbursty"   # k_on, k_off >> 1    (fast switching; ~Poisson)
        for kon in (10.0, 50.0), koff in (10.0, 50.0), k in (75.0, 200.0)
            push!(ps, (k_on = kon, k_off = koff, k = k))
        end
    elseif regime == "control"     # k_on, k_off ~ 1     (classic telegraph)
        for kon in (0.5, 2.0), koff in (0.5, 2.0), k in (75.0, 250.0)
            push!(ps, (k_on = kon, k_off = koff, k = k))
        end
    else
        error("unknown regime \"$regime\" (use bursty, nonbursty, control)")
    end
    return ps
end

# ---------------------------------------------------------
# Simulate one gene: latent Poisson-Beta counts, then binomial capture
# ---------------------------------------------------------
function simulate_gene(rng, kon, koff, k, p, s)
    y = Vector{Int}(undef, length(s))
    @inbounds for j in eachindex(s)
        x = rand(rng, Beta(kon, koff))
        m = rand(rng, Poisson(k * s[j] * x))          # latent mRNA
        y[j] = m == 0 ? 0 : rand(rng, Binomial(m, p))  # captured UMIs
    end
    return y
end

function generate_group(regime::String, rng)
    group = "synthetic_$(regime)"
    sets  = param_sets_for(regime)
    ntest = length(sets) * NREP

    σ2     = log(1 + SFCV^2)                              # log-normal s_j, mean 1
    s_true = rand(rng, LogNormal(-σ2 / 2, sqrt(σ2)), NCELLS)

    counts = Matrix{Int}(undef, ntest + NBG, NCELLS)
    truth  = DataFrame(Gene = String[], k_on_True = Float64[], k_off_True = Float64[],
                       k_True = Float64[], p_capture = Float64[])

    g = 0
    for (si, p) in enumerate(sets)
        mean_obs = PCAPTURE * p.k * p.k_on / (p.k_on + p.k_off)
        mean_obs < MIN_MEAN && @warn "set $si: expected observed mean $(round(mean_obs, digits=2)) < MIN_MEAN; these genes will not be fitted" regime p
        for r in 1:NREP
            g += 1
            counts[g, :] = simulate_gene(rng, p.k_on, p.k_off, p.k, PCAPTURE, s_true)
            push!(truth, ("$(regime)_set$(lpad(si, 2, '0'))_rep$(lpad(r, 3, '0'))",
                          p.k_on, p.k_off, p.k, PCAPTURE))
        end
    end

    # background genes (observed scale, below MIN_MEAN)
    bg_means = min.(rand(rng, LogNormal(log(0.5), 1.2), NBG), BG_MAX_MEAN)
    for (i, m) in enumerate(bg_means)
        counts[ntest + i, :] = [rand(rng, Poisson(m * s_true[j])) for j in 1:NCELLS]
    end
    gene_names = vcat(truth.Gene, ["bg_$(lpad(i, 5, '0'))" for i in 1:NBG])

    tot = vec(sum(counts, dims = 1))
    println("  $group: $ntest test genes + $NBG background, $NCELLS cells, p = $PCAPTURE, " *
            "mean total UMI = $(round(mean(tot), digits = 0)), " *
            "corr(s_emp, s_true) = $(round(cor(tot ./ mean(tot), s_true), digits = 4))")

    dir = joinpath(DATA_ROOT, group)
    mkpath(dir); mkpath(ESTIMATE_DIR)
    MatrixMarket.mmwrite(joinpath(dir, "$(group)_umi_counts.mtx"), sparse(counts))
    CSV.write(joinpath(dir, "$(group)_genes.csv"), DataFrame(gene = gene_names))
    CSV.write(joinpath(ESTIMATE_DIR, "true_parameters_$(group).csv"), truth)
    println("    wrote $dir/ and $(ESTIMATE_DIR)/true_parameters_$(group).csv")
end

println("Regimes: ", join(REGIMES, ", "), "   (p_capture = $PCAPTURE)")
for (ri, regime) in enumerate(REGIMES)
    generate_group(regime, MersenneTwister(SEED + ri))
end
println("Done.")
