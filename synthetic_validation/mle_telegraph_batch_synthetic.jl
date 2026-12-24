############################################################
# MLE for telegraph (Poisson-Beta) model WITH PER-CELL SIZE FACTORS
# BATCH DRIVER: fits every group folder under TG_DATA_ROOT.
#
# The copy that fitted the synthetic data of S4-S6 Figs. Likelihood, bounds, starting points and
# Nelder-Mead settings are those of fitting/mle_telegraph_batch.jl; this copy also writes f2_Obs and merges
# the true parameters into mle_estimates_<GROUP>.csv, which plot_recovery_thinned.py reads.
#
# Model:
#   x_ij ~ Beta(k_on, k_off)
#   y_ij ~ Poisson(k_eff * s_j * x_ij)
#
# where s_j = total_UMI_j / mean(total_UMI) is a known per-cell
# size factor capturing library-size variation.
#
# Identifiability:
#   k_on, k_off : identifiable (Beta shape)
#   k_eff = p * k : compound (Poisson scale, up to unknown p)
#
# Reads groups produced by generate_telegraph_synthetic_thinned.jl:
#   <TG_DATA_ROOT>/<GROUP>/<GROUP>_umi_counts.mtx   (genes x cells, integer)
#   <TG_DATA_ROOT>/<GROUP>/<GROUP>_genes.csv
# Writes:
#   <TG_ESTIMATE_DIR>/mle_sizefactor_estimates_<GROUP>.csv   (always; estimates only)
#   <TG_ESTIMATE_DIR>/mle_estimates_<GROUP>.csv              (only if a truth file exists:
#       <TG_ESTIMATE_DIR>/true_parameters_<GROUP>.csv, e.g. from
#       generate_telegraph_synthetic_thinned.jl -> merged truth + estimates)
# A group is skipped if mle_sizefactor_estimates_<GROUP>.csv already exists;
# delete that file to refit.
#
# Config via environment variables (all optional):
#   TG_DATA_ROOT     default "data/mtx_csv"
#   TG_ESTIMATE_DIR  default "estimate"
#   TG_GROUP         only process the folder with exactly this name (array jobs)
#   TG_FILTER        only process folders whose name contains this substring
#                    (e.g. "mesenchymal_stem_cell"); empty = all groups
############################################################

using SpecialFunctions: loggamma
using StatsBase: countmap
using Optim
using DataFrames, CSV
using SparseArrays, MatrixMarket
using Statistics
using Base.Threads

println("Threads: ", Threads.nthreads())

# ---------------------------------------------------------
# Settings
# ---------------------------------------------------------
const MIN_MEAN = 2.0

data_root    = get(ENV, "TG_DATA_ROOT",    "data/mtx_csv")
estimate_dir = get(ENV, "TG_ESTIMATE_DIR", "estimate")
group_filter = get(ENV, "TG_FILTER",       "")
group_exact  = get(ENV, "TG_GROUP",        "")   # exact folder name (array jobs)
mkpath(estimate_dir)

# ---------------------------------------------------------
# log M(a, b, x) = log _1F_1(a; b; x)   [REPLACED 2026-09-26: exact for large x]
# ---------------------------------------------------------
function logM_kummer(a::Float64, b::Float64, x::Float64;
                     maxiter::Int=10_000_000, tol::Float64=1e-17)
    # log 1F1(a; b; x) for a > 0, b >= a, x >= 0, by summing the power series
    # outward from its largest term.  The terms t_k = (a)_k x^k / ((b)_k k!) are
    # unimodal in k with peak near k* (root of t_{k+1}/t_k = 1) and width ~ sqrt(x),
    # so only ~20 sqrt(x) terms are needed instead of ~x.  The previous version
    # summed from k = 0 with a 20,000-term cap and was truncated -- i.e. returned a
    # WRONG likelihood -- whenever x = k_eff * s_j exceeded ~2e4.
    # Verified against mpmath (40 digits): max relative error 4e-13 for
    # a in [1e-3, 1e3], b - a in [1e-3, 3e3], x in [1e-3, 1e5].
    x <= 0.0 && return 0.0
    c    = x - b + 1.0
    disc = c * c + 4.0 * (a - 1.0) * x
    ks   = disc < 0.0 ? 0 : max(0, floor(Int, (c + sqrt(disc)) / 2))
    lp   = loggamma(a + ks) - loggamma(a) + ks * log(x) -
           loggamma(b + ks) + loggamma(b) - loggamma(ks + 1.0)
    s = 1.0                                   # terms relative to t_{k*}
    t = 1.0; k = ks; n = 0
    @inbounds while n < maxiter               # upward from the peak
        t *= (a + k) * x / ((b + k) * (k + 1)); k += 1; n += 1
        s += t
        t < tol * s && break
    end
    t = 1.0; k = ks
    @inbounds while k > 0 && n < maxiter      # downward to k = 0
        t *= (b + k - 1) * k / ((a + k - 1) * x); k -= 1; n += 1
        s += t
        t < tol * s && break
    end
    n >= maxiter && @warn "logM_kummer hit maxiter" a b x maxlog = 5
    return lp + log(s)
end

# ---------------------------------------------------------
# log Poisson-Beta PMF (λ is now k_eff * s_j)      [VERBATIM]
# ---------------------------------------------------------
function log_pmf_pb(n::Int, α::Float64, β::Float64, λ::Float64)
    if n == 0
        return -λ + logM_kummer(β, α + β, λ)
    end
    return n * log(λ) - λ - loggamma(n + 1.0) +
           loggamma(α + β) - loggamma(α) +
           loggamma(n + α) - loggamma(n + α + β) +
           logM_kummer(β, n + α + β, λ)
end

# ---------------------------------------------------------
# Negative log-likelihood WITH per-cell size factors   [VERBATIM]
# ---------------------------------------------------------
function neg_loglik_sf(log_params::AbstractVector,
                       counts_vec::AbstractVector{<:Integer},
                       size_factors::AbstractVector{Float64})
    lo = (-7.0, -7.0, -7.0)
    hi = ( 7.0,  7.0, 10.0)
    pen = 0.0
    for i in 1:3
        if log_params[i] < lo[i]; pen += 1e4 * (lo[i] - log_params[i])^2; end
        if log_params[i] > hi[i]; pen += 1e4 * (log_params[i] - hi[i])^2; end
    end
    α    = exp(clamp(log_params[1], lo[1], hi[1]))
    β    = exp(clamp(log_params[2], lo[2], hi[2]))
    keff = exp(clamp(log_params[3], lo[3], hi[3]))

    nll = 0.0
    @inbounds for j in eachindex(counts_vec)
        λ_j = keff * size_factors[j]
        nll -= log_pmf_pb(Int(counts_vec[j]), α, β, λ_j)
    end
    return nll + pen
end

# ---------------------------------------------------------
# Fit one gene (with size factors)      [VERBATIM]
# ---------------------------------------------------------
function fit_gene_sf(counts_vec::AbstractVector{<:Integer},
                     size_factors::AbstractVector{Float64})
    m = mean(counts_vec)

    if m <= 0.0 || length(unique(counts_vec)) == 1
        return (k_on=NaN, k_off=NaN, k_eff=NaN, nll=NaN, converged=false)
    end

    starts = [
        [log(1.0), log(1.0), log(2m  + 0.1)],
        [log(0.3), log(1.0), log(5m  + 0.1)],
        [log(0.1), log(0.5), log(10m + 0.1)],
        [log(2.0), log(2.0), log(1.5m + 0.1)],
    ]

    best_nll      = Inf
    best_params   = [NaN, NaN, NaN]
    any_converged = false

    for x0 in starts
        try
            res = optimize(p -> neg_loglik_sf(p, counts_vec, size_factors),
                           x0, NelderMead(),
                           Optim.Options(iterations = 3000,
                                         g_tol      = 1e-7,
                                         f_reltol   = 1e-9))
            if Optim.minimum(res) < best_nll
                best_nll      = Optim.minimum(res)
                best_params   = Optim.minimizer(res)
                any_converged = any_converged || Optim.converged(res)
            end
        catch err
            @warn "optimization failed" exception=err
        end
    end

    return (k_on      = exp(best_params[1]),
            k_off     = exp(best_params[2]),
            k_eff     = exp(best_params[3]),
            nll       = best_nll,
            converged = any_converged)
end

# ---------------------------------------------------------
# Switching-noise fraction f_2 = 1 - sigma_D^2 / sigma_2^2  (telegraph, N = 2)
#
# Rates are in units of the mRNA degradation rate, so
#   alpha = T_on/T_m = 1/k_off,  beta = T_off/T_m = 1/k_on,  gamma = k_eff.
# Algebraically identical to the paper's closed form, rewritten so it never
# overflows (beta = 1/k_on reaches e^7, so e^beta would overflow) and avoids
# the cancellation in the numerator.  Checked against 50-digit arithmetic:
# max relative error ~1e-10 over the whole optimiser box.
# Bursty limit (k_off -> Inf, b = k_eff/k_off fixed):
#   f_2 -> b/(1+b) * [k_on + 1/2 - 1/(exp(1/k_on) - 1)]
# NOTE: computed from fitted parameters this is the OBSERVED-scale f_2; with
# capture efficiency p it is not the latent f_2 (use gamma = k_eff/p for that).
# ---------------------------------------------------------
function f2_telegraph(k_on::Real, k_off::Real, k_eff::Real)
    a, b, g = 1.0 / k_off, 1.0 / k_on, Float64(k_eff)
    s   = a + b
    mu  = g * a / s
    ex2 = mu * g * a * b^2 / (s * (s + a * b))         # sigma_2^2 - mu
    u   = expm1(a)                                     # Inf for tiny k_off: q/u -> 0, still correct
    q   = -expm1(-b)                                   # 1 - e^{-beta}
    exD = g^2 * (a * b / s^2 - q / (s * (1.0 + q / u)))  # sigma_D^2 - mu
    return (ex2 - exD) / (mu + ex2)
end

# ---------------------------------------------------------
# Process ONE group folder
# ---------------------------------------------------------
function process_group(data_dir::String, prefix::String)
    mtx_file   = joinpath(data_dir, "$(prefix)_umi_counts.mtx")
    genes_file = joinpath(data_dir, "$(prefix)_genes.csv")
    out_file   = joinpath(estimate_dir, "mle_sizefactor_estimates_$(prefix).csv")   # estimates only
    truth_file = joinpath(estimate_dir, "true_parameters_$(prefix).csv")            # optional (synthetic)
    merged_file = joinpath(estimate_dir, "mle_estimates_$(prefix).csv")             # truth + estimates

    if isfile(out_file)
        println("  [skip] already done -> $out_file")
        return
    end
    if !isfile(mtx_file) || !isfile(genes_file)
        println("  [skip] missing input files in $data_dir")
        return
    end

    println("Loading $mtx_file")
    counts_sparse = MatrixMarket.mmread(mtx_file)
    gene_names    = CSV.read(genes_file, DataFrame)[:, 1]
    n_total_genes = size(counts_sparse, 1)
    n_cells       = size(counts_sparse, 2)
    println("  total genes = $n_total_genes, cells = $n_cells")

    # ---- per-cell size factors ----
    total_UMIs   = vec(sum(counts_sparse, dims=1))
    mean_UMI     = mean(total_UMIs)
    size_factors = Float64.(total_UMIs ./ mean_UMI)
    println("  mean total UMI = $(round(mean_UMI, digits=0)), " *
            "s_j median = $(round(median(size_factors), digits=3)), " *
            "s_j CV = $(round(std(size_factors)/mean(size_factors), digits=3))")

    # ---- gene filter ----
    gene_means = vec(mean(counts_sparse, dims=2))
    gene_vars  = Float64[]
    for i in 1:n_total_genes
        push!(gene_vars, var(Vector{Float64}(counts_sparse[i, :])))
    end

    keep_idx = findall(gene_means .>= MIN_MEAN)
    n_fit    = length(keep_idx)
    println("  Genes with mean ≥ $MIN_MEAN : $n_fit / $n_total_genes")
    if n_fit == 0
        println("  [skip] no genes pass MIN_MEAN")
        return
    end

    counts_fit = Matrix(counts_sparse[keep_idx, :])

    # ---- fit all genes in parallel ----
    results = Vector{NamedTuple}(undef, n_fit)
    println("  Fitting $n_fit genes on $(nthreads()) threads ..."); flush(stdout)
    done = Threads.Atomic{Int}(0)
    t0   = time()
    step = max(1, n_fit ÷ 20)                      # progress report every ~5%
    @time @threads for idx in 1:n_fit
        @inbounds counts_i = view(counts_fit, idx, :)
        results[idx] = fit_gene_sf(counts_i, size_factors)
        k = Threads.atomic_add!(done, 1) + 1
        if k % step == 0 || k == n_fit
            el = (time() - t0) / 60
            println("    progress: $k / $n_fit genes, $(round(el, digits=1)) min elapsed, " *
                    "~$(round(el * (n_fit - k) / k, digits=1)) min left")
            flush(stdout)
        end
    end

    # ---- assemble ----
    est = DataFrame(
        Gene          = gene_names[keep_idx],
        Mean_Obs      = gene_means[keep_idx],
        Var_Obs       = gene_vars[keep_idx],
        Fano_Obs      = gene_vars[keep_idx] ./ max.(gene_means[keep_idx], 1e-9),
        k_on_Est      = [r.k_on  for r in results],
        k_off_Est     = [r.k_off for r in results],
        k_eff_Est     = [r.k_eff for r in results],
        NLL           = [r.nll   for r in results],
        Converged     = [r.converged for r in results],
    )

    est.On_Fraction   = est.k_on_Est ./ (est.k_on_Est .+ est.k_off_Est)
    est.Mean_Pred     = est.k_eff_Est .* est.On_Fraction
    est.BurstSize_Obs = est.k_eff_Est ./ est.k_off_Est
    est.BurstFreq_Obs     = est.k_on_Est
    est.f2_Obs        = f2_telegraph.(est.k_on_Est, est.k_off_Est, est.k_eff_Est)   # NaN for skipped genes

    s_ab = est.k_on_Est .+ est.k_off_Est
    est.Fano_Pred = 1.0 .+ est.k_eff_Est .* est.k_off_Est ./ (s_ab .* (s_ab .+ 1.0))

    sort!(est, :Mean_Obs, rev=true)

    # ---- 1. ALWAYS save the estimates first, so a later error can't lose the fit ----
    CSV.write(out_file, est)
    println("Wrote $out_file  ($(nrow(est)) genes, estimates only)")

    # ---- 2. If a ground-truth file exists (synthetic data), also save truth + estimates ----
    if isfile(truth_file)
        truth  = CSV.read(truth_file, DataFrame)
        truth.Gene = string.(truth.Gene)
        est.Gene   = string.(est.Gene)
        merged = innerjoin(truth, est, on = :Gene, makeunique = true)
        CSV.write(merged_file, merged)
        println("Wrote $merged_file  ($(nrow(merged)) genes, merged truth + estimates)")
        n_missing = nrow(truth) - nrow(merged)
        n_missing > 0 && println("  note: $n_missing truth genes not fitted " *
                                 "(mean < MIN_MEAN or not in the matrix)")
    else
        println("  no truth file at $truth_file -> skipped merge (fine for real data)")
    end
end

# ---------------------------------------------------------
# Discover group folders and loop
# ---------------------------------------------------------
groups = String[]
for entry in sort(readdir(data_root))
    d = joinpath(data_root, entry)
    isdir(d) || continue
    (isempty(group_filter) || occursin(group_filter, entry)) || continue
    (isempty(group_exact) || entry == group_exact) || continue
    isfile(joinpath(d, "$(entry)_umi_counts.mtx")) || continue
    push!(groups, entry)
end

println("\nData root : $data_root")
isempty(group_filter) || println("Filter    : \"$group_filter\"")
println("Found $(length(groups)) group(s):")
for g in groups; println("  - $g"); end

for (i, g) in enumerate(groups)
    println("\n═════ [$i/$(length(groups))] $g ═════")
    try
        process_group(joinpath(data_root, g), g)
    catch err
        @error "group failed, continuing" group=g exception=(err, catch_backtrace())
    end
end

println("\nAll groups done.")
