# Computes accuracy_test (sanity check), dispersion bias (regression slope of
# tbv_m on EBV, for the 100 test individuals -- b=1 means no dispersion bias, b<1
# means EBVs are overdispersed relative to true values, b>1 means underdispersed),
# and level bias (mean(EBV) - mean(tbv_m), i.e. average over/under-prediction on
# the observed scale) for every surviving mcmc_rep<N>_feat<FS>_pct<PCT>/ directory
# on this host.
#
# Reads the raw MCMC_samples_EBV_NonLinear.txt trace (posterior mean = column means)
# since the final EBV_NonLinear.txt summary file doesn't always survive cleanup.
#
# Usage: julia compute_dispersion.jl > dispersion_results.csv

using DelimitedFiles, Statistics

basedir = normpath(joinpath(@__DIR__, "..", ".."))   # <work> directory (script in <work>/jwas_experiment/scripts)
resultsdir = joinpath(basedir, "jwas_experiment", "results")

println("replicate,featureset,pctstring,n_samples,accuracy_test_recomputed,dispersion_slope_test,intercept_test,bias_test")

for entry in readdir(resultsdir)
    m = match(r"^mcmc_rep(\d+)_feat(\w+)_pct([\d.z]+)$", entry)
    m === nothing && continue
    rep_id = m.captures[1]
    featureset = m.captures[2]
    pctstring = m.captures[3]

    tracefile = joinpath(resultsdir, entry, "MCMC_samples_EBV_NonLinear.txt")
    isfile(tracefile) || continue

    datadir = featureset == "full" ?
        joinpath(basedir, "pca_experiment", "data", "data$rep_id", "full") :
        joinpath(basedir, "pca_experiment", "data", "data$rep_id", "pca", featureset)
    isdir(datadir) || continue

    try
        tbv_m = vec(readdlm(joinpath(datadir, "tbv_m.txt")))

        lines = readlines(tracefile)
        n = length(split(lines[1], ','))
        n == 1055 || continue
        datalines = lines[2:end]
        good_rows = Vector{Vector{Float64}}()
        for l in datalines
            parts = split(l, ',')
            length(parts) != n && continue
            try
                push!(good_rows, parse.(Float64, parts))
            catch
                continue
            end
        end
        nsamples = length(good_rows)
        nsamples < 10 && continue
        samples = reduce(hcat, good_rows)'
        ebv = vec(mean(samples, dims=1))

        test_idx = 956:1055
        ebv_test = ebv[test_idx]
        tbv_test = tbv_m[test_idx]

        acc_test = cor(ebv_test, tbv_test)

        # regression of TRUE tbv_m on EBV (standard dispersion-bias convention):
        # tbv_m = a + b*EBV + e ; b=1 -> no bias. Manual OLS (avoids a GLM dependency).
        me, mt = mean(ebv_test), mean(tbv_test)
        slope = sum((ebv_test .- me) .* (tbv_test .- mt)) / sum((ebv_test .- me) .^ 2)
        intercept = mt - slope * me

        # level bias: mean(EBV) - mean(true tbv_m) on test individuals (0 = unbiased)
        bias = me - mt

        println("$rep_id,$featureset,$pctstring,$nsamples,$acc_test,$slope,$intercept,$bias")
    catch e
        println(stderr, "ERROR on $entry: $e")
    end
end
