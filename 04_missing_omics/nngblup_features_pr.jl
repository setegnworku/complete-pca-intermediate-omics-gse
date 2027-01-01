# Scaled complete PCA (Table 4, 50% and 70% missing):
# copy of nngblup_features.jl (md5 cc2668b4) with ONLY these changes:
#   1. G and R of every PC node multiplied by scale = p_orig / r (p_orig = 1,200 original features, read from
#      data<rep>/omics.txt; r = number of PC columns), so the total prior omics variance equals that of the features;
#   2. result file, MCMC folder and GRM csv carry the tag '_pr', so arm 2 outputs are never overwritten;
#   3. the scale and the scaled G and R are printed.
# Everything else (data, masks, seed 123, sigma2_e, sigma2_alpha, MCMC settings) is unchanged.
# NN-GBLUP (linear activation) via JWAS -- feature-set-parameterized variant of nngblup.jl,
# for comparing the full 1200-gene transcriptome against PCA-reduced feature sets
# (pca_experiment/data/data<rep>/pca/<T>/omics.txt, T in {25,50,75,95,100}, produced by
# scripts/pca_reduce.jl) against the original full-transcriptome baseline
# (pca_experiment/data/data<rep>/full/omics.txt).
#
# Model, missing-omics masking, GRM handling, accuracy computation, and all other logic
# are unchanged from nngblup.jl -- the only difference is that the number of latent traits
# (num_hidden_nodes / G / R sizes / gene column count) is read from the chosen omics.txt's
# actual column count instead of being hardcoded to 1200, so the same script works for the
# full set and every PCA-reduced set without editing.
#
# Usage:  julia nngblup_features.jl <rep> <featureset> <chain_length> [pctstring] [burnin] [thin]
#   rep         : 1-5
#   featureset  : "full", or one of "25","50","75","95","100" (selects pca/<featureset>)
#   chain_length: integer, MCMC chain length
#   pctstring   : optional, missing-omics mask to apply on top of the chosen feature set
#                 (default "0.00" = no missing individuals)
#   burnin      : optional, default 0
#   thin        : optional, default 1

using Pkg
Pkg.activate(joinpath(@__DIR__, "..", "JWASenv16"))
using DataFrames, CSV, Random, Distributions, JWAS, DelimitedFiles, LinearAlgebra
Random.seed!(123)

nthreads = parse(Int, get(ENV, "SLURM_CPUS_PER_TASK", "4"))
BLAS.set_num_threads(nthreads)
println("BLAS threads set to $nthreads")

@static if Sys.iswindows()
    try
        r = ccall((:_setmaxstdio, "ucrtbase"), Cint, (Cint,), 8192)
        println("Set max stdio via ucrtbase -> $r")
    catch e
        println("Could not set max stdio via ucrtbase: $e")
        try
            r = ccall((:_setmaxstdio, "msvcrt"), Cint, (Cint,), 8192)
            println("Set max stdio via msvcrt -> $r")
        catch e2
            println("Could not set max stdio via msvcrt: $e2")
        end
    end
end

rep_id       = parse(Int, ARGS[1])
featureset   = ARGS[2]                                        # "full" or "25"/"50"/"75"/"95"/"100"
chain_length = parse(Int, ARGS[3])
pctstring    = length(ARGS) >= 4 ? ARGS[4] : "0.00"
burnin       = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 0
thin         = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 1
@assert burnin < chain_length "burnin ($burnin) must be less than chain_length ($chain_length)"

@show rep_id, featureset, chain_length, pctstring, burnin, thin

basedir  = normpath(joinpath(@__DIR__, "..", ".."))   # parent of jwas_experiment/ and pca_experiment/
datadir  = featureset == "full" ?
    joinpath(basedir, "pca_experiment", "data", "data$rep_id", "full") :
    joinpath(basedir, "pca_experiment", "data", "data$rep_id", "pca", featureset)
@assert isdir(datadir) "feature-set directory not found: $datadir"
jwasdir  = joinpath(basedir, "jwas_experiment")
maskfile = joinpath(jwasdir, "masks", "missingIndex.rep$rep_id.pct$pctstring.txt")
resultfile = joinpath(jwasdir, "results", "nngblup_rep$(rep_id)_feat$(featureset)_pr_pct$(pctstring).txt")

############ READ + DERIVE DATA ##########
omics_mat = readdlm(joinpath(datadir, "omics.txt"))          # 1055 x p  (p depends on featureset)
y_raw     = vec(readdlm(joinpath(datadir, "y.txt")))          # phenotype incl. a_r
tbv       = vec(readdlm(joinpath(datadir, "tbv.txt")))        # total TBV (a_m + a_r)
tbv_m     = vec(readdlm(joinpath(datadir, "tbv_m.txt")))      # omics-mediated TBV only (a_m)

a_r     = tbv .- tbv_m
y_no_ar = y_raw .- a_r

n, p = size(omics_mat)
@assert n == 1055
println("feature count (num_hidden_nodes) = $p")
p_orig = size(readdlm(joinpath(basedir, "pca_experiment", "data", "data$rep_id", "omics.txt")), 2)
@assert p_orig == 1200
scale = p_orig / p
println("ARM3_PR_SCALING p_orig=$p_orig r=$p scale=$scale G=$(1.22 * scale) R=$(0.78 * scale)")

# missing-omics index (training individuals, 1-based, within 1:955), empty at pct=0.00
missingIndex = Int[]
if isfile(maskfile) && filesize(maskfile) > 0
    missingIndex = Int.(vec(readdlm(maskfile)))
end
@show length(missingIndex)

# build omics DataFrame: ID, y, gene1..gene<p>
omics_name = ["gene$i" for i in 1:p]
omics = DataFrame(omics_mat, Symbol.(omics_name))
insertcols!(omics, 1, :ID => string.(1:n))
insertcols!(omics, 2, :y => y_no_ar)
for i in 3:size(omics, 2)
    omics[!, i] = convert(Vector{Union{Missing,Float64}}, omics[!, i])
end
omics[!, :y] = convert(Vector{Union{Missing,Float64}}, omics[!, :y])

omics[956:1055, :y] .= missing                 # unknown phenotype for test individuals
if !isempty(missingIndex)
    omics[missingIndex, 3:end] .= missing      # unknown omics for masked training individuals
end
@show [count(ismissing, col) for col in eachcol(omics)][1:5]

# write GRM to a temp CSV once per (rep, featureset) (ID column + matrix, comma-separated, no header)
grmcsv = joinpath(jwasdir, "data", "GRM_data$(rep_id)_feat$(featureset)_pr.csv")
if !isfile(grmcsv)
    GRM = readdlm(joinpath(datadir, "GRM_geno.txt"))
    open(grmcsv, "w") do io
        for i in 1:n
            println(io, string(i, ",", join(GRM[i, :], ",")))
        end
    end
end

############ FIXED VARIANCE COMPONENTS (Christensen et al. 2021, verbatim from Zhao et al.,
############ sized to the actual feature count p instead of hardcoded 1200) ##########
G = Matrix(Diagonal(repeat([1.22 * scale], p)))   # genetic variance per feature (h2m=0.61)
R = Matrix(Diagonal(repeat([0.78 * scale], p)))   # residual variance per feature
genotypes = get_genotypes(grmcsv, G; separator=',', method="GBLUP", header=false,
                           G_is_marker_variance=false, estimateVariance=false)

model_equation = "y = intercept + genotypes"
user_σ2_yobs      = 19.37777777777778   # fixed residual variance for observed phenotype
user_σ2_weightsNN = 0.01                # fixed variance for omics->phenotype weights (alpha)

model = build_model(model_equation, R;
                     num_hidden_nodes=p,
                     latent_traits=omics_name,
                     nonlinear_function="linear",
                     user_σ2_yobs=user_σ2_yobs,
                     user_σ2_weightsNN=user_σ2_weightsNN)

mcmc_out_folder = joinpath(jwasdir, "results", "mcmc_rep$(rep_id)_feat$(featureset)_pr_pct$(pctstring)")
t0 = time()
out = runMCMC(model, omics, chain_length=chain_length, burnin=burnin,
              output_samples_frequency=thin, printout_model_info=false,
              estimate_variance=false, output_folder=mcmc_out_folder)
elapsed = time() - t0

############ ACCURACY (validate against tbv_m, per Zhao et al.'s own convention) ##########
ebv = out["EBV_NonLinear"][!, :EBV]
accuracy_all  = cor(ebv, tbv_m)
accuracy_test = cor(ebv[956:1055], tbv_m[956:1055])

@show rep_id, featureset, chain_length
@show accuracy_all
@show accuracy_test
@show elapsed

open(resultfile, "w") do io
    println(io, "replicate,featureset,num_features,proportion,chain_length,accuracy_test,accuracy_all,elapsed_sec,n_missing")
    println(io, "$rep_id,$featureset,$p,$pctstring,$chain_length,$accuracy_test,$accuracy_all,$elapsed,$(length(missingIndex))")
end
println("RESULT_WRITTEN: $resultfile")
