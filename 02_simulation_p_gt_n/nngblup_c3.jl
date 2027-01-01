# Table 2: NN-MM (JWAS NN-GBLUP, linear activation) on a population with p > n (n = 500),
# run separately on the original features (full/) and on the complete PCs (pca100/).
# Adapted, through intermediate copies that are not part of this repository, from the main-run script
# ../01_zhao_data/nngblup_features.jl. Changes:
#   (a) the fixed variance components G, R, sigma2_y and sigma2_w are read from vc.csv (this population's simulated values,
#       written by prep_c3.R) instead of Zhao's values, which belong to Zhao's data scale;
#   (b) n and the validation rows (the last n_val rows) are read from vc.csv instead of the fixed 1,055 and 956-1055;
#   (c) the vc.csv path is an extra argument; (d) the result line also gives the dispersion slope.
# Unchanged: seed 123, thin = 1 (every sample saved), burn-in 0, a_r subtracted from y,
# GBLUP with the relationship matrix, linear activation, no variance estimation.
#
# Usage: julia nngblup_c2.jl <datadir> <vc.csv> <label> <chain_length> <outdir>
#   datadir: folder with omics.txt (1055 x p), y.txt, tbv.txt, tbv_m.txt, GRM_geno.txt   (written by prep_c2.R)

using Pkg
Pkg.activate(joinpath(@__DIR__, "..", "environment")); t_script0 = time()
using DataFrames, CSV, Random, Distributions, JWAS, DelimitedFiles, LinearAlgebra
Random.seed!(123)

nthreads = parse(Int, get(ENV, "SLURM_CPUS_PER_TASK", "4"))
BLAS.set_num_threads(nthreads)
println("BLAS threads set to $nthreads")

datadir      = ARGS[1]
vcfile       = ARGS[2]
featureset   = ARGS[3]                                        # label, e.g. "p500_pca100"
chain_length = parse(Int, ARGS[4])
benchdir     = ARGS[5]; mkpath(benchdir)
rep_id = 0; pctstring = "0.00"; burnin = 0; thin = 1
@show datadir, vcfile, featureset, chain_length, benchdir
@assert isdir(datadir) "data folder not found: $datadir"
vc = CSV.read(vcfile, DataFrame); @show vc
resultfile = joinpath(benchdir, "result_$(featureset).txt")

############ READ + DERIVE DATA ##########
omics_mat = readdlm(joinpath(datadir, "omics.txt"))          # 1055 x p  (p depends on featureset)
y_raw     = vec(readdlm(joinpath(datadir, "y.txt")))          # phenotype incl. a_r
tbv       = vec(readdlm(joinpath(datadir, "tbv.txt")))        # total TBV (a_m + a_r)
tbv_m     = vec(readdlm(joinpath(datadir, "tbv_m.txt")))      # omics-mediated TBV only (a_m)

a_r     = tbv .- tbv_m
y_no_ar = y_raw .- a_r

n, p = size(omics_mat)
n_val = Int(vc.n_val[1]); @assert n == Int(vc.n[1])   # change (was: @assert n == 1055)
vrows = (n - n_val + 1):n
println("feature count (num_hidden_nodes) = $p")

# build omics DataFrame: ID, y, gene1..gene<p>   (complete records: no missing-omics mask)
omics_name = ["gene$i" for i in 1:p]
omics = DataFrame(omics_mat, Symbol.(omics_name))
insertcols!(omics, 1, :ID => string.(1:n))
insertcols!(omics, 2, :y => y_no_ar)
for i in 3:size(omics, 2)
    omics[!, i] = convert(Vector{Union{Missing,Float64}}, omics[!, i])
end
omics[!, :y] = convert(Vector{Union{Missing,Float64}}, omics[!, :y])

omics[vrows, :y] .= missing                   # unknown phenotype for test individuals
@show [count(ismissing, col) for col in eachcol(omics)][1:5]

# write GRM to a temp CSV (ID column + matrix, comma-separated, no header)
grmcsv = joinpath(benchdir, "GRM_$(featureset).csv")
if !isfile(grmcsv)
    GRM = readdlm(joinpath(datadir, "GRM_geno.txt"))
    open(grmcsv, "w") do io
        for i in 1:n
            println(io, string(i, ",", join(GRM[i, :], ",")))
        end
    end
end

############ FIXED VARIANCE COMPONENTS: this population's simulated values (vc.csv) ##########
G = Matrix(Diagonal(repeat([Float64(vc.G[1])], p)))   # genetic variance per node (0.61)
R = Matrix(Diagonal(repeat([Float64(vc.R[1])], p)))   # residual variance per node (0.39)
genotypes = get_genotypes(grmcsv, G; separator=',', method="GBLUP", header=false,
                           G_is_marker_variance=false, estimateVariance=false)

model_equation = "y = intercept + genotypes"
user_σ2_yobs      = Float64(vc.s2_yobs[1])   # residual variance of y - a_r (1 - c2m - h2ar)
user_σ2_weightsNN = Float64(vc.s2_w[1])      # variance of the omics -> phenotype weights (mean(alpha^2))

model = build_model(model_equation, R;
                     num_hidden_nodes=p,
                     latent_traits=omics_name,
                     nonlinear_function="linear",
                     user_σ2_yobs=user_σ2_yobs,
                     user_σ2_weightsNN=user_σ2_weightsNN)

mcmc_out_folder = joinpath(benchdir, "mcmc_$(featureset)")
t0 = time()
out = runMCMC(model, omics, chain_length=chain_length, burnin=burnin,
              output_samples_frequency=thin, printout_model_info=false,
              estimate_variance=false, output_folder=mcmc_out_folder)
elapsed = time() - t0

############ ACCURACY AND DISPERSION (validate against tbv_m) ##########
ebv = out["EBV_NonLinear"][!, :EBV]
accuracy_all  = cor(ebv, tbv_m)
accuracy_test = cor(ebv[vrows], tbv_m[vrows])
ev = ebv[vrows]; tv = tbv_m[vrows]; mev = sum(ev) / length(ev); mtv = sum(tv) / length(tv)
dispersion_test = sum((ev .- mev) .* (tv .- mtv)) / sum((ev .- mev) .^ 2)

@show featureset, chain_length
@show accuracy_all
@show accuracy_test
@show dispersion_test
@show elapsed

open(resultfile, "w") do io
    println(io, "label,num_features,chain_length,accuracy_test,dispersion_test,accuracy_all,elapsed_sec,sec_per_iter,total_script_sec,node")
    println(io, "$featureset,$p,$chain_length,$accuracy_test,$dispersion_test,$accuracy_all,$elapsed,$(elapsed / chain_length),$(time() - t_script0),$(get(ENV, "SLURMD_NODENAME", "NA"))")
end
println("RESULT_WRITTEN: $resultfile")
