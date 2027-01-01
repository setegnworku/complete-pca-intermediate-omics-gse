# Complete PCA from the individuals WITH omics only ("observed basis"), for NN-MM with missing omics records.
# Used for Table 4: 10, 30, 50 and 70% of the training individuals without omics, masks of Zhao et al. (2022)
# (mask r on data set r, as in the runs with the original features).
#
# Based on pca_reduce.jl (Paper 1 repo, 03_nnmm_simulation/code). Changes:
#   1. the feature means and the SVD use only the individuals with omics (the masked individuals are left out);
#   2. only the nonzero PCs are kept (r = individuals with omics - 1 here, because p > n);
#   3. the rows of the masked individuals are written as NaN, so a run fails loudly if the mask is not applied
#      (nngblup_features.jl sets these rows to missing and JWAS samples them, as for the original features);
#   4. checks are written to check_obs.csv in each output folder, and the written file is read back and compared.
# The validation individuals (956-1055) have omics, so they are part of the basis.
#
# Usage: julia pca_observed.jl <basedir> <rep> <pctstring> [<pctstring> ...]
#   e.g. julia pca_observed.jl <work> 1 0.10z 0.30z 0.50z 0.70z
# Output: <basedir>/pca_experiment/data/data<rep>/pca/obs<pctstring>/{omics.txt, y.txt, tbv.txt, tbv_m.txt, GRM_geno.txt, check_obs.csv}
using DelimitedFiles, LinearAlgebra, Statistics

basedir = ARGS[1]
rep = ARGS[2]
datadir = joinpath(basedir, "pca_experiment", "data", "data$rep")
maskdir = joinpath(basedir, "jwas_experiment", "masks")
M = readdlm(joinpath(datadir, "omics.txt"))
n, p = size(M)
@assert (n, p) == (1055, 1200)

for pct in ARGS[3:end]
    mask = Int.(vec(readdlm(joinpath(maskdir, "missingIndex.rep$rep.pct$pct.txt"))))
    @assert allunique(mask) && all(1 .<= mask .<= 955)
    obs = setdiff(1:n, mask)
    Mc = M[obs, :] .- mean(M[obs, :], dims=1)
    F = svd(Mc)
    r = count(F.S .> 1e-8 * F.S[1])
    V = F.V[:, 1:r]
    S = fill(NaN, n, r)
    S[obs, :] = Mc * V

    # checks: the similarity matrix of the individuals with omics is unchanged; V has orthonormal columns
    K = Mc * Mc'
    d_sim = maximum(abs.(S[obs, :] * S[obs, :]' .- K))
    d_orth = maximum(abs.(V' * V - I))
    nanrows = findall(i -> all(isnan, S[i, :]), 1:n)
    @assert nanrows == sort(mask)

    outdir = joinpath(datadir, "pca", "obs$pct")
    mkpath(outdir)
    open(joinpath(outdir, "omics.txt"), "w") do io
        writedlm(io, S, ' ')
    end
    for f in ["y.txt", "tbv.txt", "tbv_m.txt", "GRM_geno.txt"]
        cp(joinpath(datadir, f), joinpath(outdir, f); force=true)
    end

    # read back as nngblup_features.jl does
    B = readdlm(joinpath(outdir, "omics.txt"))
    @assert eltype(B) == Float64 && size(B) == (n, r)
    @assert findall(i -> all(isnan, B[i, :]), 1:n) == sort(mask)
    d_read = maximum(abs.(B[obs, :] .- S[obs, :]))

    nxt = r < length(F.S) ? F.S[r+1] : 0.0
    open(joinpath(outdir, "check_obs.csv"), "w") do io
        println(io, "rep,pct,n_masked,n_with_omics,n_pcs,smallest_kept_singular_value,next_singular_value,",
                    "max_abs_diff_similarity,max_abs_similarity,max_abs_dev_orthonormal,max_abs_diff_readback")
        println(io, join([rep, pct, length(mask), length(obs), r, F.S[r], nxt, d_sim, maximum(abs.(K)), d_orth, d_read], ","))
    end
    println("data$rep pct $pct: masked $(length(mask)), with omics $(length(obs)), PCs $r, ",
            "similarity max diff $d_sim (largest entry $(maximum(abs.(K)))), orthonormality dev $d_orth, ",
            "read-back diff $d_read -> $outdir")
end
println("DONE")
