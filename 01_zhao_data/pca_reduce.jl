# Builds two things per replicate, for comparing full-transcriptome NN-GBLUP against
# PCA-feature-reduced NN-GBLUP:
#
#   pca_experiment/data/data<rep>/full/       -- explicit "no missing, full transcriptome"
#                                                 baseline: a copy of the original 1200-gene
#                                                 omics.txt (+y/tbv/tbv_m/GRM), unchanged.
#   pca_experiment/data/data<rep>/pca/<T>/    -- for T in {25,50,75,95,100}: omics.txt
#                                                 replaced by the first N principal-component
#                                                 scores, where N is the smallest number of
#                                                 PCs whose cumulative variance explained
#                                                 reaches T% (100 = all PCs, i.e. min(955,1200)
#                                                 components, a lossless rotation of the full
#                                                 feature set).
#
# PCA is fit (centered, unscaled) on ALL 1055 individuals (train+test together), per
# instruction -- i.e. this is an unsupervised feature-reduction of the omics block itself,
# not something fit train-only and projected onto held-out rows.
#
# Usage: julia pca_reduce.jl <rep>

using DelimitedFiles, LinearAlgebra, Statistics

rep_id = ARGS[1]
datadir = joinpath(normpath(joinpath(@__DIR__, "..", "..")), "pca_experiment", "data", "data$rep_id")   # <work>/pca_experiment (script in <work>/jwas_experiment/scripts)

omics = readdlm(joinpath(datadir, "omics.txt"))   # 1055 x 1200
n, p = size(omics)
@assert n == 1055

mu = vec(mean(omics, dims=1))
omics_c = omics .- mu'

# SVD-based PCA on the centered full matrix: omics_c = U*S*V', columns of V are the
# principal-axis loadings (rotation), eigenvalues of the covariance are S.^2/(n-1).
F = svd(omics_c)
eigvals = (F.S .^ 2) ./ (n - 1)
varexp = cumsum(eigvals) ./ sum(eigvals) .* 100
max_pc = length(F.S)          # = min(n, p) = 1055 here

println("max_pc = $max_pc")
println("variance explained by first 10 PCs: ", round.(varexp[1:min(10,max_pc)], digits=2))

# PC scores for all 1055 individuals
rotation = F.V                 # p x max_pc
proj_all = omics_c * rotation  # 1055 x max_pc

function copy_side_files(srcdir, dstdir)
    for f in ["y.txt", "tbv.txt", "tbv_m.txt", "GRM_geno.txt"]
        cp(joinpath(srcdir, f), joinpath(dstdir, f); force=true)
    end
end

# --- full transcriptome baseline (no missing) ---
fulldir = joinpath(datadir, "full")
mkpath(fulldir)
cp(joinpath(datadir, "omics.txt"), joinpath(fulldir, "omics.txt"); force=true)
copy_side_files(datadir, fulldir)
println("wrote full/ (p=$p, no missing) -> $fulldir")

# --- PCA-reduced feature sets ---
pcadir = joinpath(datadir, "pca")
mkpath(pcadir)
thresholds = [25, 50, 75, 95, 100]
for th in thresholds
    npc = th == 100 ? max_pc : findfirst(v -> v >= th, varexp)
    outdir = joinpath(pcadir, string(th))
    mkpath(outdir)
    reduced = proj_all[:, 1:npc]
    open(joinpath(outdir, "omics.txt"), "w") do io
        writedlm(io, reduced, ' ')
    end
    copy_side_files(datadir, outdir)
    println("threshold=$th% -> npc=$npc written to $outdir")
end
println("DONE")
