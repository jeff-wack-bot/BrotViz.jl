# The kneading sequence gifs of the 2022 Python version (issue #3): the kneading sequences of all
# fractions p/q with one denominator q, for q = 1, 2, …, played forwards and back.
#
#     julia --project=<env with BrotViz and CairoMakie> sandbox/kneadinggifs.jl [outdir]
using CairoMakie, BrotViz

outdir = get(ARGS, 1, joinpath(@__DIR__, "output"))
mkpath(outdir)

# kneading1to311_100.gif: degree 2, denominators 1 to 310, 100 ms per frame
kneadingfractionanimation(joinpath(outdir, "kneading_degree2_1to310.gif"), 1:310; size=(1000, 1000))

# the higher degree versions (kneading.py had `degree = 4`)
kneadingfractionanimation(joinpath(outdir, "kneading_degree3_1to200.gif"), 1:200; degree=3, size=(1000, 1000))
kneadingfractionanimation(joinpath(outdir, "kneading_degree4_1to200.gif"), 1:200; degree=4, size=(1000, 1000))

# Uncapped: every spoke in full, radius = the longest orbit among all the denominators
kneadingfractionanimation(joinpath(outdir, "kneading_degree2_1to310_full.gif"), 1:310; maxrings=nothing, size=(1000, 1000))
kneadingfractionanimation(joinpath(outdir, "kneading_degree3_1to200_full.gif"), 1:200; degree=3, maxrings=nothing, size=(1000, 1000))
kneadingfractionanimation(joinpath(outdir, "kneading_degree4_1to200_full.gif"), 1:200; degree=4, maxrings=nothing, size=(1000, 1000))
