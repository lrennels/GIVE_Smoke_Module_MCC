using Mimi, MimiGIVE, CSVFiles, Query, DataFrames, Random, Statistics, Dates, VegaLite

# Includes
include("../../src/constants.jl")
include("../../src/main_model.jl")
include("../../src/mcs.jl")
include("../../src/scc.jl")

# Paths
output_root = joinpath(@__DIR__, "..", "output", "output_mcc")
figures_root = joinpath(@__DIR__, "..", "output", "figures_mcc")

mkpath(output_root)
mkpath(figures_root)

# Run
include("01_analysis_mcc.jl")
