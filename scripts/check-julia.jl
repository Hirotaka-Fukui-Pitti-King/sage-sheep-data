# Parse every source before execution; then test real Parquet interoperability.
function invalid(node)
    node isa Expr && (node.head in (:error, :incomplete) || any(invalid, node.args))
end
for file in vcat(filter(path -> endswith(path, ".jl"), readdir(joinpath(dirname(@__DIR__), "Julia"); join=true)),
                 [@__FILE__, joinpath(@__DIR__, "setup-julia.jl")])
    ast = Meta.parseall(read(file, String))
    invalid(ast) && error("Syntax error: ", file)
end
include(joinpath(dirname(@__DIR__), "Julia", "parquet_interface.jl"))
using DataFrames
mktempdir() do dir
    original = DataFrame(id=[1, 2, 3], label=["a", "b", "c"],
        value=Union{Missing,Float64}[0.12345678901234568, missing, -Inf],
        flag=Union{Missing,Bool}[true, false, missing])
    path = soe_write_parquet(joinpath(dir, "roundtrip.parquet"), original)
    parquet_compare_tables(original, soe_read_parquet(path))
end
println("Julia syntax and Parquet round-trip passed.")
