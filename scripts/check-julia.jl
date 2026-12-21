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
function check_parquet_roundtrip()
    dir = mktempdir()
    try
        original = DataFrame(id=[1, 2, 3], label=["a", "b", "c"],
            value=Union{Missing,Float64}[0.12345678901234568, missing, -Inf],
            flag=Union{Missing,Bool}[true, false, missing])
        path = soe_write_parquet(joinpath(dir, "roundtrip.parquet"), original)
        parquet_compare_tables(original, soe_read_parquet(path))

        # Exercise the unchanged-file and atomic replacement paths as well.
        original_bytes = read(path)
        soe_write_parquet(path, original)
        read(path) == original_bytes || error("Unchanged Parquet file was rewritten")
        revised = copy(original)
        revised[1, :value] = -0.5
        soe_write_parquet(path, revised)
        parquet_compare_tables(revised, soe_read_parquet(path))
        original[1, :value] == 0.12345678901234568 || error("Input table changed")

        # Verify immediate deletion, even while the decoded tables are live.
        reloaded = soe_read_parquet(path)
        rm(path)
        !ispath(path) || error("Parquet file was not removed")
        parquet_compare_tables(revised, reloaded)
    finally
        # Unlike mktempdir's do-block cleanup, this must propagate a failure.
        rm(dir; recursive=true)
    end
    !ispath(dir) || error("Temporary Parquet directory was not removed")
    nothing
end
check_parquet_roundtrip()
println("Julia syntax, Parquet round-trip, replacement and cleanup passed.")
