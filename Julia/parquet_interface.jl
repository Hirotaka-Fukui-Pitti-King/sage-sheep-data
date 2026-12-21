# Parquet-only I/O shared by model, calibration checks, MAP and NUTS.
using DataFrames
import Parquet2

function soe_read_parquet(path)
    endswith(path,".parquet") && isfile(path) || error("Missing Parquet input: ",path)
    # Windows may retain mapped file handles after materializing a DataFrame.
    # The writer must be able to replace or remove a file immediately after reading it.
    DataFrame(Parquet2.Dataset(path; use_mmap = !Sys.iswindows()); copycols = true)
end

function parquet_scalar_equal(a,b;atol=0.0,rtol=0.0)
    isequal(a,b) && return true
    (ismissing(a) || ismissing(b)) && return false
    (a isa Bool || b isa Bool) && return false
    if a isa Real && b isa Real
        isfinite(a) && isfinite(b) && return isapprox(a,b;atol=atol,rtol=rtol)
    end
    false
end

function parquet_compare_tables(a,b;atol=0.0,rtol=0.0)
    names(a)==names(b) && size(a)==size(b) || error("Table schema or shape mismatch")
    worst=0.0
    for k in names(a), i in 1:nrow(a)
        x=a[i,k]; y=b[i,k]
        parquet_scalar_equal(x,y;atol=atol,rtol=rtol) ||
            error("Table value mismatch: ",k," row ",i," ",repr(x)," != ",repr(y))
        if x isa Real && y isa Real && isfinite(x) && isfinite(y)
            worst=max(worst,abs(Float64(x)-Float64(y)))
        end
    end
    worst
end

function soe_write_parquet(path,df)
    endswith(path,".parquet") || error("Parquet output required")
    # Rewriting a completed file must not invalidate downstream hashes.
    if isfile(path)
        existing = soe_read_parquet(path)
        if names(existing) == names(df) && size(existing) == size(df) &&
                all(parquet_scalar_equal(existing[i, k], df[i, k]) for k in names(df) for i in 1:nrow(df))
            return path
        end
    end
    mkpath(dirname(path))
    tmp=tempname(dirname(path))*".parquet"
    try
        typed = copy(df)
        for k in names(typed)
            if eltype(typed[!, k]) === Missing
                T = k in ("pass", "fd_pass") ? Bool : Float64
                typed[!, k] = Vector{Union{Missing,T}}(typed[!, k])
            end
        end
        Parquet2.writefile(tmp,typed;compression_codec=:zstd)
        parquet_compare_tables(df,soe_read_parquet(tmp))
        mv(tmp,path;force=true)
    finally
        isfile(tmp) && rm(tmp)
    end
    path
end

