# Keep the original estimation environment locked; only add Parquet I/O.
using Pkg, TOML
const REPO_ROOT = dirname(@__DIR__)
const ORIGINAL = joinpath(REPO_ROOT, "environment", "original")
const ACTIVE = joinpath(REPO_ROOT, "environment", "replication")

function verify_original_packages(original, active)
    base = TOML.parsefile(joinpath(original, "Manifest.toml"))
    changed = TOML.parsefile(joinpath(active, "Manifest.toml"))
    for (name, entries) in base["deps"]
        candidates = get(changed["deps"], name, [])
        for entry in entries
            matches = filter(candidate -> candidate["uuid"] == entry["uuid"], candidates)
            length(matches) == 1 || error("Original dependency missing: ", name)
            for field in ("version", "git-tree-sha1", "path", "repo-url", "repo-rev")
                get(only(matches), field, nothing) == get(entry, field, nothing) ||
                    error("Original dependency changed: ", name, " / ", field)
            end
        end
    end
    true
end

function setup_julia()
    metadata = TOML.parsefile(joinpath(ORIGINAL, "Manifest.toml"))
    VERSION == VersionNumber(metadata["julia_version"]) ||
        error("Use the original Julia version ", metadata["julia_version"])
    if !isdir(ACTIVE)
        # Resolve an added I/O package only, in a temporary environment.
        tmp = mktempdir(joinpath(REPO_ROOT, "environment"))
        try
            for file in ("Project.toml", "Manifest.toml")
                cp(joinpath(ORIGINAL, file), joinpath(tmp, file))
            end
            Pkg.activate(tmp)
            Pkg.add("Parquet2"; preserve=Pkg.PRESERVE_ALL)
            verify_original_packages(ORIGINAL, tmp)
            mv(tmp, ACTIVE)
        finally
            isdir(tmp) && rm(tmp; recursive=true)
        end
    end
    verify_original_packages(ORIGINAL, ACTIVE)
    Pkg.activate(ACTIVE)
    Pkg.instantiate()
    verify_original_packages(ORIGINAL, ACTIVE)
    println("Original numerical dependencies unchanged. Commit environment/replication/Project.toml and Manifest.toml.")
end

setup_julia()
