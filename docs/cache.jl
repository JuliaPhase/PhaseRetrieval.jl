# Cache for the long calculations of the tutorials. It is used by `tutorials/*.jl` and is not a part of the package.
import JLD2, SHA

const CACHEDIR = joinpath(@__DIR__, "_cache")

# hash of the tutorial and of the source of the package
function sourcehash(tutorial)
    root = dirname(@__DIR__)
    files = [joinpath(dir, f) for (dir, _, fs) in walkdir(joinpath(root, "src")) for f in fs]
    ctx = SHA.SHA256_CTX()
    for f in [joinpath(root, "tutorials", tutorial); sort!(files)]
        SHA.update!(ctx, codeunits(relpath(f, root)))
        SHA.update!(ctx, read(f))
    end
    return bytes2hex(SHA.digest!(ctx))[1:16]
end

"""
    cached(f, name, tutorial)

Value of `f()`, stored in `docs/_cache/<name>_<hash>.jld2`. The hash is that of `tutorials/<tutorial>` and of `src/`, so
the value is calculated again after any change in them, but not after a change in the other packages: delete the folder
`docs/_cache` then. Store arrays and numbers, not the types of the package.
"""
function cached(f, name, tutorial)
    file = joinpath(CACHEDIR, "$(name)_$(sourcehash(tutorial)).jld2")
    isfile(file) && return JLD2.load(file, "value")
    mkpath(CACHEDIR)
    value = f()
    foreach(old -> startswith(basename(old), name * "_") && rm(old), readdir(CACHEDIR; join=true))
    JLD2.jldsave(file; value)
    return value
end
