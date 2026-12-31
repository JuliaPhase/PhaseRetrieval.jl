# Phase retrieval with intermediate phase unwrapping (O. Soloviev, BiOS 2026, doi:10.1117/12.3079354).
#
# The method is written as a sequence of periods: `Soloviev26Iterable` keeps what does not change (the problem as two
# sets, the parameters, the factorised matrix of the unwrapping), `Soloviev26State` is one element of the sequence.
# The conditions to stop are in `solve!` only.

"""
    Soloviev26(; iterations=DRAPparam(; β=0.9), interval=100, maxit=2000,
                 polishing=APparam(; maxϵ=1e-6, maxit=1000))

Phase retrieval with intermediate phase unwrapping [1]: a projection algorithm (DRAP [2]) which is interrupted after
every `interval` iterations to replace the phase in the aperture by its least-squares unwrapped version.

Use it with a [`PRproblem`](@ref):

    solve(pr::PRproblem, Soloviev26(); start, callback, progress, keephistory=false, gtfun=nothing, verbose=false)

# Method

The problem is to find a field `x` with `|x| = a` in the pupil and `|F(x)| = A` in the focal plane. Projection algorithms
often stagnate at a field with phase residues, points around which the phase changes by ±2π, although the phase of an
optical aberration has none. The method assumes that **the true phase has no residues** and uses this between the
iterations:

1. make `interval` iterations of the algorithm `iterations` from the field `x`;
2. take the wrapped phase `ψ = arg x` in the aperture `a > 0` and find its least-squares unwrapped phase `φ`, i.e. the
   minimum of `Σ (φ_q − φ_p − W(ψ_q − ψ_p))²` over the pairs of neighbouring pixels `p`, `q` of the aperture, where `W` is
   the wrapping to (−π, π] [3];
3. continue from the field `x = a exp(iφ)`, which is zero outside the aperture.

Steps 1–3 are repeated until `maxit` iterations are made; the last period ends after step 1. Then `polishing` (the
Gerchberg–Saxton algorithm by default) brings the field to the nearest local solution.

If `ψ` has no residues, `φ` equals `ψ` up to multiples of 2π and step 2 does not change the phase. If it has, `a exp(iφ)`
is a field near `x` with a smoother phase. It usually fits the measured `A` worse than `x`, so the error grows after every
unwrapping and then decreases again.

The matrix of the least-squares problem depends only on the aperture. It is factorised once, in `init`, with
`PhaseUtils.ls_unwrapper`; after that one unwrapping costs less than one iteration of DRAP.

# Parameters

- `iterations`: the projection algorithm between the unwrappings, `DRAPparam`, `DRparam` or `APparam`. Its `maxit` and
  `snapshots` are not used. If its tolerance `maxϵ` is reached, the period ends earlier. A vector `β` of DRAP is used from
  its first element in every period.
- `interval`: number of iterations between two unwrappings, `N` in [1]. In simulations with noisy
  images of 256 × 256 pixels, the values from 25 to 200 gave the same fraction of successful starts, 10 and 500 a smaller
  one. Without noise a smaller value (25) needs fewer iterations.
- `maxit`: total number of iterations, without the polishing.
- `polishing`: the algorithm that finishes the solution, or `nothing`.

# Keyword arguments of `solve`

- `start`: the initial field, an array as `pr.a` (**the origin is at the first element**, see [`PRproblem`](@ref)). By
  default the initial value of `iterations`, and if it is not given, the zero phase, `x = a`. Another choice is
  [`spectral_initialization`](@ref).
- `callback`: function that is called after every period with its state: the field `x`, the number of iterations `k` and of
  periods `period`, the number of phase residues `residues`, `residuehist` and the `history`. If it returns `true`, no
  more periods are made and the solution is finished with the polishing.
- `progress`: show the progress of the solution (iterations, residues, the last relative change of the field) in the
  terminal, if it takes longer than a second. By default it is shown in interactive work (REPL) and not in scripts.
- `keephistory`: keep the errors at every iteration; by default as in `iterations`.
- `gtfun`: function of the field to be calculated at every iteration when the history is kept, for instance the distance to
  the known solution (AP and DRAP only).
- `verbose`: report every call of the projection algorithms.

# Result

The same pair as from the other algorithms: the field (the origin is at the first element) and the named tuple of the
history, with `solution`, `errhist`, `disthist`, `itersteps` as usual. The history has two more elements:

- `residues`: number of the phase residues in the aperture of the final field. The solution is suspicious if there are
  many of them;
- `residuehist`: the same after step 1 of every period.

To observe the periods, use `init` and `step!`; every `step!` makes one period:

```julia
it = init(pr, Soloviev26())
step!(it)
it.state.x, it.state.residues   # the field after the first period, its number of residues
sol = solve!(it)                # to the end
```

or a `callback`, here to stop at the first field without residues:

```julia
sol = solve(pr, Soloviev26(); callback = s -> s.residues == 0)
```

# When to use

The method helps when the aberration is large and the iterations stagnate at a phase with residues. For small aberrations,
when DRAP alone converges quickly, it gives no advantage and can even slow the convergence down [1]. It must not be used if
the true phase has residues (optical vortices) or jumps, e.g. of a segmented mirror. The aperture must be connected;
holes in it are allowed.

The result depends on the start, and for noisy data the convergence is not guaranteed. The sign of the even part of the
phase is not determined by one PSF: for a symmetric aperture `x(r)` and `conj(x(−r))` are equally good solutions.

# Example

```julia
using PhaseRetrieval, FFTW

r = range(-2, 2, 128)
a = [hypot(x, y) <= 1 ? 1.0 : 0.0 for x in r, y in r]
φ = [8 * (x^2 + y^2) + 5 * (x^3 - x * y^2) + 3x * y for x in r, y in r]
A = abs.(fftshift(fft(ifftshift(a .* cis.(φ)))))

pr = PRproblem(a, A)
sol = solve(pr, Soloviev26())

ψ = ifftshift(angle.(solution(sol)))   # wrapped phase, the origin is in the centre
history(sol).residues                  # 0
```

# References

If you use this method, please cite [1].

[1] O. Soloviev, "Acceleration of phase retrieval algorithms through intermediate phase unwrapping," in *Quantitative
    Phase Imaging XII*, Y. Park and Y. Liu, eds., Proc. SPIE 13861, paper 13861-45 (2026).
    [doi:10.1117/12.3079354](https://doi.org/10.1117/12.3079354)

[2] N. H. Thao, O. Soloviev, and M. Verhaegen, "Convex combination of alternating projection and Douglas–Rachford operators
    for phase retrieval," Adv. Comput. Math. 47, 33 (2021).
    [doi:10.1007/s10444-021-09861-y](https://doi.org/10.1007/s10444-021-09861-y)

[3] D. C. Ghiglia and L. A. Romero, "Robust two-dimensional weighted and unweighted phase unwrapping that uses fast
    transforms and iterative methods," J. Opt. Soc. Am. A 11, 107–117 (1994).
    [doi:10.1364/JOSAA.11.000107](https://doi.org/10.1364/JOSAA.11.000107)
"""
struct Soloviev26{I<:ProjectionsMethod,P<:Union{Nothing,ProjectionsMethod}} <: PRalgorithm
    iterations::I
    interval::Int
    maxit::Int
    polishing::P

    function Soloviev26(iterations::I, interval, maxit, polishing::P) where {I,P}
        interval > 0 || throw(ArgumentError("interval must be positive, got $interval"))
        maxit > 0 || throw(ArgumentError("maxit must be positive, got $maxit"))
        return new{I,P}(iterations, interval, maxit, polishing)
    end
end

Soloviev26(;
    iterations=DRAPparam(; β=0.9),
    interval=100,
    maxit=2000,
    polishing=APparam(; maxϵ=1e-6, maxit=1000),
) = Soloviev26(iterations, interval, maxit, polishing)

"""
    spectral_initialization(pr::PRproblem; threshold=0.8)

Initial field for the iterative algorithms: the inverse Fourier transform of the focal amplitude `pr.A` with zero phase,
in which the values not larger than `threshold * maximum(pr.A)` are replaced by zeros. As in `pr`, the origin is at the
first element.

```julia
solve(pr, Soloviev26(); start=spectral_initialization(pr))
```
"""
function spectral_initialization(pr::PRproblem; threshold=0.8)
    0 <= threshold < 1 || throw(ArgumentError("threshold must be in [0, 1), got $threshold"))
    level = threshold * maximum(pr.A)
    return ifft(ifelse.(pr.A .> level, pr.A, zero(level)))
end

# What does not change during the solution
struct Soloviev26Iterable{F<:TwoSetsFP,G<:Soloviev26,X,U,K<:NamedTuple}
    feasibility::F
    alg::G
    start::X
    a::Matrix{Float64}      # the origin is in the centre, as also in `mask`
    mask::BitMatrix
    unwrapper::U            # factorised matrix for `mask`
    kwargs::K               # for `solve` of the projection algorithms
end

"One element of the sequence: the field `x` after `k` iterations (`period` periods) and its number of residues."
struct Soloviev26State{X,H}
    x::X
    k::Int
    period::Int
    residues::Int
    residuehist::Vector{Int}
    converged::Bool         # the tolerance of the iterations is reached and there are no residues
    history::H              # as returned by the projection algorithms, for all k iterations
end

"What `init(pr, Soloviev26())` returns: the sequence and its current state."
mutable struct Soloviev26Iterator{I<:Soloviev26Iterable,C}
    const iterable::I
    const callback::C       # used by `solve!` only
    const progress::Bool    # used by `solve!` only
    state::Union{Nothing,Soloviev26State}
end

function Soloviev26Iterable(
    pr::PRproblem{<:Real,2},
    alg::Soloviev26;
    start=initial(alg.iterations),
    keephistory::Bool=keephistory(alg.iterations),
    gtfun=nothing,
    verbose::Bool=false,
)
    x0 = ismissing(start) ? pr.a : start
    size(x0) == size(pr.a) ||
        throw(DimensionMismatch("start has size $(size(x0)), the problem has size $(size(pr.a))"))
    a = Float64.(ifftshift(pr.a))   # PRproblem has moved the origin to the first element by fftshift
    mask = a .> 0
    isconnected(mask) || throw(
        ArgumentError(
            "the aperture a > 0 must be connected through the neighbours along rows and columns to unwrap the phase"
        ),
    )
    kwargs = (; keephistory, snapshots=Int[], verbose)
    isnothing(gtfun) || (kwargs = (; kwargs..., gtfun))
    return Soloviev26Iterable(TwoSetsFP(pr), alg, ComplexF64.(x0), a, mask, ls_unwrapper(mask), kwargs)
end

# true if the mask is one not empty region of pixels with common sides
function isconnected(mask::AbstractMatrix{Bool})
    first = findfirst(mask)
    isnothing(first) && return false
    todo, left = [first], copy(mask)
    left[first] = false
    while !isempty(todo)
        p = pop!(todo)
        for d in CartesianIndex.(((1, 0), (-1, 0), (0, 1), (0, -1)))
            q = p + d
            checkbounds(Bool, left, q) && left[q] && (left[q] = false; push!(todo, q))
        end
    end
    return !any(left)
end

# phase of the field in the aperture; the origin is in the centre
wrappedphase(x) = ifftshift(angle.(x))

nresidues(it::Soloviev26Iterable, x) = length(getresmapsparce(wrappedphase(x) .* ap2mask(it.mask))[3])

# a exp(iφ) with the unwrapped phase φ of the field x, zero outside the aperture
function unwrappedfield(it::Soloviev26Iterable, x)
    φ = it.unwrapper(wrappedphase(x))   # NaN outside the aperture
    return fftshift(ifelse.(it.mask, it.a .* cis.(φ), 0.0im))
end

# history of the run `new` made after the run with the history `old`
joinhist(::Nothing, new) = new
joinhist(old, new) = combinehist((nothing, old), (nothing, new))

# One period of n iterations. The phase is unwrapped before the iterations, so not after the last period.
function period(it::Soloviev26Iterable, s::Union{Nothing,Soloviev26State}, n)
    alg = it.alg.iterations
    x0 = isnothing(s) ? it.start : unwrappedfield(it, s.x)
    x, h = solve(it.feasibility, alg; x⁰=x0, ϵ=tolerance(alg), maxit=n, it.kwargs...)
    residues = nresidues(it, x)
    k, nperiods, residuehist, hist = isnothing(s) ? (0, 0, Int[], nothing) : (s.k, s.period, s.residuehist, s.history)
    return Soloviev26State(
        x, k + h.k, nperiods + 1, residues, [residuehist; residues], residues == 0 && h.k < n, joinhist(hist, h)
    )
end

Base.iterate(it::Soloviev26Iterable, s=nothing) = (new = period(it, s, it.alg.interval); (new, new))
Base.IteratorSize(::Type{<:Soloviev26Iterable}) = Base.IsInfinite()
Base.eltype(::Type{<:Soloviev26Iterable}) = Soloviev26State

"""
    init(pr::PRproblem, alg::Soloviev26; start, callback, progress, keephistory, gtfun, verbose)

Prepare the solution of `pr` with the method [`Soloviev26`](@ref): check that the aperture is connected and factorise the
matrix of the phase unwrapping. The keyword arguments are those of `solve`.

- `step!(it)` makes one period: replaces the phase by the unwrapped one (not before the first period) and makes
  `alg.interval` iterations. `it.state` is the last state: the field `x`, the number of iterations `k` and of periods
  `period`, the number of phase residues `residues` and the history;
- `solve!(it)` continues to `alg.maxit` iterations, makes the polishing and returns the solution. Only `solve!` calls
  `callback` and shows the progress.
"""
init(pr::PRproblem{<:Real,2}, alg::Soloviev26; callback=nothing, progress::Bool=showprogress(), kwargs...) =
    Soloviev26Iterator(Soloviev26Iterable(pr, alg; kwargs...), callback, progress, nothing)

# default of `progress`: a person at the terminal, not a script and not an output to a file
showprogress() = isinteractive() && stderr isa Base.TTY

# The bar appears after `dt` seconds; a shorter solution prints nothing.
progressbar(alg::Soloviev26, enabled; dt=1.0, output=stderr) =
    Progress(alg.maxit; desc="Soloviev26: ", dt, output, enabled)

showstate!(bar, s::Soloviev26State; stage="DRAP with unwrapping") = update!(
    bar,
    min(s.k, bar.n - 1);    # the last step is `finish!`, after the polishing
    showvalues=[
        ("stage", stage),
        ("iterations", s.k),
        ("residues", s.residues),
        ("relative change", round(lasterr((s.x, s.history)); sigdigits=3)),
    ],
)

init(pr::AbstractPRproblem, ::Soloviev26; kwargs...) =
    throw(ArgumentError("Soloviev26 solves only a two-dimensional PRproblem, not $(typeof(pr))"))

function step!(it::Soloviev26Iterator)
    it.state = period(it.iterable, it.state, it.iterable.alg.interval)
    return it
end

function solve!(it::Soloviev26Iterator; bar=progressbar(it.iterable.alg, it.progress))
    iterable, alg = it.iterable, it.iterable.alg
    stop = false
    while isnothing(it.state) || (it.state.k < alg.maxit && !it.state.converged && !stop)
        k = isnothing(it.state) ? 0 : it.state.k
        it.state = period(iterable, it.state, min(alg.interval, alg.maxit - k))
        showstate!(bar, it.state)
        stop = !isnothing(it.callback) && it.callback(it.state) === true
    end
    s = it.state
    x, hist, residues = copy(s.x), s.history, s.residues
    if !isnothing(alg.polishing)
        showstate!(bar, s; stage="polishing")
        x, h = solve(
            iterable.feasibility,
            alg.polishing;
            x⁰=s.x,
            ϵ=tolerance(alg.polishing),
            maxit=maxit(alg.polishing),
            iterable.kwargs...,
        )
        hist, residues = joinhist(hist, h), nresidues(iterable, x)
    end
    finish!(bar)
    return x, (; hist..., residues, residuehist=copy(s.residuehist))
end

solve(pr::AbstractPRproblem, alg::Soloviev26; kwargs...) = solve!(init(pr, alg; kwargs...))
