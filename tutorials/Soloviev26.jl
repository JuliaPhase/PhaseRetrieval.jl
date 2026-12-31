# ```@meta
# CurrentModule = PhaseRetrieval
# DocTestSetup = quote
#     using PhaseRetrieval
# end
# ```

# # Intermediate phase unwrapping

# Projection algorithms can stagnate at a field whose phase contains *residues*, the points around which the phase changes
# by ±2π. The phase of an optical aberration has no residues. The method [`Soloviev26`](@ref) uses this: it interrupts
# the DRAP algorithm after every `interval` iterations and replaces the phase in the aperture by its least-squares
# unwrapped version. The method is described in
#
# > O. Soloviev, "Acceleration of phase retrieval algorithms through intermediate phase unwrapping," in *Quantitative
# > Phase Imaging XII*, Proc. SPIE 13861, paper 13861-45 (2026). [doi:10.1117/12.3079354](https://doi.org/10.1117/12.3079354)
#
# This page repeats the simulations of the paper for a smaller image.

# ```@contents
# Pages = ["Soloviev26.md"]
# Depth = 2
# ```

# ## Simulated image

# As in the paper, a beam of 10 mm diameter is focused by a lens with the focal length of 300 mm on a camera with the
# pixel of 5.3 μm. Here the image has only 256 × 256 pixels, so that the calculations are shorter.

using PhaseRetrieval, PhaseBases
using PhaseUtils: phwrap, crop, getresmapsparce
using PhasePlots, CairoMakie
using FFTW: fftshift, ifftshift
using Random, Statistics
CairoMakie.activate!(; type="png") #hide
include(joinpath(pkgdir(PhaseRetrieval), "docs", "cache.jl")) #hide

lens = PhaseRetrieval.diaphragm(ImagingLens(300mm, 25mm), 10mm)
camera(n) = CameraChip(; pixelsize=5.3um, imagesize=(n, n), bitdepth=8, channelbitdepth=8)
config(n) = SimConfig("$n × $n pixels", ImagingSensor(; lens, cam=camera(n)), 633nm)

conf = config(256)

# The aberration is a sum of four Zernike polynomials with the amplitudes of 2, 1, 0.4 and 0.3 wavelengths:

aberration(conf) = ModalPhase([4, 6, 15, 16], [2, 1, 0.4, 0.3] * 2π, ZernikeBW(conf, 10))
phase = aberration(conf)
phase(conf)                       # adds the aberration to the configuration
p = psf(conf; quantize=false)     # no noise, no quantization

phasebar!(position, hm) = Colorbar(position, hm; label="phase, rad", ticks=([-π, 0, π], ["−π", "0", "π"]))

fig = Figure(; size=(880, 380))
ax, hm = showphasetight(collect(phase) .* conf.mask, fig[1, 1])[2:3]
ax.title = "Phase in the aperture (wrapped)"
hidedecorations!(ax)
phasebar!(fig[1, 2], hm)
axis = Axis(fig[1, 3]; title="PSF, logarithmic scale", aspect=DataAspect())
showarray!(axis, logrescale(float(collect(p))))
hidedecorations!(axis)
fig

# The phase retrieval problem is made of the two amplitudes:

a = sqrt.(Float64.(conf.ap))
pr = PRproblem(a, sqrt.(collect(Float64, p)));

# One PSF does not determine the sign of the even part of the phase: for a symmetric aperture the phase φ(r) and its
# *twin* −φ(−r) give the same image. We calculate therefore the error with respect to the nearer of the two, without the
# piston:

wrappedphase(x) = ifftshift(angle.(x))   # the solution has the origin at the first element
twin(φ) = -circshift(reverse(φ), 1 .- mod.(size(φ), 2))

function phase_error(x, φ, a)
    ψ = wrappedphase(x)
    rms(d) = sqrt(mean(abs2, phwrap.(d .- angle(sum(cis, d)))))
    return minimum(rms((ψ .- φ₀)[a .> 0]) for φ₀ in (φ, twin(φ)))
end

φ = collect(phase)
gtfun(x) = phase_error(x, φ, a)

# ## DRAP without unwrapping

# We start from the zero phase and iterate DRAP until the relative change of the field in one iteration is below 10⁻⁸.
# Then the Gerchberg–Saxton algorithm (AP) brings the field to the nearest local solution.

snapshots = [100, 200, 400, 800, 1200, 1600]
iterations = DRAPparam(; β=0.9, maxϵ=1e-8, maxit=6000, keephistory=true, snapshots)
polishing = APparam(; maxϵ=1e-6, maxit=1000, keephistory=true)
sol_drap = solve(pr, (iterations, polishing); gtfun)
gtfun(solution(sol_drap))   # error of the phase, rad

# DRAP finds the solution, but it needs many iterations. The phase of the intermediate fields contains residues, the
# points where the 2π fringes begin or end. We show the phase in the aperture and count its residues:

mask = [v > 0 ? 1.0 : NaN for v in a]
nresidues(x) = length(getresmapsparce(wrappedphase(x) .* mask)[3])

function showphases(fields, titles; ncols=length(fields))
    nrows = cld(length(fields), ncols)
    fig = Figure(; size=(210 * ncols + 70, 240 * nrows))
    for (i, (x, title)) in enumerate(zip(fields, titles))
        ax, hm = showphasetight(wrappedphase(x) .* mask, fig[fldmod1(i, ncols)...])[2:3]
        ax.title = title
        hidedecorations!(ax)
        i == 1 && phasebar!(fig[1:nrows, ncols + 1], hm)
    end
    return fig
end

showphases(
    history(sol_drap).xhist,
    ["iteration $k\n$(nresidues(x)) residues" for (k, x) in zip(snapshots, history(sol_drap).xhist)],
)

# ## With intermediate unwrapping

# Now the phase is unwrapped after every 100 iterations, which is the default `interval` of `Soloviev26`. The start and the
# tolerance are the same. To see the periods, we use `init` and `step!`; one `step!` is one period.

alg = Soloviev26(; iterations=DRAPparam(; β=0.9, maxϵ=1e-8))
it = init(pr, alg; keephistory=true, gtfun)
states = [step!(it).state for _ in 1:6]
it.state.residuehist   # number of the residues after every period

#

showphases([s.x for s in states], ["iteration $(s.k)\n$(s.residues) residues" for s in states])

# The residues disappear after a few unwrappings, and the iterations converge to the solution. The last period is shorter,
# because the tolerance is reached. `solve!` finishes the solution with AP:

sol = solve!(it)
gtfun(solution(sol))   # error of the phase, rad

# The same is done by one call, `solve(pr, alg)`. The orientation of the fringes can differ from the figure of the
# aberration, because the iterations may find the twin.

# ## Comparison of the convergence

# The upper plot shows the distance between the field and its projection on the set of the fields with the given image,
# divided by the norm of the field. The lower plot shows the error of the phase.

fig = Figure(; size=(800, 560))
top = Axis(fig[1, 1]; ylabel="relative distance", yscale=log10)
bottom = Axis(fig[2, 1]; xlabel="iteration", ylabel="phase error, rad", yscale=log10)
for (s, label) in ((sol_drap, "DRAP"), (sol, "DRAP with unwrapping every 100 iterations"))
    lines!(top, disthist(s); label)
    lines!(bottom, distgthist(s); label)
end
linkxaxes!(top, bottom)
hidexdecorations!(top; grid=false)
Legend(fig[0, 1], top; orientation=:horizontal, framevisible=false)
fig

# Both runs find the solution. Without unwrapping the iterations stagnate much longer before they begin to converge. The
# number of the iterations until the error of the phase becomes smaller than 0.1 rad is

[findfirst(<(0.1), distgthist(s)) for s in (sol_drap, sol)]   # without and with unwrapping

# This is one start. In a simulation with 20 starts, the zero phase with small random changes, 2000 iterations were
# successful in 13 runs without unwrapping and in 15 runs with it. This difference is not significant. The median number of
# the iterations before the convergence in the successful runs was 1200 without unwrapping and 500 with it. So, for an image
# without noise the unwrapping saves iterations. One unwrapping costs less than one iteration of DRAP.

# ## Noisy image

# A measured image is noisy, quantized and shows only the central part of the PSF. We simulate it with a camera of
# 512 × 512 pixels and Gaussian noise of 2 counts, and take the central 256 × 256 pixels. In general there is now no field
# that satisfies both constraints.

large = config(512)
aberration(large)(large)
image = crop(collect(psf(large; noise=(2, 0), rng=Xoshiro(1))), 256)
noisy = PRproblem(a, sqrt.(Float64.(image)));

# The result depends on the start, and not every start is successful. We take six starts, the field from
# [`spectral_initialization`](@ref) with small random changes of the phase, and solve the problem with and without
# unwrapping. Both methods make 2000 iterations of DRAP, which are followed by AP.

rng = Xoshiro(2)
x₀ = spectral_initialization(noisy)
starts = [x₀ .* cis.(0.1 .* randn(rng, size(x₀))) for _ in 1:6]
unwrapped, without = cached("Soloviev26_noisy", "Soloviev26.jl") do #hide
unwrapped = [solution(solve(noisy, Soloviev26(); start)) for start in starts]
without = [solution(solve(noisy, (DRAPparam(; x⁰=start, β=0.9, maxit=2000), polishing))) for start in starts]
(unwrapped, without) #hide
end #hide

fields = [unwrapped; without]
showphases(fields, ["$(nresidues(x)) residues\nerror $(round(gtfun(x); digits=2)) rad" for x in fields]; ncols=6)

# The upper row is with unwrapping, the lower row is without it. A successful run gives the phase of the aberration or of
# its twin, with an error of about 0.4 rad. The failed runs have an error larger than 1 rad.
#
# In practice the true phase is not known, but the number of the residues shows which run has failed: it is several times
# larger than in a successful run. We take the solution with the smallest number of the residues:

best = argmin(nresidues, unwrapped)
(residues=nresidues(best), error=round(gtfun(best); digits=2))

# The result of a run changes even with the rounding errors, so the numbers on this page can be different on another
# computer. In a simulation with 40 noisy images, 26 runs were successful with unwrapping and 4 without it. For a noisy
# image it is therefore useful to try several starts and to compare the numbers of the residues.
