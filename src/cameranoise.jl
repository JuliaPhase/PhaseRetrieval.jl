# Noise models of the camera, used by `(cam::CameraChip)(intensity; noise, rng)` in `PSF.jl`.

using MappedArrays: mappedarray

export AbstractCameraNoise, NoNoise, GaussianReadNoise, PoissonCameraNoise, FixedNoise

"""
    AbstractCameraNoise

Supertype of the noise models of a camera, passed as `noise` to
`(cam::CameraChip)(intensity; exposure, quantize, noise, rng)` and to the functions that call
the camera (`psf(conf; ...)`, `diversed_psfs`, `vectorial_psf`, `vectorial_diversed_psfs`).

Subtypes: [`NoNoise`](@ref), [`GaussianReadNoise`](@ref), [`PoissonCameraNoise`](@ref) and
the wrapper [`FixedNoise`](@ref). A tuple `(level, offset)` is accepted in place of a noise
model and means `GaussianReadNoise(level, offset)`; `(0, 0)` means `NoNoise()`.

Two modes: a model itself is *dynamic* (every read of the returned image draws new random
numbers, so repeated `collect`s are independent camera frames); `FixedNoise(model)` is one
fixed realisation. See [`FixedNoise`](@ref).

A new model `N <: AbstractCameraNoise` implements
`PhaseRetrieval.pixelnoise(n::N, maxint, bitdepth, rng)`, which returns the function
`x -> y` from the intensity of a pixel to its noisy intensity (in the same units); the camera
then maps `[0, maxint]` to `[0, 1]`, clips and quantises.
"""
abstract type AbstractCameraNoise end

"""
    NoNoise() <: AbstractCameraNoise

No noise: the camera only scales (exposure), clips and quantises the intensity. Default of
the camera; the same as the tuple `noise = (0, 0)`. Does not use the random number generator.
"""
struct NoNoise <: AbstractCameraNoise end

"""
    GaussianReadNoise(level, offset) <: AbstractCameraNoise

Noise of a fixed standard deviation `level` plus a fixed `offset`, both in units of the least
significant bit ``\\mathrm{LSB} = m / 2^{b}`` (``m`` is the intensity imaged as the full
scale by the exposure, ``b`` the bit depth of the camera). Independent of the signal. Per pixel
of intensity ``x``

```math
y = \\max\\bigl(x + \\mathrm{LSB}\\,(\\text{level}\\cdot\\xi + \\text{offset}),\\ 0\\bigr),
\\qquad \\xi \\sim N(0, 1).
```

This is the model of the tuple `noise = (level, offset)` of earlier versions; the camera
converts such a tuple to `GaussianReadNoise(level, offset)` and gives the same values for the
same state of the random number generator (dynamic noise: new values at every read).
"""
struct GaussianReadNoise <: AbstractCameraNoise
    level::Float64
    offset::Float64
end

"""
    PoissonCameraNoise(; photons, background=0, readnoise=0, offset=0, gain=nothing) <: AbstractCameraNoise

Camera with photon (shot) noise, read noise, offset (bias), gain and analog-to-digital
conversion. Per pixel of intensity ``x``, with ``m`` the intensity imaged as the full scale by
the exposure and ``b`` the bit depth of the camera:

1. expected number of photoelectrons ``\\lambda = N_\\text{ph}\\, \\max(x, 0)/m + \\lambda_b``;
2. photoelectrons ``e \\sim \\mathrm{Poisson}(\\lambda)``;
3. counts (ADU) ``c = g\\,e + c_0 + \\sigma_r\\,\\xi``, ``\\xi \\sim N(0, 1)``;
4. clipping to ``[0, 2^b - 1]`` and, if `quantize`, rounding to integer counts (done by
   the camera: the output is ``c/(2^b - 1)`` in its storage type).

For ``0 < c < 2^b - 1`` the counts have the mean ``g\\lambda + c_0`` and the variance
``g^2\\lambda + \\sigma_r^2`` (plus ``1/12`` from rounding).

# Keywords
- `photons` (``N_\\text{ph}``): expected photoelectrons at the intensity ``m``, quantum
  efficiency included. With `AutoExposure(1)` this is the brightest pixel of the frame; with
  `FixedExposure(s)` the intensity `s`.
- `background` (``\\lambda_b``): expected photoelectrons per pixel added to every pixel
  (stray light, dark current).
- `readnoise` (``\\sigma_r``): standard deviation of the read noise, in counts.
- `offset` (``c_0``): bias in counts; keeps the read noise of dark pixels above the clipping
  at 0. Subtract it, `(c - offset) / gain`, to get photoelectrons.
- `gain` (``g``): counts per photoelectron. `nothing` (default) sets
  ``g = (2^b - 1 - c_0)/N_\\text{ph}``, so that the mean image of the intensity ``m`` is the
  full scale, as without noise.

Requires a camera with a positive `bitdepth`. The photoelectrons are sampled by
[`PhaseRetrieval.poisson_rand`](@ref). The noise is dynamic (new at every read of the image);
`FixedNoise(PoissonCameraNoise(...))` gives one fixed realisation.

# Example
```julia
cam = camerasdict["UI3860"]          # 12 bit
img = cam(intensity; exposure=AutoExposure(1),
          noise=PoissonCameraNoise(; photons=1000, readnoise=2, offset=100, gain=1),
          rng=Xoshiro(1))
counts = reinterpret.(collect(img))  # integer counts, 0…4095
```
"""
struct PoissonCameraNoise <: AbstractCameraNoise
    photons::Float64
    background::Float64
    readnoise::Float64
    offset::Float64
    gain::Union{Nothing,Float64}
    function PoissonCameraNoise(photons, background, readnoise, offset, gain)
        photons > 0 || throw(ArgumentError("`photons` must be positive, got $photons"))
        background >= 0 ||
            throw(ArgumentError("`background` must be non-negative, got $background"))
        readnoise >= 0 ||
            throw(ArgumentError("`readnoise` must be non-negative, got $readnoise"))
        isnothing(gain) || gain > 0 ||
            throw(ArgumentError("`gain` must be positive or `nothing`, got $gain"))
        return new(photons, background, readnoise, offset, gain)
    end
end

PoissonCameraNoise(; photons, background=0.0, readnoise=0.0, offset=0.0, gain=nothing) =
    PoissonCameraNoise(photons, background, readnoise, offset, gain)

"""
    cameranoise(noise) -> AbstractCameraNoise

Noise model for the keyword `noise` of the camera: a model is returned as is, a tuple
`(level, offset)` is converted to `GaussianReadNoise(level, offset)`, and `(0, 0)` to
`NoNoise()`.
"""
cameranoise(n::AbstractCameraNoise) = n
cameranoise(t::Tuple{Real,Real}) = t == (0, 0) ? NoNoise() : GaussianReadNoise(t...)
cameranoise(x) = throw(
    ArgumentError(
        "`noise` must be an `AbstractCameraNoise` or a tuple `(level, offset)`, got $(repr(x))",
    ),
)

"""
    FixedNoise(model) <: AbstractCameraNoise

Fixed realisation of the noise `model` (an `AbstractCameraNoise` or a tuple
`(level, offset)`): the camera draws the noise once, on the call, and stores the noisy
intensity in an `Array`; every read of the returned image gives the same values. With a fixed
generator (`rng = Xoshiro(seed)`) the image is reproducible.

Without the wrapper the noise is *dynamic*: the camera returns a lazy mapped array that draws
new random numbers at every read of a pixel, so each `collect` of the same image is a new
camera frame (the behaviour of the tuple `noise` since the first versions). Both modes draw the
same numbers for the first read from the same state of `rng`, so
`collect(cam(x; noise=FixedNoise(n), rng=Xoshiro(1))) == collect(cam(x; noise=n, rng=Xoshiro(1)))`.
"""
struct FixedNoise{N<:AbstractCameraNoise} <: AbstractCameraNoise
    model::N
end

FixedNoise(n::FixedNoise) = n
FixedNoise(t::Tuple) = FixedNoise(cameranoise(t))

"""
    applynoise(noise::AbstractCameraNoise, imf, maxint, bitdepth, rng)

Noisy intensity for the noise-free intensity `imf`, in the units of `imf`; `maxint` is the
intensity imaged as the full scale, `bitdepth` the bit depth of the camera. Returns `imf` itself
for `NoNoise`; a lazy mapped array that draws new random numbers from `rng` at every read of a
pixel (dynamic noise) for a noise model; a new `Array` (one realisation, pixels in the linear
order of `imf`) for `FixedNoise(model)`.
"""
applynoise(n::AbstractCameraNoise, imf, maxint, bitdepth, rng) =
    mappedarray(pixelnoise(n, maxint, bitdepth, rng), imf)

applynoise(::NoNoise, imf, maxint, bitdepth, rng) = imf

function applynoise(n::FixedNoise, imf, maxint, bitdepth, rng)
    n.model isa NoNoise && return imf
    return map(pixelnoise(n.model, maxint, bitdepth, rng), imf)
end

"""
    pixelnoise(noise::AbstractCameraNoise, maxint, bitdepth, rng) -> Function

Function `x -> y` that returns the noisy intensity `y` of a pixel of intensity `x`, drawing
random numbers from `rng` at every call. A new noise model implements this method. Checks of
the parameters are done here, on the call of the camera.
"""
function pixelnoise(n::GaussianReadNoise, maxint, bitdepth, rng)
    ## the same expression as the earlier tuple model, so the values are the same
    return x -> max(x + maxint / (2^bitdepth) * (randn(rng) * n.level + n.offset), 0)
end

function pixelnoise(n::PoissonCameraNoise, maxint, bitdepth, rng)
    bitdepth > 0 || throw(
        ArgumentError("PoissonCameraNoise needs a camera with positive bit depth, got $bitdepth"),
    )
    maxint > 0 || throw(ArgumentError("the full-scale intensity must be positive, got $maxint"))
    fullscale = 2.0^bitdepth - 1
    gain = isnothing(n.gain) ? (fullscale - n.offset) / n.photons : n.gain
    gain > 0 || throw(ArgumentError("`offset` $(n.offset) leaves no range for the signal"))
    s = n.photons / maxint
    lsb = maxint / fullscale  # intensity of one count
    background, offset, readnoise = n.background, n.offset, n.readnoise
    return function (x)
        λ = max(s * x, 0.0) + background
        c = gain * poisson_rand(rng, λ) + offset + readnoise * randn(rng)
        return c * lsb
    end
end

# --- Poisson sampler ---------------------------------------------------------------------

"""
    poisson_rand(rng::AbstractRNG, λ::Real) -> Int

A sample of the Poisson distribution with mean `λ ≥ 0`.

For `λ < 10`: inversion by sequential search (the probabilities are accumulated from
`exp(-λ)`). For `λ ≥ 10`: the transformed rejection method with squeeze (PTRS) of
W. Hörmann, "The transformed rejection method for generating Poisson random variables",
Insurance: Mathematics and Economics 12, 39–45 (1993); the same algorithm as in NumPy.
"""
function poisson_rand(rng::AbstractRNG, λ::Real)
    λ >= 0 || throw(DomainError(λ, "the Poisson mean must be non-negative"))
    λ == 0 && return 0
    λ < 10 && return _poisson_inversion(rng, Float64(λ))
    return _poisson_ptrs(rng, Float64(λ))
end

function _poisson_inversion(rng, λ)
    u = rand(rng)
    p = exp(-λ)
    s = p
    k = 0
    while u > s && k < 1000  ## the cap only guards against rounding of s below u ≈ 1
        k += 1
        p *= λ / k
        s += p
    end
    return k
end

## log(k!) for integer k ≥ 0: table for k < 10, Stirling series with three terms otherwise
## (absolute error < 1e-12 for k ≥ 10)
const _LOGFACT = [log(factorial(k)) for k in 0:9]
function _logfactorial(k::Integer)
    k < 10 && return _LOGFACT[k + 1]
    x = Float64(k)
    return (x + 0.5) * log(x) - x + 0.5 * log(2π) + 1 / (12x) - 1 / (360x^3) + 1 / (1260x^5)
end

function _poisson_ptrs(rng, λ)
    slam = sqrt(λ)
    loglam = log(λ)
    b = 0.931 + 2.53 * slam
    a = -0.059 + 0.02483 * b
    invalpha = 1.1239 + 1.1328 / (b - 3.4)
    vr = 0.9277 - 3.6224 / (b - 2)
    while true
        U = rand(rng) - 0.5
        V = rand(rng)
        us = 0.5 - abs(U)
        k = floor(Int, (2a / us + b) * U + λ + 0.43)
        (us >= 0.07 && V <= vr) && return k
        (k < 0 || (us < 0.013 && V > us)) && continue
        if log(V) + log(invalpha) - log(a / (us * us) + b) <= -λ + k * loglam - _logfactorial(k)
            return k
        end
    end
end
