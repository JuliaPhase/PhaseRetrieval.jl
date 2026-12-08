```@meta
CurrentModule = PhaseRetrieval
DocTestSetup = quote
    using PhaseRetrieval
end
```

# Camera noise

The camera `cam::CameraChip` converts an intensity array to an image:

```julia
cam(intensity; exposure=AutoExposure(), quantize=true, noise=NoNoise(), rng=Random.default_rng())
```

The exposure defines the intensity ``m`` imaged as the full scale 1 (`AutoExposure(s)`:
``m = \max(\text{intensity})/s``; `FixedExposure(s)`: ``m = s``). The camera adds the noise,
maps ``[0, m]`` to ``[0, 1]`` with clipping and, if `quantize`, converts the result to the
storage type of the camera (for a ``b``-bit camera, multiples of ``1/(2^b-1)``, e.g. `N4f12`
for 12 bit). The same keywords are accepted by `psf(conf; ...)`, [`diversed_psfs`](@ref),
[`vectorial_psf`](@ref) and [`vectorial_diversed_psfs`](@ref).

The noise model is a subtype of [`AbstractCameraNoise`](@ref). The random numbers are taken
from `rng`, pixel by pixel in the order of reading.

## Dynamic and fixed noise

The camera returns a mapped view of the intensity. A noise model (or a tuple) is *dynamic*:
the view draws new random numbers at every read of a pixel, so every `collect` of the same
image is a new camera frame with the same exposure. This simulates a series of frames; the
mean of ``M`` frames has the noise variance ``\sigma^2/M``:

```julia
img = cam(intensity; noise=PoissonCameraNoise(; photons=1000))
frames = [collect(img) for _ in 1:M]   # M independent frames
mean_frame = sum(float.(f) for f in frames) / M
```

[`FixedNoise`](@ref)`(model)` draws one realisation on the call and stores the noisy
intensity in an `Array`; all reads of the image agree:

```julia
img = cam(intensity; noise=FixedNoise(PoissonCameraNoise(; photons=1000)), rng=Xoshiro(1))
collect(img) == collect(img)           # true
```

The first read of a dynamic image and the fixed image are equal for the same state of `rng`.
The tuple `noise = (level, offset)` keeps its old behaviour: dynamic, and for the same state of
the global generator the first and the following reads are the same as in PhaseRetrieval 0.2.0.

Reproducible sequence of frames with dynamic noise: pass an explicit generator,
`rng = Xoshiro(seed)`. The view keeps this generator and advances it at every read, so the
``k``-th `collect` of the image gives the same frame for the same seed. Any other read of the
view (`maximum(img)`, `img[i, j]`, display in a notebook) also takes numbers from `rng` and
shifts the sequence; `collect` the frames first and work with the arrays. The generator object
is not thread-safe: do not read one dynamic image from several threads; give each thread its
own image with its own `rng`. With the default `rng = Random.default_rng()` (task-local) the
sequence is reproducible after `Random.seed!(seed)` in the same task.

## Models

Notation: ``x`` is the intensity of a pixel, ``\xi \sim N(0, 1)``, ``b`` the bit depth of the
camera.

**[`NoNoise`](@ref)** (default; the tuple `(0, 0)`): the image is ``\min(\max(x/m, 0), 1)``,
quantised.

**[`GaussianReadNoise`](@ref)`(level, offset)`** (the tuple `(level, offset)`): noise of fixed
standard deviation and a fixed offset in units of ``\mathrm{LSB} = m/2^b``, independent of
the signal:

```math
y = \max\bigl(x + \mathrm{LSB}\,(\text{level}\cdot\xi + \text{offset}),\ 0\bigr).
```

A tuple `noise = (level, offset)` is converted to this model and gives the same values as in
PhaseRetrieval 0.2.0 for the same state of the global random number generator.

**[`PoissonCameraNoise`](@ref)`(; photons, background, readnoise, offset, gain)`**: photon
(shot) noise, read noise, offset and analog-to-digital conversion, in counts (ADU):

```math
\lambda = N_\text{ph}\,\frac{\max(x, 0)}{m} + \lambda_b, \qquad
e \sim \mathrm{Poisson}(\lambda), \qquad
c = g\,e + c_0 + \sigma_r\,\xi,
```

```math
\text{image} = \frac{\operatorname{clamp}(c,\ 0,\ 2^b - 1)}{2^b - 1},
\quad\text{rounded to integer } c \text{ if quantised.}
```

Here ``N_\text{ph}`` = `photons` is the expected number of photoelectrons at the intensity
``m`` (quantum efficiency included), ``\lambda_b`` = `background` the expected
photoelectrons added to every pixel, ``\sigma_r`` = `readnoise` and ``c_0`` = `offset` in
counts, ``g`` = `gain` in counts per photoelectron. The default `gain = nothing` sets
``g = (2^b - 1 - c_0)/N_\text{ph}``, so that the mean image of the intensity ``m`` is the full
scale, as without noise. Between the clipping limits the counts have

```math
\langle c\rangle = g\lambda + c_0, \qquad
\operatorname{Var} c = g^2\lambda + \sigma_r^2 \;(+\,1/12 \text{ from rounding}).
```

The variance grows with the signal, unlike the Gaussian model. To get photoelectrons from a
quantised image `img` of a 12-bit camera: `(reinterpret.(img) .- offset) ./ gain`.

The model needs a camera with a positive `bitdepth`; the "abstract" camera with
`bitdepth = -1` has no full scale in counts.

## Poisson sampler

The photoelectrons are sampled by an own implementation (no dependency on Distributions.jl or
PoissonRandom.jl): inversion for ``\lambda < 10`` and the transformed rejection method with
squeeze (PTRS, Hörmann 1993, as in NumPy) for ``\lambda \ge 10``. The tests compare its
moments and a ``\chi^2`` statistic with the Poisson distribution for
``\lambda = 0.3 \ldots 10^5``.

```@docs
PhaseRetrieval.poisson_rand
```

## Example

```julia
using PhaseRetrieval, Random
cam = camerasdict["UI3860"]                    # 12 bit, N4f12
ap, _ = PhaseRetrieval.aperture(-1:0.025:1, -1:0.025:1, 0.9)
imf = PhaseRetrieval.toimageplane(ap)

noise = PoissonCameraNoise(; photons=1000, readnoise=2, offset=100, gain=1)
img = collect(cam(imf; exposure=AutoExposure(1), noise=noise, rng=Xoshiro(1)))
counts = Int.(reinterpret.(img))               # 0…4095; ≈ 1100 at the peak
photoelectrons = (counts .- 100) ./ 1
```

See also the section "Noise" of the [Forward model](tutorials/Hardware.md) tutorial.
