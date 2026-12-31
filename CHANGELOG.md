# Changelog

All notable changes to PhaseRetrieval.jl are documented here.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Documentation
- `binning(arr, Q)`: the docstring said the cells are replaced by the sum of their elements;
  they are replaced by the mean (sum / Q²), as before. Now documented: the result is `Float64`
  also for fixed-point input, the rows and columns beyond the last whole cell are dropped, and
  for odd sizes the centre `n ÷ 2 + 1` of the binned grid is not the binned old centre. Tests
  for `binning` (arrays, `N0f8`, `CameraChip`).

### Added
- `Soloviev26`: phase retrieval with intermediate phase unwrapping (O. Soloviev, Proc. SPIE 13861, paper 13861-45, 2026,
  doi:10.1117/12.3079354). DRAP is interrupted after every `interval` (100) iterations, the phase in the aperture is replaced
  by its least-squares unwrapped version (`PhaseUtils.ls_unwrapper`, the matrix is factorised once per aperture), and the
  solution is finished with AP. `solve(pr, Soloviev26(); start)` for a `PRproblem`, or by periods with `init`, `step!`,
  `solve!`. `callback` is called after every period and can stop the solution; `progress` shows a progress bar, by
  default only in interactive work. New dependencies: PhaseUtils, ProgressMeter. Requires AlternatingProjections with CommonSolve and the keyword `verbose`.
- `spectral_initialization(pr; threshold=0.8)`: initial field from the brightest part of the focal amplitude.
- `init`, `solve!`, `step!`, `solution`, `history`, `itersteps`, `DRparam` are exported.
- Camera noise models (`src/cameranoise.jl`): `AbstractCameraNoise`, `NoNoise`,
  `GaussianReadNoise(level, offset)` (the model of the old tuple `noise = (level, offset)`) and
  `PoissonCameraNoise(; photons, background, readnoise, offset, gain)` — photon (Poisson)
  noise, read noise and offset in counts, gain, clipping to the bit depth of the camera;
  counts have mean `gain·λ + offset` and variance `gain²·λ + readnoise²`. Passed as `noise` to
  `(cam::CameraChip)(intensity; ...)` and through it to `psf(conf)`, `diversed_psfs`,
  `vectorial_psf`, `vectorial_diversed_psfs` (the TODO "add noise" of the vectorial model is
  done). New keyword `rng::AbstractRNG = Random.default_rng()` of the camera.
- Two noise modes: a model (or the tuple) is dynamic — the camera returns a lazy view that
  draws new random numbers at every read, so each `collect` is a new frame (series of frames,
  averaging); `FixedNoise(model)` draws one realisation on the call (stored `Array`, all reads
  equal). With `rng = Xoshiro(seed)` the sequence of dynamic frames is reproducible.
- `PhaseRetrieval.poisson_rand(rng, λ)` — own Poisson sampler (inversion for λ < 10, PTRS of
  Hörmann 1993 for λ ≥ 10), no new non-standard dependency; `Random` (stdlib) added to deps.
- Docs page "Camera noise" (`docs/src/noise.md`) with the formulas; section "Noise" in
  `tutorials/Hardware.jl`; tests `test/cameranoise.jl`.
- `strehl_exposure(conf; vectorial)` — exposure that images the peak of the aberration-free
  PSF of `conf` (same aperture and apodisation, scalar or vectorial channels) as 1, so that the
  images are in units of the Strehl ratio, as the "relative intensity" of Zemax. Unlike
  `FixedExposure(conf)` (the scalar peak |Σ ap|²) it does not clip vectorial PSFs, whose peak
  exceeds |Σ ap|² (obliquity factor cos^(−1/2) ≥ 1, two input polarisations for the random one).
- `CHANGELOG.md` — started tracking changes following Keep a Changelog format

### Changed
- `noise = (level, offset)` of the camera is converted to `GaussianReadNoise(level, offset)`
  and `(0, 0)` to `NoNoise()`; the values are the same as before for the same state of the
  global random number generator, for the first and the following reads (bitwise, tested
  against 0.2.0 with two consecutive reads); the noise stays dynamic, as before.

### Fixed
- `storagetypefun(::Val{14}, ::Val{16})` returned the undefined `N2f114`, so 14-bit cameras
  (`bitdepth=14, channelbitdepth=16`) failed; now `N2f14` (step 1/(2^14 − 1)), as in the
  table `storagetype`. Test added.

