# Tests of the camera noise models (src/cameranoise.jl) and of the camera with `noise`, `rng`.
using PhaseRetrieval
using PhaseRetrieval: poisson_rand, cameranoise, getstoragetype, get_max_intensity, mappedarray
using ImageCore
using Random
using Statistics
using Test

## The camera with the tuple `noise` as it was before the noise types (version 0.2.0): a lazy
## mapped array, `randn()` from the global generator at every access.
function camera_v020(cam, imf; exposure=AutoExposure(), quantize=true, noise=(0, 0))
    maxint = get_max_intensity(maximum(imf), exposure)
    if noise != (0, 0)
        imf = mappedarray(
            x -> max(x + maxint / (2^cam.bitdepth) * (randn() * noise[1] + noise[2]), 0), imf
        )
    end
    storagetype = quantize ? getstoragetype(cam) : Float64
    return mappedarray(scaleminmax(storagetype, 0, maxint), imf)
end

testimage() = [exp(-((i - 4.5)^2 + (j - 4)^2) / 6) for i in 1:8, j in 1:7]

## χ² quantile by the Wilson–Hilferty approximation (z = 3.09: probability 0.999)
chi2quantile(df; z=3.09) = df * (1 - 2 / (9df) + z * sqrt(2 / (9df)))^3

@testset "camera noise: tuple compatibility" begin
    img = testimage()
    cam12 = camerasdict["UI3860"]  # 12/16 bit, N4f12
    cam8 = camerasdict["UI1240"]   # 8/8 bit, N0f8

    ## Reference computed with PhaseRetrieval 0.2.0 (main a5668d9, before the noise types),
    ## Julia 1.12.6: Random.seed!(2026); a = cam12(testimage(); noise=(2, 3));
    ## reinterpret.(collect(a)), then reinterpret.(collect(a)) again (the tuple noise is drawn
    ## anew at every read)
    ref1 = [
        126 286 473 553 476 288 127
        338 779 1277 1511 1281 783 338
        659 1511 2484 2938 2489 1506 658
        915 2107 3467 4095 3468 2107 917
        917 2102 3472 4095 3471 2106 918
        656 1509 2489 2939 2489 1512 656
        336 771 1280 1510 1283 774 339
        124 288 469 556 475 286 128
    ]
    ref2 = [
        125 286 472 558 471 286 126
        340 778 1279 1508 1280 772 338
        661 1512 2488 2941 2486 1509 660
        917 2106 3470 4095 3468 2104 917
        921 2106 3470 4095 3470 2106 919
        658 1504 2485 2934 2487 1507 658
        340 778 1276 1508 1277 779 337
        130 289 468 558 472 285 127
    ]
    Random.seed!(2026)
    a = cam12(img; noise=(2, 3))
    out1 = collect(a)
    out2 = collect(a)
    @test eltype(out1) == N4f12
    @test Int.(reinterpret.(out1)) == ref1
    @test Int.(reinterpret.(out2)) == ref2

    ## the same as the 0.2.0 code for the same state of the global generator, two reads
    for (cam, kw) in (
        (cam12, (; noise=(2, 3))),
        (cam12, (; noise=(2, 3), quantize=false)),
        (cam8, (; noise=(1.5, 0.5), exposure=FixedExposure(0.8))),
        (cam8, (; noise=(0, 0))),
        (cam8, (;)),
    )
        Random.seed!(7)
        a = cam(img; kw...)
        new = (collect(a), collect(a))
        Random.seed!(7)
        b = camera_v020(cam, img; kw...)
        old = (collect(b), collect(b))
        @test new == old
        @test typeof(new) == typeof(old)
    end

    ## tuple → model
    @test cameranoise((0, 0)) === NoNoise()
    @test cameranoise((0.0, 0.0)) === NoNoise()
    @test cameranoise((2, 3)) === GaussianReadNoise(2.0, 3.0)
    @test cameranoise(PoissonCameraNoise(; photons=10)) isa PoissonCameraNoise
    @test_throws ArgumentError cameranoise(0.5)
    @test_throws ArgumentError cam12(img; noise=0.5)
    @test collect(cam12(img; noise=(2, 3), rng=Xoshiro(5))) ==
        collect(cam12(img; noise=GaussianReadNoise(2, 3), rng=Xoshiro(5)))

    ## without noise the generator is not used
    rng = Xoshiro(1)
    collect(cam12(img; rng=rng))
    collect(cam12(img; noise=(0, 0), rng=rng))
    @test rng == Xoshiro(1)

    ## the tuple noise is dynamic: repeated reads differ
    a = cam12(img; noise=(2, 3))
    @test collect(a) != collect(a)
end

@testset "camera noise: dynamic and fixed" begin
    pix = 5.2e-6
    cam12 = CameraChip((pix, pix), (100, 100), 12, 16)
    img = fill(0.5, 100, 100)
    npx = length(img)
    M = 16
    models = (
        GaussianReadNoise(20, 0),
        PoissonCameraNoise(; photons=1000, background=5, readnoise=3, offset=100, gain=2),
    )
    ## variance of one frame in units of the full scale (quantize=false: no rounding)
    σ2 = (20 / 2^12)^2, (4 * (500 + 5) + 9) / 4095^2

    for (n, v) in zip(models, σ2)
        ## dynamic: every read is a new frame; the mean of M frames has the variance σ²/M
        a = cam12(img; exposure=FixedExposure(1.0), quantize=false, noise=n, rng=Xoshiro(1))
        f1, f2 = collect(a), collect(a)
        @test f1 != f2
        @test isapprox(var(f1), v; rtol=0.1)
        avg = sum(collect(a) for _ in 1:M) / M
        @test isapprox(var(avg), v / M; rtol=0.1)  # relative std of the estimate ≈ 1.4 %

        ## dynamic with an explicit generator: the sequence of frames is reproducible
        b = cam12(img; exposure=FixedExposure(1.0), quantize=false, noise=n, rng=Xoshiro(1))
        @test collect(b) == f1 && collect(b) == f2

        ## fixed: one realisation, all reads equal, equal to the first dynamic read
        c = cam12(img; exposure=FixedExposure(1.0), quantize=false, noise=FixedNoise(n),
            rng=Xoshiro(1))
        g1 = collect(c)
        @test g1 == collect(c) == f1
        @test parent(c) isa Array  # the noisy intensity is stored

        ## quantised output, both modes
        q = cam12(img; noise=FixedNoise(n), rng=Xoshiro(2))
        @test collect(q) == collect(q)
        q = cam12(img; noise=n, rng=Xoshiro(2))
        @test collect(q) != collect(q)
    end

    ## FixedNoise of a tuple, of NoNoise, nested
    @test FixedNoise((2, 3)) === FixedNoise(GaussianReadNoise(2.0, 3.0))
    @test FixedNoise((0, 0)) === FixedNoise(NoNoise())
    @test FixedNoise(FixedNoise((2, 3))) === FixedNoise((2, 3))
    rng = Xoshiro(3)
    timg = testimage()
    @test collect(cam12(timg; noise=FixedNoise((0, 0)), rng=rng)) == collect(cam12(timg))
    @test rng == Xoshiro(3)
    Random.seed!(5)
    a = collect(camera_v020(cam12, timg; noise=(2, 3)))
    Random.seed!(5)
    @test collect(cam12(timg; noise=FixedNoise((2, 3)))) == a

    ## the parameters are checked on the call, also for dynamic noise
    camf = CameraChip((pix, pix), (8, 7), -1, -1)
    @test_throws ArgumentError camf(timg; noise=PoissonCameraNoise(; photons=10))
    @test_throws ArgumentError camf(timg; noise=FixedNoise(PoissonCameraNoise(; photons=10)))
end

@testset "storage types" begin
    ## 14-bit camera in a 16-bit channel: N2f14, step 1/(2^14 − 1)
    cam14 = CameraChip((5.2e-6, 5.2e-6), (8, 7), 14, 16)
    @test PhaseRetrieval.getstoragetype(cam14) == N2f14
    out = collect(cam14(testimage()))
    @test eltype(out) == N2f14
    @test eps(N2f14) == 1 / (2^14 - 1)
    @test maximum(reinterpret.(out)) == 2^14 - 1
    @test float.(out) ≈ reinterpret.(out) ./ (2^14 - 1)
    for (b, c, T) in ((8, 8, N0f8), (10, 16, N6f10), (12, 16, N4f12), (16, 16, N0f16))
        @test PhaseRetrieval.getstoragetype(CameraChip((1.0, 1.0), (2, 2), b, c)) == T
    end
end

@testset "PoissonCameraNoise" begin
    pix = 5.2e-6
    cam16 = CameraChip((pix, pix), (500, 400), 16, 16)  # N0f16
    cam12 = CameraChip((pix, pix), (500, 400), 12, 16)  # N4f12
    n = 400 * 500

    ## moments in counts: mean g·λ + c0, variance g²·λ + σr²
    noise = PoissonCameraNoise(; photons=1000, background=5, readnoise=3, offset=100, gain=2)
    img = fill(0.3, 400, 500)
    out = collect(cam16(img; exposure=FixedExposure(1.0), quantize=false, noise=noise,
        rng=Xoshiro(1)))
    c = out .* (2^16 - 1)
    λ = 0.3 * 1000 + 5
    @test abs(mean(c) - (2λ + 100)) < 5 * sqrt((4λ + 9) / n)
    @test isapprox(var(c), 4λ + 9; rtol=0.03)

    ## gain = nothing: the intensity of the full scale has the mean count 2^b − 1
    noise = PoissonCameraNoise(; photons=1000)
    img = fill(0.5, 400, 500)
    out = collect(cam12(img; exposure=FixedExposure(1.0), quantize=false, noise=noise,
        rng=Xoshiro(2)))
    c = out .* 4095
    g = 4095 / 1000
    @test abs(mean(c) - g * 500) < 5 * sqrt(g^2 * 500 / n)
    @test isapprox(var(c), g^2 * 500; rtol=0.03)

    ## clipping to [0, 2^b − 1] and quantisation to integer counts
    noise = PoissonCameraNoise(; photons=3000, readnoise=3, gain=1)
    img = [Float64(j > 250) * (i / 400) for i in 1:400, j in 1:500]  # dark half, ramp to 1
    q = collect(cam12(img; exposure=FixedExposure(0.5), noise=noise, rng=Xoshiro(3)))
    f = collect(cam12(img; exposure=FixedExposure(0.5), quantize=false, noise=noise,
        rng=Xoshiro(3)))
    @test eltype(q) == N4f12
    raw = Int.(reinterpret.(q))
    @test minimum(raw) == 0 && maximum(raw) == 4095
    @test raw == round.(Int, clamp.(f .* 4095, 0, 4095))
    @test all(0 .<= f .<= 1)
    @test all(raw[img .>= 0.75] .== 4095)  # λ ≥ 4500 > 4095 counts: saturated
    dark = raw[:, 1:250]
    @test 0.5 < mean(dark .== 0) < 0.63  # P(3ξ < 0.5) = 0.566

    ## reproducibility with a fixed generator
    img = testimage()
    noise = PoissonCameraNoise(; photons=200, background=2, readnoise=1.5, offset=10)
    a = collect(cam12(img[1:8, 1:7]; noise=noise, rng=Xoshiro(4)))
    @test a == collect(cam12(img[1:8, 1:7]; noise=noise, rng=Xoshiro(4)))
    @test a != collect(cam12(img[1:8, 1:7]; noise=noise, rng=Xoshiro(5)))
    rng = Xoshiro(6)
    b1 = collect(cam12(img; noise=noise, rng=rng))
    b2 = collect(cam12(img; noise=noise, rng=rng))
    @test b1 != b2  # the generator advances

    ## SimConfig: scalar and vectorial PSFs pass `noise` and `rng` to the camera
    ims = ImagingSensor(; lens=ImagingLens(300mm, 25mm),
        cam=CameraChip(; pixelsize=5.3um, imagesize=(16, 16), bitdepth=12, channelbitdepth=16))
    conf = SimConfig("t", ims, 633nm)
    conf.diversity = (; a=zeros(16, 16), b=throughfocus(conf, 1e-4))
    @test collect.(diversed_psfs(conf; noise=noise, rng=Xoshiro(7))) ==
        collect.(diversed_psfs(conf; noise=noise, rng=Xoshiro(7)))
    vconf = PhaseRetrieval._vectorial_sim_config("v", ims, 633nm, LinearPolarization(0))
    v = collect(vectorial_psf(vconf; noise=noise, rng=Xoshiro(8)))
    @test v == collect(vectorial_psf(vconf; noise=noise, rng=Xoshiro(8)))
    @test v != collect(vectorial_psf(vconf))

    ## argument checks
    @test_throws ArgumentError PoissonCameraNoise(; photons=0)
    @test_throws ArgumentError PoissonCameraNoise(; photons=10, readnoise=-1)
    @test_throws ArgumentError PoissonCameraNoise(; photons=10, background=-1)
    @test_throws ArgumentError PoissonCameraNoise(; photons=10, gain=0)
    camf = CameraChip((pix, pix), (8, 7), -1, -1)  # abstract camera, no bit depth
    @test_throws ArgumentError camf(img; noise=PoissonCameraNoise(; photons=10))
    @test_throws ArgumentError cam12(img; noise=PoissonCameraNoise(; photons=10, offset=5000))
end

@testset "poisson_rand" begin
    @test poisson_rand(Xoshiro(1), 0) == 0
    @test poisson_rand(Xoshiro(1), 0.0) == 0
    @test_throws DomainError poisson_rand(Xoshiro(1), -1)
    @test_throws DomainError poisson_rand(Xoshiro(1), NaN)
    @test poisson_rand(Xoshiro(1), 2.5) isa Int

    n = 200_000
    logpmf(k, λ) = k * log(λ) - λ - PhaseRetrieval._logfactorial(k)
    @test PhaseRetrieval._logfactorial(20) ≈ log(factorial(20)) rtol = 1e-12
    for (i, λ) in enumerate((0.3, 3.0, 9.9, 10.0, 30.0, 1e3, 1e5))
        rng = Xoshiro(100 + i)
        x = [poisson_rand(rng, λ) for _ in 1:n]
        @test all(>=(0), x)
        ## moments: mean λ, variance λ; Var of the sample variance ≈ (λ + 2λ²)/n
        @test abs(mean(x) - λ) < 5 * sqrt(λ / n)
        @test abs(var(x) - λ) < 5 * sqrt((λ + 2λ^2) / n)
        ## χ² test on bins with at least 20 expected counts; tails merged into the end bins
        λ <= 1e3 || continue
        ks = filter(k -> n * exp(logpmf(k, λ)) >= 20, 0:ceil(Int, λ + 20sqrt(λ) + 20))
        k1, k2 = first(ks), last(ks)
        p = [exp(logpmf(k, λ)) for k in k1:k2]
        p[1] += sum(exp(logpmf(k, λ)) for k in 0:(k1 - 1); init=0.0)
        p[end] = 1 - sum(p[1:(end - 1)])
        obs = [count(==(k), x) for k in k1:k2]
        obs[1] += count(<(k1), x)
        obs[end] += count(>(k2), x)
        χ2 = sum((obs .- n .* p) .^ 2 ./ (n .* p))
        df = length(p) - 1
        @test χ2 < chi2quantile(df)
    end
end
