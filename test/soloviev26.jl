using PhaseRetrieval
using FFTW, LinearAlgebra, Random, Test
using PhaseRetrieval.PhaseUtils: PhaseUtils, phwrap

# disc in an array of size `sz`, the origin in the centre; phase without symmetry, the unwrapped values are known
function soloviev26_example(sz; scale=1.0, hole=0.0)
    x = [(i - sz[1] ÷ 2 - 1) / 16 for i in 1:sz[1], j in 1:sz[2]]
    y = [(j - sz[2] ÷ 2 - 1) / 16 for i in 1:sz[1], j in 1:sz[2]]
    a = @. ifelse(hole <= hypot(x, y) <= 1, 1.0 + 0.2x, 0.0)
    φ = @. scale * (8 * (x^2 + y^2) + 5 * (x^3 - x * y^2) + 3x * y)
    return a, φ, abs.(fftshift(fft(ifftshift(a .* cis.(φ)))))
end
# RMS phase difference in the aperture without the piston, for the nearer of the two solutions with the same PSF
function soloviev26_phase_error(x, a, φ)
    m, ψ = a .> 0, ifftshift(angle.(x))
    rms(t) = (d = phwrap.((ψ .- t)[m]); d = phwrap.(d .- angle(sum(cis, d))); sqrt(sum(abs2, d) / length(d)))
    return min(rms(φ), rms(-circshift(reverse(φ), 1 .- mod.(size(φ), 2))))
end

@testset "Soloviev26" begin
    noresidues(it, x) = PhaseRetrieval.nresidues(it, x) == 0
    unwrappedfield = PhaseRetrieval.unwrappedfield

    a, φ, A = soloviev26_example((64, 64))
    pr = PRproblem(a, A)

    @testset "unwrapping step, size $sz, hole $hole" for (sz, hole) in
                                                        (((64, 64), 0.0), ((63, 70), 0.0), ((64, 61), 0.3))
        aₛ, φₛ, Aₛ = soloviev26_example(sz; hole)
        it = PhaseRetrieval.Soloviev26Iterable(PRproblem(aₛ, Aₛ), Soloviev26())
        # no residues: the phase stays, the amplitude becomes a, zero outside
        amp = 0.5 .+ rand(Xoshiro(1), sz...)
        x = fftshift(amp .* cis.(φₛ))
        @test noresidues(it, x)
        @test unwrappedfield(it, x) ≈ fftshift(aₛ .* cis.(φₛ)) rtol = 1e-10
        # residues: removed; the same phase as from the iterative solution of the same least-squares problem
        x = fftshift(amp .* cis.(φₛ .+ 1.2 .* randn(Xoshiro(2), sz...)))
        @test !noresidues(it, x)
        u = unwrappedfield(it, x)
        @test abs.(u) ≈ fftshift(aₛ)
        if hole == 0
            ref = PhaseUtils.unwrap_LS(ifftshift(angle.(x)), aₛ .> 0)
            d = angle.(cis.(ref) .* conj.(ifftshift(u)))[aₛ .> 0]
            @test maximum(abs, phwrap.(d .- angle(sum(cis, d)))) < 1e-3
        end
    end

    @testset "the sequence of the paper" begin
        start = spectral_initialization(pr)
        β, N, K = 0.9, 20, 70
        polishing = APparam(; maxϵ=1e-9, maxit=15)
        alg = Soloviev26(; iterations=DRAPparam(; β), interval=N, maxit=K, polishing)
        sol = solve(pr, alg; start, keephistory=true, gtfun=norm)

        it = PhaseRetrieval.Soloviev26Iterable(pr, alg)
        x, residues = start, Int[]
        for n in (20, 20, 20, 10)
            isempty(residues) || (x = unwrappedfield(it, x))
            x = solution(solve(pr, DRAPparam(; β, maxit=n); x⁰=x, verbose=false))
            push!(residues, PhaseRetrieval.nresidues(it, x))
        end
        x = solution(solve(pr, polishing; x⁰=x, verbose=false))
        @test solution(sol) ≈ x rtol = 1e-10
        @test history(sol).residuehist == residues
        @test history(sol).residues == PhaseRetrieval.nresidues(it, x)
        @test itersteps(sol) == length(errhist(sol)) == length(disthist(sol)) == length(distgthist(sol)) == K + 15
        # without the history the same field
        @test solution(solve(pr, alg; start)) == solution(sol)
        @test isempty(errhist(solve(pr, alg; start)))
        # without the polishing the field of the last period
        sol0 = solve(pr, Soloviev26(; interval=N, maxit=K, polishing=nothing); start)
        @test itersteps(sol0) == K && history(sol0).residues == residues[end]
    end

    @testset "init, step!, solve!" begin
        alg = Soloviev26(; interval=20, maxit=60)
        ref = solve(pr, alg)
        start = complex(pr.a)
        it = init(pr, alg; start)
        @test isnothing(it.state)
        step!(it)
        @test (it.state.k, it.state.period) == (20, 1)
        step!(it)
        @test (it.state.k, it.state.period) == (40, 2)
        x = copy(it.state.x)
        sol = solve!(it)
        @test solution(sol) == solution(ref)
        @test solution(solve!(it)) == solution(ref)         # only the polishing is repeated
        @test start == pr.a                                 # the input is not changed
        states = collect(Iterators.take(it.iterable, 2))
        @test states[2].x == x && states[1].x != x
    end

    @testset "noiseless solution" begin
        # an aberration for which the solution is found from every start near x = a (20 of 20 starts, 2026-12-31);
        # for larger ones the result depends on the rounding errors
        aₛ, φₛ, Aₛ = soloviev26_example((64, 64); scale=0.5)
        sol = solve(PRproblem(aₛ, Aₛ), Soloviev26(; interval=50))
        @test soloviev26_phase_error(solution(sol), aₛ, φₛ) < 1e-6
        @test history(sol).residues == 0
    end

    @testset "stops at the solution" begin
        x = fftshift(a .* cis.(φ))
        sol = solve(pr, Soloviev26(; iterations=DRAPparam(; β=0.9, maxϵ=1e-8)); start=x)
        @test itersteps(sol) < 50
        @test solution(sol) ≈ x
    end

    @testset "callback and progress" begin
        alg = Soloviev26(; interval=20, maxit=70)
        ref = solve(pr, alg)
        seen = Tuple{Int,Int,Int}[]
        sol = solve(pr, alg; callback=s -> (push!(seen, (s.period, s.k, s.residues)); nothing))
        @test getindex.(seen, 1) == 1:4 && getindex.(seen, 2) == [20, 40, 60, 70]
        @test getindex.(seen, 3) == history(sol).residuehist
        @test solution(sol) == solution(ref)
        # true stops the periods, the polishing is made
        it = init(pr, alg; callback=s -> s.k >= 40)
        sol = solve!(it)
        @test it.state.k == 40 && itersteps(sol) > 40
        @test length(history(sol).residuehist) == 2
        # not interactive: no progress; with progress the same solution
        @test !init(pr, alg).progress || (isinteractive() && stderr isa Base.TTY)
        io = IOBuffer()
        shown = solve!(init(pr, alg); bar=PhaseRetrieval.progressbar(alg, true; dt=0, output=io))
        text = String(take!(io))
        @test all(occursin(text), ("Soloviev26", "iterations", "residues", "polishing", "100%"))
        @test solution(shown) == solution(ref)
        # a short solution prints nothing
        solve!(init(pr, alg); bar=PhaseRetrieval.progressbar(alg, true; dt=1000, output=io))
        @test isempty(take!(io))
    end

    @testset "quiet, other iterations, errors" begin
        printed = mktemp() do path, io
            redirect_stdout(() -> (@test_logs solve(pr, Soloviev26(; interval=5, maxit=10))), io)
            flush(io)
            read(path, String)
        end
        @test isempty(printed)
        for iterations in (DRparam(), APparam())
            @test itersteps(solve(pr, Soloviev26(; iterations, interval=5, maxit=10, polishing=nothing))) == 10
        end
        @test Soloviev26().interval == 100
        @test_throws ArgumentError Soloviev26(; interval=0)
        @test_throws ArgumentError Soloviev26(; maxit=0)
        @test_throws DimensionMismatch solve(pr, Soloviev26(); start=ones(3, 3))
        @test_throws ArgumentError spectral_initialization(pr; threshold=1)
        two = zeros(32, 32)
        two[5:10, 5:10] .= 1
        two[20:25, 20:25] .= 1
        @test_throws ArgumentError solve(PRproblem(two, ones(32, 32)), Soloviev26())
        @test_throws ArgumentError solve(PDPRproblem(a, [A, A], [zero(a), φ]), Soloviev26())
    end
end
