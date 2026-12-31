module PhaseRetrieval
using LinearAlgebra
using Random: Random, AbstractRNG
using Statistics
using FFTW
using SampledDomains: CartesianDomain2D, dualRange, dualDomain
import Base: show, collect
import SampledDomains: make_centered_domain2D, getranges
using PhaseBases
using ImageCore
using ProgressMeter: Progress, update!, finish!
using PhaseUtils: PhaseUtils, ls_unwrapper, getresmapsparce, ap2mask

import AlternatingProjections:
    Problem,
    Algorithm,
    init,
    solve,
    solve!,
    step!,
    TwoSetsFP,
    IterativeAlgorithm,
    ProjectionsMethod,
    APparam,
    initial,
    tolerance,
    maxit,
    keephistory,
    snapshots, # these we will need to change
    errhist,
    disthist,
    distgthist,
    combinehist,
    lasterr
using AlternatingProjections

export SHdiversity
export psf, subpsf, logrescale
export removepiston, removetiptilt, twinphase
export gaussian_apodization
export solution, history, itersteps, errhist, disthist, distgthist

# export Linear

include("types.jl")
include("Field.jl")
include("hardware.jl")
include("cameranoise.jl")
include("utils.jl")
include("functions.jl")
include("methods.jl")
include("ShackHartmann/SHphase.jl")
include("PSF.jl")
include("VectorialPSF.jl")

include("PRproblem.jl")
include("soloviev26.jl")

export AbstractPRproblem,
    PRproblem,
    PRproblemSat,
    PDPRproblem,
    prproblem,
    appsftoPR,
    init,
    solve,
    solve!,
    step!,
    stochasticSolveKeep,
    stochasticSolve,
    GS,
    GSparam,
    AP,
    DRAP,
    DRparam,
    APparam,
    DRAPparam,
    Soloviev26,
    spectral_initialization

end
