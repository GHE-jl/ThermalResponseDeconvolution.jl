# ThermalResponseDeconvolution.jl

[![CI](https://github.com/GHE-jl/ThermalResponseDeconvolution.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/GHE-jl/ThermalResponseDeconvolution.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/ThermalResponseDeconvolution.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

A Julia package to recover the **outlet g-function of a ground heat exchanger** by deconvolution
of paired fluid-temperature and heat-load data (Dion et al., 2022, 2023). The data can come from a
thermal response test (TRT) or from ground source heat pump (GSHP) operating data: the method only
assumes a constant time step, not a controlled experiment. Deconvolution is posed as a constrained,
multi-objective optimization problem (temperature misfit plus first- and second-derivative
regularization), solved with [Optimization.jl](https://github.com/SciML/Optimization.jl) and the
NLopt SLSQP backend.

In the GHE.jl ecosystem, it is the model-free counterpart of
[ThermalResponseTest.jl](https://github.com/GHE-jl/ThermalResponseTest.jl), which infers ground
properties from an assumed ground model. Neither package depends on the other. The recovered
outlet g-function (outlet temperature response to `Tin − Tout = 1`) is the measured counterpart of
the one modeled by [GroundHeatExchangerTRCM.jl](https://github.com/GHE-jl/GroundHeatExchangerTRCM.jl)
and [GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl).

## Installation

```julia
using Pkg
Pkg.add("ThermalResponseDeconvolution")
```

## Example

With the sample data shipped in `data/` (`DelimitedFiles` is only needed to read the file):

```julia
using ThermalResponseDeconvolution, DelimitedFiles

file = joinpath(pkgdir(ThermalResponseDeconvolution), "data", "data.csv")
data, _ = readdlm(file, ',', header = true)
t, Tin, Tout = (Float64.(data[:, j]) for j in 1:3)    # time [s], inlet/outlet temperatures [degC]
f = diff([0.0; Tin .- Tout])                          # incremental perturbation function [degC]
Texp = Tout .- Tout[1]                                # measured temperature variation [degC]
ĝ, gOpt = deconvolution(t, f, Texp; n = 50, c = 2)    # outlet g-function and its node values
rms(convolution(f, ĝ) .- Texp)                        # temperature RMSE [degC]
```

## Documentation

The [documentation](https://GHE-jl.github.io/ThermalResponseDeconvolution.jl/) has a tutorial, the
modeling theory, the API reference and the references. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) reproduces its figures and numbers.
