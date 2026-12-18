# Tutorial

This tutorial walks through a complete deconvolution, from raw fluid-temperature and heat-load
data to a validated experimental outlet g-function, using the sample data shipped in `data/`. Every
function used here is documented in the [API reference](@ref).

## 1. Load the data

One requirement on the input data is a **constant time step**. Here `t` is a time array
starting at 0 [s], `Tin`/`Tout` are the inlet/outlet fluid temperatures [degC], measured either
during a thermal response test or from normal GSHP operation:

```julia
using DelimitedFiles
using ThermalResponseDeconvolution

data, _ = readdlm("data/data.csv", ',', header=true)
t    = Float64.(data[:, 1])
Tin  = Float64.(data[:, 2])
Tout = Float64.(data[:, 3])
```

## 2. Build the deconvolution inputs

`deconvolution` takes an **incremental perturbation function** `f` (the discrete derivative of the
inlet/outlet temperature difference) and the **measured temperature variation** `Texp` (relative
to its initial value). A second requirement on the input data is that the initial time step (at `t = 0`)
corresponds to the initial ground temperature `T_g`, such that:

```julia
f = diff([0.0; Tin .- Tout])
Texp = Tout .- Tout[1]
```

## 3. Run the deconvolution

```julia
ĝ, gOpt = deconvolution(t, f, Texp; n=50, c=2)
```

- `n` is the number of log-spaced nodes the optimization solves for `ĝ`, returned at
  every index `t` and interpolated from those nodes `gOpt(τ)` (see [`set_nodes`](@ref) to recover their
  positions, and [Modeling theory](@ref) for why a reduced node set is used).
- `c=2` enforces both a positive first derivative and a negative second derivative past roughly
  3 h into the record (see [Modeling theory](@ref) for the full constraint set, `c=1` or `c=0`
  relax it).

## 4. Validate against the reconstructed temperature

Since `ĝ(t)` is an experimental outlet g-function, convolving it back with `f` should reproduce the
measured temperature response. This is the standard sanity check, and does not require any
reference outlet g-function to be known:

```julia
T̂ = collect(convolution(f, ĝ))

rmse_T = rms(T̂ .- Texp)
```

## 5. Locate the optimization nodes on the curve

`gOpt(τ)` holds the optimized values *before* interpolation, at the node indices returned by
`set_nodes` (called with the same `length(Texp)` and `n` used in step 3):

```julia
id = set_nodes(length(Texp), 50)

# ĝ[id] ≈ gOpt: the interpolation passes exactly through the optimized node values
```

`script/script_deconvolution.jl` runs this full example end to end, additionally plotting `ĝ`,
its derivative, and `T̂` against a reference solution.
