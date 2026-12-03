"""
    VVUQ

Shared library of the validation workflows in this repository (see `workflows/`).

The core has no heavy dependencies: slice lists, list sources with checksums, convergence gate, error metrics,
input-uncertainty propagation, stage bookkeeping and the run manifest. The functions that need FUSE (turning a
DIII-D or MAST slice into a FUSE `dd`, running a flux match, seeding uncertain inputs) are declared here and
implemented in the package extension that loads together with FUSE.
"""
module VVUQ

import JSON
import SHA
import TOML
import ForwardDiff
using Printf
using Statistics
using Dates
using Random

include("lists.jl")
include("sources.jl")
include("gate.jl")
include("metrics.jl")
include("uq.jl")
include("stages.jl")
include("provenance.jl")
include("fuse_api.jl")

export Slice, read_lists, converged
export mean_relative_error, ratio_statistics, median_absolute_relative_error, fraction_within
export UncertainInput, uncertain_inputs, linear_sigma, variance_shares, deviation_in_sigma
export load_workflow, resolve_list, resolve_reference, resolve_declared, write_manifest

end
