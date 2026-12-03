# API Reference

## Lists

```@docs
Slice
read_lists
VVUQ.extra_value
VVUQ.single_device
load_workflow
resolve_list
resolve_reference
VVUQ.resolve_declared
VVUQ.sha256_file
```

## Acceptance and metrics

```@docs
converged
mean_relative_error
ratio_statistics
median_absolute_relative_error
fraction_within
```

## Uncertainty propagation

```@docs
UncertainInput
uncertain_inputs
linear_sigma
variance_shares
deviation_in_sigma
VVUQ.sample_factors
```

## Stages and provenance

```@docs
VVUQ.set_status
VVUQ.select_stages
write_manifest
VVUQ.package_versions
```

## With FUSE loaded

```@docs
VVUQ.prepare_d3d_shot
VVUQ.prepare_mast_slice
VVUQ.fluxmatch_act
VVUQ.FluxMatchJob
VVUQ.PrepareJob
VVUQ.apply_theta!
VVUQ.seeded_dd
```
