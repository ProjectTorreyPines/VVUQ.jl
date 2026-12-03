#!/bin/bash
# Run the workflow inside the published FUSE container, so that nothing has to be installed or compiled except VVUQ
# itself (about a minute, once). Same arguments as run.jl:
#
#   launchers/run_container.sh lists/mast_100.txt --workdir WORK_MAST --reference reference/mast_reference_metrics.csv
#
# The image is taken from, in this order: the shared image store of NERSC project m3739 (podman-hpc), the image store
# of the user, the GitHub container registry (ghcr.io/projecttorreypines/fuse; about 20 GB, pulled once).
#
#   FUSE_IMAGE_VERSION      image tag (default v1.2.2, the oldest FUSE this workflow runs on)
#   VVUQ_CONTAINER_CACHE    folder for the Julia environment with VVUQ and for the python of the MAST fetch
#                           (default ~/.cache/vvuq_container)
#   VVUQ_CONTAINER_MOUNTS   further folders to make visible in the container, separated by colons
#   VVUQ_CONTAINER_RUNTIME  podman-hpc, podman or docker (default: the first one found)
#   JULIA_NUM_THREADS       threads of the main process (default 8)
#
# DIII-D fetch: source the setup of the FDP environment first, so that FDP_PROJECT is set and `pixi` is on the PATH;
# its folders are mounted and the fetch runs its python from inside the container. VVUQ_FDP_PYTHON overrides the command.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
repo=$(cd "$here/../.." && pwd)
version=${FUSE_IMAGE_VERSION:-v1.2.2}
cache=${VVUQ_CONTAINER_CACHE:-$HOME/.cache/vvuq_container}/$version
shared_store=${FUSE_SHARED_IMAGES:-/global/cfs/cdirs/m3739/shared_images}
registry_image=ghcr.io/projecttorreypines/fuse:$version
mkdir -p "$cache"

# --- image ---------------------------------------------------------------------------------------------------------
runtime=${VVUQ_CONTAINER_RUNTIME:-}
if [ -z "$runtime" ]; then
    for r in podman-hpc podman docker; do command -v $r >/dev/null && { runtime=$r; break; }; done
fi
[ -n "$runtime" ] || { echo "ERROR: no container runtime (podman-hpc, podman, docker) found" >&2; exit 1; }
run=("$runtime")
has_image() { "$@" images --format '{{.Repository}}:{{.Tag}}' 2>/dev/null | grep -qx "$image"; }
if [ "$runtime" = podman-hpc ]; then
    image=localhost/fuse:$version           # name of the migrated (read-only, usable in jobs) image
    if [ -r "$shared_store" ] && has_image podman-hpc --squash-dir "$shared_store"; then
        run=(podman-hpc --squash-dir "$shared_store")
    elif ! has_image podman-hpc; then
        echo "### pulling $registry_image (about 20 GB, several minutes, once)"
        podman-hpc pull "$registry_image"
        podman-hpc tag "$registry_image" "$image"
        podman-hpc migrate "fuse:$version"
    fi
else
    image=$registry_image                   # pulled by the first `run`
fi

# --- folders and variables visible in the container --------------------------------------------------------------
mounts=("$repo" "$PWD" "$HOME" "$cache")
add_mount() { [ -d "$1" ] && mounts+=("$(cd "$1" && pwd)") || true; }
prev=""
for a in "$@"; do
    v=${a#--*=}                              # value of --option=value, else the argument itself
    [ "$prev" = --workdir ] && mkdir -p "$v"
    case "$a" in --workdir=*) mkdir -p "$v" ;; esac
    if [ -d "$v" ]; then add_mount "$v"; elif [[ "$v" == */* ]]; then add_mount "$(dirname "$v")"; fi
    prev=$a
done
envs=(-e HOME="$HOME" -e JULIA_NUM_THREADS="${JULIA_NUM_THREADS:-8}" -e OPENBLAS_NUM_THREADS=1)
if [ -n "${FDP_PROJECT:-}" ]; then
    add_mount "$(dirname "$FDP_PROJECT")"
    add_mount "${PIXI_CACHE_DIR:-}"
    add_mount "${FDP_OMAS_ROOT:-}"
    if [ -z "${VVUQ_FDP_PYTHON:-}" ] && pixi=$(command -v pixi); then
        add_mount "$(dirname "$pixi")"
        export VVUQ_FDP_PYTHON="$pixi run --manifest-path $FDP_PROJECT/pixi.toml -e omas fdp run python -I"
    fi
    export FDP_NO_AUTO_LOGIN=${FDP_NO_AUTO_LOGIN:-1}      # no terminal for the login prompt
fi
IFS=: read -r -a extra <<< "${VVUQ_CONTAINER_MOUNTS:-}"
for m in "${extra[@]}"; do add_mount "$m"; done
for name in $(compgen -e | grep -E '^(FDP_|PIXI_|VVUQ_)' || true); do envs+=(-e "$name"); done
volumes=()
while read -r m; do volumes+=(-v "$m:$m"); done < <(printf '%s\n' "${mounts[@]}" | sort -u)

# --- inside the container ------------------------------------------------------------------------------------------
# The environment is a copy of the one baked into the image with VVUQ added from this checkout, in a writable depot
# stacked on the baked one; all other packages keep their baked, precompiled versions.
inside='
set -euo pipefail
repo=$1; cache=$2; shift 2
export JULIA_PROJECT=$cache/env JULIA_DEPOT_PATH=$cache/depot:/opt/fuse/.julia
(
    flock 9
    if ! grep -qs "path = \"$repo\"" "$cache/env/Manifest.toml"; then
        echo "### setting up the Julia environment in $cache/env (once)"
        mkdir -p "$cache/env" "$cache/depot"
        cp /opt/fuse/Project.toml /opt/fuse/Manifest.toml "$cache/env/"
        fuse --startup-file=no -e "
            using Pkg; Pkg.offline(true)
            Pkg.develop(path=ARGS[1]; preserve=Pkg.PRESERVE_ALL)
            need = [p for p in (\"ArgParse\", \"JSON\", \"LaTeXStrings\", \"Plots\") if !haskey(Pkg.project().dependencies, p)]
            isempty(need) || Pkg.add(need; preserve=Pkg.PRESERVE_ALL)
            import VVUQ, FUSE" "$repo"
    fi
    mast=no; for a in "$@"; do [ -f "$a" ] && grep -qs "^MAST" -- "$a" && mast=yes; done
    if [ $mast = yes ] && [ -z "${VVUQ_MAST_PYTHON:-}" ] && [ ! -x "$cache/mast_python/bin/python" ]; then
        echo "### setting up the python of the MAST fetch in $cache/mast_python (once)"
        python3 -m venv "$cache/mast_python"
        "$cache/mast_python/bin/pip" install --quiet numpy xarray zarr s3fs
    fi
) 9> "$cache/setup.lock"
[ -n "${VVUQ_MAST_PYTHON:-}" ] || export VVUQ_MAST_PYTHON=$cache/mast_python/bin/python
exec fuse --startup-file=no "$repo/workflows/core_transport/run.jl" "$@"
'
exec "${run[@]}" run --rm --network host "${volumes[@]}" "${envs[@]}" -w "$PWD" "$image" bash -c "$inside" vvuq "$repo" "$cache" "$@"
