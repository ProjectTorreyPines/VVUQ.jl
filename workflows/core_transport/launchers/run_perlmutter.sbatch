#!/bin/bash
#SBATCH -q regular -C cpu -N 1 -t 02:00:00 -J vvuq_core_transport
# Example launcher (NERSC Perlmutter). Set the account with `sbatch -A <account> run_perlmutter.sbatch [options]`.
#
# Needs: JULIA_PROJECT pointing at an environment with VVUQ and the dependencies of this workflow, and for the DIII-D
# fetch stage the FDP environment (https://github.com/GA-FDP) with OMAS and a valid `fdp login` token.
#   FDP_SETUP   script that puts `fdp` / `pixi` on the PATH and defines FDP_PROJECT
#   WORK        work folder (default $SCRATCH/vvuq_core_transport_d3d)
here=$(dirname "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/x")/..
[ -f "$here/run.jl" ] || here=$(dirname "$0")/..
WORK=${WORK:-$SCRATCH/vvuq_core_transport_d3d}

if [ -n "${FDP_SETUP:-}" ]; then
    source "$FDP_SETUP"
    export FDP_NO_AUTO_LOGIN=1     # a batch job cannot answer the login prompt
    export VVUQ_FDP_PYTHON="pixi run --manifest-path $FDP_PROJECT/pixi.toml -e omas fdp run python -I"
fi

julia --threads=8 "$here/run.jl" "$here/lists/d3d_Lmode_100.txt" "$here/lists/d3d_Hmode_100.txt" \
    --workdir "$WORK" --reference "$here/reference/d3d_reference_metrics.csv" --n_fetch 24 --n_workers 64 "$@"
