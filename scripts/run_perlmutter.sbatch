#!/bin/bash
#SBATCH -q regular -C cpu -N 1 -t 02:00:00 -J vvuq
# Example launcher (NERSC Perlmutter). Set the account with `sbatch -A <account> run_perlmutter.sbatch [script arguments]`.
#
# Needs: JULIA_PROJECT pointing at an environment with VVUQ, and for the fetch stage the FDP environment
# (https://github.com/GA-FDP) with OMAS and a valid `fdp login` token.
#   FDP_SETUP   script that puts `fdp` / `pixi` on the PATH and defines FDP_PROJECT
#   WORK        work folder (default $SCRATCH/vvuq)
here=${SLURM_SUBMIT_DIR:-$(dirname "$0")}
WORK=${WORK:-$SCRATCH/vvuq}

if [ -n "${FDP_SETUP:-}" ]; then
    source "$FDP_SETUP"
    export FDP_NO_AUTO_LOGIN=1     # a batch job cannot answer the login prompt
    export VVUQ_FDP_PYTHON="pixi run --manifest-path $FDP_PROJECT/pixi.toml -e omas fdp run python -I"
fi

julia --threads=8 "$here/run_fluxmatch_validation.jl" "$here/../lists/d3d_Lmode_100.txt" "$here/../lists/d3d_Hmode_100.txt" \
    --workdir "$WORK" --reference "$here/../lists/d3d_reference_metrics.csv" --n_fetch 24 --n_workers 64 "$@"
