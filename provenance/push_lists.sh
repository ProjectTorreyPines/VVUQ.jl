#!/bin/bash
# Publish the frozen lists of a workflow in the FDP origin, so that a run can fetch them from there
# (VVUQ_LIST_SOURCE=origin). Needs write access to the origin namespace.
#
#   push_lists.sh WORKFLOW ORIGIN_PREFIX          e.g. push_lists.sh core_transport pelican://<federation>/<namespace>/vvuq
#
# Each list goes to ORIGIN_PREFIX/WORKFLOW/<version>/<file>. Afterwards put that address into the `origin` field of the
# list in workflows/WORKFLOW/workflow.toml. A published list is never overwritten: a changed list gets a new version.
# The upload command is taken from VVUQ_ORIGIN_PUT (default: pelican object put).
set -euo pipefail
workflow=$1; prefix=${2%/}
dir=$(cd "$(dirname "$0")/../workflows/$workflow" && pwd)
version=$(grep -m1 '^version' "$dir/workflow.toml" | cut -d'"' -f2)
put=${VVUQ_ORIGIN_PUT:-pelican object put}
grep '^file = ' "$dir/workflow.toml" | cut -d'"' -f2 | while read -r file; do
    target="$prefix/$workflow/$version/$(basename "$file")"
    echo "$dir/$file -> $target   sha256 $(sha256sum "$dir/$file" | cut -d' ' -f1)"
    [ "${DRY_RUN:-0}" = 1 ] || $put "$dir/$file" "$target"
done
