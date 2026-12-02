#!/bin/bash
# Bundle what a maintainer with server access needs to publish one validation run:
#   - the frozen lists of the workflow (for a folder in the FDP origin),
#   - a local Common Metadata Framework store of the run (for the CMF server),
#   - checksums and a note with the steps,
# as a folder and as OUT_DIR.zip.
#
#   make_handoff.sh WORKFLOW RUN_MANIFEST.json [RUN_MANIFEST2.json ...] OUT_DIR
#
# Needs a python with cmflib (PYTHON, default python) and the cmf command (CMF, default cmf). Nothing is uploaded by this script.
set -euo pipefail
workflow=$1; shift
out=${@: -1}; manifests=("${@:1:$#-1}")
here=$(cd "$(dirname "$0")" && pwd); dir=$here/../workflows/$workflow
version=$(grep -m1 '^version' "$dir/workflow.toml" | cut -d'"' -f2)
mkdir -p "$out/lists" "$out/manifests"; out=$(cd "$out" && pwd)
grep '^file = ' "$dir/workflow.toml" | cut -d'"' -f2 | while read -r f; do cp "$dir/$f" "$out/lists/"; done
# cmflib records into a git repository initialised with `cmf init` (command in CMF, default cmf); the artifact copies it
# tracks go to dvc_store/, and cmf_store.git is the local git remote it asks for
if [ ! -d "$out/cmf_store/.git" ]; then
    mkdir -p "$out/cmf_store" "$out/dvc_store"
    git init -q --bare "$out/cmf_store.git"
    (cd "$out/cmf_store" && git init -q && git remote add cmf_origin "$out/cmf_store.git" && ${CMF:-cmf} init local --path "$out/dvc_store" --git-remote-url "$out/cmf_store.git")
fi
for m in "${manifests[@]}"; do
    cp "$m" "$out/manifests/"
    ${PYTHON:-python} "$here/record_cmf.py" "$m" --store "$out/cmf_store"
done
(cd "$out" && find lists manifests cmf_store -type f -not -path "*/.git/*" -not -path "*/.dvc/*" -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS)
commit=$(git -C "$here" rev-parse HEAD 2>/dev/null || echo unknown)
cat > "$out/README.md" <<NOTE
# Hand-off: VVUQ workflow \`$workflow\` (version $version)

Repository: https://github.com/ProjectTorreyPines/VVUQ.jl (commit $commit)

## 1. Shot lists -> FDP origin

Files in \`lists/\`. Please put them in one folder of the origin, for example \`<namespace>/vvuq/$workflow/$version/\`,
and keep the file names. A published list is not changed later; a new selection gets a new version folder.

$(cd "$out" && sha256sum lists/* | sed 's/^/    /')

Please send back the address of the folder. It goes into the \`origin\` field of each list in
\`workflows/$workflow/workflow.toml\`, after which a run with \`VVUQ_LIST_SOURCE=origin\` (or a TokSearch agent) fetches
the lists from there and checks them against the checksums above.

## 2. Run record -> CMF server

\`cmf_store/\` is a local CMF repository written by cmflib: \`mlmd\` (the metadata) and \`artifacts/\` (the lists,
scripts, run manifests and result tables that the metadata refers to; their tracked copies are in
\`cmf_store/.dvc/cache\`). Pipeline name: \`vvuq-$workflow\`. It was initialised with \`cmf init local\` and no server,
so its settings are placeholders: the git remote and the artifact store point at folders of the machine it was made
on (\`dvc_store/\` is that artifact store, still empty), and the server address is \`http://127.0.0.1:80\`. To publish,
from inside \`cmf_store/\`: re-run \`cmf init\` with the server address, which replaces these settings, then
\`cmf metadata push -p vvuq-$workflow\` (only \`mlmd\` is needed for this) and, if the artifacts are to be stored as
well, \`cmf artifact push -p vvuq-$workflow\`.

The run manifests, and with them the metadata, contain the paths of the work folders on the machine of the run.

\`manifests/\` holds the run manifests the store was built from. \`SHA256SUMS\` covers every file of this bundle.
NOTE
(cd "$(dirname "$out")" && rm -f "$(basename "$out").zip" && zip -q -r "$(basename "$out").zip" "$(basename "$out")")
echo "hand-off bundle in $out and $out.zip"
