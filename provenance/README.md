# Provenance

Two things make a validation result traceable: the lists it was scored on, and a record of what produced it.

## Lists in the FDP origin

Lists and reference results with restricted data (DIII-D) are kept in the origin of the Fusion Data Platform only;
public ones (MAST) are also in the repository. The frozen lists live in `workflows/<name>/lists/` and are to be published in the origin of the Fusion
Data Platform. `workflow.toml` holds, for every list, the file, its SHA-256 checksum and its `origin` address.

- `push_lists.sh WORKFLOW ORIGIN_PREFIX` uploads the lists of a workflow (`DRY_RUN=1` only prints what it would do).
  It needs write access to the origin namespace. After the upload, put the printed address into the `origin` field.
- A run uses the copy in the repository by default. With `VVUQ_LIST_SOURCE=origin` it downloads the list from its
  `origin` address (command in `VVUQ_ORIGIN_GET`, default `pelican object get`). The checksum is verified either way.
- A published list is not changed. A new selection is a new list with a new name or version.

Status: no list has been published yet (`origin` fields are empty), pending write access to the origin.

## Runs in the Common Metadata Framework

Every run writes `<workdir>/manifests/run_manifest_<time>.json`: the workflow, its version and the repository commit;
the lists with checksums and origins; the stages that ran; the settings; the versions of FUSE and the transport
packages; and the result files with checksums.

`record_cmf.py RUN_MANIFEST.json --store DIR` registers such a manifest in a CMF metadata store: one pipeline per
workflow (`vvuq-<name>`), one stage per stage of the run, the lists and scripts as inputs, the result files and
summary metrics as outputs. It needs the Python package `cmflib`.

The store is local. Publishing it to a CMF server is done with the CMF client from inside the store folder
(`cmf init ...` with the server address, then `cmf metadata push -p vvuq-<name>`).

Status: recording into a local store works; no server address is configured yet.
