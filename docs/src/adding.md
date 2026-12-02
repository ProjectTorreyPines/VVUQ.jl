# Adding a workflow

A workflow is a folder `workflows/<name>/` that is its own Julia project.

| File | Purpose |
|------|---------|
| `README.md` | what is validated, how to run it, how the lists were selected, what the output means |
| `workflow.toml` | name, version, stages, lists with checksums and origin addresses, input uncertainties |
| `Project.toml` | `VVUQ` and whatever the workflow needs (FUSE, a solver, a plotting package) |
| `run.jl` | command line |
| `src/` | the stages |
| `lists/` | frozen lists |
| `reference/` | reference results the lists were selected from, when they may be published |
| `test/` | tests that run without data access |

## Steps

1. Write `workflow.toml`:

   ```toml
   name = "my_workflow"
   version = "0.1.0"
   stages = ["fetch", "prepare", "run", "analyze"]

   [lists.my_list]
   file = "lists/my_list.txt"
   origin = ""            # address in the FDP origin once published
   sha256 = "..."         # sha256sum lists/my_list.txt

   [uncertainties]        # optional: 1 sigma of the uncertain inputs, as fractions
   Te = 0.125
   ```

2. Write the lists, one slice per line: `device shot time_ms [mode [name=value ...]]`.

3. Implement the stages with the shared pieces:
   - `VVUQ.read_lists`, `VVUQ.resolve_list` for the lists;
   - `VVUQ.set_status` to record the outcome of each item, so that a stage can skip what is done;
   - the fetchers in `devices/` and, with FUSE loaded, `VVUQ.prepare_d3d_shot` / `VVUQ.prepare_mast_slice` for a FUSE `dd`;
   - `VVUQ.converged`, `VVUQ.ratio_statistics` and the other metrics for the analysis;
   - `VVUQ.uncertain_inputs`, `VVUQ.seeded_dd`, `VVUQ.linear_sigma` for uncertainty bands;
   - `VVUQ.write_manifest` at the end of a run.

4. Add tests and list the workflow in the README of the repository.

The `pedestal` folder is a small example of the frame; `core_transport` is a complete workflow.
