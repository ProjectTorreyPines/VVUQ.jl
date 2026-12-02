"""Register one run of a VVUQ workflow in the Common Metadata Framework (CMF).

    python record_cmf.py RUN_MANIFEST.json [--store DIR] [--pipeline NAME]

RUN_MANIFEST.json is written by every run into `<workdir>/manifests/`. This script does not rerun anything. It records,
in a CMF metadata store, a pipeline with one stage per stage of the run:

  - the lists (path, SHA-256 checksum, address in the FDP origin) as inputs of the first stage,
  - the scripts of the workflow and the shared fetchers as inputs of every stage, with the repository commit,
  - the settings and package versions as properties of each execution,
  - the result files (metrics, per-slice tables) as outputs of the last stage, and the summary metrics.

The store is local (`--store`, default `./cmf_store`): cmflib keeps copies of the recorded files under
`<store>/artifacts` and the metadata in `<store>/mlmd`. Publishing it to a CMF server is a separate step
(`cmf metadata push`, see README.md).
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git(*args):
    try:
        return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return ""


def flat(d, prefix=""):
    """CMF properties are scalars: flatten nested settings into `a.b` keys with string values where needed."""
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, f"{prefix}{k}."))
        elif isinstance(v, (int, float, str, bool)):
            out[f"{prefix}{k}"] = v
        else:
            out[f"{prefix}{k}"] = json.dumps(v)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("manifest")
    ap.add_argument("--store", default="cmf_store")
    ap.add_argument("--pipeline", default=None, help="pipeline name (default: vvuq-<workflow name>)")
    a = ap.parse_args()

    manifest_file = Path(a.manifest).resolve()
    m = json.loads(manifest_file.read_text())
    name = m["workflow"]["name"]
    wdir = REPO / "workflows" / name
    code = sorted(p for p in [wdir / "run.jl", wdir / "workflow.toml", *wdir.glob("src/*.jl"), *(REPO / "devices").glob("*/*.py")] if p.is_file())
    common = {"repository": git("remote", "get-url", "origin"), "commit": m["workflow"].get("commit") or git("rev-parse", "HEAD"),
              "uncommitted_changes": bool(git("status", "--porcelain", "-uno")), "workflow_version": m["workflow"].get("version", ""),
              "run_time": m.get("time", ""), **flat(m.get("packages", {}), "package."), **flat(m.get("settings", {}), "setting.")}

    store = Path(a.store).resolve()
    store.mkdir(parents=True, exist_ok=True)
    os.chdir(store)                      # cmflib writes relative to the working directory
    from cmflib import cmf               # imported late so that --help works without it
    meta = cmf.Cmf(filepath="mlmd", pipeline_name=a.pipeline or f"vvuq-{name}")

    def keep(path, sub):
        dst = Path("artifacts") / name / sub / Path(path).name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dst)
        return str(dst)

    stages = m["stages"]
    for k, stage in enumerate(stages):
        meta.create_context(pipeline_stage=stage)
        meta.create_execution(execution_type=f"{name}-{stage}", cmd=f"julia run.jl <lists> --stage {stage}", custom_properties=common)
        for p in code:
            meta.log_dataset(keep(p, "code"), "input", custom_properties={"source_path": str(p.relative_to(REPO)), "sha256": sha256(p)})
        if k == 0:
            for l in m["lists"]:
                meta.log_dataset(keep(l["path"], "lists"), "input", custom_properties={"sha256": l["sha256"], "origin": l.get("origin", "")})
            meta.log_dataset(keep(manifest_file, "manifests"), "input", custom_properties={"sha256": sha256(manifest_file)})
        if k == len(stages) - 1:
            for o in m.get("outputs", []):
                meta.log_dataset(keep(o["path"], "results"), "output", custom_properties={"sha256": o["sha256"], "source_path": o["path"]})
                if Path(o["path"]).name == "metrics.json":
                    for row in json.loads(Path(o["path"]).read_text().replace("NaN", "null")):
                        label = "_".join(str(row.get(x, "")) for x in ("mode", "fidelity", "model"))
                        meta.log_execution_metrics(label, {key: v for key, v in row.items() if isinstance(v, (int, float)) and not isinstance(v, bool)})
    print(f"recorded pipeline vvuq-{name} ({', '.join(stages)}) in {store}/mlmd")


if __name__ == "__main__":
    main()
