"""Record one performance case in a fresh adapter process."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="workload JSON")
    parser.add_argument("target", type=Path, help="adapter command JSON")
    parser.add_argument("out", type=Path, help="new output directory")
    args = parser.parse_args()
    case_path, target_path, out = (p.resolve() for p in (args.case, args.target, args.out))
    case = json.loads(case_path.read_text())
    target = json.loads(target_path.read_text())
    command = target["command"]
    if not isinstance(command, list) or not command or not all(isinstance(arg, str) for arg in command):
        parser.error("target.command must be a nonempty array of strings")
    timeout = case["timeout_seconds"]
    if type(timeout) is not int or timeout < 1:
        parser.error("case.timeout_seconds must be a positive integer")
    threads = dict.fromkeys(
        ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
         "VECLIB_MAXIMUM_THREADS", "R_DATATABLE_NUM_THREADS"], "1"
    )
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    if case.get("require_bound_cpu") and (affinity is None or len(affinity) != 1):
        parser.error("this case requires one CPU in the process affinity mask")
    out.mkdir(parents=True)
    observation_path = out / "observation.json"
    record = {
        "schema_version": 1,
        "case": case["case"],
        "case_sha256": sha256(case_path),
        "target_sha256": sha256(target_path),
        "host": platform.node(),
        "architecture": platform.machine(),
        "os": sys.platform,
        "cpu_affinity": affinity,
        "slurm_job_id": os.getenv("SLURM_JOB_ID"),
    }
    try:
        with (out / "adapter.log").open("w", encoding="utf-8") as log:
            subprocess.run(
                [*command, str(case_path), str(out)],
                stdout=log, stderr=subprocess.STDOUT, check=True, timeout=timeout,
                env={**os.environ, **target.get("env", {}), **threads},
            )
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        # The runner starts exactly one single-worker benchmark process.
        record["peak_memory"] = {
            "bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
            "scope": "whole-process peak RSS, including setup and validation",
        }
        observed = json.loads(observation_path.read_text())
        if observed["case"] != case["case"] or not observed["stages"]:
            raise ValueError("adapter returned the wrong case or no stage observations")
        for stage in observed["stages"]:
            checksum = sha256(out / stage["artifact"])
            if checksum != stage["sha256"]:
                raise ValueError(f"invalid checksum for {stage['artifact']}")
        record.update(status="recorded", observation=observed)
    except (OSError, KeyError, ValueError, subprocess.SubprocessError) as error:
        record.update(status="execution_failed", error=str(error))
    (out / "run.json").write_text(json.dumps(record, allow_nan=False, indent=2) + "\n")
    print(f"{case['case']}: {record['status']} ({out / 'run.json'})")
    return int(record["status"] != "recorded")


if __name__ == "__main__":
    sys.exit(main())
