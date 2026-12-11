"""Run portable correctness cases through separate package processes."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

REFERENCE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REFERENCE_DIR))
import reference


def read_target(path):
    target = reference.read_case(path)
    command = target["command"]
    if not isinstance(command, list) or not command or not all(
        isinstance(arg, str) and arg for arg in command
    ):
        raise ValueError(f"{path}: command must be a nonempty array of strings")
    env = target.get("env", {})
    if not isinstance(env, dict) or not all(
        isinstance(key, str) and isinstance(value, str) for key, value in env.items()
    ):
        raise ValueError(f"{path}: env must map strings to strings")
    return command, env


def read_expected(catalog, manifest, selected):
    entries = {entry["case"]: entry for entry in manifest["cases"]}
    expected = {}
    for name in selected:
        case = reference.read_case(reference.case_file(REFERENCE_DIR, entries[name]))
        checkpoints = {}
        for checkpoint, path in catalog[name].items():
            value = case
            for key in path:
                value = value[key]
            if value is None:
                raise ValueError(f"{name}: frozen checkpoint {checkpoint} is missing")
            checkpoints[checkpoint] = value
        expected[name] = checkpoints
    return expected


def run_case(target, case, expected, run_dir, tolerance, timeout):
    command, env = target
    run_dir.mkdir(parents=True)
    output = run_dir / "result.json"
    log = run_dir / "adapter.log"
    record = {"case": case, "output": str(output), "log": str(log)}
    try:
        with log.open("w", encoding="utf-8") as stream:
            subprocess.run(
                [*command, case, str(output)],
                env={**os.environ, **env},
                stdout=stream,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=True,
            )
        run = reference.read_case(output)
        if run["schema_version"] != 1 or run["case"] != case:
            raise ValueError("adapter returned the wrong result schema or case")
        if not isinstance(run["implementation"], dict) or not run["implementation"]:
            raise ValueError("adapter omitted implementation metadata")
        observed = run["checkpoints"]
        if not isinstance(observed, dict) or set(observed) != set(expected):
            raise ValueError("adapter returned a different set of checkpoints")
        differences = {}
        for name, value in expected.items():
            mismatch = reference.differences(
                observed[name], value, tolerance, path=name, nan_is_na=False
            )
            if mismatch:
                differences[name] = mismatch
        record.update(
            implementation=run["implementation"],
            status="discrepancy" if differences else "pass",
            differences=differences,
        )
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as error:
        record.update(status="execution_failed", error=str(error))
    return record


def main():
    catalog = reference.read_case(Path(__file__).with_name("cases.json"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--case", choices=catalog, action="append")
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--timeout", type=float, default=120, help="seconds per case")
    args = parser.parse_args()
    if not math.isfinite(args.tolerance) or args.tolerance < 0:
        parser.error("--tolerance must be finite and nonnegative")
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("--timeout must be finite and positive")

    try:
        targets = {"baseline": read_target(args.baseline), "candidate": read_target(args.candidate)}
        manifest = reference.read_manifest(REFERENCE_DIR)
        selected = list(dict.fromkeys(args.case or catalog))
        expected = read_expected(catalog, manifest, selected)
        out = args.out.resolve()
        out.mkdir(parents=True)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))

    records = {}
    for label, target in targets.items():
        records[label] = [
            run_case(target, name, expected[name], out / label / name, args.tolerance, args.timeout)
            for name in selected
        ]
        for result in records[label]:
            print(f"{label} {result['case']}: {result['status']}")
    report = {
        "reference_version": manifest["sceptre_version"],
        "reference_commit": manifest["sceptre_commit"],
        "manifest_sha256": hashlib.sha256((REFERENCE_DIR / "manifest.json").read_bytes()).hexdigest(),
        "catalog_sha256": hashlib.sha256(Path(__file__).with_name("cases.json").read_bytes()).hexdigest(),
        "tolerance": args.tolerance,
        "runs": records,
    }
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return int(any(result["status"] != "pass" for results in records.values() for result in results))


if __name__ == "__main__":
    sys.exit(main())
