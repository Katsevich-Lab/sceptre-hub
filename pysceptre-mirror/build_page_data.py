"""Write mirror-data.js, the data of the site's mirror list page, from mirror.json and a check report.

Usage: python3 build_page_data.py [--report report-v0.6.0.txt] [--reference DIR]
                                  [--results results-v0.6.0.json] [--checked NAME SHORT]
                                  [--out mirror-data.js]

The report is check_signatures.py's text output, or its --json output (a
.json file). The page names the checked pysceptre by its version in the report
("pysceptre v0.6.0", short "v0.6.0") unless --checked gives a name and a short
form. From the reference results' manifest (--reference, by default
../reference-results) it adds, per function, the recorded cases that call it
and an `agreement` entry: its entry in check_results.py's JSON report
(--results), or null without one.
Standard library only. site/build.sh and preview.py run it; overview.qmd and
mirror.js show the data.
"""

import argparse
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

SECTIONS = {
    "MISSING": "missing",
    "ARGUMENT MISMATCH": "argument mismatch",
    "DEFAULT MISMATCH": "default mismatch",
    "PRESENT": "matching",
    "NOT CHECKED": "not checked",
}


def parse_report(text):
    """Return (header lines, {python name: {"status": [...], "details": [...]}}, extra Python functions)."""
    header, results, extras = [], {}, []
    section, current = None, None
    for line in text.splitlines():
        head = re.match(r"^([A-Z]\S.*?) \((\d+)\)$", line)
        if head:
            name = head.group(1)
            section = "extras" if name.startswith("INFO") else SECTIONS.get(name)
            current = None
            continue
        if section is None:
            if line.strip():
                header.append(line.strip())
            continue
        if line.startswith("      ") and current:
            results[current]["details"].append(line.strip())
        elif line.startswith("  ") and line.strip():
            name = re.sub(r" \(R [^)]*\)$", "", line.strip())
            if section == "extras":
                extras.append(name)
                continue
            current = name
            entry = results.setdefault(name, {"status": [], "details": []})
            entry["status"].append(section)
    return header, results, extras


def results_from_json(report):
    """parse_report()'s (header, results, extras) from a JSON report of check_signatures.py."""
    header = report["header"] + [report["summary_line"]]
    results = {}
    for fn in report["functions"]:
        info = [f"info    : {p}" for p in fn["info"]]
        args = [f"argument: {p}" for p in fn["argument_problems"]]
        defaults = [f"default : {p}" for p in fn["default_problems"]]
        status = fn["status"]
        if status == "argument mismatch":
            entry = {"status": [status], "details": args + info}
            if defaults:
                entry["status"].append("default mismatch")
                entry["details"] += defaults
        elif status == "default mismatch":
            entry = {"status": [status], "details": defaults + info}
        elif status == "not checked":
            entry = {"status": [status], "details": []}
        else:
            entry = {"status": [status], "details": info}
        results[fn["python_name"]] = entry
    extras = report["extras"] + [f"{f['python_name']} exists although it is marked {f['status']}"
                                 for f in report["present_not_ported"]]
    return header, results, extras


def read_report(path):
    text = Path(path).read_text()
    if Path(path).suffix == ".json":
        return results_from_json(json.loads(text))
    return parse_report(text)


def coverage(mirror, folder):
    """Per mirrored function (by R name), the recorded cases that call it; None without a manifest."""
    manifest = Path(folder) / "manifest.json"
    if not manifest.exists():
        return None
    data = json.loads(manifest.read_text())
    cases = [c for c in data["cases"] if c["functions_called"] or c["getters_called"]]
    functions = {}
    for fn in mirror["functions"]:
        name = fn["r_name"]
        called = [c["case"] for c in cases if name in c["functions_called"] or name in c["getters_called"]]
        functions[name] = {"cases": called, "agreement": None}
    return {"format": data.get("format"), "sceptre_version": data.get("sceptre_version"),
            "sceptre_commit": data.get("sceptre_commit"), "n_cases": len(cases), "files": {c["case"]: c.get("file") for c in cases}, "functions": functions}


def add_results(reference, path):
    """Fill each function's `agreement` from check_results.py's JSON report."""
    report = json.loads(Path(path).read_text())
    recorded = report["reference"]["sceptre_commit"]
    if reference.get("sceptre_commit") and recorded != reference["sceptre_commit"]:
        print(f"warning: {Path(path).name} replayed the cases of sceptre commit {recorded}, "
              f"not those of the reference results here ({reference['sceptre_commit']})", file=sys.stderr)
    for name, entry in reference["functions"].items():
        entry["agreement"] = report["functions"].get(name)
    reference["results"] = {"file": Path(path).name, "signatures": report["signatures"],
                            "tolerance": report["tolerance"], "summary": report["summary"],
                            "random_draws_note": report["random_draws"]["note"]}


def checked_name(header):
    """The checked pysceptre's name and short form, from the version in the report's module line."""
    module = next((line for line in header if line.startswith("module:")), "")
    m = re.search(r"\bv?(\d+\.\d+\.\d+\S*?)[,)\s]", module + " ")
    return (f"pysceptre v{m.group(1)}", f"v{m.group(1)}") if m else ("the checked pysceptre", "checked")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mirror", default=str(HERE / "mirror.json"))
    parser.add_argument("--report", default=str(HERE / "report-v0.6.0.txt"))
    parser.add_argument("--reference", default=str(HERE.parent / "reference-results"),
                        help="folder of the reference results (default: ../reference-results)")
    parser.add_argument("--results", default=str(HERE / "results-v0.6.0.json"),
                        help="check_results.py's JSON report (default: results-v0.6.0.json); '' for none")
    parser.add_argument("--checked", nargs=2, metavar=("NAME", "SHORT"),
                        help='how the page names the checked pysceptre, for example "your pysceptre" "yours"')
    parser.add_argument("--out", default=str(HERE / "mirror-data.js"))
    args = parser.parse_args(argv)

    mirror = json.loads(Path(args.mirror).read_text())
    header, results, extras = read_report(args.report)
    data = {
        "mirror": mirror,
        "report": {"header": header, "results": results, "extras": extras,
                   "file": Path(args.report).name},
        "checked": dict(zip(("name", "short"), args.checked or checked_name(header))),
        "reference": coverage(mirror, args.reference),
    }
    if args.results and data["reference"] is not None:
        add_results(data["reference"], args.results)
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    Path(args.out).write_text(f"window.MIRROR = {payload};\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
