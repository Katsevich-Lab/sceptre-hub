"""Write mirror-data.js, the data of the site's mirror list page, from mirror.json and a check report.

Usage: python3 build_page_data.py [--report report-v0.6.0.txt] [--checked NAME SHORT] [--out mirror-data.js]

The page names the checked pysceptre by its version in the report ("pysceptre
v0.6.0", short "v0.6.0") unless --checked gives a name and a short form.
Standard library only. site/build.sh and preview.py run it; overview.qmd and
mirror.js show the data.
"""

import argparse
import json
import re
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


def checked_name(header):
    """The checked pysceptre's name and short form, from the version in the report's module line."""
    module = next((line for line in header if line.startswith("module:")), "")
    m = re.search(r"\bv?(\d+\.\d+\.\d+\S*?)[,)\s]", module + " ")
    return (f"pysceptre v{m.group(1)}", f"v{m.group(1)}") if m else ("the checked pysceptre", "checked")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mirror", default=str(HERE / "mirror.json"))
    parser.add_argument("--report", default=str(HERE / "report-v0.6.0.txt"))
    parser.add_argument("--checked", nargs=2, metavar=("NAME", "SHORT"),
                        help='how the page names the checked pysceptre, for example "your pysceptre" "yours"')
    parser.add_argument("--out", default=str(HERE / "mirror-data.js"))
    args = parser.parse_args(argv)

    mirror = json.loads(Path(args.mirror).read_text())
    header, results, extras = parse_report(Path(args.report).read_text())
    data = {
        "mirror": mirror,
        "report": {"header": header, "results": results, "extras": extras,
                   "file": Path(args.report).name},
        "checked": dict(zip(("name", "short"), args.checked or checked_name(header))),
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    Path(args.out).write_text(f"window.MIRROR = {payload};\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
