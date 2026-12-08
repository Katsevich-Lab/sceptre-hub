"""Build mirror.html, a browsable view of the mirror list, from mirror.json and a check report.

Usage: python3 build_page.py [--report report-v0.6.0.txt] [--out mirror.html]

Standard library only. The page is one self-contained HTML file with the data embedded.
"""

import argparse
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "page-template.html"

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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mirror", default=str(HERE / "mirror.json"))
    parser.add_argument("--report", default=str(HERE / "report-v0.6.0.txt"))
    parser.add_argument("--out", default=str(HERE / "mirror.html"))
    args = parser.parse_args(argv)

    mirror = json.loads(Path(args.mirror).read_text())
    header, results, extras = parse_report(Path(args.report).read_text())
    data = {
        "mirror": mirror,
        "report": {"header": header, "results": results, "extras": extras,
                   "file": Path(args.report).name},
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = TEMPLATE.read_text().replace("/*DATA*/null", payload)
    Path(args.out).write_text(page)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
