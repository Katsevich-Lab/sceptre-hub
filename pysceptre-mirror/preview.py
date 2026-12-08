#!/usr/bin/env python3
"""Show the mirror list page for your own pysceptre: its signatures and results checked against sceptre's.

Usage: python preview.py [--group 1|2|all] [--extdata DIR] [--out DIR] [--no-open]

Run it with the Python that has your pysceptre installed, for example an
editable install in your virtual environment:

    /path/to/pysceptre/.venv/bin/python /path/to/sceptre-hub/pysceptre-mirror/preview.py

It checks that pysceptre's signatures with check_signatures.py, replays the
reference results (../reference-results) against it with check_results.py,
writes the page's data from the two JSON reports, renders the page with Quarto
and opens it in your browser. After a
change to pysceptre, run it again and reload the page. The page says which
branch and commit it checked, and whether there were uncommitted changes.

Needs Quarto on PATH. Writes only to the output folder, by default _preview/
next to this script (not committed).
"""

import argparse
import json
import shutil
import subprocess
import sys
import webbrowser
from pathlib import Path

from check_results import module_source

HERE = Path(__file__).resolve().parent
PAGE_FILES = ["overview.qmd", "mirror.js", "mirror.css"]


def describe(module):
    """Where the checked pysceptre comes from: its git branch and commit, if it is a checkout."""
    source = module_source(module)
    if source is None:
        raise SystemExit(f"{module} is not importable with {sys.executable}: run this script with the Python "
                         f"that has your {module} installed.")
    if source["commit"] is None:
        return f"installed at {source['location']}"
    return f"{source['branch']} @ {source['commit']}" + (
        ", with uncommitted changes" if source["uncommitted_changes"] else "")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--group", choices=["1", "2", "all"], default="1")
    parser.add_argument("--module", default="pysceptre")
    parser.add_argument("--extdata", metavar="DIR",
                        help="sceptre's inst/extdata folder, to replay the cases that import files")
    parser.add_argument("--out", default=str(HERE / "_preview"), help="folder for the page (default: _preview/ here)")
    parser.add_argument("--no-open", action="store_true", help="do not open the page in a browser")
    args = parser.parse_args(argv)
    if shutil.which("quarto") is None:
        raise SystemExit("Quarto is not on PATH: install it from https://quarto.org.")

    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for name in PAGE_FILES:
        shutil.copy2(HERE / name, out / name)

    # 1 means something is missing or mismatched, which is what the page is for
    label = "local, " + describe(args.module)
    report = out / "report.json"
    report.unlink(missing_ok=True)
    check = subprocess.run([sys.executable, str(HERE / "check_signatures.py"), "--group", args.group,
                            "--module", args.module, "--label", label, "--json", str(report)],
                           capture_output=True, text=True)
    if check.returncode not in (0, 1) or not report.exists():
        sys.stderr.write(check.stderr)
        raise SystemExit("check_signatures.py failed.")

    # the same pysceptre, replayed on the reference cases; 1 means a call disagrees
    results = out / "results.json"
    results.unlink(missing_ok=True)
    replay = subprocess.run([sys.executable, str(HERE / "check_results.py"), "--module", args.module,
                             "--signatures", str(report), "--label", label, "--json", str(results),
                             *(["--extdata", args.extdata] if args.extdata else [])],
                            capture_output=True, text=True)
    if replay.returncode not in (0, 1) or not results.exists():
        sys.stderr.write(replay.stderr)
        raise SystemExit("check_results.py failed.")

    subprocess.run([sys.executable, str(HERE / "build_page_data.py"), "--report", str(report),
                    "--results", str(results),
                    "--checked", "your pysceptre", "yours", "--out", str(out / "mirror-data.js")],
                   check=True, stdout=subprocess.DEVNULL)
    render = subprocess.run(["quarto", "render", "overview.qmd", "-M", "theme:cosmo"], cwd=out,
                            capture_output=True, text=True)
    if render.returncode != 0:
        sys.stderr.write(render.stderr)
        raise SystemExit("Quarto could not render the page.")

    page = out / "overview.html"
    summary = json.loads(report.read_text())["summary_line"]
    replayed = next(line for line in replay.stdout.splitlines() if line.startswith("summary:"))
    print(f"pysceptre {label}\n{summary}\nresults {replayed}\npage: {page}")
    if not args.no_open:
        webbrowser.open(page.as_uri())


if __name__ == "__main__":
    main()
