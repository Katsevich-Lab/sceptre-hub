#!/usr/bin/env python3
"""Show the mirror list page for your own pysceptre: its signatures checked against the list.

Usage: python preview.py [--group 1|2|all] [--out DIR] [--no-open]

Run it with the Python that has your pysceptre installed, for example an
editable install in your virtual environment:

    /path/to/pysceptre/.venv/bin/python /path/to/sceptre-hub/pysceptre-mirror/preview.py

It checks that pysceptre with check_signatures.py, writes the page's data from
the JSON report and the reference results' manifest (../reference-results),
renders the page with Quarto and opens it in your browser. After a
change to pysceptre, run it again and reload the page. The page says which
branch and commit it checked, and whether there were uncommitted changes.

Needs Quarto on PATH. Writes only to the output folder, by default _preview/
next to this script (not committed).
"""

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import webbrowser
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGE_FILES = ["overview.qmd", "mirror.js", "mirror.css"]


def git(folder, *args):
    out = subprocess.run(["git", "-C", str(folder), *args], capture_output=True, text=True)
    return out.stdout.strip() if out.returncode == 0 else None


def describe(module):
    """Where the checked pysceptre comes from: its git branch and commit, if it is a checkout."""
    spec = importlib.util.find_spec(module)
    if spec is None or not spec.origin:
        raise SystemExit(f"{module} is not importable with {sys.executable}: run this script with the Python "
                         f"that has your {module} installed.")
    folder = Path(spec.origin).parent
    commit = git(folder, "rev-parse", "--short", "HEAD")
    if commit is None:
        return f"installed at {folder}"
    branch = git(folder, "rev-parse", "--abbrev-ref", "HEAD")
    changed = git(folder, "status", "--porcelain", "--untracked-files=no")
    return f"{branch} @ {commit}" + (", with uncommitted changes" if changed else "")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--group", choices=["1", "2", "all"], default="1")
    parser.add_argument("--module", default="pysceptre")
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

    subprocess.run([sys.executable, str(HERE / "build_page_data.py"), "--report", str(report),
                    "--checked", "your pysceptre", "yours", "--out", str(out / "mirror-data.js")],
                   check=True, stdout=subprocess.DEVNULL)
    render = subprocess.run(["quarto", "render", "overview.qmd", "-M", "theme:cosmo"], cwd=out,
                            capture_output=True, text=True)
    if render.returncode != 0:
        sys.stderr.write(render.stderr)
        raise SystemExit("Quarto could not render the page.")

    page = out / "overview.html"
    summary = json.loads(report.read_text())["summary_line"]
    print(f"pysceptre {label}\n{summary}\npage: {page}")
    if not args.no_open:
        webbrowser.open(page.as_uri())


if __name__ == "__main__":
    main()
