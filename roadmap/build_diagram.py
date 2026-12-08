"""Draw the roadmap's work plan: the steps, their dependencies and a rough timeline.

Usage: python3 roadmap/build_diagram.py [--svg roadmap/work-plan.svg] [--fragment PATH]

The steps, what each covers, when it is done and what it needs are listed below;
everything else is computed. Columns come from the dependencies (the longest
chain), unless fixed by hand; vertical positions are set by hand. An arrow runs
from a step to one that cannot start without it.

Each step has an issue in sceptre-hub (ISSUES), and a click on a step opens it.
--svg writes the drawing that ROADMAP.md shows; each step's details are its
tooltip. --fragment writes the same drawing as an HTML block for the site, with
the details shown on hover. Standard library only.
"""

import argparse
import html
import textwrap
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ISSUE_URL = "https://github.com/Katsevich-Lab/sceptre-hub/issues/{}"

# kind of step: fill, outline, legend name
KINDS = {"F": ("#F1EFE8", "#5F5E5A", "Shared"), "R": ("#E6F1FB", "#185FA5", "R package"),
         "P": ("#EAF3DE", "#3B6D11", "Python package"), "N": ("#EEEDFE", "#534AB7", "Pipeline")}

# id: (label, corner tag); the first letter of the id is its kind
STEPS = {
    "F1": ("Record reference results from sceptre 0.99.1", ""),
    "F2": ("Settle the data format, draft the analysis format", ""),
    "F3": ("List what pysceptre mirrors", ""),
    "R3": ("Move sceptre to the new formats; address Bioc review", "R"),
    "PA": ("Port the in-memory workflow to pysceptre", "Py"),
    "R8": ("Speed up fitting and resampling in sceptre", "R"),
    "N1": ("Move the pipeline to the new formats and sceptre", "Nf"),
    "RD": ("Update the book for the new sceptre", "R"),
    "PB": ("Port the file-based functions to pysceptre", "Py"),
    "P9": ("Add GPU support to pysceptre", "Py"),
    "ND": ("Update the book's pipeline chapters", "Nf"),
    "RB": ("Submit sceptre to Bioconductor", "R"),
    "PD": ("Add pysceptre to the book", "Py"),
}
# id: the step's issue in sceptre-hub
ISSUES = {"F2": 16, "F1": 17, "F3": 18, "R3": 19, "PA": 20, "RB": 21, "N1": 22,
          "RD": 23, "PB": 24, "R8": 25, "ND": 26, "PD": 27, "P9": 28}
# id: (what it covers, done when)
DETAILS = {
    "F1": ("Land the frozen-behaviour suite: 32 cases recorded from 0.99.1, and the snapshot of the exported functions with their arguments and defaults. Add runs with counts in .odm files, the intermediate tables Python needs to match, a pipeline run, and a dataset above 1,000 cells.",
           "Recording twice gives identical results, and the suite runs in CI on every R pull request."),
    "F2": ("Settle the hub data file format (Dec 8). Agree a starting version of the analysis format, which may change as R and Python are written.",
           "Both validators pass on the reference files, and reading one back gives the same counts, covariates and guide table as a 0.99.1 import."),
    "F3": ("The list of R's exported functions that pysceptre ports, with their arguments and defaults, plus a short list of exceptions with reasons: the ondisc compatibility pieces, R-only conventions with a Python counterpart (BPPARAM and n_jobs, SingleCellExperiment and MuData, S4 print and plot methods). Parse import is ported. write_outputs_to_directory is expected to give way to analysis folders. Functions only pysceptre has are its maintainer's call. The pipeline's internals are not exported, so they are out.",
           "The list exists for both port groups: final for the first, planned signatures for the second, which become final when the R update fixes them and the list is rebuilt from its snapshot. A signature check compares pysceptre with it."),
    "R3": ("SingleCellExperiment inside the object; seed and BiocParallel; input checks and the result-changing fixes chosen; reading the data file; importers writing it; counts on disk in it, the CRT included; writing and reading analysis folders; ondisc deprecated, with converters for old data; the vignette and DESCRIPTION. Speed is not the goal here.",
           "With seed = 4, reference results unchanged, or each change recorded and accepted; every change to the exported functions visible in the snapshot and approved; speed and memory measured against 0.99.1."),
    "PA": ("The parts of sceptre the R update leaves alone, with the same names, arguments, defaults and results: the analysis object; set_analysis_parameters, assign_grnas, run_qc and the three analyses; the pair constructors cis, trans and positive-control; the five accessors; the plots and print. Import from matrices in memory, so there is something to analyse. parallel and n_processors become n_jobs. Needs neither format.",
           "The signature check passes for these functions, and results equal the 0.99.1 reference results within the agreed tolerance."),
    "R8": ("Faster model fitting and resampling in R.",
           "Results unchanged within the agreed tolerance on every reference setting, and faster than 0.99.1 on one machine."),
    "N1": ("The pipeline reads the data file, calls sceptre's exported functions instead of its internals, and writes analysis folders, result tables and plots.",
           "The same data file and settings give the same result tables as the R package, and the analysis folder passes the validator."),
    "RD": ("The book updated to the new sceptre: the data file, SingleCellExperiment import, the seed, BPPARAM, on-disk analysis, and moving from ondisc.",
           "The book builds and every chunk runs."),
    "PB": ("The parts that depend on the formats or the R update: reading the data file and keeping counts on disk in it; importers writing it (10x, Parse, and MuData where R takes a SingleCellExperiment); saving and reading analysis folders (read_sceptre_object, write_sceptre_object, write_outputs_to_directory); the seed; and any result-changing fixes from the R update. ondisc is never ported.",
           "The signature check passes in full against the updated sceptre, and the same data file and settings give the same result tables as R within the agreed tolerance."),
    "P9": ("The association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install.",
           "GPU results match CPU results from the same seed within tolerance."),
    "ND": ("The book's pipeline chapters updated to the data file and the new pipeline.",
           "The book builds and the examples run."),
    "RB": ("Submit sceptre to Bioconductor once the reviewer's points are met, ondisc is deprecated and the updated pipeline runs on it, so the released package supports the pipeline. Bioconductor reviews only the documentation shipped with the package, so the book is not part of it.",
           "BiocCheck and R CMD check pass against Bioconductor devel on four platforms."),
    "PD": ("pysceptre beside sceptre in the book: the same steps in Python.",
           "The book builds and every chunk runs."),
}
# (step, a step it needs)
NEEDS = [
    ("R3", "F1"), ("R3", "F2"), ("PA", "F1"), ("PA", "F3"),
    ("N1", "R3"), ("RB", "R3"), ("RD", "R3"), ("PB", "R3"), ("PB", "PA"),
    ("ND", "N1"), ("PD", "PB"), ("PD", "RD"), ("R8", "R3"), ("P9", "PB"),
]
# needs between two steps in the same column, drawn as a short vertical arrow
NEEDS_SAME_COLUMN = [("RB", "N1")]
FIXED_COLUMN = {"RB": 2, "R8": 3, "P9": 3, "PD": 3, "ND": 3}
# vertical position of each step, in rows
ROW = {
    "F2": 1, "F1": 2, "F3": 3,
    "R3": 1, "PA": 3,
    "RB": 0, "N1": 1, "RD": 2, "PB": 3,
    "R8": -0.85, "ND": 1, "PD": 2, "P9": 3,
}
# a row where a long arrow runs, when the nearest gap is not the clearest
CHANNEL = {("R8", "R3"): -0.85}
# rough timeline: label, first column, last column
TIMELINE = [("Dec 7–8", 0, 0), ("Dec 8–31", 1, 1), ("January", 2, 2), ("February", 3, 3)]

W, H, PITCH, X0, ROWP = 230, 62, 310, 20, 88
FONT, WRAP = 14, 30
ARROW = "#666666"


def layout():
    need = defaultdict(list)
    for a, b in NEEDS:
        need[a].append(b)
    column = {}

    def col(n):
        if n not in column:
            column[n] = FIXED_COLUMN.get(n, 1 + max((col(m) for m in need[n]), default=-1))
        return column[n]
    for n in STEPS:
        col(n)
    for a, b in NEEDS:
        assert column[a] > column[b], (a, b)
    for a, b in NEEDS_SAME_COLUMN:
        assert column[a] == column[b], (a, b)
    assert set(ROW) == set(STEPS) == set(DETAILS) == set(ISSUES)
    return column


def draw(id_prefix=""):
    column = layout()
    ncol = max(column.values()) + 1
    top, r0 = 46, min(ROW.values())

    def y(v):
        return top + (v - r0) * ROWP

    def left(c):
        return X0 + c * PITCH
    timeline_y = y(max(ROW.values())) + H / 2 + 26
    legend_y = timeline_y + 48
    height = legend_y + 18
    width = X0 + (ncol - 1) * PITCH + W + 22
    for c in range(ncol):
        ys = sorted(y(ROW[n]) for n in STEPS if column[n] == c)
        assert all(v - u >= H + 12 for u, v in zip(ys, ys[1:])), ("steps overlap in column", c)

    def clear(yy, c):
        return all(abs(yy - y(ROW[n])) > H / 2 + 8 for n in STEPS if column[n] == c)

    # where arrows leave and enter a box: spread along its side
    inc, out = defaultdict(list), defaultdict(list)
    for a, b in NEEDS:
        inc[a].append(b)
        out[b].append(a)

    def spread(n, others):
        yc = y(ROW[n])
        others = sorted(others, key=lambda m: (y(ROW[m]), column[m]))
        k = len(others)
        step = 0 if k == 1 else min(10, (H - 16) / (k - 1))
        return {m: yc + (i - (k - 1) / 2) * step for i, m in enumerate(others)}
    pin = {(s, a): v for a in inc for s, v in spread(a, inc[a]).items()}
    pout = {(b, t): v for b in out for t, v in spread(b, out[b]).items()}

    def s_curve(x1, y1, x2, y2):
        dx = (x2 - x1) / 2
        return f"C{x1+dx:.0f} {y1:.0f} {x2-dx:.0f} {y2:.0f} {x2:.0f} {y2:.0f}"
    gap = PITCH - W
    paths = []
    for a, b in NEEDS:  # an arrow from b to a
        x1, y1, x2, y2 = left(column[b]) + W, pout[(b, a)], left(column[a]), pin[(b, a)]
        if column[a] - column[b] == 1:
            d = f"M{x1:.0f} {y1:.0f}" + s_curve(x1, y1, x2, y2)
        else:
            mids = range(column[b] + 1, column[a])
            cands = sorted({y(v) for v in ROW.values()} | {y(v) + ROWP / 2 for v in ROW.values()} | {y(r0) - ROWP / 2},
                           key=lambda c: abs(c - y1) + abs(c - y2))
            yc = y(CHANNEL[(a, b)]) if (a, b) in CHANNEL else next(c for c in cands if all(clear(c, m) for m in mids))
            xa, xb = x1 + gap, x2 - gap
            d = f"M{x1:.0f} {y1:.0f}" + s_curve(x1, y1, xa, yc) + f"L{xb:.0f} {yc:.0f}" + s_curve(xb, yc, x2, y2)
        paths.append(d)

    esc = html.escape
    marker = f"{id_prefix}arrow"
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
         f'font-family="-apple-system,Helvetica,Arial,sans-serif" role="img" aria-label="The work plan: steps, their dependencies and a rough timeline">',
         f'<defs><marker id="{marker}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
         f'<path d="M0 0L10 5L0 10z" fill="{ARROW}"/></marker></defs>',
         f'<rect width="{width}" height="{height}" fill="#ffffff"/>']
    for d in paths:
        o.append(f'<path d="{d}" fill="none" stroke="#ffffff" stroke-width="6"/>')
        o.append(f'<path d="{d}" fill="none" stroke="{ARROW}" stroke-width="2" marker-end="url(#{marker})"/>')
    for a, b in NEEDS_SAME_COLUMN:
        xm = left(column[a]) + W / 2
        ya, yb = y(ROW[a]), y(ROW[b])
        y_from, y_to = (yb - H / 2, ya + H / 2) if ya < yb else (yb + H / 2, ya - H / 2)
        o.append(f'<path d="M{xm:.0f} {y_from:.0f}L{xm:.0f} {y_to:.0f}" fill="none" stroke="{ARROW}" stroke-width="2" marker-end="url(#{marker})"/>')
    for n, (label, tag) in STEPS.items():
        fill, stroke, _ = KINDS[n[0]]
        x, yc = left(column[n]), y(ROW[n])
        what, done = DETAILS[n]
        o.append(f'<a href="{ISSUE_URL.format(ISSUES[n])}" target="_blank">'
                 f'<g class="step" data-title="{esc(label)}" data-what="{esc(what)}" data-done="{esc(done)}" data-issue="{ISSUES[n]}">'
                 f'<title>{esc(label + ". " + what + " Done when: " + done)}</title>')
        o.append(f'<rect x="{x}" y="{yc-H/2}" width="{W}" height="{H}" rx="5" fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>')
        lines = textwrap.wrap(label, WRAP)
        for i, ln in enumerate(lines):
            ty = yc + 4.5 + (i - (len(lines) - 1) / 2) * 15
            o.append(f'<text x="{x+W/2}" y="{ty:.0f}" text-anchor="middle" font-size="{FONT}" fill="#222">{esc(ln)}</text>')
        o.append(f'<text x="{x+W-4}" y="{yc+H/2-4}" text-anchor="end" font-size="11" font-weight="700" fill="{stroke}">{tag}</text>')
        o.append('</g></a>')
    for k, (label, c0, c1) in enumerate(TIMELINE):
        x0, x1 = max(6, left(c0) - gap / 2 + 3), min(width - 6, left(c1) + W + gap / 2 - 3)
        o.append(f'<rect x="{x0:.0f}" y="{timeline_y}" width="{x1-x0:.0f}" height="26" rx="4" fill="{"#eef0f3" if k % 2 == 0 else "#e2e6eb"}"/>')
        o.append(f'<text x="{(x0+x1)/2:.0f}" y="{timeline_y+17.5}" text-anchor="middle" font-size="13" font-weight="600" fill="#555">{esc(label)}</text>')
    lx = X0
    for fill, stroke, name in KINDS.values():
        o.append(f'<rect x="{lx}" y="{legend_y-11}" width="13" height="13" fill="{fill}" stroke="{stroke}" stroke-width="1.5"/>')
        o.append(f'<text x="{lx+19}" y="{legend_y}" font-size="13" fill="#444">{esc(name)}</text>')
        lx += 19 + 8 * len(name) + 26
    o.append('</svg>')
    return "\n".join(o)


FRAGMENT = """<style>
.work-plan { position: relative; overflow-x: auto; margin: 0.5rem 0 1rem; }
.work-plan svg { display: block; width: 100%; height: auto; min-width: 820px; }
.work-plan .step { cursor: pointer; }
.work-plan a:hover rect, .work-plan a:focus rect { filter: brightness(0.95); }
.work-plan a, .work-plan a text { text-decoration: none; }
.work-plan a:focus { outline: none; }
.work-plan a:focus-visible rect { stroke-width: 3; }
.work-plan-hint { font-size: 0.9rem; color: #6c757d; margin: 0.25rem 0 1rem; }
.work-plan-tip { position: fixed; display: none; max-width: 26rem; background: #fff; border: 1px solid #ced4da; border-radius: 0.5rem;
  box-shadow: 0 4px 14px rgba(0, 0, 0, 0.15); padding: 0.7rem 0.85rem; font-size: 0.88rem; line-height: 1.45; z-index: 1100; }
.work-plan-tip h4 { font-size: 0.95rem; margin: 0 0 0.4rem; }
.work-plan-tip p { margin: 0 0 0.4rem; }
.work-plan-tip p:last-child { margin: 0; }
</style>
<div class="work-plan">
SVG
</div>
<p class="work-plan-hint">Hover over a step for what it covers and when it is done; click it to open its issue.</p>
<div class="work-plan-tip" role="tooltip"></div>
<script>
{
  const tip = document.querySelector(".work-plan-tip");
  const esc = t => { const d = document.createElement("div"); d.textContent = t; return d.innerHTML; };
  function show(g, x, y) {
    tip.innerHTML = "<h4>" + esc(g.dataset.title) + " <small>#" + esc(g.dataset.issue) + "</small></h4><p><strong>Covers</strong> " + esc(g.dataset.what) +
      "</p><p><strong>Done when</strong> " + esc(g.dataset.done) + "</p>";
    tip.style.display = "block";
    place(x, y);
  }
  function place(x, y) {
    const w = tip.offsetWidth, h = tip.offsetHeight;
    let left = x + 16, top = y + 16;
    if (left + w > innerWidth - 8) left = Math.max(8, x - w - 16);
    if (top + h > innerHeight - 8) top = Math.max(8, innerHeight - h - 8);
    tip.style.left = left + "px"; tip.style.top = top + "px";
  }
  function hide() { tip.style.display = "none"; }
  document.querySelectorAll(".work-plan .step").forEach(g => {
    const a = g.parentNode;
    g.querySelector("title")?.remove();
    g.addEventListener("mouseenter", e => show(g, e.clientX, e.clientY));
    g.addEventListener("mousemove", e => place(e.clientX, e.clientY));
    g.addEventListener("mouseleave", hide);
    a.addEventListener("focus", () => { const r = g.getBoundingClientRect(); show(g, r.right, r.top); });
    a.addEventListener("blur", hide);
  });
  addEventListener("scroll", hide, {passive: true});
}
</script>
"""


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--svg", default=str(HERE / "work-plan.svg"))
    parser.add_argument("--fragment", default=None, help="also write the drawing as an HTML block for the site")
    args = parser.parse_args(argv)
    Path(args.svg).write_text(draw() + "\n")
    if args.fragment:
        Path(args.fragment).write_text(FRAGMENT.replace("SVG", draw("work-plan-")))


if __name__ == "__main__":
    main()
