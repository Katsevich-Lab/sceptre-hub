"""Draw the roadmap's work plan from its issues: the steps, their dependencies and a timeline.

Usage: python3 roadmap/build_diagram.py --fragment PATH [--svg PATH] [--data FILE]

Each step of the work plan is an issue in sceptre-hub labelled "work plan", and
the issues are the only place the plan is written: the title names the step,
the body says what it covers and when it is done, a label says where it lands
(shared, R package, Python package, pipeline), the milestone is its month, and
its blocked-by links are the steps it needs, and its Status in the work plan
project (Todo, In Progress, Done) is its status; its "Goals it serves" names
goals in the table of ROADMAP.md, whose Type says if a goal's deadline is hard
or soft. This script reads them with the
GitHub CLI (gh) and draws them. All it adds is layout: the row of each step
(ROW) and, where the nearest gap is not the clearest, the row a long arrow runs
in (CHANNEL). A new step needs a row here before the diagram can be drawn.

Columns are the milestones, in order of due date. An arrow runs from a step to
one that cannot start without it: left to right, or straight up or down
between two steps of the same month. Each box shows its status in its top
right corner, with GitHub's colours, and a step that serves only goals with
soft deadlines has a dashed border. Steps closed as completed are done
whatever their Status; steps closed as not planned are left out. Reading the
project needs a token that can read organization projects; without one, every
open step is drawn as to do and a warning is printed.

--fragment writes an HTML block for the site, whose steps show their details on
hover and open their issues on click. --svg writes the drawing alone, for a
preview. --data reads a saved answer of the query instead of asking GitHub.
Standard library only, besides gh.
"""

import argparse
import html
import json
import re
import subprocess
import sys
import textwrap
from collections import defaultdict
from pathlib import Path

REPO_OWNER, REPO_NAME, LABEL = "Katsevich-Lab", "sceptre-hub", "work plan"
ROADMAP = Path(__file__).resolve().parent.parent / "ROADMAP.md"
PROJECT = 10  # the work plan project, whose Status field holds each step's status

# label: kind of step (fill, outline, legend name, corner tag)
KINDS = {"shared": ("#F1EFE8", "#5F5E5A", "Shared", ""),
         "R package": ("#E6F1FB", "#185FA5", "R package", "R"),
         "Python package": ("#EAF3DE", "#3B6D11", "Python package", "Py"),
         "pipeline": ("#EEEDFE", "#534AB7", "Pipeline", "Nf")}

# issue number: vertical position of the step, in rows
ROW = {16: 1, 17: 2, 18: 3,
       19: 1, 20: 3,
       29: 0, 22: 1, 23: 2, 24: 3, 30: 4,
       25: -0.85, 21: 0, 26: 1, 27: 2, 28: 3, 31: 4}
# (step, step it needs): the row its arrow runs in
CHANNEL = {(25, 19): -0.85}

W, H, PITCH, X0, ROWP = 230, 62, 310, 20, 88
FONT, WRAP = 14, 30
ARROW = "#666666"

# status: (legend name, colour), the colours GitHub gives the three statuses
STATUS = {"todo": ("To do", "#59636e"), "doing": ("In progress", "#9a6700"), "done": ("Done", "#8250df")}
STATUS_NAMES = {"Todo": "todo", "In Progress": "doing", "Done": "done"}

QUERY = """query($owner: String!, $name: String!, $label: String!) {
  repository(owner: $owner, name: $name) {
    issues(first: 100, labels: [$label], states: [OPEN, CLOSED]) {
      nodes { number title body url state stateReason
        milestone { title dueOn }
        labels(first: 20) { nodes { name } }
        blockedBy(first: 50) { nodes { number repository { nameWithOwner } } } } } } }"""


STATUS_QUERY = """query($owner: String!, $name: String!, $label: String!) {
  repository(owner: $owner, name: $name) {
    issues(first: 100, labels: [$label], states: [OPEN, CLOSED]) {
      nodes { number
        projectItems(first: 20) { nodes { project { number }
          status: fieldValueByName(name: "Status") { ... on ProjectV2ItemFieldSingleSelectValue { name } } } } } } } }"""


def graphql(query):
    return subprocess.run(["gh", "api", "graphql", "-f", f"query={query}", "-F", f"owner={REPO_OWNER}",
                           "-F", f"name={REPO_NAME}", "-F", f"label={LABEL}"],
                          check=True, capture_output=True, text=True).stdout


def fetch():
    """The issues, each with its Status in the project where the token can read it."""
    answer = json.loads(graphql(QUERY))
    try:
        found = json.loads(graphql(STATUS_QUERY))["data"]["repository"]["issues"]["nodes"]
    except (subprocess.CalledProcessError, KeyError, TypeError) as e:
        print("warning: could not read the work plan project, so open steps are drawn as to do:",
              getattr(e, "stderr", "") or e, file=sys.stderr)
        return answer
    status = {i["number"]: (v["status"] or {}).get("name")
              for i in found for v in i["projectItems"]["nodes"] if v["project"]["number"] == PROJECT}
    if not status:  # a token that cannot read the project sees no project items, without an error
        print("warning: no step is in the work plan project as this token sees it, so open steps are drawn as to do",
              file=sys.stderr)
    for i in answer["data"]["repository"]["issues"]["nodes"]:
        i["status"] = status.get(i["number"])
    return answer


def section(body, name):
    m = re.search(r"\*\*" + re.escape(name) + r"\.\*\*\s*(.*?)(?:\n\s*\n|$)", body or "", re.S)
    return " ".join(m.group(1).split()) if m else ""


def goal_types(text):
    """Goal name: its deadline type (hard or soft), from the goals table of ROADMAP.md."""
    rows = [[c.strip() for c in line.strip().strip("|").split("|")] for line in text.splitlines()
            if line.startswith("|")]
    header = next(r for r in rows if r[0] == "Goal")
    col = header.index("Type")
    return {r[0].strip("*"): r[col].lower() for r in rows if r[0].startswith("**")}


def read_plan(answer, types):
    """The steps, the milestones in order, and the dependencies between steps."""
    nodes = answer["data"]["repository"]["issues"]["nodes"]
    steps = {}
    for i in nodes:
        if i["state"] == "CLOSED" and i["stateReason"] != "COMPLETED":
            continue
        kinds = [l["name"] for l in i["labels"]["nodes"] if l["name"] in KINDS]
        problems = []
        if len(kinds) != 1:
            problems.append("exactly one of the labels " + ", ".join(KINDS))
        if not i["milestone"]:
            problems.append("a milestone (its month)")
        if i["number"] not in ROW:
            problems.append(f"a row in ROW of roadmap/build_diagram.py")
        goals = [g.strip() for g in section(i["body"], "Goals it serves").split(";") if g.strip()]
        unknown = [g for g in goals if g not in types]
        if not goals or unknown:
            problems.append("goals it serves named as in the table of ROADMAP.md"
                            + (f" (not there: {', '.join(unknown)})" if unknown else ""))
        if problems:
            raise SystemExit(f"Step #{i['number']} ({i['title']}) needs " + " and ".join(problems) + ".")
        done = i["state"] == "CLOSED"
        steps[i["number"]] = {
            "title": i["title"], "url": i["url"], "kind": kinds[0], "done": done,
            "status": "done" if done else STATUS_NAMES.get(i.get("status"), "todo"),
            "soft": all(types[g] == "soft" for g in goals),
            "milestone": (i["milestone"]["dueOn"] or "", i["milestone"]["title"]),
            "covers": section(i["body"], "Covers"), "done_when": section(i["body"], "Done when"),
            "needs": [b["number"] for b in i["blockedBy"]["nodes"]
                      if b["repository"]["nameWithOwner"] == f"{REPO_OWNER}/{REPO_NAME}"]}
    months = sorted({s["milestone"] for s in steps.values()})
    column = {n: months.index(s["milestone"]) for n, s in steps.items()}
    needs, same = [], []
    for n, s in steps.items():
        for b in s["needs"]:
            if b not in steps:
                continue
            if column[b] > column[n]:
                raise SystemExit(f"Step #{n} needs #{b}, which is due in a later month.")
            (same if column[b] == column[n] else needs).append((n, b))
    for n, b in same:
        lo, hi = sorted((ROW[n], ROW[b]))
        if any(column[m] == column[n] and lo < ROW[m] < hi for m in steps):
            raise SystemExit(f"Steps #{n} and #{b} are in the same month with a step between them: move one in ROW.")
    return steps, [t for _, t in months], column, needs, same


def draw(plan, id_prefix=""):
    steps, months, column, needs, same = plan
    rows = {n: ROW[n] for n in steps}
    ncol = len(months)
    top, r0 = 46, min(rows.values())

    def y(v):
        return top + (v - r0) * ROWP

    def left(c):
        return X0 + c * PITCH
    timeline_y = y(max(rows.values())) + H / 2 + 26
    height = timeline_y + 26 + 8
    width = X0 + (ncol - 1) * PITCH + W + 22
    for c in range(ncol):
        ys = sorted(y(rows[n]) for n in steps if column[n] == c)
        if not all(v - u >= H + 12 for u, v in zip(ys, ys[1:])):
            raise SystemExit(f"Steps overlap in {months[c]}: spread them out in ROW.")

    def clear(yy, c):
        return all(abs(yy - y(rows[n])) > H / 2 + 8 for n in steps if column[n] == c)

    # where arrows leave and enter a box: spread along its side
    inc, out = defaultdict(list), defaultdict(list)
    for a, b in needs:
        inc[a].append(b)
        out[b].append(a)

    def spread(n, others):
        yc = y(rows[n])
        others = sorted(others, key=lambda m: (y(rows[m]), column[m]))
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
    for a, b in needs:  # an arrow from b to a
        x1, y1, x2, y2 = left(column[b]) + W, pout[(b, a)], left(column[a]), pin[(b, a)]
        if column[a] - column[b] == 1:
            d = f"M{x1:.0f} {y1:.0f}" + s_curve(x1, y1, x2, y2)
        else:
            mids = range(column[b] + 1, column[a])
            cands = sorted({y(v) for v in rows.values()} | {y(v) + ROWP / 2 for v in rows.values()} | {y(r0) - ROWP / 2},
                           key=lambda c: abs(c - y1) + abs(c - y2))
            yc = y(CHANNEL[(a, b)]) if (a, b) in CHANNEL else next(c for c in cands if all(clear(c, m) for m in mids))
            xa, xb = x1 + gap, x2 - gap
            d = f"M{x1:.0f} {y1:.0f}" + s_curve(x1, y1, xa, yc) + f"L{xb:.0f} {yc:.0f}" + s_curve(xb, yc, x2, y2)
        paths.append(d)

    esc = html.escape
    marker = f"{id_prefix}arrow"
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
         f'font-family="-apple-system,Helvetica,Arial,sans-serif" role="img" aria-label="The work plan: steps, their dependencies and a timeline">',
         f'<defs><marker id="{marker}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
         f'<path d="M0 0L10 5L0 10z" fill="{ARROW}"/></marker></defs>',
         f'<rect width="{width}" height="{height}" fill="#ffffff"/>']
    for d in paths:
        o.append(f'<path d="{d}" fill="none" stroke="#ffffff" stroke-width="6"/>')
        o.append(f'<path d="{d}" fill="none" stroke="{ARROW}" stroke-width="2" marker-end="url(#{marker})"/>')
    for a, b in same:
        xm = left(column[a]) + W / 2
        ya, yb = y(rows[a]), y(rows[b])
        y_from, y_to = (yb - H / 2, ya + H / 2) if ya < yb else (yb + H / 2, ya - H / 2)
        o.append(f'<path d="M{xm:.0f} {y_from:.0f}L{xm:.0f} {y_to:.0f}" fill="none" stroke="{ARROW}" stroke-width="2" marker-end="url(#{marker})"/>')
    for n in sorted(steps):
        s = steps[n]
        fill, stroke, _, tag = KINDS[s["kind"]]
        x, yc = left(column[n]), y(rows[n])
        state = STATUS[s["status"]][0].lower()
        o.append(f'<g class="step" role="link" tabindex="0" data-href="{esc(s["url"])}" data-title="{esc(s["title"])}" data-what="{esc(s["covers"])}" data-done="{esc(s["done_when"])}" '
                 f'data-issue="{n}" data-state="{state}">'
                 f'<title>{esc(s["title"] + ". " + s["covers"] + " Done when: " + s["done_when"])}</title>')
        faded = ' opacity="0.55"' if s["done"] else ""
        dash = ' stroke-dasharray="6 4"' if s["soft"] else ""
        o.append(f'<rect x="{x}" y="{yc-H/2}" width="{W}" height="{H}" rx="5" fill="{fill}" stroke="{stroke}" stroke-width="1.6"{dash}{faded}/>')
        ink = "#777" if s["done"] else "#222"
        lines = textwrap.wrap(s["title"], WRAP)
        for i, ln in enumerate(lines):
            ty = yc + 4.5 + (i - (len(lines) - 1) / 2) * 15
            o.append(f'<text x="{x+W/2}" y="{ty:.0f}" text-anchor="middle" font-size="{FONT}" fill="{ink}">{esc(ln)}</text>')
        o.append(f'<text x="{x+W-4}" y="{yc+H/2-4}" text-anchor="end" font-size="11" font-weight="700" fill="{stroke}">{esc(tag)}</text>')
        o.append(status_icon(s["status"], x + W - 12, yc - H / 2 + 12))
        o.append('</g>')
    for k, label in enumerate(months):
        shade = "#eef0f3" if k % 2 == 0 else "#e2e6eb"
        x0, x1 = max(6, left(k) - gap / 2 + 3), min(width - 6, left(k) + W + gap / 2 - 3)
        o.append(f'<rect x="{x0:.0f}" y="{timeline_y}" width="{x1-x0:.0f}" height="26" rx="4" fill="{shade}"/>')
        o.append(f'<text x="{(x0+x1)/2:.0f}" y="{timeline_y+17.5}" text-anchor="middle" font-size="13" font-weight="600" fill="#555">{esc(label)}</text>')
    # the legend, in the top left corner, which the steps leave empty: one row
    # each, its marks in columns shared by the rows
    box = lambda fill, stroke, dash: (lambda lx, ly: f'<rect x="{lx}" y="{ly-11}" width="13" height="13" fill="{fill}" '
                                      f'stroke="{stroke}" stroke-width="1.5"{dash}/>')
    legend = [("Where it lands", [(box(f, k, ""), name) for f, k, name, _ in KINDS.values()]),
              ("Status", [((lambda key: lambda lx, ly: status_icon(key, lx + 6.5, ly - 4.5))(key), name)
                          for key, (name, _) in STATUS.items()]),
              ("Deadline type", [(box("#fff", "#5F5E5A", ""), "Hard"),
                                         (box("#fff", "#5F5E5A", ' stroke-dasharray="3 2"'), "Soft")])]
    ncols = max(len(items) for _, items in legend)
    widths = [max((19 + 7.5 * len(items[k][1]) + 22 for _, items in legend if k < len(items)), default=0)
              for k in range(ncols)]
    x_mark = X0 + 7.5 * max(len(head) for head, _ in legend) + 20
    for r, (head, items) in enumerate(legend):
        ly = top - 14 + 26 * r
        o.append(f'<text x="{X0}" y="{ly}" font-size="13" font-weight="600" fill="#444">{esc(head)}</text>')
        lx = x_mark
        for k, (mark, name) in enumerate(items):
            o.append(mark(lx, ly))
            o.append(f'<text x="{lx+19}" y="{ly}" font-size="13" fill="#444">{esc(name)}</text>')
            lx += widths[k]
    o.append('</svg>')
    return "\n".join(o)


def status_icon(status, cx, cy, r=6.5):
    """GitHub's marks: an open circle to do, a half-filled one in progress, a check in a disc done."""
    colour = STATUS[status][1]
    if status == "done":
        return (f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" fill="{colour}"/>'
                f'<path d="M{cx-3:.1f} {cy:.1f}l2.1 2.2l4-4.3" fill="none" stroke="#fff" stroke-width="1.7" '
                f'stroke-linecap="round" stroke-linejoin="round"/>')
    ring = f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r-0.8}" fill="#fff" stroke="{colour}" stroke-width="1.6"/>'
    if status == "doing":
        h = r - 3
        ring += f'<path d="M{cx:.1f} {cy-h:.1f}A{h} {h} 0 0 1 {cx:.1f} {cy+h:.1f}z" fill="{colour}"/>'
    return ring


FRAGMENT = """<style>
.work-plan { position: relative; overflow-x: auto; margin: 0.5rem 0 1rem; }
.work-plan svg { display: block; width: 100%; height: auto; min-width: 820px; }
.work-plan .step { cursor: pointer; }
.work-plan .step:hover rect, .work-plan .step:focus rect { filter: brightness(0.95); }
.work-plan .step:focus { outline: none; }
.work-plan .step:focus-visible rect { stroke-width: 3; }
.work-plan-hint { font-size: 0.9rem; color: #6c757d; margin: 0.25rem 0 1rem; }
.work-plan-tip { position: fixed; display: none; max-width: 26rem; background: #fff; border: 1px solid #ced4da; border-radius: 0.5rem;
  box-shadow: 0 4px 14px rgba(0, 0, 0, 0.15); padding: 0.7rem 0.85rem; font-size: 0.88rem; line-height: 1.45; z-index: 1100; }
.work-plan-tip h4 { font-size: 0.95rem; margin: 0 0 0.4rem; }
.work-plan-tip p { margin: 0 0 0.4rem; }
.work-plan-tip p:last-child { margin: 0; }
</style>
<div class="work-plan">
{drawing}
</div>
<p class="work-plan-hint">Hover over a step for what it covers and when it is done; click it to open its issue.</p>
<div class="work-plan-tip" role="tooltip"></div>
<script>
{
  const tip = document.querySelector(".work-plan-tip");
  const esc = t => { const d = document.createElement("div"); d.textContent = t; return d.innerHTML; };
  function show(g, x, y) {
    tip.innerHTML = "<h4>" + esc(g.dataset.title) + " <small>#" + esc(g.dataset.issue) + (g.dataset.state ? ", " + esc(g.dataset.state) : "") + "</small></h4><p><strong>Covers</strong> " + esc(g.dataset.what) +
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
    // a box opens its issue itself: an <a> inside the drawing would break Quarto's page script
    const open = () => window.open(g.dataset.href, "_blank", "noopener");
    g.querySelector("title")?.remove();
    g.addEventListener("click", open);
    g.addEventListener("keydown", e => { if (e.key === "Enter") { e.preventDefault(); open(); } });
    g.addEventListener("mouseenter", e => show(g, e.clientX, e.clientY));
    g.addEventListener("mousemove", e => place(e.clientX, e.clientY));
    g.addEventListener("mouseleave", hide);
    g.addEventListener("focus", () => { const r = g.getBoundingClientRect(); show(g, r.right, r.top); });
    g.addEventListener("blur", hide);
  });
  addEventListener("scroll", hide, {passive: true});
}
</script>
"""



def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fragment", help="write the drawing as an HTML block for the site")
    parser.add_argument("--svg", help="write the drawing alone, for a preview")
    parser.add_argument("--data", help="read a saved answer of the query instead of asking GitHub")
    args = parser.parse_args(argv)
    if not (args.fragment or args.svg):
        parser.error("give --fragment, --svg or both")
    plan = read_plan(json.loads(Path(args.data).read_text()) if args.data else fetch(), goal_types(ROADMAP.read_text()))
    if args.svg:
        Path(args.svg).write_text(draw(plan) + "\n")
    if args.fragment:
        Path(args.fragment).write_text(FRAGMENT.replace("{drawing}", draw(plan, "work-plan-")))


if __name__ == "__main__":
    main()
