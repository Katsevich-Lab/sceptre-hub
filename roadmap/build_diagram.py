"""Draw the roadmap's work plan from its issues: the steps, their dependencies and a timeline.

Usage: python3 roadmap/build_diagram.py --fragment PATH [--svg PATH] [--data FILE]

Each step of the work plan is a sceptre-hub issue labelled "work plan".
Its title, body, label, milestone, blocked-by links and native status supply
the diagram. The "Goals it serves" section names goals in ROADMAP.md, whose
Type supplies the hard or soft border. Closed issues appear if completed.

Columns follow milestone due dates, with links to those milestones in the
timeline. Arrows run from prerequisites to their dependent steps. Preferred
rows and arrow channels tune the layout. New and moved steps fit around them.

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
import textwrap
from collections import defaultdict
from datetime import date
from pathlib import Path

REPO_OWNER, REPO_NAME, LABEL = "Katsevich-Lab", "sceptre-hub", "work plan"
ROADMAP = Path(__file__).resolve().parent.parent / "ROADMAP.md"

# label: kind of step (fill, outline, legend name, corner tag)
KINDS = {"shared": ("#F1EFE8", "#5F5E5A", "Shared", ""),
         "R package": ("#E6F1FB", "#185FA5", "R package", "R"),
         "Python package": ("#EAF3DE", "#3B6D11", "Python package", "Py"),
         "pipeline": ("#EEEDFE", "#534AB7", "Pipeline", "Nf")}

# issue number: preferred vertical position of the step
# The two December prerequisites of #19 sit immediately above and below it.
PREFERRED_ROW = {16: 0, 17: 2, 19: 1, 20: 3,
                 29: 0, 22: 1, 23: 2, 30: 4,
                 25: -0.85, 21: 0, 26: 1, 27: 2, 28: 3, 31: 4}
# (step, step it needs): the row its arrow runs in
CHANNEL = {(25, 19): -0.85}

W, H, PITCH, X0, ROWP = 230, 62, 310, 20, 88
FONT, WRAP = 14, 30
ARROW = "#666666"

# Shapes from GitHub's issue status menu. The icon paths use a 16 × 16 canvas.
OPEN_ISSUE_RING = "M8 0a8 8 0 1 1 0 16A8 8 0 0 1 8 0M1.5 8a6.5 6.5 0 1 0 13 0 6.5 6.5 0 0 0-13 0"
OPEN_ISSUE_COLOUR = "#1a7f37"
STATUS = {
    "todo": ("To do", OPEN_ISSUE_COLOUR, (
        OPEN_ISSUE_RING,
        "M8 3a5 5 0 0 1 5 5 .75.75 0 0 1-1.5 0A3.5 3.5 0 0 0 8 4.5.75.75 0 0 1 8 3",
    )),
    "doing": ("In progress", OPEN_ISSUE_COLOUR, (
        OPEN_ISSUE_RING,
        "M8 3a5 5 0 0 1 0 10 .75.75 0 0 1 0-1.5 3.5 3.5 0 0 0 0-7A.75.75 0 0 1 8 3",
    )),
    "review": ("Under review", OPEN_ISSUE_COLOUR, (
        OPEN_ISSUE_RING,
        "M8 3a5 5 0 1 1-5 5 .75.75 0 0 1 1.5 0A3.5 3.5 0 1 0 8 4.5.75.75 0 0 1 8 3",
    )),
    "done": ("Done", "#8250df", (
        "M11.28 6.78a.75.75 0 0 0-1.06-1.06L7.25 8.69 5.78 7.22a.75.75 0 0 0-1.06 1.06l"
        "2 2a.75.75 0 0 0 1.06 0l3.5-3.5Z",
        "M16 8A8 8 0 1 1 0 8a8 8 0 0 1 16 0Zm-1.5 0a6.5 6.5 0 1 0-13 0 6.5 6.5 0 0 0 13 0Z",
    )),
}
STATUS_NAMES = {"todo": "todo", "in progress": "doing", "in review": "review", "done": "done"}

QUERY = """query($owner: String!, $name: String!, $label: String!) {
  repository(owner: $owner, name: $name) {
    issues(first: 100, labels: [$label], states: [OPEN, CLOSED]) {
      nodes { number title body url state stateReason
        status { name }
        milestone { number title dueOn url }
        labels(first: 20) { nodes { name } }
        blockedBy(first: 50) { nodes { number repository { nameWithOwner } } } } } } }"""


def fetch():
    return json.loads(subprocess.check_output(
        ["gh", "api", "graphql", "-f", f"query={QUERY}", "-F", f"owner={REPO_OWNER}",
         "-F", f"name={REPO_NAME}", "-F", f"label={LABEL}"],
        text=True,
    ))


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
    steps, milestones = {}, {}
    for i in nodes:
        if i["state"] == "CLOSED" and i["stateReason"] != "COMPLETED":
            continue
        kinds = [l["name"] for l in i["labels"]["nodes"] if l["name"] in KINDS]
        problems = []
        if len(kinds) != 1:
            problems.append("exactly one of the labels " + ", ".join(KINDS))
        if not i["milestone"] or not i["milestone"]["dueOn"]:
            problems.append("a milestone with a due date (its month)")
        goals = [g.strip() for g in section(i["body"], "Goals it serves").split(";") if g.strip()]
        unknown = [g for g in goals if g not in types]
        if not goals or unknown:
            problems.append("goals it serves named as in the table of ROADMAP.md"
                            + (f" (not there: {', '.join(unknown)})" if unknown else ""))
        if problems:
            raise SystemExit(f"Step #{i['number']} ({i['title']}) needs " + " and ".join(problems) + ".")
        done = i["state"] == "CLOSED"
        status = i.get("status")
        if isinstance(status, dict):
            status = status.get("name")
        milestone = i["milestone"]
        milestone_number = milestone["number"]
        milestones[milestone_number] = milestone
        steps[i["number"]] = {
            "title": i["title"], "url": i["url"], "kind": kinds[0], "done": done,
            "status": "done" if done else STATUS_NAMES.get((status or "").strip().lower(), "todo"),
            "soft": all(types[g] == "soft" for g in goals),
            "milestone": milestone_number,
            "covers": section(i["body"], "Covers"), "done_when": section(i["body"], "Done when"),
            "needs": [b["number"] for b in i["blockedBy"]["nodes"]
                      if b["repository"]["nameWithOwner"] == f"{REPO_OWNER}/{REPO_NAME}"]}
    timeline = sorted(milestones.values(), key=lambda m: (m["dueOn"], m["number"]))
    milestone_columns = {milestone["number"]: c for c, milestone in enumerate(timeline)}
    column = {n: milestone_columns[s["milestone"]] for n, s in steps.items()}
    rows = {}
    for c in range(len(timeline)):
        numbers = sorted((n for n in steps if column[n] == c),
                         key=lambda n: (PREFERRED_ROW.get(n, float("inf")), n))
        previous = -2
        for n in numbers:
            preferred = PREFERRED_ROW.get(n, previous + 1)
            rows[n] = preferred if (preferred - previous) * ROWP >= H + 12 else previous + 1
            previous = rows[n]
    needs, same = [], []
    for n, s in steps.items():
        for b in s["needs"]:
            if b not in steps:
                continue
            if column[b] > column[n]:
                raise SystemExit(f"Step #{n} needs #{b}, which is due in a later month.")
            (same if column[b] == column[n] else needs).append((n, b))
    return steps, timeline, column, rows, needs, same


def milestone_label(milestone):
    due = date.fromisoformat(milestone["dueOn"][:10])
    title = milestone["title"]
    return due.strftime("%b %Y") if title == due.strftime("%B %Y") else title


def draw(plan, id_prefix=""):
    steps, timeline, column, rows, needs, same = plan
    ncol = len(timeline)
    top, r0 = 46, min(rows.values())

    def y(v):
        return top + (v - r0) * ROWP

    def left(c):
        return X0 + c * PITCH
    timeline_y = y(max(rows.values())) + H / 2 + 26
    legend_top, legend_pitch, legend_height = timeline_y + 40, 24, 82
    height = legend_top + legend_height + 12
    width = X0 + (ncol - 1) * PITCH + W + 22

    def clear(yy, c):
        return all(abs(yy - y(rows[n])) > H / 2 + 8 for n in steps if column[n] == c)

    # where arrows leave and enter a box: spread along its side
    inc, out = defaultdict(list), defaultdict(list)
    for a, b in needs:
        inc[a].append(b)
        out[b].append(a)

    def spread(n, others):
        yc = y(rows[n])
        k = len(others)
        step = 0 if k == 1 else min(10, (H - 16) / (k - 1))
        return {m: yc + (i - (k - 1) / 2) * step for i, m in enumerate(others)}

    pout = {
        (b, a): v
        for b, targets in out.items()
        for a, v in spread(b, sorted(targets, key=lambda a: (y(rows[a]), column[a]))).items()
    }
    channels = {y(v) for v in rows.values()} | {y(v) + ROWP / 2 for v in rows.values()} | {y(r0) - ROWP / 2}

    def approach_y(a, b):
        start_y = pout[b, a]
        if column[a] - column[b] == 1:
            return start_y
        mids = range(column[b] + 1, column[a])
        preferred = CHANNEL.get((a, b))
        if preferred is not None and all(clear(y(preferred), m) for m in mids):
            return y(preferred)
        candidates = sorted(channels, key=lambda c: (abs(c - start_y) + abs(c - y(rows[a])), c))
        return next(c for c in candidates if all(clear(c, m) for m in mids))

    # The last gap is shared by arrows from the adjacent column and arrows
    # crossing an intermediate column. Use their y positions at that gap so
    # their vertical order is preserved as they enter each destination.
    approach = {(a, b): approach_y(a, b) for a, b in needs}
    pin = {
        (b, a): v
        for a, sources in inc.items()
        for b, v in spread(a, sorted(sources, key=lambda b: (approach[a, b], column[b]))).items()
    }

    def s_curve(x1, y1, x2, y2):
        dx = (x2 - x1) / 2
        return f"C{x1+dx:.0f} {y1:.0f} {x2-dx:.0f} {y2:.0f} {x2:.0f} {y2:.0f}"
    gap = PITCH - W
    paths = []
    for a, b in needs:  # an arrow from b to a
        x1, y1, x2, y2 = left(column[b]) + W, pout[b, a], left(column[a]), pin[b, a]
        if column[a] - column[b] == 1:
            d = f"M{x1:.0f} {y1:.0f}" + s_curve(x1, y1, x2, y2)
        else:
            yc = approach[a, b]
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
        lo, hi = sorted((ya, yb))
        if any(column[m] == column[a] and lo < y(rows[m]) < hi for m in steps):
            edge = left(column[a]) + W
            d = f"M{edge:.0f} {yb:.0f}h12V{ya:.0f}H{edge:.0f}"
        else:
            d = f"M{xm:.0f} {y_from:.0f}L{xm:.0f} {y_to:.0f}"
        o.append(f'<path d="{d}" fill="none" stroke="{ARROW}" stroke-width="2" marker-end="url(#{marker})"/>')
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
    for k, milestone in enumerate(timeline):
        label = milestone_label(milestone)
        o.append(f'<g class="milestone" role="link" tabindex="0" data-href="{esc(milestone["url"])}" '
                 f'aria-label="{esc(milestone["title"])} milestone">')
        shade = "#eef0f3" if k % 2 == 0 else "#e2e6eb"
        x0, x1 = max(6, left(k) - gap / 2 + 3), min(width - 6, left(k) + W + gap / 2 - 3)
        o.append(f'<rect x="{x0:.0f}" y="{timeline_y}" width="{x1-x0:.0f}" height="26" rx="4" fill="{shade}"/>')
        o.append(f'<text x="{(x0+x1)/2:.0f}" y="{timeline_y+17.5}" text-anchor="middle" font-size="13" font-weight="600" fill="#555">{esc(label)}</text>')
        o.append("</g>")
    # Legend below the month band, with its marks aligned in columns.
    box = lambda fill, stroke, dash: (lambda lx, ly: f'<rect x="{lx}" y="{ly-11}" width="13" height="13" fill="{fill}" '
                                      f'stroke="{stroke}" stroke-width="1.5"{dash}/>')
    legend = [("Where it lands", [(box(f, k, ""), name) for f, k, name, _ in KINDS.values()]),
              ("Status", [((lambda key: lambda lx, ly: status_icon(key, lx + 6.5, ly - 4.5))(key), name)
                          for key, (name, _, _) in STATUS.items()]),
              ("Deadline type", [(box("#fff", "#5F5E5A", ""), "Hard"),
                                         (box("#fff", "#5F5E5A", ' stroke-dasharray="3 2"'), "Soft")])]
    ncols = max(len(items) for _, items in legend)
    widths = [max((19 + 7.5 * len(items[k][1]) + 22 for _, items in legend if k < len(items)), default=0)
              for k in range(ncols)]
    heading_width = 7.5 * max(len(head) for head, _ in legend) + 20
    padding = 18
    legend_width = heading_width + sum(widths) - 22 + 2 * padding
    legend_x = (width - legend_width) / 2
    label_x = legend_x + padding
    x_mark = label_x + heading_width
    o.append('<g aria-label="Work plan key">')
    o.append(f'<rect x="{legend_x}" y="{legend_top}" width="{legend_width}" height="{legend_height}" '
             f'rx="6" fill="#fafbfc" stroke="#ced4da"/>')
    for r, (head, items) in enumerate(legend):
        ly = legend_top + 21 + legend_pitch * r
        o.append(f'<text x="{label_x}" y="{ly}" font-size="13" font-weight="600" fill="#444">{esc(head)}</text>')
        lx = x_mark
        for k, (mark, name) in enumerate(items):
            o.append(mark(lx, ly))
            o.append(f'<text x="{lx+19}" y="{ly}" font-size="13" fill="#444">{esc(name)}</text>')
            lx += widths[k]
    o.append('</g>')
    o.append('</svg>')
    return "\n".join(o)


def status_icon(status, cx, cy, r=6.5):
    """Draw the GitHub issue status icon centered at (cx, cy)."""
    _, colour, paths = STATUS[status]
    drawing = "".join(f'<path d="{path}"/>' for path in paths)
    return (f'<g aria-hidden="true" fill="{colour}" '
            f'transform="translate({cx-r:.1f} {cy-r:.1f}) scale({r/8})">{drawing}</g>')


FRAGMENT = """<style>
.work-plan { position: relative; overflow-x: auto; margin: 0.5rem 0 1rem; }
.work-plan svg { display: block; width: 100%; height: auto; min-width: 820px; }
.work-plan g[role="link"] { cursor: pointer; }
.work-plan g[role="link"]:hover rect { filter: brightness(0.95); }
.work-plan g[role="link"]:focus-visible { outline: 2px solid #0969da; }
.work-plan .milestone:hover text { text-decoration: underline; }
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
<p class="work-plan-hint">Hover over a step for details. Click a step or a month to open its GitHub issue or milestone.</p>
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
  // Handle links without SVG anchors, which conflict with Quarto's link script.
  document.querySelectorAll(".work-plan g[role=link]").forEach(g => {
    const open = () => window.open(g.dataset.href, "_blank", "noopener");
    g.addEventListener("click", open);
    g.addEventListener("keydown", e => { if (e.key === "Enter") { e.preventDefault(); open(); } });
  });
  document.querySelectorAll(".work-plan .step").forEach(g => {
    g.querySelector("title")?.remove();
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
    answer = json.loads(Path(args.data).read_text()) if args.data else fetch()
    plan = read_plan(answer, goal_types(ROADMAP.read_text()))
    if args.svg:
        Path(args.svg).write_text(draw(plan) + "\n")
    if args.fragment:
        Path(args.fragment).write_text(FRAGMENT.replace("{drawing}", draw(plan, "work-plan-")))


if __name__ == "__main__":
    main()
