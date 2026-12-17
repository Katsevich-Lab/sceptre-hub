"""Shared interactive tree and verification helpers for the two format overviews."""
import html
import json
import re
from pathlib import Path

import anndata as ad
import h5py
import pandas as pd

# Set by the page that uses this module: the example file it shows, and the
# machine-readable definitions of its fields.
SCREEN = screen_spec = None
ROWS = 5
pd.set_option("display.width", 120)
pd.set_option("display.max_columns", 12)


def text(value) -> str:
    """Plain text as HTML, with `code` spans."""
    return re.sub(r"`([^`]+)`", r"<code>\1</code>", html.escape(str(value)))


def n(count, noun) -> str:
    return f"{count:,} {noun}{'' if count == 1 else 's'}"


def cell(value) -> str:
    if isinstance(value, float):
        return f"{int(value)}" if value == int(value) and abs(value) < 1e15 else f"{value:.4g}"
    if hasattr(value, "__len__") and not isinstance(value, str):
        shown = ", ".join(f"{v:.3g}" for v in list(value)[:4])
        return f"[{shown}{', …' if len(value) > 4 else ''}]"
    return str(value)


DATASET_ID = "Identifier assigned at import and shared by the data file and its analyses."
CELL_ID = "Identifier of a cell in the data file."
GUIDE_ID = "Identifier of a guide in the gRNA modality."
MARK = "<sup>*</sup>"


def meanings(fields) -> str:
    """Definitions stay collapsed independently of the folders and sample values."""
    items = "".join(f"<dt><code>{html.escape(name)}</code></dt><dd>{text(label)}</dd>"
                    for name, label in fields.items())
    return f"<details class='meanings'><summary>Field meanings</summary><dl>{items}</dl></details>"


def rows(frame, *, optional=(), index=True, results=False) -> str:
    """Mark optional columns after escaping the sample data. Missing values use a dash."""
    head = frame.head(ROWS)
    table = head.map(cell, na_action="ignore").to_html(
        index=index, na_rep="—", border=0, classes="rows", escape=True)
    marked = set(optional).intersection(head.columns)
    for name in marked:
        label = html.escape(name)
        table = table.replace(f"<th>{label}</th>", f"<th>{label}{MARK}</th>")

    notes = []
    if marked:
        notes.append(f"{MARK} Optional column")
    if head.isna().any().any():
        notes.append("— Missing value")
    key = f"<p class='more'>{' · '.join(notes)}</p>" if notes else ""
    more = f"<p class='more'>… {n(len(frame) - len(head), 'more row')}</p>" if len(frame) > len(head) else ""
    kind = "results-scroll" if results else "table-scroll"
    return f"{key}<div class='{kind}' tabindex='0'>{table}</div>{more}"


def indexed_table(frame, id_label, definitions, required=()) -> str:
    """The cell or feature ID is the table index, separate from its annotation columns."""
    optional = set(frame.columns).difference(required)
    fields = {"Index": id_label}
    fields.update({name: definitions[name] for name in frame.columns})
    return rows(frame, optional=optional) + meanings(fields)


def row(name, what, size, depth, folder=False) -> str:
    folder = " folder" if folder else ""
    return (f"<summary class='row{folder}'><span class='name'><code>{html.escape(name)}</code></span>"
            f"<span class='what'>{text(what)}</span><span class='size'>{html.escape(size)}</span></summary>")


def leaf(name, what, size, body, depth) -> str:
    return f"<li><details>{row(name, what, size, depth)}<div class='body'>{body}</div></details></li>"


def branch(name, what, size, children, depth) -> str:
    """A folder or a group: closed at first, except the top one."""
    return f"<li><details{' open' if depth == 0 else ''}>{row(name, what, size, depth, True)}<ul>{''.join(children)}</ul></details></li>"


def as_tree(top) -> str:
    return ("<div class='tree'><div class='bar'><button onclick=\"treeAll(this, true)\">Open all folders</button>"
            f"<button onclick=\"treeAll(this, false)\">Close all</button></div><ul>{top}</ul></div>")


def matrix_preview(matrix, obs, var, *, guides=False, assignments=False) -> str:
    corner = pd.DataFrame(matrix[:ROWS, :6].toarray(), index=obs.index[:ROWS], columns=var.index[:6])
    fields = {
        "Rows": CELL_ID,
        "Columns": GUIDE_ID if guides else "Feature identifiers in this modality.",
        "Values": "1 for an assigned guide and 0 otherwise." if assignments else "Raw counts.",
        "Storage": "Compressed by column, one guide at a time." if guides else "Compressed by column, one feature at a time.",
    }
    return rows(corner) + meanings(fields)


def metadata_preview(screen) -> str:
    """Show optional entries and the condition on genome_build without a status column."""
    entries = screen_spec["metadata"]["entries"]
    fields = {name: info["description"] for name, info in entries.items()}
    fields.update(dataset_id=DATASET_ID, genome_build="Reference genome for the target coordinates.")
    body = []
    for name, info in entries.items():
        value = ad.io.read_elem(screen[f"uns/{name}"]) if name in screen["uns"] else "—"
        mark = "" if info["required"] or info.get("required_with_positions") else MARK
        body.append(f"<tr><th>{html.escape(name)}{mark}</th><td>{html.escape(str(value))}</td></tr>")
    return (f"<p class='more'>{MARK} Optional entry · — Absent entry</p>"
            "<div class='table-scroll'><table class='rows'><thead><tr><th>Entry</th><th>Value</th></tr></thead>"
            f"<tbody>{''.join(body)}</tbody></table></div>"
            "<p class='more'><code>genome_build</code> is required with target positions.</p>"
            + meanings(fields))


def screen_tree() -> str:
    """Show the roles of the H5MU groups, with example values inside each preview."""
    measurements = {c["name"]: c["description"] for c in screen_spec["cell_tables"]["every_modality"]}
    guides = {c["name"]: c["description"] for c in screen_spec["grna_table"]}
    required = {c["name"] for c in screen_spec["grna_table"] if c["required"]}
    children = []
    with h5py.File(SCREEN) as f:
        for name in sorted(f["mod"], key=lambda m: m == screen_spec["modalities"]["grna"]):
            grna = name == screen_spec["modalities"]["grna"]
            counts = ad.io.read_elem(f[f"mod/{name}/X"])
            obs = ad.io.read_elem(f[f"mod/{name}/obs"])
            var = ad.io.read_elem(f[f"mod/{name}/var"])
            unit = "guides" if grna else "features"
            role = "Guide counts and targets" if grna else "A measured modality such as RNA"
            measurement = "Guide" if grna else name.upper()
            requirement = "Required" if grna else "At least one required"
            if grna:
                features = indexed_table(var, GUIDE_ID, guides, required)
            else:
                features = indexed_table(var, "Feature identifier in this modality.", {"gene_name": "Gene symbol."})
            children.append(branch(f"mod/{name}", role, requirement, [
                leaf("X", "Raw counts", f"cells × {unit}",
                     matrix_preview(counts, obs, var, guides=grna), 2),
                leaf("obs", f"{measurement} measurements for each cell", "one row per cell",
                     indexed_table(obs, CELL_ID, measurements), 2),
                leaf("var", "Each guide and what it targets" if grna else "Information about each measured feature",
                     "one row per guide" if grna else "one row per feature", features, 2),
            ], 1))
        shared = ad.io.read_elem(f["obs"])
        children.append(leaf("obs", "Cell information shared across modalities", "one row per cell",
                             indexed_table(shared, CELL_ID, {"batch": "Experimental batch for the cell."}), 1))
        children.append(leaf("uns", "Properties of the dataset", "Required", metadata_preview(f), 1))
    return as_tree(branch("<dataset-name>.h5mu", screen_spec["descriptions"]["file"], "MuData", children, 0))


def status(shows: dict) -> str:
    """What each check of the verification suite found when the page was rendered.
    `shows` says, for each group of checks, what it establishes."""
    found = {}
    for path in sorted(Path("verify/out/results").glob("*.json")):
        name, language = path.stem.rsplit("-", 1)
        checks = json.loads(path.read_text())
        if name == "encodings":
            # Historical reader observations live in the maintainer report. The
            # public encoding row counts only round trips of supported columns.
            checks = [c for c in checks if not c["detail"].startswith("forbidden kind")
                      and c["check"] != "neither sceptre nor pysceptre was loaded"]
        found.setdefault(name, {})[language] = [c["result"] for c in checks]
    cases = {c["name"]: c for c in json.loads(Path("conformance/cases.json").read_text())}
    for language in ("r", "python"):
        results = json.loads(Path(f"conformance/results-{language}.json").read_text())
        found.setdefault("conformance", {})[language] = [
            "pass" if sorted(r["rules"]) == cases[name]["expect"] and r["conforms"] == cases[name]["conforms"]
            and False not in [v for k, v in r.items() if k != "conforms"] else "fail"
            for name, r in results.items()]
    if set(found) != set(shows) or any(set(v) != {"r", "python"} for v in found.values()):
        raise SystemExit("Run verify/run.sh before rendering: this page reports its results.")

    def passed(results) -> str:
        fails = results.count("fail")
        differ = len(results) - results.count("pass") - fails   # a forbidden kind that reads otherwise than recorded
        return (f"{results.count('pass'):,} of {len(results):,}" + ("" if fails == 0 else " — FAILING")
                + ("" if differ == 0 else f" ({differ} read otherwise than recorded)"))
    lines = "".join(f"<tr><td><code>{name}</code></td><td>{text(shows[name])}</td><td>{passed(found[name]['r'])}</td><td>{passed(found[name]['python'])}</td></tr>" for name in shows)
    return f"<table class='status'><thead><tr><th>Check</th><th>What it shows</th><th>Passed in R</th><th>Passed in Python</th></tr></thead><tbody>{lines}</tbody></table>"


def rule_counts(spec) -> dict:
    """How many statements a SPEC.md has of each kind, and how many of its file
    rules the validators check, counted from its tables."""
    rows = [line for line in Path(spec).read_text().splitlines() if re.match(r"\| [AD]\d+\.\d+ \|", line)]
    kind = [line.split("|")[2].strip() for line in rows]
    check = [line.rstrip().rstrip("|").split("|")[-1].strip() for line in rows]
    checked = [k == "file" and (c.lower().startswith("v") or "types: V" in c) for k, c in zip(kind, check)]
    return {
        "all": len(rows), "file": kind.count("file"), "behaviour": kind.count("behaviour"), "guidance": kind.count("guidance"),
        "file_checked": sum(checked),
        "behaviour_tested": sum(k == "behaviour" and not c.startswith("none") for k, c in zip(kind, check)),
    }


def cases() -> list:
    return json.loads(Path("conformance/cases.json").read_text())


