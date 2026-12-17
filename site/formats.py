"""Assemble the five File formats pages from the two format folders in _work."""
from pathlib import Path
import re
import sys

FORMATS = {
    "data": ("perturb-seq-data-format", "Perturb-seq data format"),
    "analysis": ("sceptre-analysis-format", "SCEPTRE analysis format"),
}
PAGES = {"SPEC.md": "specifications", "RATIONALE.md": "rationales", "overview.qmd": "index"}
ROOT = Path("_work/file-formats")


def header(title):
    return (f"---\ntitle: {title}\ntoc-depth: 4\n---\n\n"
            "[Perturb-seq data format](#data) · [SCEPTRE analysis format](#analysis)\n\n")


def example_pages():
    """Split the executed sources by purpose, preserving each chunk's real output."""
    pages = {
        "index": [Path("file-formats.md").read_text(), (ROOT / FORMATS["data"][0] / "_overview_style.md").read_text()],
        "reading-and-writing": [header("Reading and writing")],
        "validation": [header("Validation")],
    }
    for key, (folder, title) in FORMATS.items():
        source = (ROOT / folder / "overview.md").read_text()
        content = source.split("\n## Example\n", 1)[1]
        tree, rest = content.split("\n## Reading\n", 1)
        code, checks = rest.split("\n## Validation\n", 1)
        section = f"## {title} {{#{key}}}\n"
        pages["index"].append(section + tree)
        # The data example has R and Python tabs under Reading.
        code = re.sub(r"^## (R|Python)$", r"#### \1", code, flags=re.M)
        code = code.replace("\n## Writing\n", f"\n### Writing {{#{key}-writing}}\n")
        pages["reading-and-writing"].append(section + f"\n### Reading {{#{key}-reading}}\n" + code)
        pages["validation"].append(section + headings(checks, key, shift=0))

    for page, parts in pages.items():
        (ROOT / (page + ".md")).write_text("\n\n".join(parts))


def headings(text, key, shift):
    """Keep each source heading's fragment under a format-specific prefix."""
    used = set()

    def heading(match):
        level, label = match.groups()
        slug = re.sub(r"[^\w -]", "", label.lower()).replace(" ", "-")
        anchor = f"{key}-{slug}"
        if anchor in used:
            raise ValueError(f"Repeated heading in {key}: {label}")
        used.add(anchor)
        return f"{'#' * shift}{level} {label} {{#{anchor}}}"

    return re.sub(r"^(##+) (.+)$", heading, text, flags=re.M)


def document(source, key):
    """Namespace headings and cross-references while keeping numbered rule IDs intact."""
    folder, title = FORMATS[key]
    text = (ROOT / folder / source).read_text().split("\n", 1)[1]
    def link(match):
        target = match[1]
        # Keep links to sibling format pages inside the current site or local preview.
        base = "https://katsevich-lab.github.io/sceptre-hub/file-formats/"
        if target.startswith(base):
            return "](" + target[len(base):].replace(".html#", ".md#") + ")"
        if target.startswith(("https:", "http:", "mailto:")):
            return match[0]
        path, _, fragment = target.partition("#")
        section = key
        for other, (directory, _) in FORMATS.items():
            prefix = f"../{directory}/"
            if path.startswith(prefix):
                section = other
                path = path[len(prefix):] or "overview.qmd"
                break
        if not path or path in PAGES:
            page = PAGES[path] + ".md" if path and path != source else ""
            anchor = section + ("-" + fragment if fragment else "")
            return f"]({page}#{anchor})"
        # Supplementary schema files and directories stay in the source repository.
        kind = "tree" if path.endswith("/") else "blob"
        return f"](https://github.com/Katsevich-Lab/sceptre-hub/{kind}/main/{folder}/{target})"

    text = headings(text, key, shift=1)
    text = re.sub(r"\]\(([^)\n]+)\)", link, text)
    return f"## {title} {{#{key}}}\n{text}"


def redirects():
    """Old bookmarks retain their format, rule number or section fragment."""
    for key, (folder, _) in FORMATS.items():
        output = Path("_site/file-formats") / folder
        output.mkdir(exist_ok=True)
        for source, page in PAGES.items():
            old = Path(source).stem
            principles = "the-eight-principles" if key == "data" else "the-principles"
            html = f"""<!doctype html><meta charset="utf-8"><title>File formats</title>
<a href="../{page}.html#{key}">Open the {key} format</a>
<script>
const fragment = location.hash.slice(1);
let page = "{page}";
let anchor = "{key}";
if (/^[AD]\\d+\\.\\d+$/.test(fragment)) {{
  page = "specifications";
  anchor = fragment;
}}
else if (page === "index") {{
  if (["principles", "choices-made"].includes(fragment)) {{
    page = "rationales";
    anchor += "-{principles}";
  }} else if (["reading", "writing", "r", "python"].includes(fragment)) {{
    page = "reading-and-writing";
    anchor += fragment === "writing" ? "-writing" : "-reading";
  }} else if (fragment === "validation") {{
    page = "validation";
  }} else if (["the-validator", "the-suite", "the-sceptre-suite", "automatic-runs", "at-real-size",
               "the-conformance-folders", "the-conformance-files", "what-conforms-means"].includes(fragment)) {{
    page = "validation";
    anchor += "-" + fragment;
  }}
}} else if (fragment) anchor += "-" + fragment;
location.replace("../" + page + ".html#" + anchor);
</script>"""
            (output / f"{old}.html").write_text(html)


if __name__ == "__main__":
    if sys.argv[1:] == ["--redirects"]:
        redirects()
    else:
        example_pages()
        for source in ("SPEC.md", "RATIONALE.md"):
            page = PAGES[source]
            body = "\n\n".join(document(source, key) for key in FORMATS)
            (ROOT / f"{page}.md").write_text(header(page.title()) + body)
