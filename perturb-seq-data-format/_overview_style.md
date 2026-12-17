```{=html}
<style>
/* Standalone renders also include the validation tables. */
table.status { display: block; overflow-x: auto; }
.tree { container-type: inline-size; border: 1px solid rgba(120, 130, 150, 0.35); border-radius: 8px; padding: 0.5em 0.7em 0.7em; margin: 0.8em 0 1.4em; font-size: 0.93em; }
.tree .bar { display: flex; gap: 0.5em; justify-content: flex-end; margin-bottom: 0.2em; }
.tree .bar button { font-size: 0.8em; padding: 0.1em 0.6em; border: 1px solid rgba(120, 130, 150, 0.45); border-radius: 4px; background: none; color: inherit; cursor: pointer; }
.tree .bar button:hover { background: rgba(120, 130, 150, 0.15); }
.tree ul { list-style: none; margin: 0; padding-left: 0; }
.tree li, .tree details { margin: 0; }
.tree ul ul { margin-left: 0.55em; padding-left: 0.85em; border-left: 1px solid rgba(120, 130, 150, 0.35); }
/* a row: the name and the size on one line, the description under the name */
.tree summary.row { display: grid; grid-template-columns: minmax(0, 1fr) auto; gap: 0 1.2em; align-items: baseline;
  padding: 0.22em 0.4em; border-radius: 4px; cursor: pointer; list-style: none; color: inherit; }
.tree summary.row::-webkit-details-marker { display: none; }
.tree summary.row:hover { background: rgba(120, 130, 150, 0.14); }
.tree .name { display: flex; align-items: baseline; min-width: 0; overflow-wrap: anywhere; }
.tree .name::before { content: "▸"; flex: none; width: 1.1em; opacity: 0.6; }
.tree details[open] > summary .name::before { content: "▾"; }
.tree .name code { min-width: 0; white-space: normal; overflow-wrap: anywhere; background: none; padding: 0; color: inherit; font-size: 0.95em; }
.tree .folder .name code { font-weight: 700; }
.tree .what { grid-column: 1 / -1; grid-row: 2; padding-left: 1.1em; font-size: 0.93em; opacity: 0.75; }
.tree .size { opacity: 0.85; font-size: 0.88em; white-space: nowrap; font-variant-numeric: tabular-nums; }
/* On wide trees the filename, description and status fit on one line. */
@container (min-width: 42rem) {
  .tree summary.row { grid-template-columns: 18rem 1fr auto; gap: 0 0.75rem; }
  .tree .what { grid-row: auto; grid-column: auto; padding-left: 0; }
}
.tree .body { margin: 0.3em 0 0.9em 1.5em; padding: 0.5em 0.7em; overflow-x: auto; font-size: 0.88em; background: rgba(120, 130, 150, 0.08); border-radius: 6px; }
.tree .body pre { overflow-x: auto; margin: 0; padding: 0; background: none; border: none; font-size: 0.95em; }
.tree table.rows { width: auto; margin: 0.2em 0; border-collapse: collapse; font-variant-numeric: tabular-nums; }
.tree table.rows th, .tree table.rows td { padding: 0.15em 0.8em 0.15em 0; text-align: left; border-bottom: 1px solid rgba(120, 130, 150, 0.25); white-space: nowrap; }
.tree table.rows th { font-weight: 600; }
.tree .more { margin: 0.2em 0; opacity: 0.85; }
.tree .meanings { margin-top: 0.55em; }
.tree .meanings summary { cursor: pointer; font-weight: 600; }
.tree .meanings dl { margin: 0.45em 0 0; }
.tree .meanings dt code { white-space: normal; overflow-wrap: anywhere; }
.tree .meanings dd { margin: 0 0 0.45em; }
@container (min-width: 40rem) {
  .tree .meanings dl { display: grid; grid-template-columns: minmax(0, 30%) 1fr; column-gap: 1em; }
}
.tree .table-scroll, .tree .results-scroll { overflow-x: auto; }
.tree .body sup { color: #1464ad; font-weight: bold; font-size: 0.85em; }
/* Pin the example's two key columns only when enough room remains for values. */
@container (min-width: 40rem) {
  .tree .results-scroll tr > :is(:first-child, :nth-child(2)) {
    position: sticky; left: 0; z-index: 1; background-color: var(--bs-body-bg, white);
    min-width: 12em; max-width: 12em; white-space: normal; overflow-wrap: anywhere; box-sizing: border-box;
  }
  .tree .results-scroll tr > :nth-child(2) {
    left: 12em; min-width: 15em; max-width: 15em; border-right: 1px solid #cad2dc;
  }
  .tree .results-scroll tr > :nth-child(3) { padding-left: 0.8em; }
}
</style>
<script>
function treeAll(button, open) {
  const tree = button.closest(".tree");
  // folders only: a file's contents open on a click of its own
  tree.querySelectorAll("details").forEach(d => { if (d.querySelector(":scope > ul")) d.open = open; else if (!open) d.open = false; });
  // Keep the data file's single root open. The analysis starts with sibling entries.
  const root = tree.querySelector(":scope > ul > li:only-child > details");
  if (!open && root && root.querySelector(":scope > ul")) root.open = true;
}
</script>
```
