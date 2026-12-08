// Shows the mirror list (window.MIRROR, written by build_page_data.py) on overview.qmd.
{
const M = window.MIRROR.mirror, R = window.MIRROR.report, C = window.MIRROR.checked, REF = window.MIRROR.reference;
const $ = id => document.getElementById(id);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
const anchor = n => "fn-" + n.replace(/[^A-Za-z0-9]+/g, "-");

const CATS = [
  ["Import", n => n.startsWith("import_")],
  ["Set up", n => n === "set_analysis_parameters"],
  ["Assign and QC", n => n === "assign_grnas" || n === "run_qc"],
  ["Analyses", n => /^run_(calibration|power|discovery)/.test(n)],
  ["Pairs", n => n.startsWith("construct_")],
  ["Accessors", n => n.startsWith("get_")],
  ["Plots", n => n.startsWith("plot_")],
  ["Object methods", n => n === "print" || n === "plot"],
  ["Save and load", n => /^(read|write)_/.test(n)]
];
const STATUS = {port: "Same in Python", counterpart: "Python equivalent", deferred: "Deferred", never: "Not ported"};
const CHECK = {"missing": "missing", "argument mismatch": "arguments differ", "default mismatch": "defaults differ", "matching": "matches", "not checked": "not checked"};
const CHECK_CLASS = {"missing": "ck-missing", "argument mismatch": "ck-differ", "default mismatch": "ck-differ", "matching": "ck-match"};

const F = M.functions.map(f => ({...f, cat: (CATS.find(([, t]) => t(f.r_name)) || ["Other"])[0], check: R.results[f.python_name] || null}));
const callsFor = f => M.open_judgment_calls.filter(o => o.item === f.r_name ||
  f.r_arguments.some(a => a.name === o.item || a.python_name === o.item || (a.r_default || "").includes(o.item)));
const isOpen = f => callsFor(f).length > 0;
const isNew = f => (f.planned || "").startsWith("new");
const checkText = f => f.check ? f.check.status.map(s => CHECK[s] || s).join(", ") : "not checked";
const checkClass = f => f.check ? (CHECK_CLASS[f.check.status[0]] || "") : "";

// recorded sceptre cases that call each function, and agreement of results with R
const HUB = "https://github.com/Katsevich-Lab/sceptre-hub/blob/main/reference-results/";
const cov = f => REF ? REF.functions[f.r_name] || {cases: [], agreement: null} : null;
const nCases = f => cov(f) ? cov(f).cases.length : 0;
const casesText = n => n === 1 ? "1 case" : `${n} cases`;
// agreement: check_results.py's entry for the function. "20 of 23 agree" counts the cases compared;
// a case blocked by an earlier call that did not agree is listed, not counted.
const RES = REF ? REF.results : null;
const agreement = f => cov(f) ? cov(f).agreement : null;
const agreeText = a => !a ? "not run yet" : a.summary || a.status;
const agreeClass = a => !a ? "" : a.status === "agree" ? "ck-match" : a.status === "differ" ? "ck-differ" : "";
const caseLink = n => REF.files[n] ? `<a href="${esc(HUB + REF.files[n])}"><code>${esc(n)}</code></a>` : `<code>${esc(n)}</code>`;
function outcomeItem(o) {
  if (o.status === "differ") {
    const d = o.difference;
    return `<li class="differ">${caseLink(o.case)} call ${esc(o.call)} (<code>${esc(o.function)}</code>): <code>${esc(d.path)}</code>: ${esc(d.message)}; actual <code>${esc(d.actual)}</code>, expected <code>${esc(d.expected)}</code></li>`;
  }
  if (o.status === "blocked") {
    const b = o.blocked_by;
    return `<li>${caseLink(o.case)} blocked by <code>${esc(b.function)}</code> (call ${esc(b.call)}, ${esc(b.status)})${o.reason ? ": " + esc(o.reason) : ""}</li>`;
  }
  return `<li>${caseLink(o.case)} not compared${o.reason ? ": " + esc(o.reason) : ""}</li>`;
}
function resultsBlock(a) {
  let out = `<p class="mirror-agree">Results against R: <span class="${agreeClass(a)}">${esc(agreeText(a))}</span>`;
  if (a && a.status === "waiting") out += `. Its results are compared once its signature matches.`;
  else if (a && a.blocked) out += `. The count is of cases compared; a blocked case stopped at an earlier call that did not agree.`;
  out += `</p>`;
  if (a && a.cases && a.cases.length) out += `<ul class="mirror-outcomes">${a.cases.map(outcomeItem).join("")}</ul>`;
  if (a && a.random_draws) out += `<p class="mirror-agree">${esc(a.random_draws.note[0].toUpperCase() + a.random_draws.note.slice(1))}: ` +
    Object.entries(a.random_draws.tables).map(([t, cols]) => `<code>${esc(t)}</code> (${cols.map(esc).join(", ")})`).join("; ") + `.</p>`;
  return out;
}
function casesBlock(f) {
  const c = cov(f); if (!c) return "";
  const list = c.cases.map(caseLink).join("");
  return `<h4>Recorded cases: ${c.cases.length ? casesText(c.cases.length) : "none"}</h4>
    ${c.cases.length ? `<div class="mirror-cases">${list}</div>` : `<p class="mirror-cases-none">No recorded sceptre ${esc(REF.sceptre_version || "")} case calls it.</p>`}
    ${c.cases.length ? resultsBlock(c.agreement) : ""}`;
}

// Python and R values as code
const pyVal = v => v === null ? "None" : v === true ? "True" : v === false ? "False" : typeof v === "string" ? JSON.stringify(v) : String(v);
const pyDefault = d => !d ? "" : d.rule === "equals" ? pyVal(d.value) : d.rule === "none" || d.rule === "none_or_empty" ? "None" :
  d.rule === "sequence" ? "(" + d.value.map(pyVal).join(", ") + ")" : "";
const pyDefaultWords = d => !d ? "" : d.rule === "required" ? "required" : d.rule === "var_keyword" ? "any keywords" :
  d.rule === "none_or_empty" ? "None or an empty " + (d.container === "DataFrame" ? "DataFrame" : "sequence") : pyDefault(d);

function pySig(f) {
  if (f.status === "never" || f.status === "deferred") return `<span class="c"># not ported</span>`;
  if (!f.python_parameters.length) return `<span class="c"># a method of the sceptre object class</span>\n${esc(f.python_name)}(self)`;
  const lines = f.python_parameters.map(p => {
    const d = pyDefault(p.default), txt = esc(p.name) + (d ? "=" + esc(d) : "");
    return p.group === 2 && f.group === 1 ? `    <span class="later">${txt}</span>,  <span class="c"># after the R update</span>` : `    ${txt},`;
  });
  return `${esc(f.python_name)}(\n${lines.join("\n")}\n)`;
}
function rSig(f) {
  const n = f.r_arguments.length;
  const lines = f.r_arguments.map((a, i) => {
    const comma = i < n - 1 ? "," : "", nm = esc(a.name);
    if (a.r_default === null) {
      const txt = nm + (a.r_default_planned ? " = " + esc(a.r_default_planned) : "");
      return isNew(f) ? `    ${txt}${comma}` : `    <span class="later">${txt}</span>${comma}  <span class="c"># planned</span>`;
    }
    return `    ${nm}${a.r_default !== "" ? " = " + esc(a.r_default) : ""}${comma}` +
      (a.r_default_planned ? `  <span class="c"># planned: ${esc(a.r_default_planned)}</span>` : "");
  });
  return `${esc(f.r_name)}(\n${lines.join("\n")}\n)`;
}
function argTable(f) {
  const rows = f.r_arguments.map(a => {
    const py = a.status === "never" ? `<span class="text-body-secondary">not ported</span>` : a.python_name ? `<code>${esc(a.python_name)}</code>` : "";
    const pd = a.python_default ? pyDefaultWords(a.python_default) : a.python_name === "n_jobs" ? pyDefault(M.counterpart_parameters.n_jobs.default) : "";
    const rd = a.r_default === null ? "" : a.r_default === "" ? "required" : a.r_default;
    const note = [a.reason, a.python_default?.note].filter(Boolean).join(" ");
    return `<tr class="${a.status === "never" ? "never" : ""}">
      <td><code>${esc(a.name)}</code></td>
      <td>${rd ? `<code>${esc(rd)}</code>` : `<span class="text-body-secondary">not in 0.99.1</span>`}${a.r_default_planned ? `<div class="planned">planned: <code>${esc(a.r_default_planned)}</code></div>` : ""}</td>
      <td>${py}</td><td>${pd ? `<code>${esc(pd)}</code>` : ""}</td>
      <td class="text-center">${a.group}</td><td class="note">${esc(note)}</td></tr>`;
  }).join("");
  return `<div class="table-responsive"><table class="table table-sm table-hover mirror-args">
    <thead><tr><th>R argument</th><th>R default</th><th>Python</th><th>Python default</th><th class="text-center">Group</th><th>Note</th></tr></thead>
    <tbody>${rows}</tbody></table></div>`;
}
const statusBadge = f => `<span class="badge st st-${f.status}">${STATUS[f.status]}</span>`;
function entry(f) {
  const notes = [];
  if (f.reason) notes.push(`<div class="mirror-note">${esc(f.reason)}</div>`);
  if (f.planned) notes.push(`<div class="mirror-note">${isNew(f) ? "New in the planned R update" : "The planned R update changes this signature"}; planned, not final.</div>`);
  callsFor(f).forEach(o => notes.push(`<div class="mirror-note open"><strong>Open call.</strong> ${esc(o.note)}</div>`));
  let check = "";
  if (f.group === 1 && f.check) {
    const items = f.check.details.map(d => `<li class="${d.startsWith("info") ? "info" : ""}">${esc(d.replace(/^\w+\s*:\s*/, ""))}</li>`).join("");
    check = `<h4>In ${esc(C.name)}: <span class="${checkClass(f)}">${esc(checkText(f))}</span></h4>${items ? `<ul class="mirror-check">${items}</ul>` : ""}`;
  }
  const badges = [statusBadge(f), `<span class="badge text-bg-light border">Group ${f.group}</span>`];
  if (isOpen(f)) badges.push(`<span class="badge st-open">Open call</span>`);
  if (REF) badges.push(`<span class="badge cov${nCases(f) ? "" : " none"}" title="Recorded sceptre cases that call it">${esc(casesText(nCases(f)))}</span>`);
  const a = agreement(f);
  if (a && nCases(f)) badges.push(`<span class="badge res${a.status === "waiting" ? " waiting" : ""} ${agreeClass(a)}" title="Results against R on the recorded cases">${esc(agreeText(a))}</span>`);
  const target = f.status === "never" ? "not ported" : f.status === "deferred" ? "deferred" : f.python_name;
  return `<details class="mirror-fn" id="${anchor(f.r_name)}">
    <summary>
      <span class="names"><code class="rn">${esc(f.r_name)}</code><span class="arrow">→</span><code class="pn">${esc(target)}</code></span>
      <span class="badges">${badges.join("")}</span>
      <span class="ck ${checkClass(f)}">${f.group === 1 ? esc(C.short) + ": " + esc(checkText(f)) : "later"}</span>
    </summary>
    <div class="body">
      <div class="sigs">
        <div><h4>${isNew(f) ? "R, planned update" : "R, sceptre 0.99.1"}</h4><pre>${rSig(f)}</pre></div>
        <div><h4>Python</h4><pre>${pySig(f)}</pre></div>
      </div>
      ${notes.join("")}
      ${argTable(f)}
      ${check}
      ${casesBlock(f)}
    </div></details>`;
}

// figures and the map
const g1 = F.filter(f => f.group === 1), g2 = F.filter(f => f.group === 2);
const ported = F.filter(f => f.status === "port" || f.status === "counterpart").length;
const matching = g1.filter(f => f.check?.status.includes("matching")).length;
const exercised = F.filter(f => (f.status === "port" || f.status === "counterpart") && nCases(f) > 0).length;
function resultsFig() {
  const compared = F.filter(f => agreement(f)?.compared > 0);
  if (!compared.length) return ["0", "functions compared with R so far: their signatures must match first"];
  return [`${compared.filter(f => agreement(f).differ === 0).length} of ${compared.length}`, "functions agree with R on every compared case"];
}
$("mirror-figs").innerHTML = [
  [`${ported} of ${F.length}`, "sceptre functions pysceptre will have"],
  [g1.length, "can be ported now (group 1)"],
  [`${matching} of ${g1.length}`, "of those match in " + C.name],
  ...(REF ? [[`${exercised} of ${ported}`, `functions exercised by recorded cases (${REF.n_cases} cases)`]] : []),
  ...(RES ? [resultsFig()] : []),
  [M.open_judgment_calls.length, "open judgment calls", "open"]
].map(([b, s, c]) => `<div class="fig ${c || ""}"><b>${esc(b)}</b><span>${esc(s)}</span></div>`).join("");

const tile = f => `<a class="tile st-${f.status}" href="#${anchor(f.r_name)}" data-go="${anchor(f.r_name)}">
  <code>${esc(f.r_name)}</code>${isOpen(f) ? `<span class="dot" title="Open call"></span>` : ""}
  <small class="${f.group === 1 ? checkClass(f) : ""}">${f.group === 1 ? esc(checkText(f)) : esc(STATUS[f.status].toLowerCase())}</small>${REF && nCases(f) ? `<small class="cov">${esc(casesText(nCases(f)))}${agreement(f)?.compared || agreement(f)?.blocked ? `<span class="${agreeClass(agreement(f))}"> · ${esc(agreeText(agreement(f)))}</span>` : ""}</small>` : ""}</a>`;
const group = (g, list) => {
  const cats = CATS.map(([c]) => c).filter(c => list.some(f => f.cat === c));
  return `<section class="grp grp${g}"><h3>Group ${g} <span>${esc(g === "1" ? "now" : "after the R update")}</span></h3>
    <div class="cats">${cats.map(c => `<div class="cat"><h4>${esc(c)}</h4>${list.filter(f => f.cat === c).map(tile).join("")}</div>`).join("")}</div></section>`;
};
$("mirror-map").innerHTML = group("1", g1) + group("2", g2);
$("mirror-legend").innerHTML = Object.entries(STATUS).map(([k, v]) => `<span><i class="sw st-${k}"></i>${esc(v)}</span>`).join("") +
  `<span><i class="dot"></i>Open call</span><span>Small text: what the check found in ${esc(C.name)}</span>` +
  (REF ? `<span>Cases: recorded sceptre ${esc(REF.sceptre_version || "")} cases that call the function${RES ? ", and how many of those compared agree with R" : ""}</span>` : "");

// filters and the list
const state = {q: "", group: "all", status: "all", open: false};
function buttons(id, key, options) {
  const box = $(id);
  box.innerHTML = options.map(([v, t]) => `<button type="button" class="btn btn-outline-primary${state[key] === v ? " active" : ""}" data-v="${esc(v)}">${esc(t)}</button>`).join("");
  box.addEventListener("click", e => {
    const b = e.target.closest("button"); if (!b) return;
    state[key] = b.dataset.v;
    box.querySelectorAll("button").forEach(x => x.classList.toggle("active", x === b));
    render();
  });
}
buttons("mirror-fgroup", "group", [["all", "All"], ["1", "Group 1"], ["2", "Group 2"]]);
buttons("mirror-fstatus", "status", [["all", "Any status"], ...Object.entries(STATUS)]);
$("mirror-fopen").addEventListener("change", e => { state.open = e.target.checked; render(); });
$("mirror-q").addEventListener("input", e => { state.q = e.target.value; render(); });
function render() {
  const q = state.q.trim().toLowerCase();
  const shown = F.filter(f => (state.group === "all" || String(f.group) === state.group) &&
    (state.status === "all" || f.status === state.status) && (!state.open || isOpen(f)) &&
    (!q || [f.r_name, f.python_name, f.cat, ...f.r_arguments.flatMap(a => [a.name, a.python_name])].some(s => (s || "").toLowerCase().includes(q))));
  $("mirror-list").innerHTML = shown.length ? shown.map(entry).join("") : `<p class="mirror-empty">No function matches. Clear the search or pick another filter.</p>`;
  $("mirror-count").textContent = `${shown.length} of ${F.length}`;
}
render();

function reset() {
  Object.assign(state, {q: "", group: "all", status: "all", open: false});
  $("mirror-q").value = ""; $("mirror-fopen").checked = false;
  document.querySelectorAll(".mirror-bar .btn").forEach(b => b.classList.toggle("active", b.dataset.v === "all"));
  render();
}
function go(id) {
  if (!id.startsWith("fn-")) return;
  if (!$(id)) reset();
  const el = $(id); if (!el) return;
  el.open = true;
  el.scrollIntoView({behavior: matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth", block: "start"});
}
document.addEventListener("click", e => {
  const t = e.target.closest("[data-go]"); if (!t) return;
  e.preventDefault();
  history.replaceState(null, "", "#" + t.dataset.go);
  go(t.dataset.go);
});
window.addEventListener("hashchange", () => go(location.hash.slice(1)));
if (location.hash) go(location.hash.slice(1));

// open calls, extras, source
const callTarget = o => F.find(f => callsFor(f).includes(o));
$("mirror-calls").innerHTML = M.open_judgment_calls.map(o => {
  const t = callTarget(o);
  return `<li><code>${esc(o.item)}</code><div>${esc(o.note)}${t ? ` <a href="#${anchor(t.r_name)}" data-go="${anchor(t.r_name)}">See ${esc(t.r_name)}</a>` : ""}</div></li>`;
}).join("");
document.querySelectorAll(".mirror-checked").forEach(e => { e.textContent = C.name; });
$("mirror-extras").innerHTML = R.extras.map(n => `<code>${esc(n)}</code>`).join(", ") || "none";
const module = (R.header.find(l => l.startsWith("module:")) || "").replace(/^module:\s*/, "");
$("mirror-source").textContent = `Built from the sceptre ${M.source.version} API snapshot (md5 ${M.source.snapshot_md5}); group 2 from ${M.planned_source.source}. Checked: ${module}.` +
  (RES ? ` Results against R: ${RES.file} (signatures: ${RES.signatures}; relative tolerance ${RES.tolerance}).` : "");
}
