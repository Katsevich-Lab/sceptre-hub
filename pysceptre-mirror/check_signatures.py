#!/usr/bin/env python3
"""Check pysceptre's function signatures against the mirror list (mirror.json).

Usage:
    python check_signatures.py [--group 1|2|all] [--module pysceptre]
                               [--mirror mirror.json] [--label TEXT] [--json PATH]

pysceptre must be importable (installed, or its src/ folder on PYTHONPATH).
The report lists, for each mirrored function in the chosen group: present,
missing, argument mismatch or default mismatch, plus information lines for
extra Python functions and parameters. Exit status is 1 if any function is
missing or has an argument or default mismatch, 0 otherwise. --json also
writes the report as JSON (see json_report()).

Only the standard library is used.
"""

from __future__ import annotations

import argparse
import importlib
import inspect
import json
import numbers
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EMPTY = inspect.Parameter.empty
VAR_KINDS = (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD)


# --- default rules ------------------------------------------------------------

def _number_ok(actual, expected, rtype):
    if isinstance(actual, bool) or not isinstance(actual, numbers.Real):
        return False
    if rtype == "integer" and not isinstance(actual, numbers.Integral):
        return False
    return actual == expected


def _value_ok(actual, expected, rtype=None):
    if expected is None:
        return actual is None
    if isinstance(expected, bool):
        return actual is expected or (type(actual).__name__ == "bool_" and bool(actual) is expected)
    if isinstance(expected, str):
        return isinstance(actual, str) and actual == expected
    return _number_ok(actual, expected, rtype)


def _is_empty_container(actual, rule):
    if isinstance(actual, (str, bytes, dict)):
        return False
    try:
        if len(actual) != 0:
            return False
    except TypeError:
        return False
    columns = rule.get("columns") or []
    found = getattr(actual, "columns", None)
    if columns and found is not None and len(found) and list(found) != columns:
        return False
    return True


def default_ok(rule, param):
    """Return True if the Python parameter's default satisfies the rule."""
    kind = rule["rule"]
    actual = param.default
    if kind == "required":
        return actual is EMPTY
    if actual is EMPTY:
        return False
    if kind == "equals":
        return _value_ok(actual, rule["value"], rule.get("type"))
    if kind == "sequence":
        expected = rule["value"]
        return (
            isinstance(actual, (list, tuple))
            and len(actual) == len(expected)
            and all(_value_ok(a, e, rule.get("type")) for a, e in zip(actual, expected))
        )
    if kind == "none_or_empty":
        return actual is None or _is_empty_container(actual, rule)
    if kind == "none":
        return actual is None
    raise ValueError(f"unknown default rule {kind!r}")


def describe_rule(rule):
    kind = rule["rule"]
    if kind == "required":
        return "no default (required)"
    if kind == "equals":
        value = rule["value"]
        if rule.get("type") == "integer":
            return f"{value!r} (int)"
        return repr(value)
    if kind == "sequence":
        return f"{tuple(rule['value'])!r} (list or tuple)"
    if kind == "none_or_empty":
        if rule["container"] == "DataFrame":
            cols = rule.get("columns") or []
            extra = f" (columns {', '.join(cols)})" if cols else ""
            return f"None or an empty DataFrame{extra}"
        return "None or an empty list/tuple/array"
    if kind == "none":
        return "None"
    return kind


def short_repr(value):
    columns = getattr(value, "columns", None)
    if columns is not None and hasattr(value, "shape"):
        return f"{type(value).__name__} of shape {value.shape} with columns {list(columns)}"
    return " ".join(repr(value).split())


def describe_actual(param):
    return "no default" if param.default is EMPTY else short_repr(param.default)


# --- resolution ---------------------------------------------------------------

def resolve(module, dotted):
    obj = module
    for part in dotted.split("."):
        obj = getattr(obj, part)
    return obj


def public_names(module):
    names = getattr(module, "__all__", None)
    if names is None:
        names = [n for n in dir(module) if not n.startswith("_")]
    return [n for n in names if not n.startswith("_") and callable(getattr(module, n, None))]


# --- checking -----------------------------------------------------------------

def in_scope(item_group, group):
    return group == "all" or str(item_group) == group


def order_scope(item_group, group):
    return group == "all" or item_group <= int(group)


def check_function(module, fn, group):
    """Return a dict: status, problems (args), default_problems, info."""
    result = {"fn": fn, "arg_problems": [], "default_problems": [], "info": []}
    try:
        obj = resolve(module, fn["python_name"])
    except AttributeError:
        result["status"] = "missing"
        return result

    if not fn["check_arguments"]:
        if fn["python_name"].endswith(".__repr__"):
            owner = resolve(module, fn["python_name"].rsplit(".", 1)[0])
            if owner.__repr__ is object.__repr__:
                result["status"] = "missing"
                result["info"].append("class exists but does not define __repr__")
                return result
        result["status"] = "present"
        result["info"].append("arguments not compared (counterpart)")
        return result

    try:
        sig = inspect.signature(obj)
    except (TypeError, ValueError) as err:
        result["status"] = "argument mismatch"
        result["arg_problems"].append(f"signature unavailable: {err}")
        return result

    params = sig.parameters
    named = {n: p for n, p in params.items() if p.kind not in VAR_KINDS}
    has_var_keyword = any(p.kind is inspect.Parameter.VAR_KEYWORD for p in params.values())
    expected = fn["python_parameters"]
    expected_names = {p["name"] for p in expected}

    for exp in expected:
        if not in_scope(exp["group"], group):
            continue
        if exp.get("kind") == "var_keyword":
            if not has_var_keyword:
                result["arg_problems"].append(
                    "missing **kwargs (R has ...)")
            continue
        name = exp["name"]
        if name not in named:
            src = "" if exp["from_r"] == [name] else f" (replaces R {', '.join(exp['from_r'])})"
            result["arg_problems"].append(f"missing argument {name}{src}")
            continue
        param = named[name]
        if param.kind is inspect.Parameter.POSITIONAL_ONLY:
            result["arg_problems"].append(f"{name} is positional-only; R arguments can be passed by name")
        if not default_ok(exp["default"], param):
            result["default_problems"].append(
                f"{name}: expected {describe_rule(exp['default'])}, found {describe_actual(param)}")

    order_expected = [
        p["name"] for p in expected
        if p.get("order_checked") and order_scope(p["group"], group) and p["name"] in named
    ]
    order_found = [n for n in named if n in set(order_expected)]
    if order_expected != order_found:
        result["arg_problems"].append(
            f"argument order: expected ({', '.join(order_expected)}), found ({', '.join(order_found)})")

    for name, param in named.items():
        if name in expected_names:
            exp = next(p for p in expected if p["name"] == name)
            if not in_scope(exp["group"], group) and not order_scope(exp["group"], group):
                result["info"].append(f"{name} present ahead of group {exp['group']}")
            continue
        if param.default is EMPTY:
            result["arg_problems"].append(f"extra required argument {name} (not in sceptre)")
        else:
            result["info"].append(f"extra argument {name}={short_repr(param.default)}")
    if has_var_keyword and not any(p.get("kind") == "var_keyword" for p in expected):
        result["info"].append("extra **kwargs")

    if result["arg_problems"]:
        result["status"] = "argument mismatch"
    elif result["default_problems"]:
        result["status"] = "default mismatch"
    else:
        result["status"] = "present"
    return result


def function_in_group(fn, group):
    if group == "all" or str(fn["group"]) == group:
        return True
    # A group-1 function with group-2 arguments is checked for those arguments.
    return group == "2" and any(str(p["group"]) == "2" for p in fn["python_parameters"])


def json_report(header, summary_line, args, mirror, module, version, results, skipped, extra_functions,
                present_never):
    """The report as a JSON-ready dict.

    `functions` has one entry per selected function, in mirror order:
    `status` is "matching", "missing", "argument mismatch", "default mismatch"
    or "not checked"; a function with both argument and default problems has
    status "argument mismatch" and non-empty `default_problems`. `extras` are
    public pysceptre functions not in the mirror; `present_not_ported` are
    never-ported or deferred functions that pysceptre has anyway.
    """
    src = mirror["source"]
    status = {"present": "matching"}
    functions = []
    for r in results:
        fn = r["fn"]
        functions.append({
            "r_name": fn["r_name"], "python_name": fn["python_name"], "group": fn["group"],
            "planned": fn.get("planned", "").startswith("new"),
            "status": status.get(r["status"], r["status"]),
            "argument_problems": r["arg_problems"], "default_problems": r["default_problems"], "info": r["info"],
        })
    for fn in skipped:
        functions.append({
            "r_name": fn["r_name"], "python_name": fn["python_name"], "group": fn["group"],
            "planned": fn.get("planned", "").startswith("new"), "status": "not checked",
            "mirror_status": fn["status"], "reason": fn.get("reason", ""),
            "argument_problems": [], "default_problems": [], "info": [],
        })
    count = {s: sum(f["status"] == s for f in functions) for s in ("matching", "missing", "not checked")}
    return {
        "format": "pysceptre-signature-report/1",
        "header": header,
        "summary_line": summary_line,
        "mirror": {"sceptre_version": src["version"], "snapshot": src["snapshot"],
                   "planned_status": mirror["planned_source"]["status"]},
        "group": args.group,
        "module": {"name": args.module, "version": version or None, "label": args.label,
                   "location": getattr(module, "__file__", None)},
        "summary": {
            "checked": len(results), "matching": count["matching"], "missing": count["missing"],
            "argument_mismatch": sum(bool(r["arg_problems"]) for r in results),
            "default_mismatch": sum(bool(r["default_problems"]) for r in results),
            "not_checked": count["not checked"],
        },
        "functions": functions,
        "extras": extra_functions,
        "present_not_ported": [{"python_name": fn["python_name"], "status": fn["status"]} for fn in present_never],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--group", choices=["1", "2", "all"], default="1")
    parser.add_argument("--module", default="pysceptre")
    parser.add_argument("--mirror", default=str(HERE / "mirror.json"))
    parser.add_argument("--label", default=None, help="text describing the checked pysceptre, for the report header")
    parser.add_argument("--json", default=None, metavar="PATH", help="also write the report as JSON to PATH")
    args = parser.parse_args(argv)

    mirror = json.loads(Path(args.mirror).read_text())
    module = importlib.import_module(args.module)
    print(f"checked module location: {getattr(module, '__file__', '?')}", file=sys.stderr)

    selected = [fn for fn in mirror["functions"] if function_in_group(fn, args.group)]
    checked = [fn for fn in selected if fn["status"] in ("port", "counterpart")]
    skipped = [fn for fn in selected if fn["status"] not in ("port", "counterpart")]
    results = [check_function(module, fn, args.group) for fn in checked]

    mirrored_top = {fn["python_name"].split(".")[0] for fn in mirror["functions"]}
    extra_functions = [n for n in public_names(module) if n not in mirrored_top]
    present_never = [fn for fn in skipped if hasattr(module, fn["python_name"])]

    missing = [r for r in results if r["status"] == "missing"]
    arg_bad = [r for r in results if r["arg_problems"]]
    default_bad = [r for r in results if r["default_problems"]]
    present = [r for r in results if r["status"] == "present"]

    src = mirror["source"]
    version = getattr(module, "__version__", "")
    out = []
    out.append("pysceptre signature check")
    out.append(f"mirror: sceptre {src['version']} API snapshot ({src['snapshot']}); "
               f"group-2 changes from the R update are {mirror['planned_source']['status']}")
    out.append(f"group {args.group}"
               + (f": {mirror['groups'][args.group]}" if args.group in mirror["groups"] else " (1 and 2)"))
    out.append(f"module: {args.module}"
               + (f" {version}" if version and version != "unknown" else "")
               + (f" ({args.label})" if args.label else ""))
    header = list(out)
    out.append("")
    out.append(
        f"summary: {len(results)} functions checked: {len(present)} present and matching, "
        f"{len(missing)} missing, {len(arg_bad)} with argument mismatches, "
        f"{len(default_bad)} with default mismatches; "
        f"{len(skipped)} not checked (never/deferred)")

    def label(fn):
        name = fn["python_name"]
        return name if name == fn["r_name"] else f"{name} (R {fn['r_name']})"

    def planned_tag(fn):
        return "  [planned, not final]" if fn.get("planned", "").startswith("new") else ""

    sections = [
        ("MISSING", missing, ("info",)),
        ("ARGUMENT MISMATCH", arg_bad, ("arg_problems", "info")),
        ("DEFAULT MISMATCH", default_bad, ("default_problems",)),
        ("PRESENT", present, ("info",)),
    ]
    tags = {"arg_problems": "argument", "default_problems": "default ", "info": "info    "}
    for title, rs, keys in sections:
        out.append("")
        out.append(f"{title} ({len(rs)})")
        for r in rs:
            out.append(f"  {label(r['fn'])}{planned_tag(r['fn'])}")
            shown = keys
            if title == "DEFAULT MISMATCH" and not r["arg_problems"]:
                shown = ("default_problems", "info")
            for key in shown:
                for p in r[key]:
                    out.append(f"      {tags[key]}: {p}")

    out.append("")
    out.append(f"NOT CHECKED ({len(skipped)})")
    for fn in skipped:
        out.append(f"  {fn['r_name']}: {fn['status']} -- {fn.get('reason', '')}")

    out.append("")
    out.append(f"INFO: extra Python functions, not in the mirror ({len(extra_functions)})")
    for n in extra_functions:
        out.append(f"  {n}")
    for fn in present_never:
        out.append(f"  {fn['python_name']} exists although it is marked {fn['status']}")

    print("\n".join(out))
    if args.json:
        report = json_report(header, out[len(header) + 1], args, mirror, module, version, results, skipped,
                             extra_functions, present_never)
        Path(args.json).write_text(json.dumps(report, indent=2) + "\n")
    failed = bool(missing or arg_bad or default_bad)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
