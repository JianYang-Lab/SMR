#!/usr/bin/env python3
"""Audit tests/cli_capability_ledger.json against SMR's C++ CLI and CTest tests.

Uses only the Python standard library. The audit checks canonical flag completeness
and order, parse_options() parse branches and arity, global-noop parser side effects, the
top-level action dispatch chain and its outputs metadata, and referenced CTest
names / Python scenarios. test_cases records where a flag appears and stays
intentionally partial: flags with an empty test_cases list are counted and
reported without failing the audit. behavioral_cases records scenarios that
assert a flag's effect, each with an "asserts" description; the ledger's
behavioral_required lists the categories (or "all") for which an empty
behavioral_cases list fails the audit.
"""

import argparse
import json
from pathlib import Path
import re
import sys


EXPECTED_FLAG_COUNT = 126
EXPECTED_TOP_LEVEL_ROUTE_COUNT = 23
EXPECTED_LEAF_ROUTE_IDS = [
    "shown", "make_bld", "fmat", "text", "qfile", "meta", "combine", "full_besd",
    "sparse_besd", "plot_triple", "plot_single", "e2e", "query_bld", "query_besd",
    "count_cis", "count_trans", "update_freq", "update_epi_esi", "recode", "multi_v1",
    "multi_v2", "smr", "est_n", "trans",
]
ALLOWED_CATEGORIES = {
    "action", "filter", "format", "heidi", "input", "ld", "meta", "noop",
    "output", "runtime", "threshold",
}
ALLOWED_NOOP_KINDS = {"none", "global_noop"}
REQUIRED_OPTION_FIELDS = {
    "flag", "arity", "category", "applicable_routes", "noop_kind", "test_cases",
    "behavioral_cases",
}
REQUIRED_ROUTE_FIELDS = {
    "id", "dispatch_order", "branch_order", "condition", "actions", "outputs",
}
CONTROL_KEYWORDS = {"if", "while", "for", "switch", "sizeof"}

# Parser side effects that must survive even when the downstream action ignores
# these five options. argv_slots counts per-occurrence value arguments consumed.
GLOBAL_NOOP_CONTRACT = {
    "--efile": {
        "argv_slots": 1,
        "assign_targets": ["ereml_flag_", "e_file_name_"],
        "require_flag_valid_ck": True,
        "require_file_exist": False,
        "echo_flag": True,
    },
    "--esd-std": {
        "argv_slots": 0,
        "assign_targets": ["esdstd_"],
        "require_flag_valid_ck": False,
        "require_file_exist": False,
        "echo_flag": True,
    },
    "--probe-var": {
        "argv_slots": 1,
        "assign_targets": ["vp_file_name_"],
        "require_flag_valid_ck": True,
        "require_file_exist": True,
        "echo_flag": True,
    },
    "--smr-file": {
        "argv_slots": 1,
        "assign_targets": ["smr_rlt_file_name_"],
        "require_flag_valid_ck": True,
        "require_file_exist": True,
        "echo_flag": True,
    },
    "--extract-trait": {
        "argv_slots": 1,
        "assign_targets": ["traitlst_name_"],
        "require_flag_valid_ck": True,
        "require_file_exist": True,
        "echo_flag": True,
    },
}


class AuditError(Exception):
    """Fatal structural error that prevents completing the audit."""


def mask_comments(text):
    """Replace C++ comments with spaces while preserving offsets and strings."""
    out = list(text)
    i, n = 0, len(text)
    while i < n:
        pair = text[i:i + 2]
        if pair == "//":
            j = text.find("\n", i)
            j = n if j == -1 else j
            out[i:j] = " " * (j - i)
            i = j
        elif pair == "/*":
            j = text.find("*/", i + 2)
            if j < 0:
                raise AuditError("unterminated C++ block comment")
            j += 2
            out[i:j] = " " * (j - i)
            i = j
        elif text[i] in "\"'":
            quote = text[i]
            i += 1
            while i < n:
                if text[i] == "\\":
                    i += 2
                    continue
                if text[i] == quote:
                    i += 1
                    break
                i += 1
        else:
            i += 1
    return "".join(out)


def skip_literal(text, pos):
    quote = text[pos]
    i = pos + 1
    while i < len(text):
        if text[i] == "\\":
            i += 2
            continue
        if text[i] == quote:
            return i + 1
        i += 1
    raise AuditError("unterminated C++ string/character literal")


def match_pair(text, pos, open_ch, close_ch):
    if pos >= len(text) or text[pos] != open_ch:
        raise AuditError(f"expected {open_ch!r} at offset {pos}")
    depth = 0
    i = pos
    while i < len(text):
        ch = text[i]
        if ch in "\"'":
            i = skip_literal(text, i)
            continue
        if ch == open_ch:
            depth += 1
        elif ch == close_ch:
            depth -= 1
            if depth == 0:
                return i
        i += 1
    raise AuditError(f"unmatched {open_ch!r} at offset {pos}")


def norm_ws(text):
    return " ".join(text.split())


def called_functions(text):
    return [
        name
        for name in re.findall(r"\b([A-Za-z_]\w*)\s*\(", text)
        if name not in CONTROL_KEYWORDS
    ]


def extract_canonical_flags(hpp_text):
    match = re.search(
        r"\bconst\s+char\s*\*\s*flgs\s*\[\s*\]\s*=\s*\{", hpp_text
    )
    if not match:
        raise AuditError("could not find flgs[] array in src/cli/option_parser.hpp")
    open_brace = hpp_text.index("{", match.start())
    close_brace = match_pair(hpp_text, open_brace, "{", "}")
    flags = re.findall(r'"((?:\\.|[^"\\])*)"', hpp_text[open_brace + 1:close_brace])
    if len(flags) != EXPECTED_FLAG_COUNT:
        raise AuditError(
            f"src/cli/option_parser.hpp flgs[] has {len(flags)} flags; expected {EXPECTED_FLAG_COUNT}"
        )
    duplicates = sorted({f for f in flags if flags.count(f) > 1})
    if duplicates:
        raise AuditError(f"src/cli/option_parser.hpp flgs[] itself contains duplicates: {duplicates}")
    return flags


def extract_option_branches(cpp_masked):
    fn_match = re.search(r"\bCliOptions\s+parse_options\s*\(", cpp_masked)
    if not fn_match:
        raise AuditError("could not find parse_options() definition in src/cli/option_parser.cpp")
    paren_pos = cpp_masked.index("(", fn_match.start())
    paren_end = match_pair(cpp_masked, paren_pos, "(", ")")
    body_open = cpp_masked.index("{", paren_end)
    body_close = match_pair(cpp_masked, body_open, "{", "}")
    fn_body = cpp_masked[body_open + 1:body_close]

    loop_match = re.search(
        r"\bfor\s*\(\s*int\s+i\s*=\s*0\s*;\s*i\s*<\s*option_num\s*;\s*i\+\+\s*\)",
        fn_body,
    )
    if not loop_match:
        raise AuditError("could not find parse_options() parsing for-loop")
    loop_open = fn_body.index("{", loop_match.end())
    loop_close = match_pair(fn_body, loop_open, "{", "}")
    loop_body = fn_body[loop_open + 1:loop_close]

    pattern = re.compile(
        r'strcmp\s*\(\s*(?:option_str\s*\[\s*i\s*\]\s*,\s*"([^"]+)"'
        r'|"([^"]+)"\s*,\s*option_str\s*\[\s*i\s*\])\s*\)'
    )
    branches = {}
    for m in pattern.finditer(loop_body):
        flag = m.group(1) or m.group(2)
        # Find the if/else-if condition parentheses enclosing this strcmp call.
        before = loop_body[:m.start()]
        if_m = list(re.finditer(r"\b(?:else\s+)?if\s*\(", before))[-1]
        cond_open = if_m.end() - 1
        cond_close = match_pair(loop_body, cond_open, "(", ")")
        b_open = cond_close + 1
        while b_open < len(loop_body) and loop_body[b_open].isspace():
            b_open += 1
        if loop_body[b_open] != "{":
            raise AuditError(f"parse branch for {flag} is not a braced block")
        b_close = match_pair(loop_body, b_open, "{", "}")
        branches.setdefault(flag, []).append(loop_body[b_open + 1:b_close])

    # Dispatch starts at the `if (options.shownflag_)` chain in dispatch_options().
    dispatch_pos = cpp_masked.index("if (options.shownflag_)", body_open + 1 + loop_close)
    return branches, dispatch_pos


def branch_arity(branch_text):
    has_next_arg = re.search(r"option_str\s*\[\s*i\s*\+\s*1\s*\]", branch_text)
    if "i--" in branch_text or has_next_arg:
        return "0..1"
    consumed = re.findall(r"option_str\s*\[\s*\+\+i\s*\]", branch_text)
    if not consumed:
        return 0
    if len(consumed) > 1 and "else" not in branch_text:
        raise AuditError("branch consumes multiple positional values on one path")
    return 1


def parse_if_chain(text, pos):
    """Parse if / else-if / final-else chain at or after pos; stop without else."""
    branches = []
    while True:
        head = re.compile(r"\s*(?:else\s+)?if\b").match(text, pos)
        if not head:
            break
        p = head.end()
        while p < len(text) and text[p].isspace():
            p += 1
        paren_end = match_pair(text, p, "(", ")")
        cond = norm_ws(text[p + 1:paren_end])
        b = paren_end + 1
        while text[b].isspace():
            b += 1
        if text[b] == "{":
            b_end = match_pair(text, b, "{", "}") + 1
            body_text = text[b + 1:b_end - 1]
        else:
            b_end = scan_statement_end(text, b)
            body_text = text[b:b_end]
        branches.append((cond, body_text.strip()))

        q = b_end
        while q < len(text) and text[q].isspace():
            q += 1
        if not re.match(r"else\b", text[q:]):
            break
        nxt = q + 4
        while nxt < len(text) and text[nxt].isspace():
            nxt += 1
        if text.startswith("if", nxt):
            pos = nxt
            continue
        if text[nxt] == "{":
            end = match_pair(text, nxt, "{", "}") + 1
            branches.append(("", text[nxt + 1:end - 1].strip()))
        else:
            end = scan_statement_end(text, nxt)
            branches.append(("", text[nxt:end].strip()))
        break
    return branches, pos


def scan_statement_end(text, start):
    depth = 0
    i = start
    while i < len(text):
        if text[i] in "\"'":
            i = skip_literal(text, i)
            continue
        if text[i] == "(":
            depth += 1
        elif text[i] == ")":
            depth -= 1
        elif text[i] == ";" and depth == 0:
            return i + 1
        i += 1
    raise AuditError("unterminated statement in dispatch chain")


def extract_source_routes(cpp_masked, dispatch_pos):
    outer, _ = parse_if_chain(cpp_masked, dispatch_pos)
    if len(outer) != EXPECTED_TOP_LEVEL_ROUTE_COUNT:
        raise AuditError(
            f"src/cli/option_parser.cpp has {len(outer)} top-level dispatch branches; "
            f"expected {EXPECTED_TOP_LEVEL_ROUTE_COUNT}"
        )
    simple_names = [
        name for name in EXPECTED_LEAF_ROUTE_IDS if name not in ("query_bld", "query_besd")
    ]
    simple_iter = iter(simple_names)
    source_routes = []
    lookup_positions = []
    for outer_index, (cond, body_text) in enumerate(outer, start=1):
        if cond == "options.lookup_flag_":
            lookup_positions.append(outer_index)
            inner_start = body_text.index("if (")
            inner, _ = parse_if_chain(body_text[inner_start:], 0)
            if len(inner) != 2 or inner[0][0] != "options.bld_file_name_" or inner[1][0] != "":
                raise AuditError("lookup inner dispatch no longer has its BLD/non-BLD branches")
            source_routes.append({
                "id": "query_bld",
                "dispatch_order": outer_index,
                "branch_order": 1,
                "condition": norm_ws(f"{cond} && {inner[0][0]}"),
                "actions": called_functions(inner[0][1]),
            })
            source_routes.append({
                "id": "query_besd",
                "dispatch_order": outer_index,
                "branch_order": 2,
                "condition": norm_ws(f"{cond} && !({inner[0][0]})"),
                "actions": called_functions(inner[1][1]),
            })
        else:
            source_routes.append({
                "id": next(simple_iter),
                "dispatch_order": outer_index,
                "branch_order": 1,
                "condition": cond,
                "actions": called_functions(body_text),
            })
    try:
        extra = next(simple_iter)
    except StopIteration:
        extra = None
    if extra is not None or [r["id"] for r in source_routes] != EXPECTED_LEAF_ROUTE_IDS:
        raise AuditError(
            "source dispatch route identities/order no longer match expected action mapping: "
            f"{[r['id'] for r in source_routes]}"
        )
    if lookup_positions != [13]:
        raise AuditError(f"lookup_flag dispatch position changed to {lookup_positions}")
    return outer, source_routes


def parse_cmake_tests(cmake_text):
    """Return {ctest_name: python_script_relative_to_tests_or_None} from CMakeLists."""
    clean = re.sub(r"#[^\n]*", "", cmake_text)
    result = {}

    def extract_add_tests(chunk, bindings=None):
        bindings = bindings or {}
        for m in re.finditer(r"\badd_test\s*\(", chunk):
            open_paren = chunk.index("(", m.start())
            close_paren = match_pair(chunk, open_paren, "(", ")")
            block = chunk[open_paren + 1:close_paren]
            name_match = re.search(r"\bNAME\s+([^\s()]+)", block)
            if not name_match:
                continue
            name = name_match.group(1).strip('"')
            for key, value in bindings.items():
                name = name.replace("${" + key + "}", value)
            if "${" in name:
                continue
            script_match = re.search(
                r"\$\{CMAKE_CURRENT_SOURCE_DIR\}/([A-Za-z0-9_.-]+\.py)", block
            )
            script = script_match.group(1) if script_match else None
            if name in result:
                raise AuditError(f"duplicate CTest registration for {name}")
            result[name] = script

    spans = []
    for fm in re.finditer(
        r"\bforeach\s*\(\s*(\w+)\s+IN\s+ITEMS\s+([^)]+)\)(.*?)\bendforeach\s*\(\s*\)",
        clean,
        flags=re.S,
    ):
        var, raw_items, body = fm.group(1), fm.group(2), fm.group(3)
        items = re.findall(r"[A-Za-z0-9_.-]+", raw_items)
        for item in items:
            extract_add_tests(body, {var: item})
        spans.append((fm.start(), fm.end()))

    top_level = list(clean)
    for start, end in spans:
        top_level[start:end] = " " * (end - start)
    extract_add_tests("".join(top_level))
    return result


def check_must_preserve(flag, mp, branch_text, errors):
    expected = GLOBAL_NOOP_CONTRACT[flag]
    if mp != expected:
        errors.append(f"{flag}: must_preserve contract mismatch: {mp!r} != {expected!r}")
    consumed = len(re.findall(r"option_str\s*\[\s*\+\+i\s*\]", branch_text))
    if consumed != expected["argv_slots"]:
        errors.append(
            f"{flag}: parser consumes {consumed} argv slots, expected {expected['argv_slots']}"
        )
    for target in expected["assign_targets"]:
        if not re.search(r"\b" + re.escape(target) + r"\s*=(?!=)", branch_text):
            errors.append(f"{flag}: parser no longer assigns must_preserve target {target}")
    has_ck = "FLAG_VALID_CK" in branch_text
    if has_ck != expected["require_flag_valid_ck"]:
        errors.append(f"{flag}: FLAG_VALID_CK presence changed ({has_ck})")
    has_fexist = re.search(r"\bfile_exist\s*\(", branch_text) is not None
    if has_fexist != expected["require_file_exist"]:
        errors.append(f"{flag}: file_exist presence changed ({has_fexist})")
    echoed = flag in branch_text and ("printf" in branch_text or "std::cout" in branch_text)
    if echoed != expected["echo_flag"]:
        errors.append(f"{flag}: stdout echo behavior changed ({echoed})")


def run_audit(ledger_path, repo_root, list_uncovered=False):
    ledger_path = Path(ledger_path)
    repo_root = Path(repo_root)
    errors = []

    try:
        ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise AuditError(f"cannot load ledger JSON {ledger_path}: {exc}") from exc
    if not isinstance(ledger, dict):
        raise AuditError("ledger root must be a JSON object")

    canonical_flags = extract_canonical_flags(
        (repo_root / "src" / "cli" / "option_parser.hpp").read_text(encoding="utf-8")
    )
    cpp_masked = mask_comments(
        (repo_root / "src" / "cli" / "option_parser.cpp").read_text(encoding="utf-8")
    )
    branches_by_flag, dispatch_pos = extract_option_branches(cpp_masked)

    canonical_set = set(canonical_flags)
    branch_set = set(branches_by_flag)
    if branch_set - canonical_set:
        errors.append(f"parser branches not in flgs[]: {sorted(branch_set - canonical_set)}")
    missing_branches = sorted(canonical_set - branch_set)
    if missing_branches:
        errors.append(f"flags missing parse_options() parse branch: {missing_branches}")
    duplicate_branches = sorted(f for f, bs in branches_by_flag.items() if len(bs) != 1)
    if duplicate_branches:
        errors.append(f"flags with duplicate parse branches: {duplicate_branches}")

    if ledger.get("schema_version") != 1:
        errors.append(f"unsupported schema_version: {ledger.get('schema_version')!r}")
    if ledger.get("canonical_flag_count") != EXPECTED_FLAG_COUNT:
        errors.append(
            f"canonical_flag_count must be {EXPECTED_FLAG_COUNT}, got {ledger.get('canonical_flag_count')!r}"
        )

    # Behavioral coverage is enforced category by category while it is filled
    # in; "all" requires every canonical flag to name its asserting scenarios.
    behavioral_required = ledger.get("behavioral_required", [])
    if behavioral_required != "all":
        valid = (
            isinstance(behavioral_required, list)
            and all(
                isinstance(category, str) and category in ALLOWED_CATEGORIES
                for category in behavioral_required
            )
            and len(set(behavioral_required)) == len(behavioral_required)
        )
        if not valid:
            errors.append("behavioral_required must be 'all' or a list of unique option categories")
            behavioral_required = []

    def behavior_enforced(category):
        return behavioral_required == "all" or category in behavioral_required

    options = ledger.get("options")
    if not isinstance(options, list):
        raise AuditError("ledger 'options' must be an array")

    opt_flags = []
    for index, opt in enumerate(options):
        if not isinstance(opt, dict):
            errors.append(f"options[{index}] is not an object")
            opt_flags.append(None)
            continue
        flag = opt.get("flag")
        opt_flags.append(flag if isinstance(flag, str) else None)
        missing_fields = sorted(REQUIRED_OPTION_FIELDS - set(opt))
        if missing_fields:
            errors.append(f"options[{index}] missing fields {missing_fields}")
            continue
        if not isinstance(flag, str) or not flag.startswith("--"):
            errors.append(f"options[{index}].flag invalid: {flag!r}")

    string_flags = [f for f in opt_flags if isinstance(f, str)]
    duplicates = sorted({f for f in string_flags if string_flags.count(f) > 1})
    if duplicates:
        errors.append(f"ledger has duplicate option entries: {duplicates}")
    missing = sorted(canonical_set - set(string_flags))
    extra = sorted(set(string_flags) - canonical_set)
    if missing:
        errors.append(f"ledger missing canonical flags: {missing}")
    if extra:
        errors.append(f"ledger has extra non-canonical flags: {extra}")
    if not duplicates and not missing and not extra and opt_flags != canonical_flags:
        errors.append("ledger option order does not match src/cli/option_parser.hpp flgs order")

    # Routes: 23 outer C++ branches, with lookup_flag expanding to two leaf actions.
    outer, source_routes = extract_source_routes(cpp_masked, dispatch_pos)
    if ledger.get("top_level_route_count") != len(outer):
        errors.append(
            f"top_level_route_count {ledger.get('top_level_route_count')!r} != source {len(outer)}"
        )
    routes = ledger.get("routes")
    if not isinstance(routes, list):
        raise AuditError("ledger 'routes' must be an array")

    route_ids = []
    for idx, route in enumerate(routes):
        if not isinstance(route, dict):
            errors.append(f"routes[{idx}] is not an object")
            continue
        route_ids.append(route.get("id"))
        missing_rfields = sorted(REQUIRED_ROUTE_FIELDS - set(route))
        if missing_rfields:
            errors.append(f"routes[{idx}] missing fields {missing_rfields}")
    valid_route_ids = set(r["id"] for r in source_routes)
    if len(route_ids) != len(set(route_ids)):
        errors.append("ledger routes contain duplicate ids")
    if route_ids != [r["id"] for r in source_routes]:
        errors.append(
            "ledger route ids/order do not match dispatch order "
            f"(expected {EXPECTED_LEAF_ROUTE_IDS}, got {route_ids})"
        )

    source_by_id = {r["id"]: r for r in source_routes}
    for route in routes:
        if not isinstance(route, dict) or route.get("id") not in source_by_id:
            continue
        rid = route["id"]
        src = source_by_id[rid]
        for key in ("dispatch_order", "branch_order"):
            val = route.get(key)
            if isinstance(val, bool) or not isinstance(val, int) or val != src[key]:
                errors.append(f"route {rid}: {key}={val!r} != source {src[key]!r}")
        cond = route.get("condition")
        if not isinstance(cond, str) or norm_ws(cond) != src["condition"]:
            errors.append(
                f"route {rid}: condition {cond!r} != source condition {src['condition']!r}"
            )
        actions = route.get("actions")
        if not isinstance(actions, list) or not all(isinstance(a, str) for a in actions):
            errors.append(f"route {rid}: actions must be a string list")
        elif actions != src["actions"] or not actions:
            errors.append(f"route {rid}: actions {actions} != source actions {src['actions']}")
        outputs = route.get("outputs")
        if (
            not isinstance(outputs, list)
            or not outputs
            or not all(isinstance(o, str) and o.strip() for o in outputs)
            or len(outputs) != len(set(outputs))
        ):
            errors.append(f"route {rid}: outputs must be a non-empty list of unique strings")

    # Per-option semantic checks now that route IDs are known.
    seen_global_noops = set()
    for opt in options:
        if not isinstance(opt, dict) or not isinstance(opt.get("flag"), str):
            continue
        flag = opt["flag"]
        category = opt.get("category")
        if not isinstance(category, str) or category not in ALLOWED_CATEGORIES:
            errors.append(f"{flag}: invalid category {category!r}")
        arity = opt.get("arity")
        if isinstance(arity, bool) or arity not in (0, 1, "0..1"):
            errors.append(f"{flag}: arity must be 0, 1, or '0..1', got {arity!r}")
        elif flag in branch_set and len(branches_by_flag[flag]) == 1:
            source_arity = branch_arity(branches_by_flag[flag][0])
            if arity != source_arity:
                errors.append(f"{flag}: ledger arity {arity!r} != source arity {source_arity!r}")

        routes_val = opt.get("applicable_routes")
        if not isinstance(routes_val, list) or not all(isinstance(r, str) for r in routes_val):
            errors.append(f"{flag}: applicable_routes must be a list of route ids")
        else:
            if len(routes_val) != len(set(routes_val)):
                errors.append(f"{flag}: duplicate route ids in applicable_routes")
            unknown = sorted(set(routes_val) - valid_route_ids)
            if unknown:
                errors.append(f"{flag}: unknown applicable_routes {unknown}")

        noop_kind = opt.get("noop_kind")
        if noop_kind not in ALLOWED_NOOP_KINDS:
            errors.append(f"{flag}: invalid noop_kind {noop_kind!r}")
        if flag in GLOBAL_NOOP_CONTRACT:
            seen_global_noops.add(flag)
            if noop_kind != "global_noop":
                errors.append(f"{flag}: expected noop_kind='global_noop', got {noop_kind!r}")
            if routes_val != []:
                errors.append(f"{flag}: global noop must have applicable_routes=[]")
            if not isinstance(opt.get("must_preserve"), dict):
                errors.append(f"{flag}: missing must_preserve object")
            elif flag in branch_set and len(branches_by_flag[flag]) == 1:
                check_must_preserve(flag, opt["must_preserve"], branches_by_flag[flag][0], errors)
        else:
            if noop_kind != "none":
                errors.append(f"{flag}: non-global-noop option must use noop_kind='none'")
            if "must_preserve" in opt:
                errors.append(f"{flag}: must_preserve only allowed on the five global noops")
            if isinstance(routes_val, list) and not routes_val:
                errors.append(f"{flag}: non-global-noop option has empty applicable_routes")

    # CTest and scenario references.
    cmake_tests = parse_cmake_tests(
        (repo_root / "tests" / "CMakeLists.txt").read_text(encoding="utf-8")
    )
    if "cli.capability_ledger.audit" not in cmake_tests:
        errors.append("CTest test cli.capability_ledger.audit is not registered in tests/CMakeLists.txt")

    scenario_cache = {}

    def scenario_source(ctest_name):
        if ctest_name not in scenario_cache:
            script_rel = cmake_tests.get(ctest_name)
            if script_rel is None:
                scenario_cache[ctest_name] = None
            else:
                path = repo_root / "tests" / script_rel
                if not path.is_file():
                    raise AuditError(f"CTest Python script missing: {path}")
                scenario_cache[ctest_name] = path.read_text(encoding="utf-8")
        return scenario_cache[ctest_name]

    def validate_cases(flag, cases, field, require_asserts):
        """Validate one scenario-reference list and return (cases, negatives)."""
        if not isinstance(cases, list):
            errors.append(f"{flag}: {field} must be an array (empty is allowed)")
            return 0, 0
        count = 0
        negatives = 0
        seen_refs = set()
        for case in cases:
            if not isinstance(case, dict):
                errors.append(f"{flag}: each {field} item must be an object")
                continue
            ctest = case.get("ctest")
            scenario = case.get("scenario")
            kind = case.get("kind", "positive")
            if not isinstance(ctest, str) or ctest not in cmake_tests:
                errors.append(f"{flag}: referenced CTest test does not exist: {ctest!r}")
                continue
            if not isinstance(scenario, str) or not scenario.strip():
                errors.append(f"{flag}: {field} item needs a non-empty scenario: {case!r}")
                continue
            if kind not in ("positive", "negative"):
                errors.append(f"{flag}: {field} kind must be positive or negative: {kind!r}")
            if require_asserts and (
                not isinstance(case.get("asserts"), str) or not case["asserts"].strip()
            ):
                errors.append(
                    f"{flag}: {field} item needs a non-empty asserts description: {case!r}"
                )
            key = (ctest, scenario, kind)
            if key in seen_refs:
                errors.append(f"{flag}: duplicate {field} reference {key}")
            seen_refs.add(key)
            source_text = scenario_source(ctest)
            if source_text is None:
                errors.append(f"{flag}: CTest {ctest} is not backed by a Python test script")
            elif scenario not in source_text:
                errors.append(
                    f"{flag}: scenario {scenario!r} not found in Python test script for {ctest}"
                )
            count += 1
            if kind == "negative":
                negatives += 1
        return count, negatives

    test_case_count = 0
    negative_case_count = 0
    behavioral_case_count = 0
    behavioral_negative_count = 0
    for opt in options:
        if not isinstance(opt, dict) or not isinstance(opt.get("flag"), str):
            continue
        flag = opt["flag"]
        count, negatives = validate_cases(flag, opt.get("test_cases"), "test_cases", False)
        test_case_count += count
        negative_case_count += negatives
        count, negatives = validate_cases(
            flag, opt.get("behavioral_cases"), "behavioral_cases", True
        )
        behavioral_case_count += count
        behavioral_negative_count += negatives
        if behavior_enforced(opt.get("category")) and not opt.get("behavioral_cases"):
            errors.append(
                f"{flag}: category {opt.get('category')!r} requires behavioral coverage, "
                "but behavioral_cases is empty"
            )

    behavioral_covered = {
        opt["flag"]
        for opt in options
        if isinstance(opt, dict)
        and isinstance(opt.get("flag"), str)
        and opt.get("behavioral_cases")
    }

    covered_flags = {
        opt["flag"] for opt in options
        if isinstance(opt, dict) and isinstance(opt.get("flag"), str) and opt.get("test_cases")
    }
    uncovered_flags = [f for f in canonical_flags if f not in covered_flags]
    stats = {
        "flag_count": len(canonical_flags),
        "top_level_route_count": len(outer),
        "leaf_route_count": len(source_routes),
        "covered_flag_count": len(covered_flags),
        "uncovered_flag_count": len(uncovered_flags),
        "uncovered_flags": uncovered_flags,
        "ctest_count": len(cmake_tests),
        "test_case_reference_count": test_case_count,
        "negative_case_reference_count": negative_case_count,
        "behavioral_case_reference_count": behavioral_case_count,
        "behavioral_negative_case_reference_count": behavioral_negative_count,
        "behavioral_covered_flag_count": len(behavioral_covered),
        "behavioral_required": behavioral_required,
    }

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1, stats

    print(
        f"CLI capability ledger audit passed: {stats['flag_count']}/{EXPECTED_FLAG_COUNT} "
        f"canonical flags matched in flgs order with parse_options() parse branches; "
        f"{stats['top_level_route_count']} top-level dispatch routes "
        f"({stats['leaf_route_count']} leaf routes including query_bld/query_besd) matched in order."
    )
    print(
        f"CTest references valid against {stats['ctest_count']} CTest names in tests/CMakeLists.txt; "
        f"{stats['test_case_reference_count']} scenario/negative references checked "
        f"({stats['negative_case_reference_count']} marked negative)."
    )
    if behavioral_required == "all":
        enforced = "all categories"
    elif behavioral_required:
        enforced = "categories " + ", ".join(behavioral_required)
    else:
        enforced = "no categories yet"
    print(
        f"Behavioral assertions: {len(behavioral_covered)}/{stats['flag_count']} flags "
        f"({behavioral_case_count} cases, {behavioral_negative_count} negative); "
        f"an empty behavioral_cases list fails for {enforced}."
    )
    if uncovered_flags:
        print(
            f"Partial test_cases coverage: {stats['covered_flag_count']} flags referenced, "
            f"{stats['uncovered_flag_count']} flags uncovered (nonzero uncovered is allowed; "
            f"coverage is NOT complete)."
        )
    else:
        print(
            f"All {stats['covered_flag_count']} canonical flags have scenario references. "
            "Line and branch coverage are measured separately by tests/run_coverage.sh."
        )
    if list_uncovered:
        print("Uncovered flags: " + ", ".join(uncovered_flags))
    return 0, stats


def main():
    default_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, default=None, help="ledger JSON path")
    parser.add_argument("--repo-root", type=Path, default=default_root, help="repository root")
    parser.add_argument(
        "--list-uncovered", action="store_true", help="also print all currently uncovered flags"
    )
    args = parser.parse_args()
    ledger = args.ledger or (args.repo_root / "tests" / "cli_capability_ledger.json")
    try:
        code, _ = run_audit(ledger, args.repo_root, args.list_uncovered)
    except Exception as exc:
        print(f"ERROR: CLI capability ledger audit aborted: {exc}", file=sys.stderr)
        return 1
    return code


if __name__ == "__main__":
    sys.exit(main())
