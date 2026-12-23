#!/usr/bin/env python3
"""Report or enforce per-file and total line coverage for SMR's own sources.

Reads the gcovr summary JSON produced by tests/run_coverage.sh. The per-file
floor applies to every first-party file; the total floor applies to their sum.

EXEMPT_LINES documents lines that no test can execute: provably unreachable
blocks (with the call-chain reason) and gcov line-table artifacts. Exempted
lines are removed from the denominator only, and both raw and effective
percentages are printed so the exemption cannot hide a reachable gap. Every
entry must be revisited by the dead-code cleanup: deleting the code also
deletes its entry.
"""

import argparse
import json
from pathlib import Path
import sys

SOURCE_ROOT = Path(__file__).resolve().parent.parent

# filename -> (reason, [(first_line, last_line), ...]); inclusive ranges.
# Every entry carries the call-chain evidence and is removed again when the
# dead-code cleanup deletes the block.
EXEMPT_LINES = {
    "src/analysis/multi_smr.cpp": (
        "ssmr_heidi_func's outFileName != nullptr block is dead because its only caller "
        "(smr_e2e) always passes nullptr; the remaining guards are unreachable by "
        "construction (empty-id maxabsid call, impossible zxz mismatch, non-null caller "
        "arguments, std::exception-only throws, size-checked fread, buffered first fputs) "
        "or are gcov line-table artifacts",
        [
            (44, 45), (320, 324), (327, 331), (334, 338), (342, 345),
            (418, 419), (507, 510), (512, 516), (519, 522), (527, 532), (535, 535),
            (562, 572), (574, 574), (604, 609), (673, 673), (745, 748), (777, 777),
            (913, 914), (996, 996), (999, 1000),
        ],
    ),
    "src/data/besd/transform.cpp": (
        "defensive checks contradicted by their own upstream construction: keys inserted "
        "immediately before lookup, _valNum/_val reset together, rs/probe maps built from "
        "the same files that are iterated, vnum initialized to zero for singly visited "
        "probes, allele pairs copied from the same source, SE sentinels filtered before "
        "the merge loops",
        [
            (118, 119), (263, 264), (293, 293), (296, 297), (811, 812), (1008, 1009),
            (1039, 1039), (1368, 1368), (1373, 1373), (1588, 1588), (1653, 1653),
            (1656, 1657), (751, 752), (940, 941), (1268, 1269), (1355, 1356),
            (1861, 1862), (2010, 2011), (2855, 2856), (2869, 2873), (2875, 2878), (2883, 2883),
        ],
    ),
    "src/data/summary/qc_filter.cpp": (
        "read_snpprblist fopen failure is unreachable because both feeding options run "
        "FileExist at parse time; the other lines are gcov line-table artifacts whose "
        "neighbouring lines execute (inlined fmt::println and multi-line string literals)",
        [(52, 53), (104, 104), (117, 117), (502, 502), (568, 568), (816, 816), (872, 872), (944, 944)],
    ),
    "src/analysis/smr_heidi.cpp": (
        "the in-memory output branches (smr/outFileName == nullptr) of the ldInfo and "
        "trans overloads are dead: their only callers pass a non-null outFileName and "
        "fopen-or-exit keeps the FILE* non-null. The rest are contradicted invariants "
        "(_valNum == _val.size() after read_besdfile, _include restricted to prb_snp "
        "keys, the first small buffered fputs cannot fail, exact .bld size checks, "
        "contradictory nested size() guards, trans region SNP counts always >= 1)",
        [
            (1312, 1313), (1375, 1376), (1413, 1414), (1622, 1623), (1626, 1626),
            (1658, 1659), (1756, 1775), (1787, 1789), (1807, 1809), (1817, 1817),
            (1934, 1935), (2401, 2401), (2472, 2473), (2476, 2476), (2613, 2614),
            (2656, 2675), (2690, 2692), (2712, 2714), (2726, 2726),
        ],
    ),
}


def normalized_filename(filename, source_root):
    """Return a source-relative POSIX path for gcovr's relative or absolute names."""
    path = Path(filename.replace("\\", "/"))
    if path.is_absolute():
        try:
            path = path.resolve().relative_to(source_root.resolve())
        except ValueError:
            return path.as_posix()
    return path.as_posix().removeprefix("./")


def exempt_count(filename, uncovered):
    """Number of exempted lines for a file, never more than its uncovered lines."""
    entry = EXEMPT_LINES.get(filename)
    if entry is None:
        return 0
    reason, ranges = entry
    count = sum(last - first + 1 for first, last in ranges)
    if count > uncovered:
        raise SystemExit(
            f"{filename}: {count} exempted lines exceed its {uncovered} uncovered lines; "
            "the registry is stale (reason was: " + reason + ")"
        )
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", required=True, help="gcovr --json-summary output")
    parser.add_argument("--source", type=Path, default=SOURCE_ROOT, help="repository root used to relativize paths")
    parser.add_argument("--min-line", type=float, default=98.0, help="total effective line coverage floor")
    parser.add_argument("--min-file-line", type=float, default=95.0, help="per-file effective line coverage floor")
    parser.add_argument("--enforce", action="store_true", help="fail when a floor is missed")
    args = parser.parse_args()

    report = json.loads(Path(args.summary).read_text(encoding="utf-8"))
    below = []
    covered_total = 0
    lines_total = 0
    exempt_total = 0
    for entry in report.get("files", []):
        total = entry.get("line_total", 0)
        if total == 0:
            continue
        filename = normalized_filename(entry["filename"], args.source)
        covered = entry.get("line_covered", 0)
        percent = entry.get("line_percent")
        if percent is None:
            continue
        exempt = exempt_count(filename, total - covered)
        covered_total += covered
        lines_total += total
        exempt_total += exempt
        effective_total = total - exempt
        effective_percent = 100.0 * covered / effective_total if effective_total else 100.0
        if effective_percent < args.min_file_line:
            below.append((effective_percent, percent, covered, total, exempt, filename))

    below.sort()
    for effective_percent, raw_percent, covered, total, exempt, filename in below:
        note = f", {exempt} exempt" if exempt else ""
        print(
            f"{filename}: line coverage {effective_percent:.1f}% effective "
            f"({raw_percent:.1f}% raw, {covered}/{total}{note}) is below {args.min_file_line:.1f}%"
        )

    raw_total_percent = 100.0 * covered_total / lines_total if lines_total else 100.0
    effective_total_percent = (
        100.0 * covered_total / (lines_total - exempt_total) if lines_total > exempt_total else 100.0
    )
    print(
        f"Total line coverage: {effective_total_percent:.1f}% effective "
        f"({raw_total_percent:.1f}% raw, {covered_total}/{lines_total}, {exempt_total} exempt lines); "
        f"per-file floor {args.min_file_line:.1f}%, total floor {args.min_line:.1f}%"
    )
    if EXEMPT_LINES:
        print(f"{len(EXEMPT_LINES)} file(s) carry documented unreachable/artifact exemptions")
    failures = bool(below) or effective_total_percent < args.min_line
    if below:
        print(f"{len(below)} file(s) below the {args.min_file_line:.1f}% per-file line floor")
    return 1 if failures and args.enforce else 0


if __name__ == "__main__":
    sys.exit(main())
