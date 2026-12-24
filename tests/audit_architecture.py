#!/usr/bin/env python3
"""Audit SMR's source-layer and CMake dependency boundaries using only stdlib."""

from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parent.parent
SOURCE_SUFFIXES = {".cpp", ".h", ".hpp"}
INCLUDE_RE = re.compile(r'^\s*#\s*include\s*["<]([^">]+)[">]', re.MULTILINE)


def include_targets(path):
    return INCLUDE_RE.findall(path.read_text(encoding="utf-8"))


def link_block(cmake_text, target):
    match = re.search(
        rf"target_link_libraries\s*\(\s*{re.escape(target)}\s+PUBLIC(.*?)\)",
        cmake_text,
        re.DOTALL,
    )
    if match is None:
        raise ValueError(f"missing PUBLIC target_link_libraries block for {target}")
    return match.group(1)


def main():
    failures = []

    umbrella = ROOT / "src" / "SMR_data.hpp"
    if umbrella.exists():
        failures.append("src/SMR_data.hpp still exists")

    for path in sorted((ROOT / "src" / "data").rglob("*")):
        if path.is_file() and path.suffix in SOURCE_SUFFIXES:
            for include in include_targets(path):
                if include.startswith("analysis/"):
                    failures.append(f"{path.relative_to(ROOT)} includes {include}")

    for path in sorted((ROOT / "src" / "analysis").rglob("*")):
        if path.is_file() and path.suffix in SOURCE_SUFFIXES:
            for include in include_targets(path):
                if include.startswith("workflows/"):
                    failures.append(f"{path.relative_to(ROOT)} includes {include}")

    cli_source = ROOT / "src" / "cli" / "option_parser.cpp"
    for include in include_targets(cli_source):
        if include.startswith("analysis/smr/") or include == "analysis/multi_smr.h":
            failures.append(f"src/cli/option_parser.cpp includes {include}")

    try:
        cmake_text = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
        cli_links = link_block(cmake_text, "smr_cli")
        workflow_links = link_block(cmake_text, "smr_workflows")
    except ValueError as error:
        failures.append(str(error))
    else:
        for library in ("smr_analysis_multi", "smr_analysis_smr"):
            if re.search(rf"\b{library}\b", cli_links):
                failures.append(f"smr_cli directly links {library}")
        for library in ("smr_besd", "smr_analysis_meta"):
            if not re.search(rf"\b{library}\b", workflow_links):
                failures.append(f"smr_workflows does not directly link {library}")

    if failures:
        print("Architecture dependency audit failed:", file=sys.stderr)
        for failure in failures:
            print(f"  - {failure}", file=sys.stderr)
        return 1

    print("Architecture dependency audit passed: 6 boundary checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
