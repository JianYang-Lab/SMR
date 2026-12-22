#!/usr/bin/env python3
"""Regression tests for the stdio JSON-RPC SMR MCP wrapper."""

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SERVER = REPO_ROOT / ".claude" / "mcp" / "smr_mcp_server.py"
if str(REPO_ROOT / "tests") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "tests"))

from run_data_management_regression import write_dense_besd
from run_regression import GENERATOR, run_command


def request(req_id, method, params=None):
    message = {"jsonrpc": "2.0", "id": req_id, "method": method}
    if params is not None:
        message["params"] = params
    return message


def call_tool(req_id, name, arguments):
    return request(req_id, "tools/call", {"name": name, "arguments": arguments})


def run_server_messages(binary, server_cwd, execution_cwd, requests):
    environment = dict(os.environ)
    environment.update(
        {
            "SMR_BIN": str(binary),
            "SMR_MCP_CWD": str(execution_cwd) if execution_cwd is not None else "",
            "SMR_MCP_TIMEOUT": "30",
        }
    )
    if execution_cwd is None:
        environment.pop("SMR_MCP_CWD")
    process = subprocess.Popen(
        [sys.executable, str(SERVER)],
        cwd=server_cwd,
        env=environment,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    payload = "".join(json.dumps(item) + "\n" for item in requests)
    stdout, stderr = process.communicate(payload, timeout=45)
    if process.returncode != 0:
        raise AssertionError(f"MCP server exited {process.returncode}: {stderr}")
    return [json.loads(line) for line in stdout.splitlines() if line.strip()]


def run_server(binary, server_cwd, execution_cwd, requests):
    responses = run_server_messages(binary, server_cwd, execution_cwd, requests)
    by_id = {response.get("id"): response for response in responses}
    if set(by_id) != {item["id"] for item in requests}:
        raise AssertionError(f"MCP response IDs {set(by_id)} != requested {set(by_id)}")
    return by_id


def result_text(response):
    if "error" in response:
        raise AssertionError(f"Unexpected JSON-RPC error: {response['error']}")
    content = response["result"]["content"]
    if len(content) != 1 or content[0]["type"] != "text":
        raise AssertionError(f"Unexpected MCP content: {content}")
    return content[0]["text"]


def make_query_dataset(work_dir):
    snps = [
        {"chr": 1, "id": "rs1000", "gd": 0, "bp": 1000000, "a1": "A", "a2": "G", "freq": 0.25},
        {"chr": 1, "id": "rs1001", "gd": 0, "bp": 1008000, "a1": "C", "a2": "T", "freq": 0.4},
    ]
    probes = [{"chr": 1, "id": "PROBE1", "gd": 0, "bp": 1002000, "gene": "GENE1", "orien": "+"}]
    cells = {(0, 0): (0.8, 0.2), (0, 1): (0.4, 0.2)}
    prefix = work_dir / "query"
    write_dense_besd(prefix, snps, probes, cells)
    return prefix


def test_protocol_and_output(binary, work_dir):
    server_cwd = work_dir / "server"
    execution_cwd = work_dir / "execution"
    server_cwd.mkdir(parents=True)
    execution_cwd.mkdir()
    prefix = make_query_dataset(execution_cwd)
    responses = run_server(
        binary,
        server_cwd,
        execution_cwd,
        [
            request(1, "initialize", {}),
            request(2, "tools/list", {}),
            request(3, "ping", {}),
            call_tool(
                4,
                "run_raw_command",
                {"args": ["--beqtl-summary", str(prefix), "--query", "1", "--out", "result"]},
            ),
        ],
    )
    initialize = responses[1]["result"]
    if initialize["serverInfo"]["name"] != "smr-mcp-server" or not initialize["capabilities"]["tools"]:
        raise AssertionError(f"Invalid initialize result: {initialize}")
    tools = responses[2]["result"]["tools"]
    if len(tools) != 17 or len({tool["name"] for tool in tools}) != 17:
        raise AssertionError(f"Expected 17 unique tools, got {len(tools)}")
    if responses[3]["result"] != {}:
        raise AssertionError(f"Invalid ping result: {responses[3]}")

    response = responses[4]
    text = result_text(response)
    output_path = execution_cwd / "result.txt"
    if not output_path.is_file():
        raise AssertionError("Raw MCP command did not create query output in SMR_MCP_CWD")
    if response["result"].get("isError"):
        raise AssertionError(f"Successful raw command marked as error: {text}")
    if "Status: SUCCESS" not in text or str(output_path) not in text:
        raise AssertionError(f"Output file from SMR_MCP_CWD was not reported: {text}")


def test_plot_flag_spelling(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    responses = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                10,
                "plot_smr",
                {
                    "bfile": str(work_dir / "missing_bed"),
                    "gwas_summary": str(work_dir / "missing.ma"),
                    "beqtl_summary": str(work_dir / "missing"),
                    "out": str(work_dir / "plot"),
                },
            )
        ],
    )
    response = responses[10]
    if not response["result"].get("isError"):
        raise AssertionError("plot_smr unexpectedly succeeded with missing inputs")
    text = result_text(response)
    if "--max_num_ld" not in text or "--max-num-ld" in text:
        raise AssertionError(f"plot_smr emitted an invalid LD-limit flag: {text}")


def test_tool_argument_contracts(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    bld = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                40,
                "make_bld",
                {"bfile": str(work_dir / "missing"), "out": str(work_dir / "ld")},
            )
        ],
    )[40]
    bld_text = result_text(bld)
    if not bld["result"].get("isError") or "--r" not in bld_text or "--r2" in bld_text:
        raise AssertionError(f"make_bld did not emit a valid LD measure: {bld_text}")

    plot = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                41,
                "plot_smr",
                {
                    "bfile": str(work_dir / "missing_bed"),
                    "gwas_summary": str(work_dir / "missing.ma"),
                    "beqtl_summary": str(work_dir / "missing"),
                    "out": str(work_dir / "plot"),
                    "probe": "PROBE1",
                    "probe_wind": 200,
                    "gene_list": str(work_dir / "genes.txt"),
                },
            )
        ],
    )[41]
    plot_text = result_text(plot)
    for flag in ("--probe", "--probe-wind", "--gene-list"):
        if flag not in plot_text:
            raise AssertionError(f"plot_smr omitted required {flag}: {plot_text}")

    meta = run_server(
        binary,
        work_dir,
        work_dir,
        [call_tool(42, "meta_analysis", {"besd_flist": "unused", "out": "unused", "method": "bogus"})],
    )[42]
    if not meta["result"].get("isError") or "Unsupported meta-analysis method" not in result_text(meta):
        raise AssertionError(f"Unknown meta-analysis method was not rejected: {result_text(meta)}")


def test_text_import(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    matrix = work_dir / "matrix.txt"
    lines = ["SNP\tgene\tbeta\tt_stat\tp"]
    for index in range(3):
        lines.append(f"rsA{index}\tGENE1\t0.2\t2\t0.01")
        lines.append(f"rsA{index}\tGENE2\t-0.2\t-2\t0.01")
    matrix.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for req_id, tool_name in ((50, "make_besd"), (51, "make_besd_dense")):
        output_prefix = work_dir / f"imported_{req_id}"
        response = run_server(
            binary,
            work_dir,
            work_dir,
            [
                call_tool(
                    req_id,
                    tool_name,
                    {
                        "eqtl_summary": str(matrix),
                        "format": "matrix_eqtl",
                        "out": str(output_prefix),
                    },
                )
            ],
        )[req_id]
        text = result_text(response)
        if response["result"].get("isError"):
            raise AssertionError(f"{tool_name} text import failed: {text}")
        for suffix in (".besd", ".esi", ".epi"):
            if not output_prefix.with_suffix(suffix).is_file():
                raise AssertionError(f"{tool_name} did not create {suffix}: {text}")
        if "--matrix-eqtl-format" not in text:
            raise AssertionError(f"{tool_name} omitted the selected text format: {text}")


def test_bld_and_plot_execution(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    fixture = work_dir / "fixture"
    run_command(
        [sys.executable, GENERATOR, "--output-dir", fixture, "--seed", "42"],
        work_dir / "generator.log",
        timeout=90,
    )
    manifest = json.loads((fixture / "manifest.json").read_text(encoding="utf-8"))
    besd_prefix = fixture / "besd"
    run_command(
        [binary, "--qfile", fixture / "eqtl.qfile", "--make-besd-dense", "--out", besd_prefix],
        work_dir / "make_besd.log",
    )
    gene_list = work_dir / "genes.txt"
    gene_list.write_text(
        "".join(
            f"{probe['chr']}\t{probe['bp'] - 1000}\t{probe['bp'] + 1000}\t{probe['gene']}\t{probe['orientation']}\n"
            for probe in manifest["probe"]
        ),
        encoding="utf-8",
    )
    probe_id = manifest["probe"][0]["probe_id"]
    responses = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(60, "make_bld", {"bfile": str(fixture / "reference"), "out": str(work_dir / "ld")}),
            call_tool(
                61,
                "plot_smr",
                {
                    "bfile": str(fixture / "reference"),
                    "gwas_summary": str(fixture / "gwas.ma"),
                    "beqtl_summary": str(besd_prefix),
                    "out": str(work_dir / "smr"),
                    "probe": probe_id,
                    "probe_wind": 200,
                    "gene_list": str(gene_list),
                },
            ),
        ],
    )
    bld_text = result_text(responses[60])
    if responses[60]["result"].get("isError"):
        raise AssertionError(f"make_bld failed with a valid fixture: {bld_text}")
    for suffix in (".bld", ".esi"):
        if not (work_dir / f"ld{suffix}").is_file():
            raise AssertionError(f"make_bld did not create {suffix}: {bld_text}")

    plot_text = result_text(responses[61])
    plot_path = work_dir / "plot" / f"smr.{probe_id}.txt"
    if responses[61]["result"].get("isError") or not plot_path.is_file():
        raise AssertionError(f"plot_smr did not create {plot_path}: {plot_text}")
    if str(plot_path) not in plot_text:
        raise AssertionError(f"plot_smr did not report its plot artifact: {plot_text}")


def test_output_prefix_semantics(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = make_query_dataset(work_dir)
    last = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                70,
                "run_raw_command",
                {"args": ["--beqtl-summary", str(prefix), "--query", "1", "--out", "one", "--out", "two"]},
            )
        ],
    )[70]
    if not (work_dir / "two.txt").is_file() or str(work_dir / "two.txt") not in result_text(last):
        raise AssertionError(f"Last --out value did not win: {result_text(last)}")

    reset = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                71,
                "run_raw_command",
                {"args": ["--beqtl-summary", str(prefix), "--out", "--query", "1"]},
            )
        ],
    )[71]
    if not (work_dir / "smr.txt").is_file() or str(work_dir / "smr.txt") not in result_text(reset):
        raise AssertionError(f"--out followed by a flag did not use the default prefix: {result_text(reset)}")


def test_update_tool_outputs(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = make_query_dataset(work_dir)
    epi_input = work_dir / "update.epi"
    epi_input.write_bytes(prefix.with_suffix(".epi").read_bytes())
    response = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                80,
                "update_epi_esi",
                {
                    "beqtl_summary": str(prefix),
                    "out": "ignored",
                    "epi_file": str(epi_input),
                },
            )
        ],
    )[80]
    text = result_text(response)
    for path in (prefix.with_suffix(".epi"), Path(f"{prefix}.bak.epi")):
        if str(path) not in text:
            raise AssertionError(f"Update did not report in-place artifact {path}: {text}")

    empty = run_server(
        binary,
        work_dir,
        work_dir,
        [call_tool(81, "update_epi_esi", {"beqtl_summary": str(prefix), "out": "ignored"})],
    )[81]
    if not empty["result"].get("isError") or "at least one" not in result_text(empty).lower():
        raise AssertionError(f"Empty update was not rejected explicitly: {result_text(empty)}")

    freq_input = work_dir / "freq.txt"
    freq_input.write_text("rs1000\tA\tG\t0.3\n", encoding="utf-8")
    freq_response = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                82,
                "update_freq",
                {
                    "beqtl_summary": str(prefix),
                    "out": "ignored",
                    "freq_file": str(freq_input),
                },
            )
        ],
    )[82]
    freq_text = result_text(freq_response)
    for path in (prefix.with_suffix(".esi"), Path(f"{freq_input}.unmatched.snp.list")):
        if str(path) not in freq_text:
            raise AssertionError(f"Frequency update did not report {path}: {freq_text}")


def test_recode_and_summary_outputs(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = make_query_dataset(work_dir)
    responses = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                90,
                "run_raw_command",
                {"args": ["--beqtl-summary", str(prefix), "--recode", "--out", "recoded"]},
            ),
            call_tool(91, "make_besd", {"eqtl_summary": str(prefix), "out": str(work_dir / "transformed")}),
        ],
    )
    recoded_text = result_text(responses[90])
    if str(work_dir / "recoded.raw") not in recoded_text:
        raise AssertionError(f"Recode output was not reported: {recoded_text}")
    summary_text = result_text(responses[91])
    if str(work_dir / "transformed.summary") not in summary_text:
        raise AssertionError(f"BESD summary output was not reported: {summary_text}")


def test_protocol_validation(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    responses = run_server_messages(
        binary,
        work_dir,
        work_dir,
        [
            {"jsonrpc": "2.0", "method": "ping"},
            [],
            None,
            "not an object",
            {"jsonrpc": "2.0", "id": 20, "method": "ping", "params": None},
            {"jsonrpc": "2.0", "id": 21},
        ],
    )
    if len(responses) != 5:
        raise AssertionError(f"Expected five protocol error responses and no notification reply: {responses}")
    for response in responses[:3]:
        if response.get("id") is not None or response.get("error", {}).get("code") != -32600:
            raise AssertionError(f"Invalid non-object request response: {response}")
    if responses[3].get("id") != 20 or responses[3].get("error", {}).get("code") != -32602:
        raise AssertionError(f"Invalid params response: {responses[3]}")
    if responses[4].get("id") != 21 or responses[4].get("error", {}).get("code") != -32600:
        raise AssertionError(f"Invalid missing-method response: {responses[4]}")


def test_status_uses_exact_line(binary, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = make_query_dataset(work_dir)
    output_path = work_dir / "FAILED_out.txt"
    responses = run_server(
        binary,
        work_dir,
        work_dir,
        [
            call_tool(
                30,
                "run_raw_command",
                {"args": ["--beqtl-summary", str(prefix), "--query", "1", "--out", "FAILED_out"]},
            )
        ],
    )
    response = responses[30]
    if response["result"].get("isError") or not output_path.is_file():
        raise AssertionError(f"Successful FAILED-named output was marked as error: {result_text(response)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()
    binary = args.smr.resolve()
    work_dir = args.work_dir.resolve()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=False)
    test_protocol_and_output(binary, work_dir / "protocol")
    test_plot_flag_spelling(binary, work_dir / "plot")
    test_protocol_validation(binary, work_dir / "validation")
    test_status_uses_exact_line(binary, work_dir / "status")
    test_tool_argument_contracts(binary, work_dir / "arguments")
    test_text_import(binary, work_dir / "text_import")
    test_bld_and_plot_execution(binary, work_dir / "execution")
    test_output_prefix_semantics(binary, work_dir / "prefixes")
    test_update_tool_outputs(binary, work_dir / "updates")
    test_recode_and_summary_outputs(binary, work_dir / "suffixes")
    print("MCP regression passed: protocol, tools, execution and output reporting.")


if __name__ == "__main__":
    main()
