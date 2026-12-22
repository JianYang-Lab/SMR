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
    print("MCP regression passed: protocol, CWD output discovery, plot spelling and error status.")


if __name__ == "__main__":
    main()
