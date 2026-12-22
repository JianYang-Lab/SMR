#!/usr/bin/env python3
"""Interleaved A/B performance benchmark for SMR (Python stdlib only)."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time


GENERATOR = Path(__file__).with_name("generate_synthetic.py")
SCENARIOS = ("make-besd", "query-besd", "combine-besd", "make-bld", "smr-bfile", "smr-bld", "smr-only")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_revision():
    repository = Path(__file__).resolve().parent.parent
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repository, capture_output=True, text=True, check=True)
    status = subprocess.run(["git", "status", "--porcelain"], cwd=repository, capture_output=True, text=True, check=True)
    return {"commit": head.stdout.strip(), "dirty": bool(status.stdout.strip())}


def cpu_description():
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(encoding="utf-8").splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor()


def environment(threads):
    result = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        result[name] = str(threads)
    result["OMP_DYNAMIC"] = "FALSE"
    result["MKL_DYNAMIC"] = "FALSE"
    return result


def run_setup(command, log_path):
    result = subprocess.run(
        [str(item) for item in command],
        capture_output=True,
        text=True,
        env=environment(1),
        check=False,
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode != 0:
        raise RuntimeError(f"Setup command failed: {command}\n{(result.stdout + result.stderr)[-4000:]}")


def run_timed(command, log_path, threads):
    """Measure one child with wait4 so max RSS belongs to this run alone."""
    started = time.perf_counter()
    with Path(log_path).open("w") as log:
        pid = os.fork()
        if pid == 0:
            try:
                os.dup2(log.fileno(), sys.stdout.fileno())
                os.dup2(log.fileno(), sys.stderr.fileno())
                argv = [str(item) for item in command]
                os.execve(argv[0], argv, environment(threads))
            finally:
                os._exit(127)
        _, status, usage = os.wait4(pid, 0)
    elapsed = time.perf_counter() - started
    exit_code = os.waitstatus_to_exitcode(status)
    if exit_code != 0:
        tail = Path(log_path).read_text(encoding="utf-8", errors="replace")[-4000:]
        raise RuntimeError(f"Benchmark command exited {exit_code}: {command}\n{tail}")
    rss_kib = usage.ru_maxrss if sys.platform != "darwin" else usage.ru_maxrss // 1024
    return {
        "wall_seconds": elapsed,
        "cpu_seconds": usage.ru_utime + usage.ru_stime,
        "max_rss_kib": rss_kib,
    }


def scenario_command(scenario, binary, input_dir, prepared_dir, output_prefix, threads, ld_wind):
    if scenario == "make-besd":
        return [binary, "--qfile", input_dir / "eqtl.qfile", "--make-besd", "--out", output_prefix]
    if scenario == "query-besd":
        return [binary, "--beqtl-summary", prepared_dir / "eqtl_dense", "--query", "1e-5", "--out", output_prefix]
    if scenario == "combine-besd":
        return [binary, "--besd-flist", prepared_dir / "combine.list", "--out", output_prefix]
    if scenario == "make-bld":
        return [
            binary,
            "--bfile",
            input_dir / "reference",
            "--make-bld",
            "--r",
            "--ld-wind",
            ld_wind,
            "--out",
            output_prefix,
        ]
    if scenario == "smr-only":
        return [
            binary,
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            prepared_dir / "eqtl_dense",
            "--smr",
            "--heidi-off",
            "--thread-num",
            threads,
            "--out",
            output_prefix,
        ]
    reference_flag = "--bfile" if scenario == "smr-bfile" else "--bld"
    reference = input_dir / "reference" if scenario == "smr-bfile" else prepared_dir / "ld"
    eqtl = prepared_dir / "eqtl_dense" if scenario == "smr-bfile" else prepared_dir / "eqtl_sparse"
    return [
        binary,
        reference_flag,
        reference,
        "--gwas-summary",
        input_dir / "gwas.ma",
        "--beqtl-summary",
        eqtl,
        "--smr",
        "--thread-num",
        threads,
        "--out",
        output_prefix,
    ]


def artifact_paths(scenario, output_prefix):
    if scenario in ("make-besd",):
        return [output_prefix.with_suffix(suffix) for suffix in (".besd", ".esi", ".epi")]
    if scenario == "query-besd":
        return [output_prefix.with_suffix(".txt")]
    if scenario == "combine-besd":
        return [output_prefix.with_suffix(suffix) for suffix in (".besd", ".esi", ".epi", ".summary")]
    if scenario == "make-bld":
        return [output_prefix.with_suffix(suffix) for suffix in (".bld", ".esi")]
    return [output_prefix.with_suffix(".smr")]


def prepare(binary, input_dir, prepared_dir, scenarios):
    prepared_dir.mkdir(parents=True, exist_ok=True)
    if any(name in scenarios for name in ("query-besd", "combine-besd", "smr-bfile", "smr-bld", "smr-only")):
        for name, flag in (("eqtl_sparse", "--make-besd"), ("eqtl_dense", "--make-besd-dense")):
            run_setup(
                [binary, "--qfile", input_dir / "eqtl.qfile", flag, "--out", prepared_dir / name],
                prepared_dir / "logs" / f"{name}.log",
            )
    if "combine-besd" in scenarios:
        (prepared_dir / "combine.list").write_text(f"{prepared_dir / 'eqtl_sparse'}\n", encoding="utf-8")
    if "smr-bld" in scenarios:
        run_setup(
            [
                binary,
                "--bfile",
                input_dir / "reference",
                "--make-bld",
                "--r",
                "--ld-wind",
                "100",
                "--out",
                prepared_dir / "ld",
            ],
            prepared_dir / "logs" / "ld.log",
        )


def summarize(run):
    return {
        "wall_seconds": run["wall_seconds"],
        "cpu_seconds": run["cpu_seconds"],
        "max_rss_kib": run["max_rss_kib"],
        "artifact_sha256": run["hashes"][0],
        "repeat_hashes_stable": all(value == run["hashes"][0] for value in run["hashes"][1:]),
        "median_wall_seconds": statistics.median(run["wall_seconds"]),
        "median_cpu_seconds": statistics.median(run["cpu_seconds"]),
        "median_max_rss_kib": statistics.median(run["max_rss_kib"]),
        "wall_range_seconds": [min(run["wall_seconds"]), max(run["wall_seconds"])],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=20261222)
    parser.add_argument("--individuals", type=int, default=512)
    parser.add_argument("--snps", type=int, default=6000)
    parser.add_argument("--probes", type=int, default=80)
    parser.add_argument("--ld-wind", type=int, default=100)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--scenarios", nargs="+", choices=SCENARIOS, default=list(SCENARIOS))
    args = parser.parse_args()
    if not hasattr(os, "fork") or not hasattr(os, "wait4"):
        parser.error("run_benchmark.py requires POSIX fork/wait4 for per-run resource measurements")
    if args.repeats < 1 or args.warmups < 0 or any(value < 1 for value in args.threads):
        parser.error("--repeats and --threads must be positive; --warmups must be non-negative")

    baseline = args.baseline.resolve()
    candidate = args.candidate.resolve()
    input_dir = args.work_dir / "input"
    prepared_dir = args.work_dir / "prepared"
    input_dir.mkdir(parents=True, exist_ok=True)
    run_setup(
        [
            sys.executable,
            GENERATOR,
            "--output-dir",
            input_dir,
            "--seed",
            args.seed,
            "--individuals",
            args.individuals,
            "--snps",
            args.snps,
            "--probes",
            args.probes,
            "--no-include-dosages",
        ],
        args.work_dir / "generator.log",
    )
    prepare(baseline, input_dir, prepared_dir, set(args.scenarios))

    implementations = {"baseline": baseline, "candidate": candidate}
    measurements = {}
    output_mismatches = []
    for scenario in args.scenarios:
        for threads in args.threads:
            key = f"{scenario}/threads-{threads}"
            measurements[key] = {}
            run_dir = args.work_dir / "runs" / scenario / f"threads-{threads}"
            run_dir.mkdir(parents=True, exist_ok=True)
            for label, binary in implementations.items():
                measurements[key][label] = {"wall_seconds": [], "cpu_seconds": [], "max_rss_kib": [], "hashes": []}

            for iteration in range(args.warmups + args.repeats):
                order = list(implementations.items())
                if iteration % 2:
                    order.reverse()
                for label, binary in order:
                    output_prefix = run_dir / label / "output"
                    output_prefix.parent.mkdir(parents=True, exist_ok=True)
                    command = scenario_command(
                        scenario, binary, input_dir, prepared_dir, output_prefix, threads, args.ld_wind
                    )
                    log_path = run_dir / label / f"iteration-{iteration}.log"
                    measured = run_timed(command, log_path, threads)
                    hashes = [sha256(path) for path in artifact_paths(scenario, output_prefix)]
                    if iteration >= args.warmups:
                        for metric in ("wall_seconds", "cpu_seconds", "max_rss_kib"):
                            measurements[key][label][metric].append(measured[metric])
                        measurements[key][label]["hashes"].append(hashes)

            for label in implementations:
                hashes = measurements[key][label]["hashes"]
                if any(value != hashes[0] for value in hashes[1:]):
                    output_mismatches.append(f"{key}/{label}: outputs differ between repeats")
                measurements[key][label]["repeat_hashes_stable"] = all(value == hashes[0] for value in hashes[1:])
            if measurements[key]["baseline"]["hashes"][0] != measurements[key]["candidate"]["hashes"][0]:
                output_mismatches.append(f"{key}: baseline and candidate artifacts differ")
            measurements[key]["outputs_match"] = (
                measurements[key]["baseline"]["hashes"][0] == measurements[key]["candidate"]["hashes"][0]
            )
            for label in implementations:
                measurements[key][label] = summarize(measurements[key][label])

    comparisons = {}
    for key, values in measurements.items():
        base, cand = values["baseline"], values["candidate"]
        comparisons[key] = {
            "wall_ratio": cand["median_wall_seconds"] / base["median_wall_seconds"],
            "cpu_ratio": cand["median_cpu_seconds"] / base["median_cpu_seconds"],
            "max_rss_ratio": cand["median_max_rss_kib"] / max(1, base["median_max_rss_kib"]),
            "outputs_match": values["outputs_match"] if "outputs_match" in values else False,
        }

    report = {
        "configuration": {
            "seed": args.seed,
            "individuals": args.individuals,
            "snps": args.snps,
            "probes": args.probes,
            "ld_wind": args.ld_wind,
            "warmups": args.warmups,
            "repeats": args.repeats,
            "threads": args.threads,
            "scenarios": args.scenarios,
        },
        "platform": {
            "description": platform.platform(),
            "processor": cpu_description(),
            "python": platform.python_version(),
        },
        "source": source_revision(),
        "binaries": {
            label: {"path": str(path), "sha256": sha256(path)} for label, path in implementations.items()
        },
        "measurements": measurements,
        "comparisons": comparisons,
        "output_mismatches": output_mismatches,
    }
    args.work_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.work_dir / "report.json"
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    for scenario in args.scenarios:
        for threads in args.threads:
            key = f"{scenario}/threads-{threads}"
            comparison = comparisons[key]
            print(
                f"{key}: wall={comparison['wall_ratio']:.3f}x cpu={comparison['cpu_ratio']:.3f}x "
                f"rss={comparison['max_rss_ratio']:.3f}x outputs_match={comparison['outputs_match']}"
            )
    print(f"Benchmark report: {report_path}")
    if output_mismatches:
        raise SystemExit("Benchmark output validation failed:\n" + "\n".join(output_mismatches))


if __name__ == "__main__":
    main()
