#!/usr/bin/env python3

"""Dispatch curated test selections from a manifest."""

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional


TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
MANIFEST_PATH = TESTS_DIR / "test_suites.yml"
# tempfile.gettempdir() honours TMPDIR, so on a shared cluster this lands on
# scratch rather than the login node's /tmp.
MPLCONFIGDIR = Path(tempfile.gettempdir()) / "udales-matplotlib"
PURPOSE_ORDER = {
    "unit": 0,
    "integration": 1,
    "reference": 2,
    "system": 2,
    "regression": 99,
}


def _load_manifest() -> Dict[str, Any]:
    manifest: Dict[str, Any] = {"groups": {}}
    current_group: Optional[Dict[str, Any]] = None
    current_suite: Optional[Dict[str, Any]] = None
    current_list_key: Optional[str] = None

    with MANIFEST_PATH.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip()
            stripped = line.strip()

            if not stripped or stripped.startswith("#"):
                continue

            indent = len(line) - len(line.lstrip(" "))

            if indent == 0 and stripped.startswith("description:"):
                manifest["description"] = stripped.split(":", 1)[1].strip()
                continue

            if indent == 0 and stripped == "groups:":
                continue

            if indent == 2 and stripped.endswith(":"):
                group_name = stripped[:-1]
                current_group = {"suites": [], "includes": []}
                manifest["groups"][group_name] = current_group
                current_suite = None
                current_list_key = None
                continue

            if current_group is None:
                raise RuntimeError(f"Invalid test manifest structure in {MANIFEST_PATH}: {line}")

            if indent == 4 and stripped.endswith(":"):
                current_list_key = stripped[:-1]
                if current_list_key not in current_group:
                    current_group[current_list_key] = []
                current_suite = None
                continue

            if indent == 6 and stripped.startswith("- "):
                item = stripped[2:]
                if current_list_key == "includes":
                    current_group["includes"].append(item)
                    continue

                if current_list_key == "suites":
                    if ":" not in item:
                        raise RuntimeError(f"Invalid suite entry in {MANIFEST_PATH}: {line}")
                    key, value = item.split(":", 1)
                    current_suite = {key.strip(): value.strip().strip('"'), "command": []}
                    current_group["suites"].append(current_suite)
                    continue

            if indent == 8 and current_suite is not None:
                if stripped == "command:":
                    continue
                if ":" in stripped:
                    key, value = stripped.split(":", 1)
                    current_suite[key.strip()] = value.strip().strip('"')
                    continue

            if indent == 10 and stripped.startswith("- ") and current_suite is not None:
                current_suite["command"].append(stripped[2:].strip().strip('"'))
                continue

            raise RuntimeError(f"Unsupported YAML structure in {MANIFEST_PATH}: {line}")

    if "groups" not in manifest or not isinstance(manifest["groups"], dict):
        raise RuntimeError(f"Invalid test manifest: {MANIFEST_PATH}")
    return manifest


def _expand_groups(
    manifest: Dict[str, Any],
    selection: str,
    seen: Optional[List[str]] = None,
) -> List[Dict[str, Any]]:
    if seen is None:
        seen = []
    if selection in seen:
        cycle = " -> ".join(seen + [selection])
        raise RuntimeError(f"Cyclic test group definition in {MANIFEST_PATH}: {cycle}")

    groups = manifest["groups"]
    if selection not in groups:
        raise RuntimeError(f"Unknown test group '{selection}' in {MANIFEST_PATH}")

    group = groups[selection]
    suites: List[Dict[str, Any]] = []

    for include in group.get("includes", []):
        suites.extend(_expand_groups(manifest, include, seen + [selection]))

    for suite in group.get("suites", []):
        suites.append(suite)

    return suites


def _format_command(command: List[str], variables: Dict[str, str]) -> List[str]:
    return [part.format(**variables) for part in command]


def _sort_suites(suites: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    return sorted(
        suites,
        key=lambda suite: PURPOSE_ORDER.get(suite.get("kind", suite.get("purpose", "unspecified")), 50),
    )


def _run_command(
    label: str,
    suite_class: str,
    kind: str,
    command: List[str],
    env: Dict[str, str],
    component: str = "unspecified",
    platform: str = "any",
    cost: str = "unspecified",
) -> int:
    print(f"\n==> {label}")
    print(f"class: {suite_class}")
    print(f"kind: {kind}")
    print(f"component: {component}")
    print(f"platform: {platform}")
    print(f"cost: {cost}")
    print(" ".join(command))
    completed = subprocess.run(command, cwd=REPO_ROOT, env=env)
    status = "PASS" if completed.returncode == 0 else "FAIL"
    print(f"result: {status}")
    if completed.returncode != 0:
        print(f"{label} failed with exit code {completed.returncode}", file=sys.stderr)
    return completed.returncode


def _select_python_interpreter(explicit: Optional[str] = None) -> str:
    """Return the interpreter used to launch child test suites.

    Preference: an explicit ``--python`` argument, then the
    ``UDALES_TEST_PYTHON`` environment variable, then the active interpreter
    (``sys.executable``). Preferring the active interpreter means tests run in
    whatever environment the caller activated (e.g. ``tools/python/.venv``),
    rather than a hard-coded venv path that may be stale or missing deps.
    """
    if explicit:
        return explicit
    override = os.environ.get("UDALES_TEST_PYTHON")
    if override:
        return override
    return sys.executable


def _build_child_env() -> Dict[str, str]:
    MPLCONFIGDIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["MPLCONFIGDIR"] = str(MPLCONFIGDIR)
    return env


PLATFORMS = ("any", "linux", "macos", "hpc")


def _host_platform() -> str:
    """The platform this process is running on, as the manifest names it."""
    return "macos" if sys.platform == "darwin" else "linux"


def _platform_allows(suite_platform: str, requested: str, host: str) -> bool:
    """Whether a suite labelled ``suite_platform`` runs under ``--platform requested``.

    ``any`` suites always run. OS-labelled suites run on that OS. ``hpc``
    suites are the ones too large for a CI runner and run only when the
    caller says ``--platform hpc``; that flag also runs the host OS's suites,
    since an HPC node is still a Linux (or macOS) machine. ``--platform any``
    is the escape hatch that runs everything regardless of label.
    """
    if requested == "any" or suite_platform == "any":
        return True
    if suite_platform == requested:
        return True
    return requested == "hpc" and suite_platform == host


def main() -> int:
    manifest = _load_manifest()
    groups = manifest["groups"]

    parser = argparse.ArgumentParser(
        description=manifest.get(
            "description",
            "Run curated test selections by support level from tests/test_suites.yml.",
        )
    )
    parser.add_argument(
        "selection",
        choices=sorted(groups.keys()),
        help="Which curated test selection to run.",
    )
    parser.add_argument(
        "--branch-a",
        default="master",
        help="Reference branch for supported regression tests (default: master).",
    )
    parser.add_argument(
        "--branch-b",
        default="HEAD",
        help="Comparison branch or revision for supported regression tests (default: HEAD).",
    )
    parser.add_argument(
        "--build-type",
        choices=["Debug", "Release"],
        default="Release",
        help="Build type for supported regression tests (default: Release).",
    )
    parser.add_argument(
        "--platform",
        choices=PLATFORMS,
        default=None,
        help=(
            "Where the tests are running. Defaults to this machine's OS. Suites "
            "labelled platform: hpc in the manifest are too large for a CI runner "
            "and run only with --platform hpc (which also runs the host OS's "
            "suites). --platform any runs everything regardless of label."
        ),
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="Print the selection and whether each suite would run or be skipped, without running anything.",
    )
    parser.add_argument(
        "--python",
        default=None,
        help=(
            "Interpreter used to launch child test suites. Defaults to the "
            "active interpreter (or the UDALES_TEST_PYTHON environment variable)."
        ),
    )
    args = parser.parse_args()

    variables = {
        "python": _select_python_interpreter(args.python),
        "repo_root": str(REPO_ROOT),
        "tests_dir": str(TESTS_DIR),
        "branch_a": args.branch_a,
        "branch_b": args.branch_b,
        "build_type": args.build_type,
        "build_type_lower": args.build_type.lower(),
    }

    suites = _sort_suites(_expand_groups(manifest, args.selection))
    host = _host_platform()
    requested = args.platform or host
    child_env = _build_child_env()
    exit_codes = []
    suite_results = []

    print(f"selection: {args.selection}  platform: {requested} (host {host})")

    for suite in suites:
        label = suite["label"]
        suite_class = suite.get("class", "unspecified")
        kind = suite.get("kind", suite.get("purpose", "unspecified"))
        component = suite.get("component", "unspecified")
        platform = suite.get("platform", "any")
        cost = suite.get("cost", "unspecified")
        if not _platform_allows(platform, requested, host):
            # Skipped visibly, never silently: a gap the summary shows is a
            # gap someone can act on.
            suite_results.append((label, suite_class, kind, component, platform, cost, None))
            continue
        if args.list:
            suite_results.append((label, suite_class, kind, component, platform, cost, 0))
            continue
        command = _format_command(suite["command"], variables)
        suite_env = child_env.copy()
        for key, value in suite.items():
            if key.startswith("env_"):
                suite_env[key[len("env_"):]] = value.format(**variables)
        code = _run_command(
            label,
            suite_class,
            kind,
            command,
            suite_env,
            component=component,
            platform=platform,
            cost=cost,
        )
        exit_codes.append(code)
        suite_results.append((label, suite_class, kind, component, platform, cost, code))

    print("\nSummary" + ("  (--list: nothing was run)" if args.list else ""))
    n_skip = 0
    for label, suite_class, kind, component, platform, cost, code in suite_results:
        if code is None:
            status = f"SKIP (platform: {platform}, running as {requested})"
            n_skip += 1
        elif args.list:
            status = "would run"
        else:
            status = "PASS" if code == 0 else "FAIL"
        print(f"- {label} [{suite_class}, {kind}, {component}, {platform}, {cost}]: {status}")
    if n_skip:
        print(f"skipped {n_skip} suite(s) not for platform {requested!r}; "
              f"run them on the target machine with --platform hpc")

    if not any(code is not None for *_, code in suite_results):
        # A selection that ran nothing must not read as a pass: it means every
        # suite was filtered out by --platform (or the group is empty).
        print(f"ERROR: selection {args.selection!r} executed zero suites under "
              f"--platform {requested!r} (host {host}); refusing to report PASS. "
              f"Check the platform: labels in {MANIFEST_PATH} or pass --platform.",
              file=sys.stderr)
        return 3

    if args.list:
        return 0
    overall = "PASS" if all(code == 0 for code in exit_codes) else "FAIL"
    print(f"overall: {overall}")

    return 0 if overall == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
