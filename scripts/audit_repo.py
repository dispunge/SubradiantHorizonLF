#!/usr/bin/env python3
"""
Repository-level verification audit helper invoked by `make audit`.

Checks:
1. Zero uncommented `sorry` or `admit` placeholders in `lean/**/*.lean`.
2. Key invariants in `manuscript/data/lf_horizon_subradiance.json` (when present).
"""
from __future__ import annotations

import json
import pathlib
import re
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent


def strip_lean_comments(text: str) -> str:
    """Remove `-- ...` line comments and nested `/- ... -/` block comments."""
    out = []
    i, n, depth = 0, len(text), 0
    while i < n:
        if depth == 0 and text[i : i + 2] == "--":
            nl = text.find("\n", i + 2)
            if nl == -1:
                break
            out.append("\n")
            i = nl + 1
        elif text[i : i + 2] == "/-":
            depth += 1
            i += 2
        elif depth > 0 and text[i : i + 2] == "-/":
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(text[i])
            elif text[i] == "\n":
                out.append("\n")
            i += 1
    return "".join(out)


def check_lean_sources() -> None:
    lean_dir = REPO_ROOT / "lean"
    lean_files = sorted(
        p for p in lean_dir.rglob("*.lean") if ".lake" not in p.parts
    )
    pattern = re.compile(r"\b(sorry|admit)\b")
    offenders: list[str] = []
    for lf in lean_files:
        cleaned = strip_lean_comments(lf.read_text(encoding="utf-8"))
        for lineno, line in enumerate(cleaned.splitlines(), start=1):
            if pattern.search(line):
                offenders.append(f"{lf.relative_to(REPO_ROOT)}:{lineno}")
    if offenders:
        raise RuntimeError(f"Unproved Lean placeholders found: {', '.join(offenders)}")
    print(f"OK: Zero `sorry`/`admit` across {len(lean_files)} Lean source file(s).")


def check_json_summaries() -> None:
    horizon_json = REPO_ROOT / "manuscript" / "data" / "lf_horizon_subradiance.json"
    if horizon_json.is_file():
        data = json.loads(horizon_json.read_text(encoding="utf-8"))
        st = data.get("self_test", {})
        if st.get("kraus_cptp_max_err", 1.0) >= 1e-12:
            raise RuntimeError(f"Kraus CPTP error out of bounds: {st.get('kraus_cptp_max_err')}")
        if st.get("collective_chsh_bound_max_err", 1.0) >= 1e-8:
            raise RuntimeError(f"Collective CHSH error out of bounds: {st.get('collective_chsh_bound_max_err')}")
        if abs(st.get("subradiant_limit_brukner", 0.0) - 2.5) >= 1e-8:
            raise RuntimeError(f"Unexpected Brukner subradiant plateau: {st.get('subradiant_limit_brukner')}")

        # Cross-check manuscript Table I rows against JSON sweep
        sec3 = (REPO_ROOT / "manuscript" / "sections" / "03_collective_bounds.tex").read_text(encoding="utf-8")
        by_n1 = {round(float(r["N_1"]), 2): r for r in data.get("sweep", [])}
        for n1 in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
            if n1 not in by_n1:
                raise RuntimeError(f"Missing N_1={n1} in lf_horizon_subradiance.json")
            r = by_n1[n1]
            expected_tokens = [
                f"{r['excess_1F_SB']:+.4f}",
                f"{r['excess_2F_Brukner']:+.4f}",
                f"{r['excess_2F_GLF_eq9']:+.4f}",
                f"{r['excess_2F_GLF_singlet']:+.4f}",
            ]
            for tok in expected_tokens:
                if tok not in sec3:
                    raise RuntimeError(f"Table I mismatch for N_1={n1}: token {tok!r} not found in 03_collective_bounds.tex")
        print("OK: Verified JSON summary & Table I values in manuscript/data/lf_horizon_subradiance.json.")

    waveguide_json = REPO_ROOT / "manuscript" / "data" / "lf_waveguide_analog.json"
    if waveguide_json.is_file():
        wdata = json.loads(waveguide_json.read_text(encoding="utf-8"))
        sec4 = (REPO_ROOT / "manuscript" / "sections" / "04_waveguide_analog.tex").read_text(encoding="utf-8")
        for row in wdata.get("willow_table_ii", []):
            n1 = row["N_1"]
            for tok in (
                f"{row['margin_1F_SB']:+.4f}",
                f"{row['margin_2F_Brukner']:+.4f}",
                f"{row['margin_2F_GLF_singlet']:+.4f}",
            ):
                if tok not in sec4:
                    raise RuntimeError(f"Table II mismatch for N_1={n1}: token {tok!r} not found in 04_waveguide_analog.tex")
        print("OK: Verified JSON summary & Table II values in manuscript/data/lf_waveguide_analog.json.")


def main() -> int:
    check_lean_sources()
    check_json_summaries()
    return 0


if __name__ == "__main__":
    sys.exit(main())
