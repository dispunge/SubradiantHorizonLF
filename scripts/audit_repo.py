#!/usr/bin/env python3
"""
Repository-level verification audit helper invoked by `make audit`.

Checks:
1. Zero uncommented `sorry` or `admit` placeholders in `lean/**/*.lean`.
2. Abstract character count <= 1920 in `manuscript/main.tex`.
3. Zero unused BibTeX keys in `manuscript/bibliography/references.bib`.
4. Zero occurrences of prohibited overclaim phrases ("equivalence theorem", "nine decades")
   across manuscript TeX, README, and Python docstrings.
5. Zero Overfull `\\hbox` > 2.0 pt in `manuscript/main.log` (when present).
6. Key invariants & verbatim table agreement in `manuscript/data/lf_*.json`.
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


def check_abstract_and_phrasing() -> None:
    main_tex = (REPO_ROOT / "manuscript" / "main.tex").read_text(encoding="utf-8")
    m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", main_tex, flags=re.DOTALL)
    if not m:
        raise RuntimeError("Could not locate \\begin{abstract}...\\end{abstract} in manuscript/main.tex")
    abs_text = " ".join(m.group(1).strip().split())
    if len(abs_text) > 1920:
        raise RuntimeError(f"Abstract length {len(abs_text)} exceeds arXiv 1920-character limit!")
    print(f"OK: Abstract length {len(abs_text)} <= 1920 characters.")

    banned = ("equivalence theorem", "nine decades")
    targets = [
        REPO_ROOT / "README.md",
        REPO_ROOT / "lf_horizon_subradiance.py",
        REPO_ROOT / "lf_waveguide_analog.py",
        *(REPO_ROOT / "manuscript").glob("*.tex"),
        *(REPO_ROOT / "manuscript" / "sections").glob("*.tex"),
    ]
    for path in targets:
        if not path.is_file():
            continue
        low = path.read_text(encoding="utf-8").lower()
        for phrase in banned:
            if phrase in low:
                raise RuntimeError(f"Banned phrase {phrase!r} found in {path.relative_to(REPO_ROOT)}")
    print("OK: Zero banned overclaim phrases across manuscript, README, and scripts.")


def check_unused_bibtex() -> None:
    bib_path = REPO_ROOT / "manuscript" / "bibliography" / "references.bib"
    bib_text = bib_path.read_text(encoding="utf-8")
    bib_keys = set(re.findall(r"@\w+\{\s*([^,\s]+)\s*,", bib_text))

    tex_files = [
        *(REPO_ROOT / "manuscript").glob("*.tex"),
        *(REPO_ROOT / "manuscript" / "sections").glob("*.tex"),
    ]
    cited_keys: set[str] = set()
    cite_re = re.compile(r"\\cite\w*\{([^}]+)\}")
    for tf in tex_files:
        for grp in cite_re.findall(tf.read_text(encoding="utf-8")):
            for k in grp.split(","):
                cited_keys.add(k.strip())

    unused = sorted(bib_keys - cited_keys)
    missing = sorted(cited_keys - bib_keys)
    if missing:
        raise RuntimeError(f"Missing BibTeX entries for cited keys: {missing}")
    if unused:
        raise RuntimeError(f"Unused BibTeX entries in references.bib: {unused}")
    print(f"OK: All {len(bib_keys)} BibTeX entries cited with zero unused or missing keys.")


def check_latex_overfull() -> None:
    log_path = REPO_ROOT / "manuscript" / "main.log"
    if not log_path.is_file():
        return
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    overfull_re = re.compile(r"Overfull \\hbox \(([0-9.]+)pt too wide\).*")
    bad = []
    for m in overfull_re.finditer(log_text):
        pts = float(m.group(1))
        if pts > 2.0:
            bad.append(m.group(0))
    if bad:
        raise RuntimeError("Overfull \\hbox > 2.0pt detected:\n  " + "\n  ".join(bad))
    print("OK: Zero Overfull \\hbox > 2.0pt in manuscript/main.log.")

    underfull_bad = re.findall(r"Underfull \\hbox \(badness 10000\).*", log_text)
    if len(underfull_bad) > 3:
        raise RuntimeError(
            f"{len(underfull_bad)} Underfull \\hbox (badness 10000) lines (> 3 budget):\n  "
            + "\n  ".join(underfull_bad[:10])
        )
    print(f"OK: {len(underfull_bad)} Underfull \\hbox (badness 10000) line(s) (<= 3 budget).")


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
        if st.get("exact_brukner_plateau_max_err", 1.0) >= 1e-8:
            raise RuntimeError(f"Exact Brukner plateau check failed: {st.get('exact_brukner_plateau_max_err')}")

        sec3 = (REPO_ROOT / "manuscript" / "sections" / "03_collective_bounds.tex").read_text(encoding="utf-8")
        by_n1 = {round(float(r["N_1"]), 2): r for r in data.get("sweep", [])}
        for n1 in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
            if n1 not in by_n1:
                raise RuntimeError(f"Missing N_1={n1} in lf_horizon_subradiance.json")
            r = by_n1[n1]
            expected_tokens = [
                f"{r['excess_1F_SB']:+.4f}",
                f"{r['excess_2F_SB']:+.4f}",
                f"{r['excess_2F_Brukner']:+.4f}",
                f"{r['excess_2F_GLF_max']:+.4f}",
                f"{r['excess_2F_GLF_eq9']:+.4f}",
                f"{r['excess_2F_GLF_singlet']:+.4f}",
            ]
            for tok in expected_tokens:
                if tok not in sec3:
                    raise RuntimeError(f"Table II mismatch for N_1={n1}: token {tok!r} not found in 03_collective_bounds.tex")
        print("OK: Verified JSON summary & Table II values in manuscript/data/lf_horizon_subradiance.json.")

    waveguide_json = REPO_ROOT / "manuscript" / "data" / "lf_waveguide_analog.json"
    if waveguide_json.is_file():
        wdata = json.loads(waveguide_json.read_text(encoding="utf-8"))
        sec4 = (REPO_ROOT / "manuscript" / "sections" / "04_waveguide_analog.tex").read_text(encoding="utf-8")
        for row in wdata.get("willow_table_ii", []):
            n1 = row["N_1"]
            for tok in (
                f"{row['margin_1F_SB']:+.4f}",
                f"{row['margin_2F_SB']:+.4f}",
                f"{row['margin_2F_Brukner']:+.4f}",
                f"{row['margin_2F_GLF_max']:+.4f}",
            ):
                if tok not in sec4:
                    raise RuntimeError(f"Table III mismatch for N_1={n1}: token {tok!r} not found in 04_waveguide_analog.tex")
        print("OK: Verified JSON summary & Table III values in manuscript/data/lf_waveguide_analog.json.")


def main() -> int:
    check_lean_sources()
    check_abstract_and_phrasing()
    check_unused_bibtex()
    check_latex_overfull()
    check_json_summaries()
    return 0


if __name__ == "__main__":
    sys.exit(main())
