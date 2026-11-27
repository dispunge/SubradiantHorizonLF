# Manuscript Build

The default build performs a clean rebuild: verify or install Python requirements, regenerate numerical figures and JSON summaries directly into `figures/` and `data/`, clean stale LaTeX/REVTeX auxiliary artifacts (including `mainNotes.bib`), compile `main.tex` in `nonstopmode`, and run post-build audit checks on `main.log`, `main.blg`, `main.pdf`, and the repository verification suite.

```bash
cd manuscript
./build.sh
```

Other commands:

```bash
./build.sh rebuild  # default; clean, regenerate figures/JSON, compile, and audit
./build.sh build    # clean stale aux files, compile existing inputs, and audit
./build.sh figures  # regenerate figures and JSON summaries only
./build.sh audit    # verify zero undefined refs/citations, clean BibTeX, no Type 3 fonts, and zero-sorry Lean sources
./build.sh clean    # remove generated and LaTeX build artifacts
```
