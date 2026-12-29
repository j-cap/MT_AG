# Research report and focused short manuscript

- `main.tex` is the full research report, including Phase 1 and all P2A–P2G experiments.
- `summary_main.tex` is the focused short manuscript on **globally referenced cooperative localization**: absolute accuracy on nodes 2–4, reference uncertainty and availability, and separately accounted reference/UWB communication costs. It uses the joint EKF and completed Phase 2 evidence; Phase 3 is explicitly proposed work.
- `summary_main.pdf` is the checked compiled short manuscript at this revision. Recompile after source edits.

The short manuscript includes only `summary_sections/00_problem.tex`, `01_system.tex`, `02_current_evidence.tex`, `03_global_reference.tex`, and `04_next_steps.tex`. Earlier summary chapters on particle filtering and AACOPF are retired from this version. Their detailed evidence remains in the full report and previous Git revisions.

In Overleaf, select `report/summary_main.tex` as the main document for the short version. Locally, with a standard LaTeX installation:

```sh
cd report
latexmk -pdf summary_main.tex
```

The rewrite reuses existing P2G figures and results. It introduces no new experiment runs or scheduling-performance claims.
