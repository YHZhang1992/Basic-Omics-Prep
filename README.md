# Basic omics preparation

Maintainable entry point for common genetics, transcriptomics, and proteomics preparation. The canonical dependency-free runner demonstrates a bulk-transcriptomics input/output contract with synthetic data; the original GWAS, DESeq2, and proteomics scripts remain under `src/legacy/` as advanced research references.

## Quick start

```bash
python workflow.py --input examples/input.csv --config config/workflow.json --output output
python -m unittest discover -s tests -v
```

## Layout

- `workflow.py` — portable validation and reference analysis
- `config/`, `examples/`, and `expected/` — executable contract and expected artifacts
- `tests/` — automated smoke test
- `src/legacy/` — original shell and R workflows
- `docs/` — environment and step-by-step run guidance

The portable workflow verifies mechanics, not production inference. Before using the legacy workflows, parameterize paths, install dependencies outside the analysis scripts, lock reference releases, and validate the statistical design.
