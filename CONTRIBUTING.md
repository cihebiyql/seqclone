# Contributing to SeqClone

Thank you for your interest in contributing to **SeqClone**! We welcome bug reports, wet-lab vector definitions, scientific benchmark additions, UI polish, MCP improvements, and documentation updates.

## Development Setup

### Prerequisites
- Python **3.11+** (recommended: managed via [`uv`](https://docs.astral.sh/uv/))
- Node.js **20+** and `npm` (required only when building or modifying `web/`)

### Local Environment
```bash
git clone https://github.com/cihebiyql/seqclone.git
cd seqclone

# 1. Python environment with dev tools
uv venv --python 3.12 .venv
# Linux/macOS: source .venv/bin/activate
# Windows:     .venv\Scripts\activate
uv pip install -e ".[dev]"

# 2. Build static frontend into src/seqclone/static_ui/
cd web
npm ci
npx tsc --noEmit
npm run build
cd ..
```

## Running Checks Before Opening a PR

```bash
# Lint & formatting
ruff check src tests packaging

# Static type checking
mypy src/seqclone packaging

# Full acceptance test suite (scientific, wet-lab, security, CLI, MCP, and license gates)
pytest tests -v

# Frontend typecheck, production build & full-stack zero-GPL compliance verify
cd web && npx tsc --noEmit && npm run build && cd ..
python packaging/collect_third_party_notices.py --check

# Packaging build & strict metadata check
python -m build --sdist --wheel
twine check --strict dist/*
```

## Scientific & Licensing Standards

- **Zero GPL / AGPL / Non-Commercial Dependencies**: Never add GPL, AGPL, Academic-only, or Non-Commercial Python or npm dependencies (including transitive dependencies such as `html2text`, `primer3-py`, `antpack`, or `riot-na`). Every PR is gated by `packaging/collect_third_party_notices.py --check`.
- **Strict Input Validation**: Never silently drop ambiguous DNA (`U`/`N`) or protein (`X`/`B`/`Z`/internal `*`) characters during primer design or cloning.
- **Physical Ligation Verification**: Any new expression vector or assembly mode must verify the re-translated ORF directly from the physically ligated plasmid DNA sequence.
- **No Proprietary Data**: Do not commit unpublished proprietary sequences, credentials, or local machine paths. Use public WHO INN / PDB / IMGT benchmarks or clearly labeled synthetic test fixtures.

## Pull Request Process

1. Fork the repository and create a feature branch from `main`.
2. Keep commits focused and well-scoped.
3. Ensure `ruff`, `mypy`, `pytest`, frontend typecheck/build, and `collect_third_party_notices.py --check` all pass.
4. Fill out the Pull Request template with a clear summary of scientific or UI changes.
