# Contributing to WASP2

Thank you for your interest in contributing to WASP2! This guide covers local
setup, testing, code style, CI/release architecture, and maintainer workflow
hygiene.

## Table of Contents

- [Code of Conduct](#code-of-conduct)
- [First-Time Contributors](#first-time-contributors)
- [Development Setup](#development-setup)
- [Running Tests](#running-tests)
- [Code Style and Linting](#code-style-and-linting)
- [CI, Release, and Maintenance Architecture](#ci-release-and-maintenance-architecture)
- [Workflow Hygiene and Rollback Policy](#workflow-hygiene-and-rollback-policy)
- [Branch Workflow](#branch-workflow)
- [Issue Guidelines](#issue-guidelines)
- [Pull Request Process](#pull-request-process)
- [Troubleshooting](#troubleshooting)
- [License](#license)

## Code of Conduct

This project follows the [Contributor Covenant Code of Conduct](CODE_OF_CONDUCT.md).
By participating, you are expected to uphold this code. Please report
unacceptable behavior to the project maintainers.

## First-Time Contributors

New to WASP2? Welcome! Here is how to get started:

1. Look for issues labeled [`good first issue`](https://github.com/mcvickerlab/WASP2/labels/good%20first%20issue) or [`help wanted`](https://github.com/mcvickerlab/WASP2/labels/help%20wanted)
2. Comment on the issue to let maintainers know you are working on it
3. Fork the repository, branch from `dev`, and follow [Development Setup](#development-setup)
4. Submit your pull request targeting `dev` following the [Pull Request Process](#pull-request-process)

We welcome contributions of all sizes, from documentation fixes to new features.

## Development Setup

WASP2 is a hybrid Python/Rust project. You need both toolchains to build from
source.

### Prerequisites

| Requirement | Version | Notes |
|-------------|---------|-------|
| Python | 3.10–3.13 | 3.10, 3.11, 3.12, 3.13 tested in CI |
| Rust | 1.88+ | Edition 2021 (MSRV 1.88 checked in CI) |
| Git | 2.0+ | For version control |
| C/C++ compilers | gcc/g++ or clang | Required for native extensions |
| libclang | System package | Required by bindgen |
| CMake | 3.14+ | Installed by isolated pip builds; needed explicitly for direct Maturin builds |
| Bioinformatics tools | System / conda | `samtools`, `bcftools`, `bedtools`, `bwa`, `bowtie2` |

> **Note:** WASP2 is developed and tested on Linux (`amd64` and `arm64`) and macOS. Windows is not officially supported.

### Setting Up the Environment

1. **Clone the repository (from `dev`):**

   ```bash
   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   ```

2. **Create a Python virtual environment:**

   Using conda:
   ```bash
   conda env create -f environment.yml
   conda activate WASP2
   ```

   Or using `venv`:
   ```bash
   python -m venv .venv
   source .venv/bin/activate
   ```

3. **Install the Rust toolchain** (1.88 or newer, if not already installed):

   ```bash
   curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
   source ~/.cargo/env
   ```

4. **Install the package, development/docs extras, and build the Rust extension:**

   ```bash
   pip install -e ".[dev,docs,plink]"
   pip install "cmake>=3.14"

   # Development build (faster compile, debug symbols)
   maturin develop -m rust/Cargo.toml

   # Release build (optimized, required for benchmarks and scientific gate)
   maturin develop --release -m rust/Cargo.toml
   ```

5. **Install pre-commit hooks:**

   ```bash
   pre-commit install
   ```

6. **Verify the installation:**

   ```bash
   make verify-cli
   python3 scripts/release_version.py --check
   ```

### Makefile Commands

```bash
make help          # Show all available commands
make build         # Build Rust extension and install package
make rust-dev      # Build Rust extension in debug mode
make test          # Run tests
make lint          # Run linters
make format        # Format code
make security      # Run security checks (bandit, cargo audit)
```

## Running Tests

### Python Tests

```bash
# Run core Python test suite (excluding benchmarks and private sanity data)
pytest tests/ -v -m "not benchmark and not sanity" \
  --ignore=tests/benchmarks --ignore=tests/sanity

# Run quick tests (exclude slow markers)
pytest tests/ -v -m "not slow"

# Run specific markers
pytest tests/ -v -m "unit"
pytest tests/ -v -m "integration"
pytest tests/ -v -m "rust"

# Run with coverage
pytest tests/ --cov=src --cov-report=html
```

### Rust Tests

```bash
# Run all locked Rust unit and integration tests
cargo test --locked --manifest-path rust/Cargo.toml
```

### Scientific Invariant Gates

WASP2 includes dedicated scientific gates verifying mapping, counting, phasing,
statistical invariants, and pairwise CLI contracts:

```bash
# Seeded Python scientific gate (requires an installed default wheel in an
# active virtualenv with dev + plink extras and hypothesis)
python -m tests.scientific_gate

# Companion native Rust scientific mapping suite
cargo test --locked --manifest-path rust/Cargo.toml --test scientific_mapping
```

`python -m tests.scientific_gate` verifies that all modules resolve from the
active virtual environment with the bounded linear solver (`RESEARCH_LINEAR`)
enabled and fails closed if any test is skipped or deselected.

### Documentation Build Check

Documentation CI fails on any Sphinx or reStructuredText warning. Verify docs
locally with `-W`:

```bash
make -C docs html SPHINXOPTS="-W --keep-going"
```

### Optional Real-Data Sanity Checks

For contributors with a reviewed local HG00731 chromosome 21 sanity dataset:

```bash
WASP2_SANITY_DATA_DIR=/path/to/reviewed/data pytest tests/sanity -v
```

Never generate expected sanity outputs from the implementation being tested.

## Code Style and Linting

### Python

We use **[ruff](https://github.com/astral-sh/ruff)** (100-character line limit,
Python 3.10+ target) and **basedpyright**:

```bash
ruff check src tests scripts
ruff format --check src tests scripts
basedpyright

# Auto-fix and format locally
ruff check --fix src tests scripts
ruff format src tests scripts
```

### Rust

We use `cargo fmt` and strict `cargo clippy` across all targets:

```bash
cargo fmt --manifest-path rust/Cargo.toml --check
cargo clippy --manifest-path rust/Cargo.toml --all-targets -- -D warnings
```

### Release Version Metadata Check

`rust/Cargo.toml` is the single source of truth for the package version. Check
that all synchronized release files match:

```bash
python3 scripts/release_version.py --check
```

### Pre-commit and Security Scanning

```bash
pre-commit run --all-files
bandit -c pyproject.toml -r src/
pip-audit
cargo audit --file rust/Cargo.lock
```

## CI, Release, and Maintenance Architecture

WASP2 separates pull-request checks, release publication, and scheduled
maintenance into distinct workflow tiers:

### PR-Time Gates (`dev` and `master`)

| Workflow | File | What It Verifies |
|----------|------|------------------|
| **CI** | `.github/workflows/ci.yml` | `ruff check` / `ruff format --check`, `scripts/release_version.py --check`, Linux `amd64`/`arm64` Python 3.10–3.13 matrix (with minimum dependency and historical `numpy==1.26.4` / `scipy==1.13.1` parity checks), `cargo test --locked`, MSRV Rust `1.88.0`, `cargo clippy --all-targets -- -D warnings`, `cargo fmt --check`, and bounded linear reference wheel tests |
| **Build** | `.github/workflows/build.yml` | Linux & macOS wheel builds (`maturin build --locked --release`), `twine check`, smoke tests, and PR-time `python -m tests.scientific_gate` on the installed Linux wheel |
| **Container CI** | `.github/workflows/docker.yml` | Dual-arch (`linux/amd64`, `linux/arm64`) Wolfi/Chainguard glibc image builds, OCI metadata & inference invariant checks, CycloneDX SBOM + linked native-library verification, and Trivy builder/runtime scans |
| **Documentation** | `.github/workflows/docs.yml` | Strict Sphinx build (`make html SPHINXOPTS="-W --keep-going"`), API anchor checks (`api/counting.html`, `api/analysis.html`, `api/mapping.html`), and GitHub Pages deploy on `master` |
| **Ecosystem** | `.github/workflows/ecosystem.yml` | Galaxy wrapper linting/testing, Nextflow stub tests (`nf-test`), and Nextflow native process regressions |
| **Security** | `.github/workflows/security.yml` | Python dependency audit + Bandit, `cargo audit`, full-history Gitleaks secret scan, and GitHub dependency review |
| **CodeQL** | `.github/workflows/codeql.yml` | Static analysis on pushes, PRs, and scheduled runs |

### Release-Gated Workflow (`Release`)

`.github/workflows/release.yml` runs on PRs to `master`, pushed `v*` tags
(validated as ancestors of `origin/master`), and manual `workflow_dispatch`:

- Verifies finalized release metadata (`scripts/release_version.py --check --release` on `v*` tags).
- Builds and tests 16 platform wheels, sdist, Pixi candidates, and Conda candidates.
- Builds dual-arch (`linux/amd64`, `linux/arm64`) Wolfi/Chainguard containers gated by strict Trivy scans (**0 CRITICAL / 0 HIGH**, no `ignore-unfixed`), CycloneDX SBOM + native-library baseline checks, and Singularity/Apptainer `.sif` conversion and smoke testing.
- Publication to PyPI, GHCR, and GitHub Releases requires `WASP2_RELEASE_ENABLED=true` and approval at the release environment gate.

### Scheduled Extended, Acceptance, and Maintenance Workflows

- **Maintenance** (`.github/workflows/maintenance.yml`): runs daily (re-validating immutable `dev` and approved stable SHAs across all reusable workflows), weekly (re-scanning the released GHCR image digest with Trivy `0 CRITICAL / 0 HIGH` and generating upstream native dependency proposals), and monthly (clean PyPI, Bioconda, and GHCR public installation checks).
- **Extended CI** (`.github/workflows/ci-extended.yml`): scheduled mutation checks (`scripts/run_mutation_checks.py`) and stress/extreme-case suites (`tests/test_stress_and_extremes.py`).
- **Acceptance Report** (`.github/workflows/acceptance-report.yml`): scheduled scientific acceptance reporting (`scripts/scientific_acceptance_report.py`), complementing controlled-hardware `archive_parity` benchmarks and optional reviewed real-data sanity checks outside the fast PR loop.

## Workflow Hygiene and Rollback Policy

All contributors and maintainers modifying CI or release infrastructure must
follow these rules:

1. **SHA-pin every GitHub Action**: pin all `uses:` entries to a 40-character
   commit SHA accompanied by an inline version comment (`# vX.Y.Z`). Never use
   unpinned tags or branch names.
2. **Minimal `permissions`**: set `permissions: contents: read` at the workflow
   top level, set `persist-credentials: false` on `actions/checkout`, and grant
   write scopes only to the specific job requiring them.
3. **Keep release metadata synchronized**: pass
   `python3 scripts/release_version.py --check` before merging (and
   `--check --release` before tagging a release).
4. **Safe reverse-order rollback**: never force-push or rewrite history on
   `dev` or `master`. Revert problematic changes in reverse chronological order
   using `git revert` on a branch, let all PR CI gates pass, and merge the
   revert cleanly.

## Branch Workflow

Development happens on `dev`; qualified releases are promoted from `dev` to
`master`:

```text
feature/* ─┐
fix/*     ─┼──→ dev ──→ master ──→ vX.Y.Z tag
docs/*    ─┘
```

### Branch Naming

- `feature/<description>` — New features
- `fix/<description>` — Bug fixes
- `docs/<description>` — Documentation updates
- `refactor/<description>` — Code refactoring
- `test/<description>` — Test additions or fixes

### Workflow

1. **Create a branch from `dev`:**

   ```bash
   git checkout dev
   git pull origin dev
   git checkout -b feature/your-feature-name
   ```

2. **Make your changes, run checks, and commit:**

   ```bash
   git add <files>
   git commit -m "feat: add your feature description"
   ```

3. **Push and open a pull request targeting `dev`:**

   ```bash
   git push -u origin feature/your-feature-name
   ```

### Commit Messages

We follow [Conventional Commits](https://www.conventionalcommits.org/):

| Prefix | Purpose |
|--------|---------|
| `feat:` | New feature |
| `fix:` | Bug fix |
| `docs:` | Documentation changes |
| `style:` | Code style changes (formatting, no logic change) |
| `refactor:` | Code refactoring |
| `test:` | Adding or updating tests |
| `chore:` | Maintenance tasks |
| `perf:` | Performance improvements |
| `ci:` | CI/CD changes |

## Issue Guidelines

### Before Creating an Issue

1. Search existing issues to avoid duplicates
2. Check the [documentation](https://mcvickerlab.github.io/WASP2/)
3. Verify you are testing on the latest release or current `dev` commit

### Bug Reports

Include:
- WASP2 version (`wasp2-map --version` or `python -c "import wasp2; print(wasp2.__version__)"`)
- Git commit SHA (`git rev-parse HEAD`) if installed from source
- Python version, OS, and CPU architecture
- Minimal reproducible example, expected vs. actual behavior, and full traceback

### Feature Requests

Include a clear description, biological or engineering motivation, and example
CLI or API usage.

## Pull Request Process

No Contributor License Agreement (CLA) is required. By submitting a PR, you
agree your contributions will be licensed under the MIT License.

1. **Ensure all local checks pass:**

   ```bash
   ruff check src tests scripts
   ruff format --check src tests scripts
   cargo fmt --manifest-path rust/Cargo.toml --check
   cargo clippy --manifest-path rust/Cargo.toml --all-targets -- -D warnings
   cargo test --locked --manifest-path rust/Cargo.toml
   cargo test --locked --manifest-path rust/Cargo.toml --test scientific_mapping
   pytest tests/ -v -m "not benchmark and not sanity" --ignore=tests/benchmarks --ignore=tests/sanity
   python -m tests.scientific_gate
   python3 scripts/release_version.py --check
   make -C docs html SPHINXOPTS="-W --keep-going"
   ```

2. **Update documentation** alongside any public CLI, API, or algorithm change.
3. **Add targeted tests** for new functionality or bug fixes.
4. **Open a pull request against `dev`** with a clear title, summary of
   changes, validation results, and linked issues (`Fixes #...`).

### PR Checklist

- [ ] Code follows Python (`ruff`) and Rust (`cargo fmt`, `cargo clippy --all-targets -- -D warnings`) guidelines
- [ ] Unit, integration, and scientific gate tests pass locally
- [ ] `python3 scripts/release_version.py --check` passes
- [ ] Documentation builds cleanly under `SPHINXOPTS="-W --keep-going"` (if docs changed)
- [ ] Workflow edits (if any) use SHA-pinned actions with `# vX.Y.Z` comments and minimal `permissions`
- [ ] Security checks pass (`bandit`, `cargo audit`, `gitleaks`)

## Troubleshooting

**Maturin build fails with "cargo not found":**
```bash
source ~/.cargo/env
```

**Pre-commit hooks fail on first run:**
```bash
pre-commit run --all-files
```

**Import errors after building:**
```bash
pip install -e ".[dev,plink]" --force-reinstall
```

**Rust extension not loading or missing `RESEARCH_LINEAR`:**
```bash
maturin develop --release -m rust/Cargo.toml
python -c "import wasp2_rust; print('OK:', wasp2_rust.research_linear_enabled())"
```

**Older x86-64 HPC nodes without AVX2:**
```bash
pip install "wasp2[legacy-cpu]" && \
  pip uninstall -y polars && \
  pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"
python scripts/check_cpu_and_polars_compat.py
```

## License

By contributing to WASP2, you agree that your contributions will be licensed
under the [MIT License](LICENSE).

---

Thank you for contributing to WASP2!
