# Local verification

Run checks on local hardware. Do not enable GitHub Actions, hosted jobs, artifact uploads or paid storage without explicit approval. Keep scripts, compact results, certificates and reproduction steps in version control. Earlier instructions referring to hosted checks are historical.

## Getting started

Use a disposable local checkout with the project dependencies installed. Run these initial checks from the repository root. Review resource requirements before starting longer computations.

```sh
set -e
python -m pytest -q tests/test_accounting.py tests/test_budget.py tests/test_status.py
python docs/research/2026-11-square-class-certificates/verify.py
python docs/research/2026-12-unified-descent/test_core.py
```

## Reproducing additional checks

The archived recipes below record exact dependency versions where pinned, test selections and build options. Use the relevant local commands with the indicated working directories. Omit runner setup, credentials, publication, repository writes and artifact uploads. Keep outputs locally and compare them with the checked-in references.

- [distribution.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/distribution.yml)
- [global-fibre-audit.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/global-fibre-audit.yml)
- [group-benchmarks.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/group-benchmarks.yml)
- [public-api.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/public-api.yml)
- [quick.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/quick.yml)
- [relative-arithmetic.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/relative-arithmetic.yml)
- [release-validation.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/release-validation.yml)
- [release.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/release.yml)
- [tests.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/tests.yml)
- [two-quadratic-audit.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/two-quadratic-audit.yml)
- [two-selmer-arithmetic.yml](https://github.com/long-algorithms/elliptic-descent/blob/790030a1bebf0cb7b4c129a76f6ab91b1bc4ab89/.github/workflows/two-selmer-arithmetic.yml)
