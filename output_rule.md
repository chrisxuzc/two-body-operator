# Output Rules

## 1. Output Directory Structure

Current code uses the MBPT config key `output_dir`, for example:

```text
project/
├── libnucleus-master_July12025/
├── results/
│   ├── stage1_audit/
│   ├── stage2_derivation/
│   ├── stage3_io_tests/
│   └── stage4_two_body_operator/
├── logs/
└── figures/
```

The existing example config uses `result/temp/`; future generated validation outputs should preferably be separated by stage.

## 2. File Naming Rules

- Bare one-body operator: `bare_<op>_1b.dat`
- Effective one-body operator: `eff_<op>_1b.dat`
- Bare two-body operator: `bare_<op>_2b.dat`
- Effective two-body operator: `eff_<op>_2b.dat`
- Round-trip test output: `<op>_2b_roundtrip.dat`
- Validation logs: `stage<N>_<short_task>.log`

## 3. Table Column Rules

| Column | Meaning | Unit | Required |
|---|---|---|---|
| `a` | first bra orbit index, 1-based in file | dimensionless | yes |
| `b` | second bra orbit index, 1-based in file | dimensionless | yes for two-body |
| `c` | first ket orbit index, 1-based in file | dimensionless | yes |
| `d` | second ket orbit index, 1-based in file | dimensionless | yes for two-body |
| `Jab` | bra two-body angular momentum | dimensionless | yes for two-body |
| `Jcd` | ket two-body angular momentum | dimensionless | yes for two-body |
| `value` | reduced matrix element | operator-dependent | yes |

## 4. Figure Output Rules

- Format: PDF for paper-quality plots; PNG only for quick inspection.
- DPI: 300 or higher for raster outputs.
- Vector output: required for final figures.
- Naming convention: `stage<N>_<quantity>_<case>.pdf`
- Required metadata: input file, operator name, truncation order, date/session.

## 5. Reproducibility Rules

- record input Hamiltonian/operator files
- record config file
- record MBPT order and shifts
- record executable or commit/build description when available
- record date/session
- record any diagram subset approximation

## 6. Connection to Plotting

- No plotting output is required in Stage 1.
- Later numerical validation tables should be saved before plotting so figures can be regenerated.

## 7. Stage Update Notes

- Stage 1 only defines output rules.
- Stage 3 must update this file once the exact two-body operator text format is implemented.
