# Formula-Code Map

## Stage:
Stage 1: one-body effective-operator audit

## Last Updated:
2026-04-27

## 1. Physical Quantity / Formula

Formula:
`O_eff = P O P + Theta_PQ + Theta_QP + Theta_QQ + folded/normalization terms`

Physical meaning:
- A bare operator `O` is transformed into a valence-space effective operator by adding MBPT diagrams that couple the valence space to excluded configurations.
- In the current code this is implemented only for one-body reduced matrix elements.

Assumptions:
- Internal MBPT reduced-matrix-element convention is Kuo's convention.
- Existing one-body implementation uses energy-dependent diagram arrays sampled on a mesh and then folded through derivative terms.

## 2. Code Location

File:
`libnucleus-master_July12025/src/libnucleus/mbpt.cpp`

Function:
`MBPT::eff_operator_1b`

Class:
`nucleus::MBPT`

Relevant variables:
- `thetaPP`: bare valence-space one-body operator contribution.
- `thetaPQ`: one-body effective-operator diagrams connecting P and Q sectors.
- `thetaQQ`: one-body effective-operator diagrams involving Q-space on both sides.
- `theta0`, `theta1`, `theta2`, `theta00`, `theta01`, `theta02`, `theta11`: sampled values and derivative/fold inputs.
- `sbox0`, `sbox1`, `sbox2`: one-body effective-Hamiltonian S-box terms used in folding.
- `teff`: final effective one-body operator matrix.

## 3. Variable Mapping

| Physics Symbol | Code Variable | Meaning | Unit / Dimension |
|---|---|---|---|
| `P` | `vs_basis`, `map_vs_to_total` | valence-space projection and orbit mapping | dimensionless index space |
| `Q` | `particles`, `holes`, `orbit_type_map` | excluded particle/hole intermediate states | dimensionless index space |
| `O` | `current_op`, `op_1b(a,c)` | bare transition operator | operator-dependent |
| `<a||O^k||c>` | `m_op1b(a,c)` | one-body reduced matrix element | operator-dependent |
| `<ab;Jab||O^k||cd;Jcd>` | `m_op2b[tag](bra,ket)` | two-body reduced matrix element | operator-dependent |
| `V` | `v_cp0`, `r_cp0`, `t_cp0` | two-body interaction in different coupling schemes | MeV |
| `epsilon_i` | `e[i]` | single-particle energy | MeV |
| energy denominator | `de + e1b[i]` etc. | MBPT denominator | MeV |
| `Theta` diagrams | `ef_op_1` ... `ef_op_32` | one-body operator Goldstone diagrams | operator unit divided by powers of MeV as appropriate |
| folded result | `fold_eff_op_1b()` | folded/normalized one-body effective operator | operator-dependent |

## 4. Implementation Notes

- `MBPT::add_operator` changes operator convention to `WignerEckartConvention::Kuo`.
- `MBPT::eff_operators` only calls `eff_operator_1b()` if `!op.has_twobody()`.
- `Operator::load_IMSRG` can read a two-body operator file, but `Operator::save_IMSRG` does not write two-body matrix elements.
- Existing Hamiltonian two-body code in `mbpt_diag_2b.cpp` computes effective interactions and should be reused only where the algebra is identical.

## 5. Checks

- [x] Formula matches code at the structural level for one-body effective operators.
- [ ] Units are consistent.
- [ ] Boundary cases checked.
- [ ] Output verified.

## 6. Stage Update Notes

- Stage 1 did not change C++ code.
- Stage 2 target confirmed by user: minimal verifiable second-order unfolded two-body X-box.
- The next formula-code update should add explicit two-body tensor operator definitions, including `Theta`, `Omega`, and `Pi`-type matrix elements if that convention is adopted from Jin et al. 2025.
