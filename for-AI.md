# Project State for AI

## 1. Project Name
Two-body effective operators in `libnucleus` MBPT

## 2. User Goal
- coding
- theory derivation
- long-term project

## 3. Project Mode
- Primary mode: staged code development from nuclear MBPT literature.
- Secondary mode: formula/code audit and derivation notes.

## 4. Expected Final Artifact
- A C++ program that can compute valence-space effective operators with both one-body and two-body operator components.
- Supporting derivation notes and formula-to-code mapping.

## 5. Current Stage
Stage 2: two-body effective-operator derivation for a minimal verifiable second-order unfolded X-box.

## 6. Project Summary
The workspace contains a C++ MBPT project, `libnucleus-master_July12025`, and four PDF references. The current code can generate/load one-body tensor operators, transform them through Hartree-Fock, and compute a valence-space one-body effective operator through MBPT diagrams in `mbpt_ef_op.cpp` and folding logic in `mbpt.cpp`. The code explicitly stops when the operator has a two-body part.

## 7. Available Materials
### User-provided materials
- `Holt和Engel - 2013 - Effective double-β-decay operator for 76Ge and 82Se.pdf`
- `Jin 等 - 2025 - Simplified and more efficient computations of angular-momentum-coupled Goldstone diagrams.pdf`
- `Kuo 等 - 1971 - A folded-diagram expansion of the model-space effe.pdf`
- `0375-94742990326-7.pdf`

### Files found in the project
- `libnucleus-master_July12025/README.md`
- `libnucleus-master_July12025/docs/`
- `libnucleus-master_July12025/CMakeFiles/config/mbpt.ini`

### Code
- `libnucleus-master_July12025/include/Operator.hpp`
- `libnucleus-master_July12025/src/libnucleus/Operator.cpp`
- `libnucleus-master_July12025/include/mbpt.hpp`
- `libnucleus-master_July12025/src/libnucleus/mbpt.cpp`
- `libnucleus-master_July12025/src/libnucleus/mbpt_ef_op.cpp`
- `libnucleus-master_July12025/src/libnucleus/mbpt_diag_2b.cpp`
- `libnucleus-master_July12025/src/mbpt/mbpt_main.cpp`

### Data
- No runtime input data has been validated in this session.

### Figures
- Only PDF figures have been identified; no project-generated figures yet.

### Notes
- This session created the persistent project state files.

## 8. References
### References provided by the user
- Holt and Engel 2013, effective double-beta decay operators.
- Jin et al. 2025, angular-momentum-coupled Goldstone diagrams for one- and two-body tensor operators.
- Kuo, Lee, Ratcliff 1971, folded-diagram expansion of model-space effective Hamiltonian.
- `0375-94742990326-7.pdf`, effective-operator folded-diagram expansion.

### References identified by AI
- None added yet.

### References already reviewed
- Initial text extraction and keyword scan completed for all four PDFs.

### References still to review
- Full equation-by-equation derivation from Jin et al. 2025 Sec. 4.2 and the effective-operator folded-diagram paper.
- Exact diagram set to implement for two-body operators.

## 9. Known Facts
- `Operator` already stores one-body matrix elements in `m_op1b` and two-body matrix elements in `m_op2b`.
- `Operator::load_IMSRG` can read a two-body operator file into `m_op2b`.
- `Operator::save_IMSRG` and `save_IMSRG_bare` currently only write one-body matrix elements and warn for two-body operators.
- `MBPT::eff_operators` calls `eff_operator_1b()` only when `!op.has_twobody()`; otherwise it stops with `two-body effective operator not support yet`.
- `mbpt_ef_op.cpp` contains 32 one-body effective-operator diagram functions `ef_op_1` through `ef_op_32`.
- Existing Hamiltonian two-body Q-box machinery should not be treated as a complete two-body transition-operator implementation; it computes effective interactions, not a general two-body tensor operator X/Theta box.

## 10. Unknowns / Open Questions
- Which truncation order should be implemented first for two-body effective operators: first-order X-box, second-order unfolded X-box, singly folded terms, or the full analogue of the current one-body implementation?
- Whether the initial two-body operator target is scalar 0νββ-like, general tensor rank `k`, or all operators supported by `Operator`.
- Whether disconnected diagrams should be included first for consistency with a partial-summation/folding scheme, or omitted with an explicit approximation.
- Whether the output format should follow the current IMSRG-like text format or a shell-model-specific format.

## 11. Assumptions
- The first implementation should be minimal and verifiable before broad optimization.
- Kuo reduced-matrix-element convention is the internal MBPT convention, matching current `MBPT::add_operator`.
- The implementation should reuse existing j-scheme channel storage and recoupled Hamiltonian accessors.

## 12. Decision Log
- Decision: Execute the work in stages and stop after Stage 1 for user confirmation.
- Reason: The requested task combines literature derivation, code audit, and new two-body implementation; the active skill requires stage confirmation.
- Date / session: 2026-04-27
- Confirmed by user: yes

- Decision: Stage 2 target is a minimal verifiable second-order unfolded two-body X-box.
- Reason: User explicitly chose this target over directly implementing the full folded effective-operator expression.
- Date / session: 2026-04-27
- Confirmed by user: yes

## 13. Evidence Status
- confirmed: code paths for current one-body effective operator and explicit two-body unsupported stop.
- partially supported: literature basis for two-body tensor operator diagrams and folded effective operators.
- speculative: final two-body implementation architecture.
- missing evidence: numerical validation case and accepted diagram truncation.

## 14. Risks and Uncertainties
- Two-body tensor operators require bra/ket two-body channels with possibly different total angular momenta; scalar Hamiltonian two-body code cannot be copied directly.
- Folded diagrams for effective operators differ from folded diagrams for effective interactions.
- Sign, phase, Wigner-Eckart convention, and antisymmetrization errors are high risk.
- Output format currently cannot save two-body operator matrix elements.

## 15. Things to Avoid
- Do not implement two-body code before fixing the exact diagram set and convention.
- Do not treat the Hamiltonian Q-box as a complete operator X-box.
- Do not silently change reduced-matrix-element conventions.
- Do not record unconfirmed stage results as completed.

## 16. Suggested Next Actions
- Derive the minimal second-order unfolded two-body X-box diagram set.
- Stage 2 derives the two-body effective-operator equations and diagram list.
- Stage 3 implements two-body storage/output path.
- Stage 4 implements and validates a minimal two-body X-box.
- Stage 5 adds folded terms and numerical checks.

## 17. Next Best Action
Derive the two-body X-box diagram set and channel conventions for a minimal second-order unfolded implementation.

## 18. Handoff Notes
Start by reading `TODO.md`, then this file, then `formula_code_map.md`. The most relevant code locations are `MBPT::eff_operator_1b`, `MBPT::fold_eff_op_1b`, `MBPT::eff_operators`, and `Operator::load_IMSRG/save_IMSRG`.
