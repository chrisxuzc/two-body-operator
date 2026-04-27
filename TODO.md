# TODO
# Stage-Based Execution System

## Stage 1: One-Body Effective Operator Audit

Goal:
- Derive the conceptual structure of the existing one-body effective-operator calculation and check it against the current C++ implementation.

Tasks:
- [x] Locate project references and C++ source files.
- [x] Identify the current one-body operator input/generation path.
- [x] Identify the current one-body MBPT effective-operator path.
- [x] Identify where two-body operator support is missing.
- [x] User confirms the audit and Stage 2 scope.

Self-check:
- [x] Is the physical interpretation reasonable?
- [x] Are the definitions consistent?
- [ ] Are the units and dimensions correct?
- [ ] Are the numerical results stable?
- [ ] Are the outputs reproducible?
- [x] Are the references properly used at initial scan level?

Stage output:
- Initial audit: `Operator` supports two-body storage and loading, but effective-operator calculation and output are one-body only. `MBPT::eff_operators` explicitly stops for two-body operators.

User confirmation required:
- Does the user agree that Stage 2 should focus on the two-body X-box/folded-operator derivation rather than immediately patching code?
- Which target should be implemented first: a minimal second-order unfolded two-body X-box, or the full folded expression needed to match the one-body workflow?

Status:
Done

Failure mode:
- Misidentifying Hamiltonian two-body Q-box diagrams as two-body transition-operator diagrams.
- Missing convention changes between Edmonds and Kuo reduced matrix elements.

Restart instructions:
- If interrupted, restart from `for-AI.md` section 17 and inspect `libnucleus-master_July12025/src/libnucleus/mbpt.cpp`.

## Stage 2: Two-Body Effective Operator Derivation

Goal:
- Derive the two-body effective-operator formula set to implement, including operator channels, angular-momentum coupling, phase convention, and folding terms.

Tasks:
- [ ] Extract relevant equations from Jin et al. 2025 for two-body tensor operator matrix elements.
- [ ] Extract effective-operator folded-diagram structure from `0375-94742990326-7.pdf`.
- [ ] Compare Holt and Engel's X-box/Q-box organization with the program's EKK/fold path.
- [ ] Define the minimal verified diagram subset for second-order unfolded two-body X-box only.
- [ ] Produce formulas that map directly to C++ loops.

Self-check:
- [ ] Is the physical interpretation reasonable?
- [ ] Are the definitions consistent?
- [ ] Are the units and dimensions correct?
- [ ] Are the numerical results stable?
- [ ] Are the outputs reproducible?
- [ ] Are the references properly used?

Stage output:
- A two-body derivation note and a formula-to-code map update.

User confirmation required:
- Confirm diagram subset and truncation order before implementation.

Status:
In Progress

Failure mode:
- Derivation is too broad to implement.
- Phase conventions are under-specified.

Restart instructions:
- Start from Jin et al. 2025 Sec. 4.2 and the current `Operator::get_2b` channel convention.

## Stage 3: Two-Body Operator I/O and Data Path

Goal:
- Make two-body operator input/output usable before adding MBPT corrections.

Tasks:
- [ ] Implement two-body output in `Operator::save_IMSRG` and `save_IMSRG_bare`.
- [ ] Add a smoke test using a loaded two-body operator and round-trip output.
- [ ] Ensure bra/ket ordering, antisymmetry phase, rank, isospin, and parity filters are preserved.

Self-check:
- [ ] Is the physical interpretation reasonable?
- [ ] Are the definitions consistent?
- [ ] Are the units and dimensions correct?
- [ ] Are the numerical results stable?
- [ ] Are the outputs reproducible?
- [ ] Are the references properly used?

Stage output:
- Two-body operator files can be saved and reloaded without changing matrix elements.

User confirmation required:
- Confirm output format compatibility with the user's downstream program.

Status:
Not Started

Failure mode:
- Output loses off-diagonal `Jab -> Jcd` tensor blocks.

Restart instructions:
- Inspect `Operator::load_IMSRG`, `Operator::reserve_2b`, and `Operator::get_2b`.

## Stage 4: Minimal Two-Body Effective Operator Implementation

Goal:
- Implement a minimal two-body effective-operator calculation for the confirmed diagram subset.

Tasks:
- [ ] Add MBPT APIs for two-body effective-operator diagrams.
- [ ] Allocate effective two-body operator blocks in the valence-space `Operator`.
- [ ] Reuse existing Hamiltonian recoupling functions where valid.
- [ ] Add a small deterministic validation case.

Self-check:
- [ ] Is the physical interpretation reasonable?
- [ ] Are the definitions consistent?
- [ ] Are the units and dimensions correct?
- [ ] Are the numerical results stable?
- [ ] Are the outputs reproducible?
- [ ] Are the references properly used?

Stage output:
- First working two-body effective operator path.

User confirmation required:
- Confirm numerical sanity and selected matrix elements.

Status:
Not Started

Failure mode:
- A diagram compiles but implements the wrong coupling scheme.

Restart instructions:
- Start from the Stage 2 formula-code map and implement one diagram at a time.

## Stage 5: Folding, Normalization, and Validation

Goal:
- Extend the minimal implementation to the folded and normalized effective operator consistent with the Hamiltonian calculation.

Tasks:
- [ ] Define two-body analogue of `thetaPP`, `thetaPQ`, `thetaQQ`, and derivatives.
- [ ] Add folding/normalization logic for two-body channels.
- [ ] Compare limiting cases against bare operator and one-body-induced diagrams.
- [ ] Document accepted approximations.

Self-check:
- [ ] Is the physical interpretation reasonable?
- [ ] Are the definitions consistent?
- [ ] Are the units and dimensions correct?
- [ ] Are the numerical results stable?
- [ ] Are the outputs reproducible?
- [ ] Are the references properly used?

Stage output:
- A more complete two-body effective-operator program with validation notes.

User confirmation required:
- Confirm final numerical behavior before treating the implementation as production.

Status:
Not Started

Failure mode:
- Folded terms double count or omit disconnected pieces.

Restart instructions:
- Start from `MBPT::fold_eff_op_1b` and the confirmed Stage 2 folded-operator equations.
