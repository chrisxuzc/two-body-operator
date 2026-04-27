# Project Dashboard

## 1. Physical Picture and Research Significance
- The project studies how a bare nuclear transition operator is renormalized when the full Hilbert space is reduced to a shell-model valence space.
- The current code can compute one-body effective operators, but important observables such as neutrinoless double-beta decay require two-body transition operators.
- The physical goal is to include correlations outside the valence space consistently with the effective Hamiltonian, so shell-model calculations use an operator matched to the same reduced space.
- The expected value is a working C++ implementation that can produce valence-space two-body effective operator matrix elements suitable for downstream shell-model calculations.

## 2. Method Origin and Theoretical Basis
- The code uses many-body perturbation theory, Goldstone diagrams, Q-box/EKK-style effective Hamiltonian machinery, and a separate effective-operator expansion.
- Kuo/Lee/Ratcliff 1971 provides the folded-diagram framework for model-space effective Hamiltonians.
- The effective-operator folded-diagram paper in `0375-94742990326-7.pdf` provides the effective-operator analogue and emphasizes linked diagrams, X-boxes, folds, and normalization issues.
- Holt and Engel 2013 gives a concrete two-body effective double-beta operator application using Q-box and X-box language.
- Jin et al. 2025 gives modern angular-momentum-coupled diagram rules, explicitly extending the formulation to two-body tensor operators.

## 3. Progress Board
- Milestone 1: One-body derivation and current code audit
  Status: Done
  Stage result: Current code supports one-body effective-operator calculation, while two-body effective-operator calculation and two-body output are not implemented.
  Visualization: none
  User confirmation: yes
  Date / session: 2026-04-27

- Milestone 2: Two-body operator derivation
  Status: In Progress
  Stage result: Target confirmed as a minimal verifiable second-order unfolded two-body X-box.
  Visualization: none
  User confirmation: yes
  Date / session: 2026-04-27

- Milestone 3: Two-body operator code implementation
  Status: Not Started
  Stage result: none
  Visualization: none
  User confirmation: no
  Date / session:

## 4. Current Task
- What is being done right now?
  Preparing Stage 2: derive the minimal second-order unfolded two-body X-box and its mapping to the existing C++ channel structure.
- Why this step matters
  The two-body implementation must be built on the correct convention, channel structure, and folding logic; otherwise sign and normalization errors will be difficult to diagnose.
- Expected output
  A derivation note and implementation-ready formula/code map for the minimal two-body X-box.
- Current uncertainty
  The exact diagram list, phase convention, and validation case still need to be fixed.
- What the user needs to check or confirm
  Later, confirm the Stage 2 derivation before C++ implementation begins.
