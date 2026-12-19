# PC-13675: Local Stable and Unstable Invariant Manifolds of Deep-Water Gravity Stokes Waves

Complete resolution of **PC-13675** (*Stable and unstable manifolds of deep-water gravity Stokes waves*) for the full inviscid, incompressible, irrotational free-surface Euler equations in one horizontal dimension, infinite depth, downward gravity, and **zero surface tension**.

## Main Result (`PROOF.md`)

For any sufficiently small nonzero periodic deep-water Stokes wave (carrier amplitude $\varepsilon > 0$, wavelength $2\pi$) and any integer period multiplier $N \ge 2/\varepsilon$ admitting unstable long sidebands, we construct nontrivial real-analytic local **unstable** and **stable** invariant disks (real dimension 1 or 2, embedded in sufficiently regular Sobolev spaces $H^s$ with velocity-compatible phase-space regularity) attached to the prescribed Stokes-wave phase:

1. **Moving-Frame Flattened Euler Formulation (§§1–2):** Exact equivalence between the laboratory-frame irrotational free-surface Euler equations in infinite depth (zero surface tension) and the flattened moving-frame $(\eta, \psi)$ system.
2. **Sideband Instability & Uniform Resolvent Derivative Gain (§§3–4):** Explicit Benjamin–Feir sideband instability for $N \ge 2/\varepsilon$ with an eigenvalue of maximal real part inside a fixed right-half-plane sector avoiding all higher integer-monomial resonances. Within this sector, the moving-frame linearized resolvent uniformly recovers one full spatial derivative across the variable-coefficient Stokes transport and the simultaneous large-degree, large-frequency limit.
3. **Analytic Majorant Convergence, Uniqueness & Time Reversal (§§5–6):** A scalar majorant yields convergent analytic parameterizations of the local unstable disk with backward-time exponential convergence to the Stokes wave; parity-time reversal $(\eta, \psi)(x) \mapsto (\eta(-x), -\psi(-x))$ and local uniqueness yield the corresponding forward-time local stable disk at the same prescribed phase.

## Contents

- `PROOF.md`: Complete, self-contained mathematical proof.
- `PC13675.lean`: Lean 4.35.0 / Mathlib v4.35.0 companion formalizing 7 core lemmas (`higher_weight`, `nonresonance`, `multiplier_bound`, `schur_unit`, `sideband_square`, `sideband_gap`, `majorant_summable`) with `-DwarningAsError=true`, zero `sorry`, and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- `verify_pc13675.py`: Standard-library offline verifier checking the harmonic extension, cubic solvability, 501 rational sideband matrices, 4,096 sector/period cases, three majorants to degree 64, and five negative controls.
- `outputs/verification_output.txt`: Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md`: Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt`: File integrity manifest.

## Reproducibility

```sh
sh check_lean.sh
python3 -I -B verify_pc13675.py
shasum -a 256 -c SHA256SUMS.txt
```
