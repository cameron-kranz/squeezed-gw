# Project: Squeezed light in GW detection (EECE 580B final project)
Requirements: docs/final_project.pdf. Report template: REVTeX 4.2, two-column (reprint).
Spec: docs/derivations.md. It is authoritative: if CLAUDE.md conflicts with it, follow derivations.md.

## Question
How do optical loss η and squeeze-angle phase jitter θ_rms limit the strain-sensitivity
gain from squeezed-vacuum injection in a Michelson interferometer? Is there an optimal r?

## Conventions (do not change without asking me)
- Vacuum quadrature variance = 1 (shot-noise units). Squeezed: V_sq = e^{-2r}, V_anti = e^{+2r}.
- Loss: V → η V + (1 − η). In the interferometer the total η is split into injection and
  readout parts, η_inj = η^s and η_ro = η^(1−s), with s = 0.5 (η_inj = η_ro = √η).
- Phase jitter δ ~ N(δ₀, θ_rms²), optional static offset δ₀ defaulting to 0:
  V(δ) = e^{-2r}cos²δ + e^{2r}sin²δ, averaged over δ.
- Interferometer model: Kimble et al., PRD 65, 022002 (2001), coupling constant K(Ω), Φ = arccot K.
- SI units. Frequencies in Hz on plots. Fixed random seed = 12345, set in one place.

## Rules
- Every analytic formula (single-mode and interferometer) lives in src/theory.py with a docstring
  citing its source.
- Every limiting case is a pytest in tests/.
- scripts/make_figures.py regenerates ALL report figures into figures/ with one command.
- Pin dependency versions in requirements.txt.
- Never edit report numbers by hand — they must come from code output.