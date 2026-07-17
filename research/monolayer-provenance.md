# Monolayer model provenance and validation targets

## Decision

Treat the repository as an **unvalidated historical implementation**, not as a source of publishable curves. Its CrI2 geometry and anisotropy landscape can be traced to a specific first-principles model, and its CrI3 lattice/topology represents the standard honeycomb monolayer, but the executable parameter sets do not preserve a documented Hamiltonian convention. Before any public quantitative experience, select one cited Hamiltonian per material, translate it explicitly to unit-vector variables, and reproduce the validation targets below.

The README citation deleted in commit `e0dff3e` (2025-03-22) was only a placeholder (`YourName2023`); it was not scientific provenance.

## What the code currently represents

The energy implementation is

\[
E=-J\sum_{\langle ij\rangle}\hat s_i\cdot\hat s_j+E_{\rm anis}(\hat s_i)
-g\mu_B H\sum_i\hat s_i\cdot\hat H,
\]

with **unit-length classical spins**, three distance-selected neighbors for CrI3 and four for CrI2. Example inputs set CrI3 `(J,K,g)=(9.73,0.94,3.8)` and CrI2 `(-4.73,0,3.8)` in meV-derived units.

| Repository value | Traceability | Finding |
|---|---|---|
| CrI2 cell `a=7.8128747 Å`, `b=3.9376100 Å`, 2 Cr + 4 I | Strong | Exact unrounded precursor of the `a=7.81 Å`, `b=3.94 Å` relaxed monolayer in Núñez-Murillo et al. The M- and O-bulk phases reduce to the same isolated-layer structure. |
| CrI2 easy vector `(-0.861,0,0.509)` | Strong | Gives `(theta,phi)=(59.4°,pi)`, matching the published easy axis `(59.45°,pi)`. |
| CrI2 anisotropy `1.266 - 0.082 cos²θ + 0.695 sin(2θ)cosφ - 0.848 sin²θ cos(2φ)` meV | Strong, with a critical mismatch | The published coefficients are `K0=1.266`, `K1=-0.082`, `K2=0.695`, **`K3=-0.048` meV**. The code's `-0.848` is not supported and changes the landscape materially. |
| CrI2 `J=-4.73 meV` | Unknown | No primary source located for this single uniform nearest-neighbor value. The traced paper predicts stripy-y AFM and cites multiple calculated exchange constants; a one-`J`, four-neighbor model has not been shown equivalent. |
| CrI3 hexagonal cell `a≈6.891 Å`, 2 Cr + 6 I; 3 Cr neighbors | Plausible | Correct material class/topology and within modern first-principles lattice estimates, but the exact coordinate file's source was not found. |
| CrI3 `J=9.73 meV` | Unsupported | Git history first used `2.76*2`, then introduced `9.73` without derivation. Primary models use different spin lengths/signs: Lado–Fernández-Rossier use `S=3/2`, `J=2.2 meV`; Pizzochero et al. report `J=-1.44 meV` under their convention. Neither maps directly to `+9.73` for unit vectors. |
| CrI3 `K=0.94 meV` | Unsupported and inactive | History changed `0.67` to `0.94` without a source. More importantly, input `K` is never assigned to the `anisotropy` variable used by `energy.f90`, so the configured value does not enter the energy. Primary targets include MAE `0.65 meV` (Lado) or single-ion `A=-0.10 meV` plus anisotropic exchange (Pizzochero), not a context-free `K`. |
| Both materials `g=3.8` | Misidentified | `3.8 mu_B/Cr` is the calculated **CrI2 local magnetic moment**, not a Landé g-factor. CrI3 calculations give `gxx=gyy=1.90`, `gzz=1.92` and about `3 mu_B/Cr`. Using `g=3.8` for both overstates/changes the Zeeman scale. |

Two additional implementation facts prevent quantitative validation as-is: `beta` is calculated as `kB/T` rather than `1/(kB*T)` for heat capacity/susceptibility, and the CrI3 model is effectively isotropic when the unassigned anisotropy happens to be zero. These observables must not be presented as validated results.

## Primary sources and credible targets

### CrI3

1. Huang et al., *Layer-dependent Ferromagnetism in a van der Waals Crystal down to the Monolayer Limit*, Nature 546 (2017), [doi:10.1038/nature22391](https://doi.org/10.1038/nature22391). Experimental targets: monolayer ferromagnetism, out-of-plane easy axis, Curie temperature about **45 K**, remanent Kerr signal and magnetic hysteresis. Coercive-field magnitude is sample/protocol dependent and should not be a hard universal target.
2. Lado and Fernández-Rossier, *On the origin of magnetic anisotropy in two dimensional CrI3*, 2D Materials 4 (2017), [doi:10.1088/2053-1583/aa75ed](https://doi.org/10.1088/2053-1583/aa75ed). Model target: an XXZ-like `S=3/2` Hamiltonian, `J=2.2 meV`, anisotropic exchange `lambda≈0.09 meV`, much smaller single-ion anisotropy, computed MAE `0.65 meV`, out-of-plane order. This is not the same Hamiltonian as the repository's one-`K` model.
3. Pizzochero, Yadav and Yazyev, *Magnetic exchange interactions in monolayer CrI3 from many-body wavefunction calculations*, 2D Materials 7 (2020), [doi:10.1088/2053-1583/ab7cab](https://doi.org/10.1088/2053-1583/ab7cab). Independent parameter target under its stated sign/spin convention: Heisenberg `J=-1.44 meV`, Kitaev `K=-0.08 meV`, single-ion `A=-0.10 meV`, and `g=(1.90,1.90,1.92)`.

Minimum validation: after declaring the chosen convention, reproduce a ferromagnetic low-temperature state, out-of-plane easy axis, finite-size scaling consistent with a transition near 45 K, and a field sweep with remanence/hysteresis qualitatively consistent with MOKE. Do not tune to 45 K while leaving the anisotropy mechanism absent.

### CrI2

`CrI2` is chemically chromium(II) iodide, but it is **not a unique magnetic-model label**. Bulk M/O phases, freestanding distorted monolayers, and substrate-grown films have yielded different AFM, FM, and helical descriptions. The repository specifically matches the rectangular, Jahn–Teller-distorted, freestanding AFM monolayer model below; it should be named that precisely.

1. Núñez-Murillo et al., *Single-layer CrI2 as a magnetic semiconductor: a detailed first-principles study*, Nanoscale 17 (2025), [doi:10.1039/D5NR01077B](https://doi.org/10.1039/D5NR01077B). This publication postdates the 2023 code, but its exact structure/easy-axis/anisotropy fingerprints identify the apparent model provenance (likely then-unpublished precursor data; repository history alone cannot prove the transfer path). Targets: `a=7.81 Å`, `b=3.94 Å`; stripy-y AFM ground state; `3.8±0.1 mu_B/Cr`; estimated Néel temperature about **40 K**; easy axes `(59.45°,pi)` and `(120.56°,0)`; coefficients `(1.266,-0.082,0.695,-0.048) meV`.
2. Zhang et al., *An antiferromagnetic two-dimensional material: Chromium diiodides monolayer*, Journal of Semiconductors 41 (2020), [doi:10.1088/1674-4926/41/12/122502](https://doi.org/10.1088/1674-4926/41/12/122502). Independent first-principles support for an AFM freestanding monolayer, but not proof of the repository's numerical Hamiltonian.
3. Peng et al., *Mott phase in a van der Waals transition-metal halide at single layer limit*, Physical Review Research 2 (2020), [doi:10.1103/PhysRevResearch.2.023264](https://doi.org/10.1103/PhysRevResearch.2.023264). Experimental substrate-grown CrI2 films plus theory favor a ferromagnetic Mott state, demonstrating why substrate/phase must be stated rather than presenting “CrI2” behavior as universal.
4. Li et al., *Observation of in-gap states in a two-dimensional CrI2/NbSe2 heterostructure*, Nano Letters 24 (2024), [doi:10.1021/acs.nanolett.4c01848](https://doi.org/10.1021/acs.nanolett.4c01848). Epitaxial single-layer CrI2 with first-principles AFM ground state; useful corroboration, but again substrate-specific.

Minimum validation: first replace the anisotropy typo and derive the exchange graph/values from a cited Hamiltonian. Then reproduce stripy-y AFM order (using the correct order parameter, not net magnetization), easy-axis minima, and a transition/crossover near the cited ~40 K with finite-size analysis. The current CrI2 `hLoop` measures sublattice canting, not a conventional ferromagnetic hysteresis loop; no primary source found that makes hysteresis a required validation target for this specific isolated AFM model.

## Consequence for the portfolio plan

The safe public baseline is a **comparison of two explicitly sourced monolayer models**: CrI3 as an out-of-plane ferromagnet and the traced freestanding distorted CrI2 model as a stripy antiferromagnet. Every curve should carry the Hamiltonian/source/version and validation status. Hysteresis can be a validated CrI3 interaction; CrI2 should lead with staggered/stripe order and anisotropy unless a later, separately sourced model justifies another behavior.
