# Recovering the intended coupled CrI₂/CrI₃ study

## Resolution

The original intent of a **stacked or otherwise coupled CrI₂/CrI₃ model cannot be recovered from the public repository or its public GitHub history**. The recoverable implementation is two independent monolayer models selected one at a time. It contains neither a mixed-material geometry nor an interlayer/interface interaction.

There is, however, a strong and time-compatible external candidate for the remembered “together” study: a 2022 first-principles paper on **in-plane CrI₂/CrI₃ ribbon superlattices**, followed in April 2023 by an experimental/DFT paper on **single-layer lateral CrI₃–CrI₂ interfaces**. These are lateral regions within one sheet, not alternating vertical monolayers. They make the memory scientifically plausible, but they do not establish that either system was the intended next stage of this repository.

Therefore:

1. Treat independent CrI₂ and CrI₃ monolayers as the only confirmed scope of the Existing Simulation.
2. Do not present a coupled system as recovered project history or a Validated Result.
3. Keep coupled CrI₂/CrI₃ out of the first public experience unless a user-supplied citable source identifies the intended geometry and Hamiltonian.
4. If such a source is recovered, decide explicitly between a lateral superlattice and a vertical stack; they are different physical systems and require different models.

## What was searched

- All commits reachable from the public `main` and `develop` branches, including commit subjects, authors, dates, diffs, and historical file contents.
- Every historical filename and repository text for `layer`, `monolayer`, `bilayer`, `interlayer`, `stack`, `heterostructure`, `interface`, `coupled`, and `hysteresis` variants.
- Every historical README revision, including the citation removed in 2025.
- Public GitHub repository metadata, branches, commits, issues, pull requests, releases, and the owner's public code results for CrI₂.
- Primary literature for exact CrI₂/CrI₃ lateral and vertical combinations, plus primary CrI₃ multilayer studies that establish what a vertical magnetic model would need to control.

## Direct repository evidence

### The public history consistently describes separate monolayers

- The first README that contains content, committed on 24 March 2023, names “[CrI2 and CrI3 Monolayer Monte Carlo Simulations](https://github.com/MrShadowPotato/MC-Simulations-of-CrI2-and-CrI3/blob/eb1cb743b6530d8740ca1381244c476dd1f03ce3/readme.md)” and says the code simulates CrI₂ and CrI₃ monolayers. It says nothing about a stack, interface, or coupling between them.
- The project began as CrI₃-only work. CrI₂ support was introduced later through commits such as “[Changes to support generation of structure and neighbors file for CrI2](https://github.com/MrShadowPotato/MC-Simulations-of-CrI2-and-CrI3/commit/e06f9fd8b628c234788418a0ff9fec3acc0c8455)” (19 May 2023), “[Add support for CrI2 compound](https://github.com/MrShadowPotato/MC-Simulations-of-CrI2-and-CrI3/commit/79091ccecdb70f919c58f7cc42d10cfa156f51fc)” (20 May), and “[Implement CrI2 hloop](https://github.com/MrShadowPotato/MC-Simulations-of-CrI2-and-CrI3/commit/a136f6f9856e2109abf9f904ab814f9a78a1fda2)” (6 June). Their diffs add branches for `compound == 'CrI2'`; they do not add a second layer to a run.
- The current input format has one `compound` and one exchange constant `J`. The reader chooses either the CrI₃ primitives/basis/neighbour cutoff or the CrI₂ equivalents. There is no layer index, material label per spin, vertical coordinate topology, cross-material neighbour list, registry, twist, separation, or interlayer/interface exchange parameter.
- The energy routine applies one Heisenberg exchange constant to every neighbour pair. It has no term that could represent CrI₂–CrI₃ coupling.
- The CrI₂ `Ma` and `Mb` arrays are antiferromagnetic **sublattices inside one CrI₂ monolayer**, not a CrI₂ layer and a CrI₃ layer. Their alternating array positions and common `compound == 'CrI2'` branch make this unambiguous.

### The hysteresis memory has a repository basis, but not a coupled-layer basis

The field driver reverses the CrI₃ field sweep after the magnetization crosses a threshold, which is a hysteresis-loop protocol. The CrI₂ branch instead records sublattice canting angles while increasing the field. Thus “hysteresis” is recoverable as an intended observable of the monolayer simulation, but no code or history ties it to a CrI₂/CrI₃ stack.

### The deleted citation is not provenance

The citation removed by “[Remove citation section from README.md](https://github.com/MrShadowPotato/MC-Simulations-of-CrI2-and-CrI3/commit/e0dff3e940c7eb252a1a14363649ed839890aaa4)” was a placeholder (`YourName2023`, `Your Name`, `Your University/Institution`). It identifies neither a paper nor a coupled geometry and cannot validate the model.

### Public GitHub adds no missing trail

The public repository has only `main` and `develop`, no tags or releases, no historical pull requests, and no pre-Wayfinder issues. The GitHub branch and commit lists match the local public refs. Public code search found no second implementation of this project under the owner account.

## Plausible external scientific context

This section establishes plausibility, not project provenance.

### A lateral CrI₂/CrI₃ superlattice was proposed before this repository

Zhao et al., “[In-plane CrI₂/CrI₃ 2D superlattices: novel electronic properties and strain induced phase transition](https://doi.org/10.1039/D2CP03059D),” *Physical Chemistry Chemical Physics* 24, 25530–25536 (2022), used density-functional theory to propose an **in-plane** heterostructure made of CrI₂ and CrI₃ ribbons. The paper reports that magnetic order depends on CrI₂ ribbon width; its supporting information uses geometries named CrI₂(*n*)/CrI₃(*m*). This paper was published before the repository and is the closest primary source found for the exact material pair.

Crucially, this is not a layer-by-layer vertical stack. It is a periodic lateral superlattice within a two-dimensional sheet. Its headline electronic observables—band structure, charge separation, and spin-polarized carriers—also cannot be produced by the repository's classical spin-only Monte Carlo Hamiltonian.

### A lateral CrI₃–CrI₂ interface was fabricated while the repository was active

Li et al., “[Two-Dimensional Magnetic Semiconducting Heterostructures of Single-Layer CrI₃–CrI₂](https://doi.org/10.1021/acsami.2c22494),” *ACS Applied Materials & Interfaces* 15, 19574–19581 (2023), reported single-layer **lateral** CrI₃–CrI₂ heterostructures on Au(111), with atomically connected zigzag and armchair interfaces and interface-localized spin-polarized states. It was published on 4 April 2023, before the repository's CrI₂ additions in May.

The timing and exact material pair make this a plausible source of the remembered broader scientific motivation. Temporal proximity is not evidence that the repository implemented or planned its model, and the paper again describes lateral rather than vertically alternating layers.

### Vertical magnetic stacks are highly geometry-dependent

For bilayer CrI₃, Sivadas et al., “[Stacking-Dependent Magnetism in Bilayer CrI₃](https://doi.org/10.1021/acs.nanolett.8b03321),” *Nano Letters* 18, 7658–7664 (2018), found from first principles that changing stacking can change interlayer exchange from antiferromagnetic to ferromagnetic. Jiang et al., “[Stacking tunable interlayer magnetism in bilayer CrI₃](https://doi.org/10.1103/PhysRevB.99.144401),” *Physical Review B* 99, 144401 (2019), likewise distinguished stacking symmetries and emphasized that the weak interlayer coupling is governed differently from intralayer exchange.

Experimentally, Huang et al., “[Layer-dependent ferromagnetism in a van der Waals crystal down to the monolayer limit](https://doi.org/10.1038/nature22391),” *Nature* 546, 270–273 (2017), measured ferromagnetic hysteresis for monolayer CrI₃, behavior consistent with an antiferromagnetic ground state for bilayer CrI₃, and ferromagnetic behavior for trilayer CrI₃. This demonstrates that layer count and interlayer order materially change field response.

These CrI₃ results do not supply a CrI₂–CrI₃ coupling constant. They show why one must not create a vertical CrI₂/CrI₃ model by simply placing the two current monolayer lattices on top of each other and guessing an exchange term.

## Evidence classification

| Claim | Classification | Consequence |
| --- | --- | --- |
| The repository models CrI₂ and CrI₃ independently, one compound per run. | Direct repository evidence | Confirmed baseline. |
| The repository intended temperature and field studies, including a CrI₃ hysteresis sweep and CrI₂ sublattice canting. | Direct repository evidence | Candidate monolayer observables, subject to validation. |
| A CrI₂/CrI₃ system was a scientifically plausible topic in 2022–2023. | Primary-literature context | Plausible motivation, not provenance. |
| The remembered system may have been the published in-plane ribbon superlattice or lateral interface. | Inference | Strong recovery lead; requires owner source confirmation. |
| The original project intended vertically alternating CrI₂ and CrI₃ monolayers. | Unsupported memory | Must not be stated publicly as fact. |
| Any particular CrI₂–CrI₃ interlayer/interface exchange constant or stacking registry was intended. | Unsupported | No quantitative coupled model can be specified. |

## What a coupled study would require if a source is recovered

The source must first settle the geometry. “Coupled CrI₂/CrI₃” is not specific enough.

| Requirement | Lateral superlattice/interface | Vertical stack |
| --- | --- | --- |
| Geometry | CrI₂ and CrI₃ ribbon widths, interface orientation (zigzag/armchair), coherent cell, strain, boundary conditions | Layer sequence and count, stacking registry, twist angle, interlayer distance, commensurate cell, boundary conditions |
| Hamiltonian | Material-labelled sites; validated CrI₂ and CrI₃ intraregion terms; a sourced cross-interface exchange graph and parameters | Per-layer intralayer terms; a sourced CrI₂–CrI₃ interlayer neighbour graph and exchange; registry dependence where relevant |
| Minimum magnetic observables | Region-resolved order parameters, interface correlations, net magnetization, field/temperature dependence | Layer-resolved magnetization, interlayer correlation, net magnetization, spin-flip/coercive fields, full forward-and-reverse hysteresis vs temperature |
| Validation target | Source-specific magnetic-order-versus-width/strain results; interface structure. Electronic DOS and charge separation need an electronic-structure method, not this spin-only Monte Carlo model | Source-specific ground-state ordering, critical/spin-flip fields, transition temperatures, and stacking dependence. No exact CrI₂/CrI₃ source was recovered. |

For either geometry, a Validated Result would also require documented parameter provenance, units and sign conventions, lattice-to-neighbour construction, equilibration and sampling checks, finite-size analysis, uncertainty across random seeds, and comparison against the source's actual observable—not merely a visually similar curve.

## Recommended next decision

Close this recovery ticket with “not recoverable from public evidence.” Create a small human-in-the-loop source-recovery task only if the owner wants the coupled idea reconsidered: locate the original thesis/report, meeting notes, email, or parameter sheet; identify whether it says *lateral* or *vertical*; and obtain permission to cite any private material publicly.

Until that happens, the product brief should not depend on a coupled CrI₂/CrI₃ experience. It may mention coupled systems only as a future research question, not as an implemented or validated part of the original project.
