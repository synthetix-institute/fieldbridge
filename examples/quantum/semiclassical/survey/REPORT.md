# Mechanisms of quantum-computing hardware

Written by `python3 -B examples/quantum/semiclassical/survey/report.py` from the results of `survey.py` (code stamp dd596bcb, versions {"python": "3.11.3", "numpy": "1.26.4", "scipy": "1.15.2"}).

The census lists 60 hardware elements described in reviews of superconducting, semiconductor, trapped-ion, neutral-atom, photonic and optomechanical platforms: 21 have a classical write, 15 have one in part and 24 have none (gates, codes and linear amplifiers store or process information without a write). 31 models represent the elements with a write; the status of every element is in `census.json`.

## Derivations and laws at the obstructions

| model | symmetric write | threshold write | phase locking | laws at the obstructions | a single change that reaches a write |
| --- | --- | --- | --- | --- | --- |
| bright_state_resonator | fold; no cusp with a supercritical sweep | reached, no law | no oscillation in the control range | second parameter (dq): no cusp found; second parameter (dc): no cusp found; second parameter (dq): no cusp found; second parameter (dc): no cusp found |  |
| cim_dopo | known law, 1.195 ± 0.150 | a single stable state: nothing to switch to | no oscillation in the control range | none: response 1.34, offset -0.02; full dynamics 1.36, -0.01; certified | remove '-0.5*s' from ds/dt (threshold write) |
| cim_pair | known law, 1.389 ± 0.144 | known law, 1.019 ± 0.000 | no oscillation in the control range | none: response 1.35, offset -0.02; full dynamics 1.34, -0.03; certified; distant branch: response 1.38, offset -0.01; full dynamics 1.37, 0.01; certified; distant branch: response 1.4, offset 0.02; full dynamics 1.39, 0.02; certified |  |
| cim_triangle | degenerate critical mode: 2 directions | known law, 1.019 ± 0.000 | no oscillation in the control range | critical space: 6 states, largest deviation 0.026, certified; critical space: 6 states, largest deviation 0.16, not certified; critical space: 6 states, largest deviation 0.167, not certified | remove '- e*(x2 + x3)' from dx1/dt (symmetric write); remove '- e*(x1 + x3)' from dx2/dt (symmetric write) |
| dissipative_cat | known law, 1.331 ± 0.126 | known law, 1.019 ± 0.000 | no oscillation in the control range | none: 2 states, largest deviation 0.031, not certified |  |
| flux_qubit_tilt | known law, 1.346 ± 0.139 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (beta): response 1.33, offset -0.02; full dynamics 1.33, 0.01; certified; second parameter (beta): response 1.31, offset -0.0; full dynamics 1.32, -0.0; certified |  |
| fluxonium | known law, 1.277 ± 0.133 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (ell): response 1.31, offset -0.02; full dynamics 1.3, -0.0; certified; second parameter (ell): response 1.31, offset 0.01; full dynamics 1.32, -0.0; certified; second parameter (ell): response 1.28, offset 0.01; full dynamics 1.3, 0.01; certified |  |
| ion_duffing | law differs, 0.904 ± 0.137 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (k): response 1.34, offset -0.78; full dynamics 1.35, -0.82; certified; second parameter (k): response 1.35, offset -0.77; full dynamics 1.39, -0.83; certified |  |
| ion_phonon_laser | law differs, 0.124 ± 0.275 | known law, 1.019 ± 0.000 | known law, 1.000 ± 0.000 | second parameter (Delta): response 0.68, offset 0.86; full dynamics 0.72, 0.8; not certified |  |
| jba_resonator | known law, 1.379 ± 0.153 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (chi): response 1.34, offset -0.78; full dynamics 1.33, -0.79; certified; second parameter (chi): response 1.35, offset -0.79; full dynamics 1.33, -0.79; certified |  |
| jpc_nondegenerate | degenerate critical mode: 2 directions | a single stable state: nothing to switch to | no oscillation in the control range | critical space: continuous family of written states | remove '+ chi*(cx*bx + cy*by)' from dax/dt (symmetric write); remove '+ chi*(cy*bx - cx*by)' from day/dt (symmetric write) |
| kerr_cat_kpo | vanishing cubic: leading term of order 5 | reached, no law | no oscillation in the control range | leading order: response 1.35, offset -0.02; full dynamics 0.11, 0.02; not certified |  |
| kpo_pair | vanishing cubic: leading term of order 5 | known law, 1.019 ± 0.000 | no oscillation in the control range | leading order: response 1.98, offset 0.01; full dynamics 0.05, 0.0; not certified; distant branch: response 1.34, offset 0.0; full dynamics 1.33, 0.01; certified; distant branch: response 1.32, offset -0.0; full dynamics 1.34, 0.01; certified | remove '- 0.5*kappa*x1' from dx1/dt (symmetric write); remove '- J*y2' from dx1/dt (symmetric write) |
| kpo_triangle | degenerate critical mode: 2 directions | reached, no law | no oscillation in the control range | critical space: 6 states, largest deviation 0.514, not certified; critical space: 6 states, largest deviation 0.042, not certified; critical space: 6 states, largest deviation 0.039, not certified | remove '- 0.5*kappa*x1' from dx1/dt (symmetric write); remove '- J*(y2 + y3)' from dx1/dt (symmetric write) |
| magnon_kerr | known law, 1.160 ± 0.209 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (Dm): response 1.28, offset -1.04; full dynamics 1.3, -1.04; certified; second parameter (Dm): response 1.33, offset -1.04; full dynamics 1.24, -1.03; certified |  |
| nuclear_bath | reached, no law | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (p): response 1.35, offset -2.28; full dynamics 1.32, -2.3; certified; second parameter (p): response 1.29, offset -2.2; full dynamics 1.27, -2.14; certified |  |
| optomech_bistable | reached, no law | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (Dl): 2 states, largest deviation 0.315, not certified |  |
| optomech_selfosc | Hopf: an oscillation, not a write | a single stable state: nothing to switch to | reached, no law | phase: phase |  |
| parametric_amplifier | no write point along the control | a single stable state: nothing to switch to | no oscillation in the control range | no write point along the control | control = kappa over [0.25, 4] (threshold write); range of p wider: [-4.5, 4.95] (threshold write) |
| phase_qubit_rfsquid | known law, 1.363 ± 0.167 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (ell): response 1.3, offset -0.01; full dynamics 1.3, 0.01; certified; second parameter (ell): response 1.33, offset -0.01; full dynamics 1.33, 0.0; certified; second parameter (ell): response 1.3, offset 0.0; full dynamics 1.33, -0.03; certified |  |
| po_amplitude_oscillator | subcritical: jump to a distant branch | a single stable state: nothing to switch to | no oscillation in the control range | distant branch: response 1.35, offset -0.02; full dynamics 1.31, 0.01; certified | remove 'eps*y' from dx/dt (symmetric write, threshold write); remove '- (delta + chi)*y' from dx/dt (threshold write) |
| pplo_oscillator | vanishing cubic: leading term of order 5 | a single stable state: nothing to switch to | no oscillation in the control range | leading order: response 1.35, offset -0.02; full dynamics 1.33, -0.02; certified | range of p wider: [-30, 33] (threshold write); range of p below: [-30, 0] (threshold write) |
| qfp_latch | known law, 1.623 ± 0.121 | a single stable state: nothing to switch to | no oscillation in the control range | none: response 1.36, offset -0.02; full dynamics 1.33, -0.0; certified |  |
| quantum_vdp | no write point along the control | no stable state: the realization oscillates | known law, 1.000 ± 0.000 | no write point along the control | range of F wider: [-20, 22] (symmetric write, threshold write); range of F below: [-20, 0] (symmetric write, threshold write) |
| rfsquid_annealer | known law, 1.248 ± 0.111 | known law, 1.019 ± 0.000 | no oscillation in the control range | none: response 1.33, offset -0.02; full dynamics 1.33, -0.02; certified |  |
| rfsquid_pair | known law, 1.289 ± 0.112 | known law, 1.019 ± 0.000 | no oscillation in the control range | none: response 1.36, offset -0.01; full dynamics 1.25, 0.01; not certified; distant branch: response 1.47, offset -0.0; full dynamics 1.51, -0.0; certified; distant branch: response 1.49, offset 0.0; full dynamics 1.56, -0.05; not certified |  |
| rfsquid_triangle | degenerate critical mode: 2 directions | known law, 1.019 ± 0.000 | no oscillation in the control range | critical space: 8 states, largest deviation 0.024, not certified; critical space: 6 states, largest deviation 0.559, not certified; critical space: 6 states, largest deviation 0.558, not certified | remove '- (th1 - eps)' from dv1/dt (symmetric write); remove '+ beta*sin(th1)' from dv1/dt (symmetric write) |
| rydberg_bistability | known law, 1.329 ± 0.127 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (Om): response 1.35, offset 0.08; full dynamics 1.33, 0.07; certified |  |
| snail_po | known law, 1.389 ± 0.114 | known law, 1.016 ± 0.004 | no oscillation in the control range | none: response 1.32, offset -0.02; full dynamics 1.28, -0.03; certified |  |
| spin_ensemble_cavity | reached, no law | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (dc): response 1.28, offset -0.96; full dynamics 1.26, -0.57; not certified; second parameter (ds): response 1.3, offset 0.31; full dynamics 1.35, 0.01; not certified; second parameter (dc): response 1.27, offset -0.93; full dynamics 1.31, -0.58; not certified; second parameter (ds): response 1.29, offset 0.33; full dynamics 1.31, 0.06; not certified |  |
| transmon_driven | known law, 1.542 ± 0.150 | known law, 1.019 ± 0.000 | no oscillation in the control range | second parameter (Delta): response 1.35, offset 0.76; full dynamics 1.34, 0.78; certified; second parameter (Delta): response 1.35, offset 0.8; full dynamics 1.33, 0.76; certified |  |

## Counts

- law at an obstruction: certified: 32
- law at an obstruction: continuous family of written states: 1
- law at an obstruction: no cusp found: 4
- law at an obstruction: not certified: 19
- law at an obstruction: phase: 1
- phase locking: known law: 2
- phase locking: reached: 1
- phase locking: stops at an obstruction: 28
- symmetric write: known law: 14
- symmetric write: reached: 5
- symmetric write: stops at an obstruction: 12
- threshold write: known law: 20
- threshold write: reached: 3
- threshold write: stops at an obstruction: 8

## Sweeps through a cusp: response to the bias and intrinsic offset

Response constant and offset at a bias of one noise floor, from the law of the completed model and from the full stochastic dynamics.

| model | second parameter | law | full dynamics |
| --- | --- | --- | --- |
| flux_qubit_tilt | beta | 1.33, -0.02 | 1.33, 0.01 |
| flux_qubit_tilt | beta | 1.31, -0.0 | 1.32, -0.0 |
| fluxonium | ell | 1.31, -0.02 | 1.3, -0.0 |
| fluxonium | ell | 1.31, 0.01 | 1.32, -0.0 |
| fluxonium | ell | 1.28, 0.01 | 1.3, 0.01 |
| ion_duffing | k | 1.34, -0.78 | 1.35, -0.82 |
| ion_duffing | k | 1.35, -0.77 | 1.39, -0.83 |
| ion_phonon_laser | Delta | 0.68, 0.86 | 0.72, 0.8 |
| jba_resonator | chi | 1.34, -0.78 | 1.33, -0.79 |
| jba_resonator | chi | 1.35, -0.79 | 1.33, -0.79 |
| magnon_kerr | Dm | 1.28, -1.04 | 1.3, -1.04 |
| magnon_kerr | Dm | 1.33, -1.04 | 1.24, -1.03 |
| nuclear_bath | p | 1.35, -2.28 | 1.32, -2.3 |
| nuclear_bath | p | 1.29, -2.2 | 1.27, -2.14 |
| phase_qubit_rfsquid | ell | 1.3, -0.01 | 1.3, 0.01 |
| phase_qubit_rfsquid | ell | 1.33, -0.01 | 1.33, 0.0 |
| phase_qubit_rfsquid | ell | 1.3, 0.0 | 1.33, -0.03 |
| rydberg_bistability | Om | 1.35, 0.08 | 1.33, 0.07 |
| spin_ensemble_cavity | dc | 1.28, -0.96 | 1.26, -0.57 |
| spin_ensemble_cavity | ds | 1.3, 0.31 | 1.35, 0.01 |
| spin_ensemble_cavity | dc | 1.27, -0.93 | 1.31, -0.58 |
| spin_ensemble_cavity | ds | 1.29, 0.33 | 1.31, 0.06 |
| transmon_driven | Delta | 1.35, 0.76 | 1.34, 0.78 |
| transmon_driven | Delta | 1.35, 0.8 | 1.33, 0.76 |

## Writes into a critical plane

| model | written states | largest deviation | certified |
| --- | ---: | ---: | --- |
| cim_triangle | 6 | 0.026 | yes |
| cim_triangle | 6 | 0.16 | no |
| cim_triangle | 6 | 0.167 | no |
| dissipative_cat | 2 | 0.031 | no |
| kpo_triangle | 6 | 0.514 | no |
| kpo_triangle | 6 | 0.042 | no |
| kpo_triangle | 6 | 0.039 | no |
| optomech_bistable | 2 | 0.315 | no |
| rfsquid_triangle | 8 | 0.024 | no |
| rfsquid_triangle | 6 | 0.559 | no |
| rfsquid_triangle | 6 | 0.558 | no |

## Differences between the laws and the full dynamics

The largest difference of a probability, with its sampling error from 8000 samples of the law and 4000 trajectories of the full dynamics. A law is not certified where a difference exceeds 0.02 and 4 errors of the full dynamics. The margin is the difference minus this limit in sampling errors, the largest over all probabilities, and is positive where the limit is exceeded. With a margin between -1 and 1 another random seed can change the verdict.

| model | write point | second parameter | largest difference | margin | certified |
| --- | ---: | --- | ---: | ---: | --- |
| cim_dopo | 1.25 |  | 0.008 ± 0.009 | -2.3 | yes |
| cim_pair | -0.2 |  | 0.005 ± 0.007 | -2.6 | yes |
| cim_pair | 0.4 |  | 0.004 ± 0.009 | -2.7 | yes |
| cim_pair | 0.4 |  | 0.011 ± 0.009 | -2.0 | yes |
| cim_triangle | -0.2 |  | 0.026 ± 0.009 | -0.3 | yes, within one error of the limit |
| cim_triangle | 0.7 |  | 0.160 ± 0.004 | +32.0 | no |
| cim_triangle | 0.7 |  | 0.167 ± 0.004 | +33.2 | no |
| dissipative_cat | 0.025 |  | 0.031 ± 0.009 | +0.2 | no, within one error of the limit |
| flux_qubit_tilt | -0.3533 | beta | 0.017 ± 0.009 | -1.3 | yes |
| flux_qubit_tilt | 0.3533 | beta | 0.009 ± 0.009 | -2.3 | yes |
| fluxonium | 0.5821 | ell | 0.013 ± 0.009 | -1.8 | yes |
| fluxonium | 5.701 | ell | 0.012 ± 0.009 | -1.9 | yes |
| fluxonium | 11.98 | ell | 0.012 ± 0.009 | -2.0 | yes |
| ion_duffing | 1.304 | k | 0.012 ± 0.010 | -2.0 | yes |
| ion_duffing | 1.835 | k | 0.012 ± 0.010 | -2.0 | yes |
| ion_phonon_laser | 0.9374 | Delta | 0.052 ± 0.010 | +2.2 | no |
| jba_resonator | 2.218 | chi | 0.008 ± 0.010 | -2.4 | yes |
| jba_resonator | 3.688 | chi | 0.014 ± 0.009 | -1.8 | yes |
| kerr_cat_kpo | 0.5 |  | 0.440 ± 0.008 | +50.6 | no |
| kpo_pair | 0.5 |  | 0.470 ± 0.008 | +55.5 | no |
| kpo_pair | 1.581 |  | 0.007 ± 0.009 | -2.4 | yes |
| kpo_pair | 1.581 |  | 0.008 ± 0.007 | -2.1 | yes |
| kpo_triangle | 0.5 |  | 0.514 ± 0.008 | +61.3 | no |
| kpo_triangle | 2.305 |  | 0.042 ± 0.009 | +2.6 | no |
| kpo_triangle | 2.305 |  | 0.039 ± 0.009 | +2.0 | no |
| magnon_kerr | 1.112 | Dm | 0.014 ± 0.009 | -1.6 | yes |
| magnon_kerr | 5.432 | Dm | 0.026 ± 0.010 | -0.5 | yes, within one error of the limit |
| nuclear_bath | 3.199 | p | 0.008 ± 0.006 | -2.1 | yes |
| nuclear_bath | 6.042 | p | 0.008 ± 0.006 | -1.9 | yes |
| optomech_bistable | 116.6 | Dl | 0.315 ± 0.007 | +42.0 | no |
| phase_qubit_rfsquid | 0.9455 | ell | 0.008 ± 0.009 | -2.3 | yes |
| phase_qubit_rfsquid | 5.338 | ell | 0.008 ± 0.009 | -2.3 | yes |
| phase_qubit_rfsquid | 7.229 | ell | 0.015 ± 0.007 | -1.1 | yes |
| po_amplitude_oscillator | 5.433 |  | 0.015 ± 0.007 | -1.2 | yes |
| pplo_oscillator | 1 |  | 0.004 ± 0.009 | -2.8 | yes |
| qfp_latch | 0.6387 |  | 0.009 ± 0.007 | -2.0 | yes |
| rfsquid_annealer | 1 |  | 0.009 ± 0.009 | -2.2 | yes |
| rfsquid_pair | 0.95 |  | 0.039 ± 0.009 | +5.6 | no |
| rfsquid_pair | 1.101 |  | 0.009 ± 0.009 | -2.2 | yes |
| rfsquid_pair | 1.101 |  | 0.021 ± 0.006 | +0.1 | no, within one error of the limit |
| rfsquid_triangle | 0.95 |  | 0.024 ± 0.007 | +0.2 | no, within one error of the limit |
| rfsquid_triangle | 1.177 |  | 0.559 ± 0.008 | +70.4 | no |
| rfsquid_triangle | 1.177 |  | 0.558 ± 0.008 | +70.6 | no |
| rydberg_bistability | 4.75 | Om | 0.006 ± 0.009 | -2.5 | yes |
| snail_po | 0.2915 |  | 0.019 ± 0.009 | -1.2 | yes |
| spin_ensemble_cavity | 0.157 | dc | 0.146 ± 0.009 | +12.3 | no |
| spin_ensemble_cavity | 0.157 | ds | 0.109 ± 0.009 | +9.1 | no |
| spin_ensemble_cavity | 0.3448 | dc | 0.154 ± 0.009 | +12.9 | no |
| spin_ensemble_cavity | 0.3448 | ds | 0.104 ± 0.009 | +8.0 | no |
| transmon_driven | 0.6102 | Delta | 0.021 ± 0.009 | -1.1 | yes |
| transmon_driven | 1.459 | Delta | 0.011 ± 0.010 | -2.1 | yes |

Calculated statements about the classical images of the hardware elements, not about the devices; the quantum dynamics at a few photons can differ (Module 15).
