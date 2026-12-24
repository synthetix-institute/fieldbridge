# Mechanisms: definitions, derivations and original publications

For each mechanism of the [web page](https://synthetix-institute.github.io/fieldbridge/), each law of retention, each law whose constant FieldBridge certifies and each mechanism in preparation: where it is defined, where the tutorial derives it (with the functions that calculate it), and the publications in which it was first found, derived or measured. The terms of the memory modules are defined in the [glossary](tutorial/memory_glossary.md), those of the quantum chapters in [Chapter 24, §1](tutorial/24_spin_language.md#1-the-words-of-the-language). The realizations of each mechanism cite their own sources in their specification files and in the [catalog of materials](materials.md).

This page is written from [`fieldbridge/site_references.py`](../fieldbridge/site_references.py) by `python3 -B -m fieldbridge mechanisms --out docs/mechanisms.md`; a test checks that it is current.

| Mechanism | Canonical form | Defined | Derived | Original publications |
| --- | --- | --- | --- | --- |
| [Bloch rotation](#bloch-rotation) | <b>ṁ</b> = <b>Ω</b> × <b>m</b> | [Chapter 24, §1](tutorial/24_spin_language.md#1-the-words-of-the-language) | [Chapter 24, §3](tutorial/24_spin_language.md#3-detaching-the-rotation-from-the-spins-of-chapter-11), [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable) | Rabi, 1937; Bloch, 1946; Feynman, Vernon and Hellwarth, 1957 |
| [Conserved observable](#conserved-observable) | [H, R] = 0 | [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable) | [Chapter 11](tutorial/11_quantum_closure.md#how-the-program-finds-the-additional-observable) | Born and Jordan, 1925; Born, Heisenberg and Jordan, 1926 |
| [Several frequencies](#several-frequencies) | closure of R larger than three operators | [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable) | [Chapter 24, §7](tutorial/24_spin_language.md#7-obstructions) | Mori, 1965; Kitagawa and Ueda, 1993 |
| [Single stable state](#single-stable-state) | ẋ = −κx, κ &gt; 0 | [Glossary, Writing](tutorial/memory_glossary.md#writing) | [Module 4, §1.1](tutorial/18_memory_writing_and_retention.md#11-write-points-and-normal-forms), [Module 8, §2](tutorial/22_memory_time.md#2-one-expression-for-the-three-regimes-of-kappa) | Lyapunov, 1892 |
| [Symmetric write (supercritical pitchfork)](#symmetric-write-supercritical-pitchfork) | ẋ = εx − x<sup>3</sup> + h | [Glossary, Writing](tutorial/memory_glossary.md#writing) | [Module 4, §1.1–1.2](tutorial/18_memory_writing_and_retention.md#12-swept-writes), [Module 9](tutorial/23_memory_codiscovery.md#4-five-classes-of-derivation) | Poincaré, 1885; Landau, 1937; Kondepudi and Nelson, 1983; Kondepudi and Nelson, 1985; Kondepudi, Moss and McClintock, 1986 |
| [One-sided write (fold)](#one-sided-write-fold) | ẋ = μ + x<sup>2</sup> | [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields) | [Module 10, §1](tutorial/25_memory_threshold_write.md#1-the-target), [Module 10, §3](tutorial/25_memory_threshold_write.md#3-the-delay-law) | Poincaré, 1885; Stoner and Wohlfarth, 1948; Haberman, 1979; Jung, Gray, Roy and Mandel, 1990 |
| [Write to a distant state (subcritical pitchfork)](#write-to-a-distant-state-subcritical-pitchfork) | ẋ = εx + ax<sup>3</sup> − x<sup>5</sup>, a &gt; 0 | [Glossary, Writing](tutorial/memory_glossary.md#writing) | [Module 4, §1.1](tutorial/18_memory_writing_and_retention.md#11-write-points-and-normal-forms) | Griffiths, 1970 |
| [Write into a degenerate mode](#write-into-a-degenerate-mode) | ż = εz − |z|<sup>2</sup>z + g z̄<sup>3</sup>, z = x + iy | [Glossary, Writing](tutorial/memory_glossary.md#writing) | [Module 9, §5](tutorial/23_memory_codiscovery.md#5-where-a-derivation-stops) | Cicogna, 1981; Golubitsky, Swift and Knobloch, 1984 |
| [Write by a uniform field](#write-by-a-uniform-field) | g U(q) − h·m(q) | [Glossary, Description of a material](tutorial/memory_glossary.md#description-of-a-material) | [Module 4, §2](tutorial/18_memory_writing_and_retention.md#2-worked-example-anisotropic-colloids-at-a-fluid-interface), [Module 4, §1.4](tutorial/18_memory_writing_and_retention.md#14-relation-between-retention-and-writing-times) | Stoner and Wohlfarth, 1948; Néel, 1949; Brown, 1963 |
| [Return-point memory](#return-point-memory) | f<sub>i</sub> = Σ<sub>j</sub> K<sub>ij</sub>σ<sub>j</sub> + h<sub>i</sub> + H, K<sub>ij</sub> ≥ 0 | [Module 12, §1](tutorial/27_memory_return_point.md#1-the-question) | [Module 12, §3](tutorial/27_memory_return_point.md#3-the-prediction-from-structure), [Module 12, §4](tutorial/27_memory_return_point.md#4-running-the-command) | Preisach, 1935; Harary, 1953; Barker et al., 1983; Middleton, 1992; Sethna et al., 1993; Angeli and Sontag, 2003 |
| [Return not exact](#return-not-exact) | a subloop that does not return; it needs η<sub>i</sub>J<sub>ij</sub>η<sub>j</sub> &lt; 0 on some coupling | [Module 12, §5](tutorial/27_memory_return_point.md#5-frustration-of-the-couplings-is-not-the-criterion) | [Module 12, §6](tutorial/27_memory_return_point.md#6-sufficient-not-necessary) | Deutsch, Dhar and Narayan, 2004; van Hecke, 2021 |
| [Perfect adaptation](#perfect-adaptation) | dφ/dt = g(q) (y − y<sub>0</sub>), g of one sign | [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure) | [Regulation 1, §4](tutorial/28_regulation_set_point.md#4-running-the-command), [Regulation 1, §7](tutorial/28_regulation_set_point.md#7-certificates) | Francis and Wonham, 1976; Barkai and Leibler, 1997; Yi et al., 2000; Sontag, 2003; Tu, Shimizu and Berg, 2008; Shinar and Feinberg, 2010; Briat, Gupta and Khammash, 2016; Cappelletti, Gupta and Khammash, 2020 |
| [Fine-tuned adaptation](#fine-tuned-adaptation) | G = 0 only where k<sub>1</sub>k<sub>4</sub> = k<sub>2</sub>k<sub>3</sub> | [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure) | [Regulation 1, §9](tutorial/28_regulation_set_point.md#9-exercises) | Ma et al., 2009; Shoval et al., 2010 |
| [Partial adaptation](#partial-adaptation) | dφ/dt = k (y − y<sub>0</sub>) − δφ: a fraction 1/(1 + kg/δ) remains | [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure) | [Regulation 1, §6](tutorial/28_regulation_set_point.md#6-leaks) | Lifshitz and Slyozov, 1961; Ma et al., 2009; Zwicker, Hyman and Jülicher, 2015; Zwicker et al., 2017; Qian and Del Vecchio, 2018 |
| [No adaptation](#no-adaptation) | no integrator: G = dy/du ≠ 0 and no return after the peak | [Regulation 1, §5](tutorial/28_regulation_set_point.md#5-controls) | [Regulation 1, §5](tutorial/28_regulation_set_point.md#5-controls) | Briat, Gupta and Khammash, 2016 |
| [Linear memory](#linear-memory) | C(k) = (1 − a²) a<sup>2k</sup>; Σ<sub>k</sub> C(k) = n<sub>lin</sub> | [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure) | [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure), [Computation 1, §6](tutorial/29_computation_capacity.md#6-measurement-noise) | Jaeger, 2002; Dambre et al., 2012; Gonon, Grigoryeva and Ortega, 2020; Ballarin, Grigoryeva and Ortega, 2024 |
| [Odd degrees only](#odd-degrees-only) | F(−x, −u) = −F(x, u): C = 0 at every even degree | [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure) | [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls) | Dambre et al., 2012; Herteux and Räth, 2020; Kubota, Takahashi and Nakajima, 2021 |
| [Nonlinear capacity](#nonlinear-capacity) | C > 0 at even degrees; Σ<sub>degrees, delays</sub> C = number of independent measured signals | [Computation 1, §2](tutorial/29_computation_capacity.md#2-the-measure) | [Computation 1, §4](tutorial/29_computation_capacity.md#4-running-the-command), [Computation 1, §7](tutorial/29_computation_capacity.md#7-the-published-bodies) | Hodgkin and Huxley, 1952; Boyd and Chua, 1985; Huang and Ferrell, 1996; Hauser et al., 2011; Dambre et al., 2012; Grigoryeva et al., 2015; Torrejon et al., 2017; Furuta et al., 2018; Hülser et al., 2023; Köster, Yanchuk and Lüdge, 2024 |
| [Non-decaying linear response](#non-decaying-linear-response) | κ = 0: x<sub>t</sub> = Σ<sub>k</sub> u<sub>t−k</sub> | [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls) | [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls) | Boyd and Chua, 1985; Jaeger, 2001 |
| [Inherited through a threshold](#inherited-through-a-threshold) | P = Φ(φ<sub>c</sub>/σ<sub>c</sub>), σ<sub>c</sub><sup>2</sup> = 2D<sub>s</sub>(π/ar)<sup>1/2</sup>Φ(aμ<sub>0</sub>(2/ar)<sup>1/2</sup>) | [Heredity 1, §2](tutorial/31_heredity_threshold.md#2-the-law) | [Heredity 1, §4](tutorial/31_heredity_threshold.md#4-running-the-command), [Heredity 1, §6](tutorial/31_heredity_threshold.md#6-lineages), [Heredity 1, §7](tutorial/31_heredity_threshold.md#7-the-published-bodies) | Kretschmer and Binder, 1979; Kondepudi and Nelson, 1983; Tilley and Zeks, 1984; van den Broeck and Mandel, 1987; Lythe, 1996; Painter, Maini and Othmer, 1999; Voituriez, Joanny and Prost, 2005; Saito, Sugimori and Hyuga, 2007; Baczynski, Lipowsky and Kierfeld, 2007; Hallatschek, Frey and Kroy, 2007; Duclos et al., 2018 |
| [Kept above the threshold](#kept-above-the-threshold) | L<sub>div</sub>/2 &gt; L<sub>c</sub>: no dip | [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure) | [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls) | Saito, Sugimori and Hyuga, 2007 |
| [Lost in the dip](#lost-in-the-dip) | ln G = ∫λ dt over a generation &lt; 0 | [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure) | [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls) | Baczynski, Lipowsky and Kierfeld, 2007 |
| [Threshold moved by division](#threshold-moved-by-division) | the halves differ in a conserved amount that sets L<sub>c</sub> | [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure) | [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls) | Brauns, Halatek and Frey, 2020 |
| [Synchronizes above a critical coupling](#synchronizes-above-a-critical-coupling) | 2/K<sub>c</sub> = (b<sub>1</sub> − i a<sub>1</sub>) [π g(Ω) − i PV∫g(ω)/(ω − Ω) dω] | [Decision 1, §2](tutorial/32_decision_population.md#2-synchronization) | [Decision 1, §5](tutorial/32_decision_population.md#5-running-the-command), [Decision 1, §7](tutorial/32_decision_population.md#7-the-published-populations) | Winfree, 1967; Kuramoto, 1975; Sakaguchi and Kuramoto, 1986; Strogatz and Mirollo, 1991 |
| [No onset of synchrony](#no-onset-of-synchrony) | b<sub>1</sub> = 0: the dispersion relation has no root inside the band | [Decision 1, §6](tutorial/32_decision_population.md#6-controls) | [Decision 1, §6](tutorial/32_decision_population.md#6-controls) | Kuramoto, 1975; Sakaguchi and Kuramoto, 1986 |
| [Follows the bias (swept write)](#follows-the-bias-swept-write) | P = Φ(π<sup>1/4</sup> h<sub>s</sub> h / (D<sub>s</sub><sup>1/2</sup>(ar)<sup>1/4</sup>)), D<sub>s</sub> ∝ 1/N | [Decision 1, §3](tutorial/32_decision_population.md#3-the-swept-collective-write) | [Decision 1, §3](tutorial/32_decision_population.md#3-the-swept-collective-write), [Decision 1, §7](tutorial/32_decision_population.md#7-the-published-populations) | Glauber, 1963; Kondepudi and Nelson, 1983; Wong and Wang, 2006; Saito, Sugimori and Hyuga, 2007; Martí et al., 2008; Pais et al., 2013; Wang et al., 2013 |
| [Set by the sample](#set-by-the-sample) | P = Φ(h / (σ<sub>th</sub><sup>2</sup> + s<sub>q</sub><sup>2</sup>)<sup>1/2</sup>), s<sub>q</sub> ∝ N<sup>−1/2</sup> | [Decision 1, §6](tutorial/32_decision_population.md#6-controls) | [Decision 1, §6](tutorial/32_decision_population.md#6-controls) | Tessone et al., 2006 |
| [Passage from a one-component seed](#passage-from-a-one-component-seed) | Λ(τ<sub>90</sub>) − Λ(τ<sub>10</sub>) = ln 13.09 | [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed) | [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed) | Haake, Haus and Glauber, 1981; Wong and Wang, 2006; Wang et al., 2013 |
| [Passage from a two-component seed](#passage-from-a-two-component-seed) | Λ(τ<sub>90</sub>) − Λ(τ<sub>10</sub>) = ln 4.675 | [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed) | [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed) | Stoner and Wohlfarth, 1948; Brown, 1963; Haake, Haus and Glauber, 1981 |
| [Linear-stage write (vacuum seed)](#linear-stage-write-vacuum-seed) | ẋ = (ε<sub>2</sub>(t) − κ/2) x + h + √(2D) ξ, 2D = κ(2n̄ + 1)/4 | [Quantum write, §2](tutorial/30_quantum_write.md#2-the-mechanism) | [Quantum write, §3](tutorial/30_quantum_write.md#3-the-worked-example), [Quantum write, §4](tutorial/30_quantum_write.md#4-the-results), [Quantum write, §6](tutorial/30_quantum_write.md#6-measured-oscillators) | Kondepudi and Nelson, 1985; Grimm et al., 2020; Roques-Carmes et al., 2023; Gu et al., 2025; Yamaji et al., 2025 |
| [Equilibrium write (balance of the wells)](#equilibrium-write-balance-of-the-wells) | dp/dt = Γ(ε<sub>2</sub>) [P<sub>eq</sub>(ε<sub>2</sub>) − p] | [Quantum write, §5](tutorial/30_quantum_write.md#5-the-control-calculation) | [Quantum write, §5](tutorial/30_quantum_write.md#5-the-control-calculation) | Marthaler and Dykman, 2006; Frattini et al., 2024 |
| [Limit cycle](#limit-cycle) | driven: φ̇ = ν − K sin φ | [Glossary, Retention](tutorial/memory_glossary.md#retention) | [Module 6](tutorial/20_memory_phase.md#1-concepts), [Module 11](tutorial/26_memory_phase_locking.md#1-the-target) | Poincaré, 1881; van der Pol, 1926; Andronov, 1929; Adler, 1946; Winfree, 1967; Lax, 1967; Guckenheimer, 1975 |
| [Neutral cycles](#neutral-cycles) | dI/dt = 0 | [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields) | [Module 11, §6](tutorial/26_memory_phase_locking.md#6-where-the-derivation-stops) | Lotka, 1920; Volterra, 1926 |
| [Exponential loss](#exponential-loss) | SNR ∝ e<sup>−2Mκ<sub>0</sub>t</sup> | [Glossary, Structure and transfer](tutorial/memory_glossary.md#structure-and-transfer) | [Module 8, §3](tutorial/22_memory_time.md#3-fields-conservation-dimension-and-the-shape-of-the-write) | Hohenberg and Halperin, 1977; Allen and Cahn, 1979 |
| [Power-law loss](#power-law-loss) | SNR ∝ t<sup>−d/2−n</sup> | [Glossary, Structure and transfer](tutorial/memory_glossary.md#structure-and-transfer) | [Module 8, §3](tutorial/22_memory_time.md#3-fields-conservation-dimension-and-the-shape-of-the-write) | Fick, 1855; Cahn, 1961; Hohenberg and Halperin, 1977 |
| [Chaotic loss of the initial state](#chaotic-loss-of-the-initial-state) | T(δ) = λ<sub>1</sub><sup>−1</sup> ln(Δ/δ) | [Module 16, §1](tutorial/36_memory_chaos_and_blow_up.md#1-two-outcomes-without-a-stable-state) | [Module 16, §2](tutorial/36_memory_chaos_and_blow_up.md#2-chaotic-loss-of-the-initial-state) | Lorenz, 1963; Lorenz, 1969; Haken, 1975; Benettin et al., 1980 |
| [Blow-up in finite time](#blow-up-in-finite-time) | x<sub>j</sub> ≈ c<sub>j</sub>(t* − t)<sup>−p<sub>j</sub></sup> | [Module 16, §1](tutorial/36_memory_chaos_and_blow_up.md#1-two-outcomes-without-a-stable-state) | [Module 16, §3](tutorial/36_memory_chaos_and_blow_up.md#3-blow-up-in-finite-time) | Kowalevski, 1889; von Foerster et al., 1960; Goriely and Hyde, 2000 |
| [Stochastic calculus convention](#stochastic-calculus-convention) | Itô μ − σ<sup>2</sup>/2, Stratonovich μ | [Chapter 10](tutorial/10_stochastic_construction.md) | [Chapter 10](tutorial/10_stochastic_construction.md#the-convention-changes-a-measurable-consequence) | Itô, 1944; Wong and Zakai, 1965; Stratonovich, 1966; van Kampen, 1981 |

## Mechanisms of the map

### Bloch rotation

Canonical form: <b>ṁ</b> = <b>Ω</b> × <b>m</b>. A three-vector of expectations rotates about a fixed axis, and the measured signal follows the Rabi law.

- **Defined:** [Chapter 24, §1](tutorial/24_spin_language.md#1-the-words-of-the-language), Eqs. (1) and (2): su(2) and the Rabi law.
- **Derived:** [Chapter 24, §3](tutorial/24_spin_language.md#3-detaching-the-rotation-from-the-spins-of-chapter-11), the rotation detached from two spins and derived on six carriers; [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable), the rotation reached through the closure of the observable. Code: `quantum.language.derive_bloch_rotation`, `rabi_law`, `closure_basis`.
- **Original publications:**
  - I. I. Rabi, Phys. Rev. 51, 652 (1937), [doi:10.1103/PhysRev.51.652](https://doi.org/10.1103/PhysRev.51.652): the probability of a transition of a moment in a rotating field (the Rabi law).
  - F. Bloch, Phys. Rev. 70, 460 (1946), [doi:10.1103/PhysRev.70.460](https://doi.org/10.1103/PhysRev.70.460): the precession of a nuclear magnetization in a field.
  - R. P. Feynman, F. L. Vernon and R. W. Hellwarth, J. Appl. Phys. 28, 49 (1957), [doi:10.1063/1.1722572](https://doi.org/10.1063/1.1722572): every two-level system as a vector that rotates in three dimensions.

### Conserved observable

Canonical form: [H, R] = 0. The observable commutes with the generator: its measured value does not change.

- **Defined:** [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable), a closure of the observable that contains one operator.
- **Derived:** [Chapter 11](tutorial/11_quantum_closure.md#how-the-program-finds-the-additional-observable), the closure of an observable under the Hamiltonian. Code: `quantum.language.closure_basis`, `observable_frequencies`.
- **Original publications:**
  - M. Born and P. Jordan, Z. Phys. 34, 858 (1925), [doi:10.1007/BF01328531](https://doi.org/10.1007/BF01328531): the equation of motion of an observable in matrix mechanics.
  - M. Born, W. Heisenberg and P. Jordan, Z. Phys. 35, 557 (1926), [doi:10.1007/BF01379806](https://doi.org/10.1007/BF01379806): quantities that commute with the Hamiltonian are constants of the motion.

### Several frequencies

Canonical form: closure of R larger than three operators. The commutators of the generator with the observable do not close on three operators: the observable moves with several frequencies, and the measured signal is not that of one rotation.

- **Defined:** [Chapter 24, §6](tutorial/24_spin_language.md#6-a-larger-algebra-the-closure-of-the-observable), a closure of more than three operators moves with several frequencies.
- **Derived:** [Chapter 24, §7](tutorial/24_spin_language.md#7-obstructions), the obstructions, and the term whose removal restores one rotation. Code: `quantum.language.observable_frequencies`, `_single_term_cause`.
- **Original publications:**
  - H. Mori, Prog. Theor. Phys. 34, 399 (1965), [doi:10.1143/PTP.34.399](https://doi.org/10.1143/PTP.34.399): the time dependence of an observable from its successive commutators with the generator.
  - M. Kitagawa and M. Ueda, Phys. Rev. A 47, 5138 (1993), [doi:10.1103/PhysRevA.47.5138](https://doi.org/10.1103/PhysRevA.47.5138): one-axis twisting, the term J<sub>z</sub><sup>2</sup> named for the junction with interaction.
- **Reviews and textbooks:** V. S. Viswanath and G. Müller, The Recursion Method (Springer, Berlin, 1994), [doi:10.1007/978-3-540-48651-0](https://doi.org/10.1007/978-3-540-48651-0).

### Single stable state

Canonical form: ẋ = −κx, κ &gt; 0. Every preparation relaxes to one state, and nothing of the preparation is kept.

- **Defined:** [Glossary, Writing](tutorial/memory_glossary.md#writing), stable state and local relaxation rate κ.
- **Derived:** [Module 4, §1.1](tutorial/18_memory_writing_and_retention.md#11-write-points-and-normal-forms), the state below the write point; [Module 8, §2](tutorial/22_memory_time.md#2-one-expression-for-the-three-regimes-of-kappa), the loss of a write at κ &gt; 0. Code: `memory.analysis.locate_writes`.
- **Original publications:**
  - A. M. Lyapunov, The general problem of the stability of motion (Kharkov, 1892); English translation in Int. J. Control 55, 531 (1992), [doi:10.1080/00207179208934253](https://doi.org/10.1080/00207179208934253): the stability of an equilibrium decided by the linearized motion.
- **Reviews and textbooks:** S. H. Strogatz, Nonlinear Dynamics and Chaos (Addison-Wesley, Reading, 1994).

### Symmetric write (supercritical pitchfork)

Canonical form: ẋ = εx − x<sup>3</sup> + h. Two stable states appear together at a supercritical pitchfork; a weak bias during the crossing selects the state that is written.

- **Defined:** [Glossary, Writing](tutorial/memory_glossary.md#writing), supercritical pitchfork, swept write.
- **Derived:** [Module 4, §1.1–1.2](tutorial/18_memory_writing_and_retention.md#12-swept-writes), the normal form and the law of the swept write, with its derivation; [Module 9](tutorial/23_memory_codiscovery.md#4-five-classes-of-derivation), the same canonical form and law constant in models from different fields. Code: `memory.analysis.normal_form`, `construct.swept_write_check`, `codiscovery.derive_symmetric_write`.
- **Original publications:**
  - H. Poincaré, Acta Math. 7, 259 (1885), [doi:10.1007/BF02402204](https://doi.org/10.1007/BF02402204): the bifurcation of a family of equilibria as a parameter changes.
  - L. D. Landau, Zh. Eksp. Teor. Fiz. 7, 19 (1937); English translation in Collected Papers of L. D. Landau (Pergamon, Oxford, 1965), p. 193, [doi:10.1016/B978-0-08-010586-4.50034-1](https://doi.org/10.1016/B978-0-08-010586-4.50034-1): the order parameter and the symmetric expansion of the free energy at a continuous transition.
  - D. K. Kondepudi and G. W. Nelson, Phys. Rev. Lett. 50, 1023 (1983), [doi:10.1103/PhysRevLett.50.1023](https://doi.org/10.1103/PhysRevLett.50.1023): symmetry breaking at a pitchfork far from equilibrium and its sensitivity to a small bias.
  - D. K. Kondepudi and G. W. Nelson, Nature 314, 438 (1985), [doi:10.1038/314438a0](https://doi.org/10.1038/314438a0): the probability that a weak bias selects the state when the bifurcation is crossed at a finite rate.
  - D. K. Kondepudi, F. Moss and P. V. E. McClintock, Physica D 21, 296 (1986), [doi:10.1016/0167-2789(86)90006-0](https://doi.org/10.1016/0167-2789(86)90006-0): this selection measured in a noisy electronic circuit.
- **Reviews and textbooks:** M. Golubitsky, I. Stewart and D. G. Schaeffer, Singularities and Groups in Bifurcation Theory, Vol. II (Springer, New York, 1988), [doi:10.1007/978-1-4612-4574-2](https://doi.org/10.1007/978-1-4612-4574-2); S. H. Strogatz, Nonlinear Dynamics and Chaos (Addison-Wesley, Reading, 1994).

### One-sided write (fold)

Canonical form: ẋ = μ + x<sup>2</sup>. A stored state disappears at a fold; a field past the threshold switches the state after a delay set by the Airy law.

- **Defined:** [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields), threshold write, write field, delay of a switch.
- **Derived:** [Module 10, §1](tutorial/25_memory_threshold_write.md#1-the-target), the target and the derivation in eight fields; [Module 10, §3](tutorial/25_memory_threshold_write.md#3-the-delay-law), the delay law. Code: `memory.codiscovery.derive_threshold_write`, `fold_delay_law`, `delay_constant`.
- **Original publications:**
  - H. Poincaré, Acta Math. 7, 259 (1885), [doi:10.1007/BF02402204](https://doi.org/10.1007/BF02402204): the bifurcation of a family of equilibria as a parameter changes.
  - E. C. Stoner and E. P. Wohlfarth, Phil. Trans. R. Soc. A 240, 599 (1948), [doi:10.1098/rsta.1948.0007](https://doi.org/10.1098/rsta.1948.0007): switching of a single-domain particle when the field removes the occupied minimum (the coercive field).
  - R. Haberman, SIAM J. Appl. Math. 37, 69 (1979), [doi:10.1137/0137006](https://doi.org/10.1137/0137006): the delay of a slowly swept fold, given by the Airy function.
  - P. Jung, G. Gray, R. Roy and P. Mandel, Phys. Rev. Lett. 65, 1873 (1990), [doi:10.1103/PhysRevLett.65.1873](https://doi.org/10.1103/PhysRevLett.65.1873): the scaling of hysteresis with the rate of the sweep.
- **Reviews and textbooks:** S. H. Strogatz, Nonlinear Dynamics and Chaos (Addison-Wesley, Reading, 1994); Y. A. Kuznetsov, Elements of Applied Bifurcation Theory, 3rd edn (Springer, New York, 2004), [doi:10.1007/978-1-4757-3978-7](https://doi.org/10.1007/978-1-4757-3978-7).

### Write to a distant state (subcritical pitchfork)

Canonical form: ẋ = εx + ax<sup>3</sup> − x<sup>5</sup>, a &gt; 0. The state loses stability at a subcritical pitchfork and jumps to a distant state.

- **Defined:** [Glossary, Writing](tutorial/memory_glossary.md#writing), subcritical pitchfork.
- **Derived:** [Module 4, §1.1](tutorial/18_memory_writing_and_retention.md#11-write-points-and-normal-forms), the normal forms and the kind of each write. Code: `memory.analysis.normal_form`.
- **Original publications:**
  - R. B. Griffiths, Phys. Rev. Lett. 24, 715 (1970), [doi:10.1103/PhysRevLett.24.715](https://doi.org/10.1103/PhysRevLett.24.715): the tricritical point, at which the quartic coefficient changes sign and a continuous transition becomes discontinuous.
- **Reviews and textbooks:** S. H. Strogatz, Nonlinear Dynamics and Chaos (Addison-Wesley, Reading, 1994).

### Write into a degenerate mode

Canonical form: ż = εz − |z|<sup>2</sup>z + g z̄<sup>3</sup>, z = x + iy. A symmetry makes the critical mode degenerate: two directions lose stability together, and the write chooses one of the states that the symmetry arranges in the critical plane, four for the symmetry of a square, not one of two.

- **Defined:** [Glossary, Writing](tutorial/memory_glossary.md#writing), degenerate critical mode.
- **Derived:** [Module 9, §5](tutorial/23_memory_codiscovery.md#5-where-a-derivation-stops), the derivation stops at R when several directions become critical together; an odd ring of convection cells and the normal form with the symmetry of a square. Code: `memory.analysis.critical_directions`, `construct.obstruction`, `predict.structural_candidates`.
- **Original publications:**
  - G. Cicogna, Lett. Nuovo Cimento 31, 600 (1981), [doi:10.1007/BF02777979](https://doi.org/10.1007/BF02777979): the branches of a symmetric bifurcation along the directions that a subgroup of the symmetry fixes (the equivariant branching lemma).
  - M. Golubitsky, J. W. Swift and E. Knobloch, Physica D 10, 249 (1984), [doi:10.1016/0167-2789(84)90179-9](https://doi.org/10.1016/0167-2789(84)90179-9): the modes of a convecting layer made degenerate by the symmetry of a square or hexagonal lattice, and the selection of a pattern among them.
- **Reviews and textbooks:** F. H. Busse, Rep. Prog. Phys. 41, 1929 (1978), [doi:10.1088/0034-4885/41/12/003](https://doi.org/10.1088/0034-4885/41/12/003); M. Golubitsky, I. Stewart and D. G. Schaeffer, Singularities and Groups in Bifurcation Theory, Vol. II (Springer, New York, 1988), [doi:10.1007/978-1-4612-4574-2](https://doi.org/10.1007/978-1-4612-4574-2); M. Golubitsky and I. Stewart, The Symmetry Perspective (Birkhäuser, Basel, 2002), [doi:10.1007/978-3-0348-8167-8](https://doi.org/10.1007/978-3-0348-8167-8).

### Write by a uniform field

Canonical form: g U(q) − h·m(q). The control only rescales the energy; a uniform field writes a state, and the barriers between states keep it.

- **Defined:** [Glossary, Description of a material](tutorial/memory_glossary.md#description-of-a-material), role of the control: scale, bias or shape.
- **Derived:** [Module 4, §2](tutorial/18_memory_writing_and_retention.md#2-worked-example-anisotropic-colloids-at-a-fluid-interface), anisotropic colloids at a fluid interface, written by a field; [Module 4, §1.4](tutorial/18_memory_writing_and_retention.md#14-relation-between-retention-and-writing-times), the relation between retention and writing times. Code: `memory.analysis.hold_time`, `write_test`.
- **Original publications:**
  - E. C. Stoner and E. P. Wohlfarth, Phil. Trans. R. Soc. A 240, 599 (1948), [doi:10.1098/rsta.1948.0007](https://doi.org/10.1098/rsta.1948.0007): hysteresis of single-domain particles written by a uniform field.
  - L. Néel, Ann. Géophys. 5, 99 (1949): thermally activated loss of the magnetization of fine grains.
  - W. F. Brown, Phys. Rev. 130, 1677 (1963), [doi:10.1103/PhysRev.130.1677](https://doi.org/10.1103/PhysRev.130.1677): the thermal fluctuations of a single-domain particle.

### Return-point memory

Canonical form: f<sub>i</sub> = Σ<sub>j</sub> K<sub>ij</sub>σ<sub>j</sub> + h<sub>i</sub> + H, K<sub>ij</sub> ≥ 0. Elements switch at thresholds of a slow drive. With cooperative couplings and a drive that pushes every element the same way, the state at a turning point is recovered exactly after any excursion inside it.

- **Defined:** [Module 12, §1](tutorial/27_memory_return_point.md#1-the-question), return-point memory.
- **Derived:** [Module 12, §3](tutorial/27_memory_return_point.md#3-the-prediction-from-structure), the drive counted as an element: the relabeling and no passing; [Module 12, §4](tutorial/27_memory_return_point.md#4-running-the-command), six realizations from three fields. Code: `memory.hysterons.predict`, `relabel`, `check`.
- **Original publications:**
  - F. Preisach, Z. Phys. 94, 277 (1935), [doi:10.1007/BF01349418](https://doi.org/10.1007/BF01349418): hysteresis as a population of elementary loops (hysterons).
  - F. Harary, Michigan Math. J. 2, 143 (1953), [doi:10.1307/mmj/1028989917](https://doi.org/10.1307/mmj/1028989917): the balance of a signed graph, here with the drive as one of its vertices.
  - J. A. Barker, D. E. Schreiber, B. G. Huth and D. H. Everett, Proc. R. Soc. Lond. A 386, 251 (1983), [doi:10.1098/rspa.1983.0035](https://doi.org/10.1098/rspa.1983.0035): return-point memory and minor loops in magnets.
  - A. A. Middleton, Phys. Rev. Lett. 68, 670 (1992), [doi:10.1103/PhysRevLett.68.670](https://doi.org/10.1103/PhysRevLett.68.670): the order of states under a monotonic drive (no passing).
  - J. P. Sethna, K. Dahmen, S. Kartha, J. A. Krumhansl, B. W. Roberts and J. D. Shore, Phys. Rev. Lett. 70, 3347 (1993), [doi:10.1103/PhysRevLett.70.3347](https://doi.org/10.1103/PhysRevLett.70.3347): return-point memory in a disordered model of first-order transitions.
  - D. Angeli and E. D. Sontag, IEEE Trans. Automat. Control 48, 1684 (2003), [doi:10.1109/TAC.2003.817920](https://doi.org/10.1109/TAC.2003.817920): the same sign condition for a monotone system with an input.
- **Reviews and textbooks:** N. C. Keim, J. D. Paulsen, Z. Zeravcic, S. Sastry and S. R. Nagel, Rev. Mod. Phys. 91, 035002 (2019), [doi:10.1103/RevModPhys.91.035002](https://doi.org/10.1103/RevModPhys.91.035002).

### Return not exact

Canonical form: a subloop that does not return; it needs η<sub>i</sub>J<sub>ij</sub>η<sub>j</sub> &lt; 0 on some coupling. After an excursion the state at a turning point differs in a measured subloop. This needs a frustrated loop through the drive, which allows a failure without forcing one.

- **Defined:** [Module 12, §5](tutorial/27_memory_return_point.md#5-frustration-of-the-couplings-is-not-the-criterion), the frustration of the couplings is not the criterion.
- **Derived:** [Module 12, §6](tutorial/27_memory_return_point.md#6-sufficient-not-necessary), a frustrated loop through the drive allows a failure and does not force one. Code: `memory.hysterons.predict`, `check`.
- **Original publications:**
  - J. M. Deutsch, A. Dhar and O. Narayan, Phys. Rev. Lett. 92, 227203 (2004), [doi:10.1103/PhysRevLett.92.227203](https://doi.org/10.1103/PhysRevLett.92.227203): random antiferromagnetic chains return exactly, although no passing fails.
  - M. van Hecke, Phys. Rev. E 104, 054608 (2021), [doi:10.1103/PhysRevE.104.054608](https://doi.org/10.1103/PhysRevE.104.054608): most transition graphs of three interacting hysterons violate return-point memory.

### Perfect adaptation

Canonical form: dφ/dt = g(q) (y − y<sub>0</sub>), g of one sign. An integrator of the error and a stable steady state: after a step of the input the output returns exactly to its set point, whatever the values of the rates.

- **Defined:** [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure), an integrator of the error and a stable steady state.
- **Derived:** [Regulation 1, §4](tutorial/28_regulation_set_point.md#4-running-the-command), published models from six fields, each with a control; [Regulation 1, §7](tutorial/28_regulation_set_point.md#7-certificates), certificates checked without repeating the search. Code: `regulation.integrator.find_integrator`, `card.card`, `certificate.check`.
- **Original publications:**
  - B. A. Francis and W. M. Wonham, Automatica 12, 457 (1976), [doi:10.1016/0005-1098(76)90006-6](https://doi.org/10.1016/0005-1098(76)90006-6): the internal model principle: a robust regulator contains a model of the signals it rejects.
  - N. Barkai and S. Leibler, Nature 387, 913 (1997), [doi:10.1038/43199](https://doi.org/10.1038/43199): adaptation in bacterial chemotaxis follows from the structure of the network, not from tuned rates.
  - T.-M. Yi, Y. Huang, M. I. Simon and J. Doyle, Proc. Natl. Acad. Sci. USA 97, 4649 (2000), [doi:10.1073/pnas.97.9.4649](https://doi.org/10.1073/pnas.97.9.4649): the chemotaxis network contains integral feedback.
  - E. D. Sontag, Syst. Control Lett. 50, 119 (2003), [doi:10.1016/S0167-6911(03)00136-1](https://doi.org/10.1016/S0167-6911(03)00136-1): adaptation to a class of inputs implies an internal model of that class.
  - Y. Tu, T. S. Shimizu and H. C. Berg, Proc. Natl. Acad. Sci. USA 105, 14855 (2008), [doi:10.1073/pnas.0807569105](https://doi.org/10.1073/pnas.0807569105): the methylation rate of chemoreceptors as a function of their activity alone.
  - G. Shinar and M. Feinberg, Science 327, 1389 (2010), [doi:10.1126/science.1183372](https://doi.org/10.1126/science.1183372): the structural source of absolute concentration robustness, EnvZ–OmpR.
  - C. Briat, A. Gupta and M. Khammash, Cell Syst. 2, 15 (2016), [doi:10.1016/j.cels.2016.01.004](https://doi.org/10.1016/j.cels.2016.01.004): the antithetic pair of controller species integrates the error, also with noise.
  - D. Cappelletti, A. Gupta and M. Khammash, J. R. Soc. Interface 17, 20200437 (2020), [doi:10.1098/rsif.2020.0437](https://doi.org/10.1098/rsif.2020.0437): an integrator, logarithmic or with a gain that depends on the state, behind absolute concentration robustness.
- **Reviews and textbooks:** K. J. Åström and R. M. Murray, Feedback Systems, 2nd edn (Princeton University Press, 2021); M. H. Khammash, Cell Syst. 12, 509 (2021), [doi:10.1016/j.cels.2021.05.020](https://doi.org/10.1016/j.cels.2021.05.020).

### Fine-tuned adaptation

Canonical form: G = 0 only where k<sub>1</sub>k<sub>4</sub> = k<sub>2</sub>k<sub>3</sub>. The output returns exactly only at tuned parameters: the integrator exists only on the surface where two paths of the input cancel.

- **Defined:** [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure), a vanishing gain at the stated parameters only.
- **Derived:** [Regulation 1, §9](tutorial/28_regulation_set_point.md#9-exercises), the subtractive feedforward loop: an integrator only on the surface where two paths cancel. Code: `regulation.card.card`, `sample_parameters`.
- **Original publications:**
  - W. Ma, A. Trusina, H. El-Samad, W. A. Lim and C. Tang, Cell 138, 760 (2009), [doi:10.1016/j.cell.2009.06.013](https://doi.org/10.1016/j.cell.2009.06.013): three-node topologies that adapt in regions of parameter space.
  - O. Shoval, L. Goentoro, Y. Hart, A. Mayo, E. Sontag and U. Alon, Proc. Natl. Acad. Sci. USA 107, 15995 (2010), [doi:10.1073/pnas.1002352107](https://doi.org/10.1073/pnas.1002352107): incoherent feedforward loops that adapt exactly and detect fold changes.
- **Reviews and textbooks:** J. E. Ferrell Jr., Cell Syst. 2, 62 (2016), [doi:10.1016/j.cels.2016.02.006](https://doi.org/10.1016/j.cels.2016.02.006).

### Partial adaptation

Canonical form: dφ/dt = k (y − y<sub>0</sub>) − δφ: a fraction 1/(1 + kg/δ) remains. A leaky integrator: after a step the output returns part of the way, and the fraction that remains falls as the leak falls.

- **Defined:** [Regulation 1, §3](tutorial/28_regulation_set_point.md#3-the-prediction-from-structure), a leaky integrator leaves the fraction 1/(1 + G) of the step.
- **Derived:** [Regulation 1, §6](tutorial/28_regulation_set_point.md#6-leaks), leaks: dilution in growing cells, Michaelis constants of a buffer node, turnover inside droplets that hold a dilute concentration. Code: `regulation.gains.clamped_gain`, `step.step_response`.
- **Original publications:**
  - I. M. Lifshitz and V. V. Slyozov, J. Phys. Chem. Solids 19, 35 (1961), [doi:10.1016/0022-3697(61)90054-3](https://doi.org/10.1016/0022-3697(61)90054-3): droplets grow or shrink with the excess of the surrounding concentration over its interfacial value.
  - W. Ma, A. Trusina, H. El-Samad, W. A. Lim and C. Tang, Cell 138, 760 (2009), [doi:10.1016/j.cell.2009.06.013](https://doi.org/10.1016/j.cell.2009.06.013): near-perfect adaptation when the enzymes on a buffer node are saturated.
  - D. Zwicker, A. A. Hyman and F. Jülicher, Phys. Rev. E 92, 012317 (2015), [doi:10.1103/PhysRevE.92.012317](https://doi.org/10.1103/PhysRevE.92.012317): turnover inside droplets sets their stationary size and suppresses ripening.
  - D. Zwicker, R. Seyboldt, C. A. Weber, A. A. Hyman and F. Jülicher, Nat. Phys. 13, 408 (2017), [doi:10.1038/nphys3984](https://doi.org/10.1038/nphys3984): active droplets divide above a critical size.
  - Y. Qian and D. Del Vecchio, J. R. Soc. Interface 15, 20170902 (2018), [doi:10.1098/rsif.2017.0902](https://doi.org/10.1098/rsif.2017.0902): dilution makes integral control in growing cells leaky; fast controller reactions make the error small.
- **Reviews and textbooks:** K. J. Åström and R. M. Murray, Feedback Systems, 2nd edn (Princeton University Press, 2021).

### No adaptation

Canonical form: no integrator: G = dy/du ≠ 0 and no return after the peak. The output moves to its new value and stays there; feedback that is only proportional reduces the change without returning it.

- **Defined:** [Regulation 1, §5](tutorial/28_regulation_set_point.md#5-controls), controls that remove the integrator.
- **Derived:** [Regulation 1, §5](tutorial/28_regulation_set_point.md#5-controls), proportional feedback reduces the change and does not return it. Code: `regulation.card.card`, `gains.attenuation`.
- **Original publications:**
  - C. Briat, A. Gupta and M. Khammash, Cell Syst. 2, 15 (2016), [doi:10.1016/j.cels.2016.01.004](https://doi.org/10.1016/j.cels.2016.01.004): a static controller of Hill type does not adapt to a change of the process.
- **Reviews and textbooks:** K. J. Åström and R. M. Murray, Feedback Systems, 2nd edn (Princeton University Press, 2021).

### Linear memory

Canonical form: C(k) = (1 − a²) a<sup>2k</sup>; Σ<sub>k</sub> C(k) = n<sub>lin</sub>. A linear body with linear observables represents past inputs, not their products: the capacity lies at degree 1, falls with the delay as the modes decay, and sums to the rank of the linear response.

- **Defined:** [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure), a linear body with linear observables: capacity at degree 1 only.
- **Derived:** [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure), the profile of one mode and the rank of the linear response, from the equations; [Computation 1, §6](tutorial/29_computation_capacity.md#6-measurement-noise), the rank counts directions far below any measurement. Code: `computation.predict.linear`, `ipc.capacities`.
- **Original publications:**
  - H. Jaeger, Short term memory in echo state networks, GMD Report 152 (German National Research Center for Information Technology, 2002): the short-term memory of an echo state network; at most the number of its variables.
  - J. Dambre, D. Verstraeten, B. Schrauwen and S. Massar, Sci. Rep. 2, 514 (2012), [doi:10.1038/srep00514](https://doi.org/10.1038/srep00514): the capacity of a dynamical system for functions of its input history.
  - L. Gonon, L. Grigoryeva and J.-P. Ortega, Physica D 414, 132721 (2020), [doi:10.1016/j.physd.2020.132721](https://doi.org/10.1016/j.physd.2020.132721): the memory capacity of a linear network equals the rank of its controllability matrix.
  - G. Ballarin, L. Grigoryeva and J.-P. Ortega, J. Mach. Learn. Res. 25(243), 1 (2024): the numerical rank of that matrix and the bias of the estimator.

### Odd degrees only

Canonical form: F(−x, −u) = −F(x, u): C = 0 at every even degree. A body odd about its steady state, measured by odd observables and driven by a symmetric input, represents products of an odd number of past inputs only.

- **Defined:** [Computation 1, §3](tutorial/29_computation_capacity.md#3-the-prediction-from-structure), an odd body, odd observables and a symmetric input: odd degrees only.
- **Derived:** [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls), a bias of the input brings the even degrees. Code: `computation.predict.odd`, `ipc.capacities`.
- **Original publications:**
  - J. Dambre, D. Verstraeten, B. Schrauwen and S. Massar, Sci. Rep. 2, 514 (2012), [doi:10.1038/srep00514](https://doi.org/10.1038/srep00514): the capacities of an echo state network vanish at even degrees.
  - J. Herteux and C. Räth, Chaos 30, 123142 (2020), [doi:10.1063/5.0028993](https://doi.org/10.1063/5.0028993): the symmetry of the equations of an echo state network and how a bias breaks it.
  - T. Kubota, H. Takahashi and K. Nakajima, Phys. Rev. Research 3, 043135 (2021), [doi:10.1103/PhysRevResearch.3.043135](https://doi.org/10.1103/PhysRevResearch.3.043135): the capacities as coefficients of an expansion of the measured signals.

### Nonlinear capacity

Canonical form: C > 0 at even degrees; Σ<sub>degrees, delays</sub> C = number of independent measured signals. Nonlinear terms move capacity to products of past inputs; with fading memory the capacities of all degrees together equal the number of independent measured signals.

- **Defined:** [Computation 1, §2](tutorial/29_computation_capacity.md#2-the-measure), with fading memory the capacities of all degrees sum to the number of independent measured signals.
- **Derived:** [Computation 1, §4](tutorial/29_computation_capacity.md#4-running-the-command), grid/quadrature capacities over specified degrees and delays for one or two state variables; [Computation 1, §7](tutorial/29_computation_capacity.md#7-the-published-bodies), published bodies from six fields. Code: `computation.exact.ExactCapacities`, `card.card`, `ipc.capacities`.
- **Original publications:**
  - A. L. Hodgkin and A. F. Huxley, J. Physiol. 117, 500 (1952), [doi:10.1113/jphysiol.1952.sp004764](https://doi.org/10.1113/jphysiol.1952.sp004764): the membrane of the squid giant axon.
  - S. Boyd and L. O. Chua, IEEE Trans. Circuits Syst. 32, 1150 (1985), [doi:10.1109/TCS.1985.1085649](https://doi.org/10.1109/TCS.1985.1085649): fading memory and the approximation of time-invariant filters by Volterra series.
  - C.-Y. F. Huang and J. E. Ferrell, Proc. Natl. Acad. Sci. USA 93, 10078 (1996), [doi:10.1073/pnas.93.19.10078](https://doi.org/10.1073/pnas.93.19.10078): ultrasensitivity of the MAPK cascade.
  - H. Hauser, A. J. Ijspeert, R. M. Füchslin, R. Pfeifer and W. Maass, Biol. Cybern. 105, 355 (2011), [doi:10.1007/s00422-012-0471-0](https://doi.org/10.1007/s00422-012-0471-0): networks of nonlinear springs and masses as computing bodies.
  - J. Dambre, D. Verstraeten, B. Schrauwen and S. Massar, Sci. Rep. 2, 514 (2012), [doi:10.1038/srep00514](https://doi.org/10.1038/srep00514): the total capacity and its distribution over degrees.
  - L. Grigoryeva, J. Henriques, L. Larger and J.-P. Ortega, Sci. Rep. 5, 12858 (2015), [doi:10.1038/srep12858](https://doi.org/10.1038/srep12858): closed-form capacities of linear and quadratic tasks for delay systems.
  - J. Torrejon et al., Nature 547, 428 (2017), [doi:10.1038/nature23011](https://doi.org/10.1038/nature23011): computing with a spin-torque oscillator in experiment.
  - T. Furuta, K. Fujii, K. Nakajima, S. Tsunegi, H. Kubota, Y. Suzuki and S. Miwa, Phys. Rev. Applied 10, 034063 (2018), [doi:10.1103/PhysRevApplied.10.034063](https://doi.org/10.1103/PhysRevApplied.10.034063): a macrospin tunnel junction measured at many times per input.
  - T. Hülser, F. Köster, L. Jaurigue and K. Lüdge, Nanophotonics 12, 937 (2023), [doi:10.1515/nanoph-2022-0415](https://doi.org/10.1515/nanoph-2022-0415): the error on a named task from the capacity profile.
  - F. Köster, S. Yanchuk and K. Lüdge, IEEE Trans. Neural Netw. Learn. Syst. 35, 7712 (2024), [doi:10.1109/TNNLS.2022.3220532](https://doi.org/10.1109/TNNLS.2022.3220532): the linear capacity at every delay from the linearization of a delay system.

### Non-decaying linear response

Canonical form: κ = 0: x<sub>t</sub> = Σ<sub>k</sub> u<sub>t−k</sub>. A mode without decay keeps the running sum of the input; its correlation with the input at any fixed delay vanishes as the sum grows.

- **Defined:** [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls), a mode without decay: no capacity at a fixed delay.
- **Derived:** [Computation 1, §5](tutorial/29_computation_capacity.md#5-controls), a rate set to zero turns the class. Code: `computation.predict.linear`.
- **Original publications:**
  - S. Boyd and L. O. Chua, IEEE Trans. Circuits Syst. 32, 1150 (1985), [doi:10.1109/TCS.1985.1085649](https://doi.org/10.1109/TCS.1985.1085649): fading memory.
  - H. Jaeger, The "echo state" approach to analysing and training recurrent neural networks, GMD Report 148 (German National Research Center for Information Technology, 2001): the echo state property: the state forgets its initial condition.

### Inherited through a threshold

Canonical form: P = Φ(φ<sub>c</sub>/σ<sub>c</sub>), σ<sub>c</sub><sup>2</sup> = 2D<sub>s</sub>(π/ar)<sup>1/2</sup>Φ(aμ<sub>0</sub>(2/ar)<sup>1/2</sup>). A daughter born below the threshold loses part of its order in the dip; growth carries it back through the pitchfork, where it keeps its parent's sign when the order that remains outweighs the noise of the crossing.

- **Defined:** [Heredity 1, §2](tutorial/31_heredity_threshold.md#2-the-law), a daughter below the threshold keeps its parent's sign with P = Φ(φ_c/σ_c).
- **Derived:** [Heredity 1, §4](tutorial/31_heredity_threshold.md#4-running-the-command), the law for a daughter, from the body's own equations; [Heredity 1, §6](tutorial/31_heredity_threshold.md#6-lineages), lineages of the full body in five fields against the law; [Heredity 1, §7](tutorial/31_heredity_threshold.md#7-the-published-bodies), the published bodies. Code: `heredity.predict.predict`, `lineage.condition`, `law.probability`.
- **Original publications:**
  - R. Kretschmer and K. Binder, Phys. Rev. B 20, 1065 (1979), [doi:10.1103/PhysRevB.20.1065](https://doi.org/10.1103/PhysRevB.20.1065): the critical thickness of a ferroelectric film with surface terms.
  - D. K. Kondepudi and G. W. Nelson, Phys. Rev. Lett. 50, 1023 (1983), [doi:10.1103/PhysRevLett.50.1023](https://doi.org/10.1103/PhysRevLett.50.1023): the sign selected by a swept pitchfork with a bias.
  - D. R. Tilley and B. Zeks, Solid State Commun. 49, 823 (1984), [doi:10.1016/0038-1098(84)90089-9](https://doi.org/10.1016/0038-1098(84)90089-9): the Landau theory of a ferroelectric film of finite thickness.
  - C. van den Broeck and P. Mandel, Phys. Lett. A 122, 36 (1987), [doi:10.1016/0375-9601(87)90771-7](https://doi.org/10.1016/0375-9601(87)90771-7): delayed bifurcations in the presence of noise.
  - G. D. Lythe, Phys. Rev. E 53, R4271 (1996), [doi:10.1103/PhysRevE.53.R4271](https://doi.org/10.1103/PhysRevE.53.R4271): a slow passage from an initial offset: the Gaussian statistics of the order.
  - K. J. Painter, P. K. Maini and H. G. Othmer, Proc. Natl. Acad. Sci. USA 96, 5549 (1999), [doi:10.1073/pnas.96.10.5549](https://doi.org/10.1073/pnas.96.10.5549): Turing patterns on a growing domain.
  - R. Voituriez, J.-F. Joanny and J. Prost, Europhys. Lett. 70, 404 (2005), [doi:10.1209/epl/i2004-10501-2](https://doi.org/10.1209/epl/i2004-10501-2): the spontaneous flow transition of an active polar gel above a critical thickness.
  - Y. Saito, T. Sugimori and H. Hyuga, J. Phys. Soc. Jpn. 76, 044802 (2007), [doi:10.1143/JPSJ.76.044802](https://doi.org/10.1143/JPSJ.76.044802): chiral autocatalysis with a critical number of molecules.
  - K. Baczynski, R. Lipowsky and J. Kierfeld, Phys. Rev. E 76, 061914 (2007), [doi:10.1103/PhysRevE.76.061914](https://doi.org/10.1103/PhysRevE.76.061914): the critical length of a filament under a fixed compressive load.
  - O. Hallatschek, E. Frey and K. Kroy, Phys. Rev. E 75, 031905 (2007), [doi:10.1103/PhysRevE.75.031905](https://doi.org/10.1103/PhysRevE.75.031905): the overdamped dynamics of a semiflexible filament with thermal noise.
  - G. Duclos et al., Nat. Phys. 14, 728 (2018), [doi:10.1038/s41567-018-0099-7](https://doi.org/10.1038/s41567-018-0099-7): the spontaneous shear flow of a confined cellular nematic above a critical width.

### Kept above the threshold

Canonical form: L<sub>div</sub>/2 &gt; L<sub>c</sub>: no dip. The daughter is born above the threshold, and the order passes to it, kept behind its barrier.

- **Defined:** [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure), the daughter is born above the threshold: no dip.
- **Derived:** [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls), division above twice the threshold. Code: `heredity.predict.predict`.
- **Original publications:**
  - Y. Saito, T. Sugimori and H. Hyuga, J. Phys. Soc. Jpn. 76, 044802 (2007), [doi:10.1143/JPSJ.76.044802](https://doi.org/10.1143/JPSJ.76.044802): chiral autocatalysis above its critical number of molecules.

### Lost in the dip

Canonical form: ln G = ∫λ dt over a generation &lt; 0. The dip removes more order than the regrowth restores: without noise the order dies out over the generations.

- **Defined:** [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure), ln G = ∫λ dt over a generation < 0.
- **Derived:** [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls), division closer to the threshold. Code: `heredity.lineage.ln_gain`.
- **Original publications:**
  - K. Baczynski, R. Lipowsky and J. Kierfeld, Phys. Rev. E 76, 061914 (2007), [doi:10.1103/PhysRevE.76.061914](https://doi.org/10.1103/PhysRevE.76.061914): the relaxation of a filament below its critical length.

### Threshold moved by division

Canonical form: the halves differ in a conserved amount that sets L<sub>c</sub>. The order is a redistribution of a conserved amount: division gives the daughters different amounts, which moves their thresholds, and the parent's order is not passed on.

- **Defined:** [Heredity 1, §3](tutorial/31_heredity_threshold.md#3-the-prediction-from-structure), division moves the daughters away from the symmetric state of their size.
- **Derived:** [Heredity 1, §5](tutorial/31_heredity_threshold.md#5-controls), a polarity of a conserved protein. Code: `heredity.predict.predict`.
- **Original publications:**
  - F. Brauns, J. Halatek and E. Frey, Phys. Rev. X 10, 041036 (2020), [doi:10.1103/PhysRevX.10.041036](https://doi.org/10.1103/PhysRevX.10.041036): polarity by mass-conserving reaction and diffusion: the window of densities.

### Synchronizes above a critical coupling

Canonical form: 2/K<sub>c</sub> = (b<sub>1</sub> − i a<sub>1</sub>) [π g(Ω) − i PV∫g(ω)/(ω − Ω) dω]. Limit-cycle units with a spread of frequencies, coupled through an observable. Reduced to phases, they lose incoherence at a critical coupling set by the density g(ω) of their frequencies and the first harmonic of the coupling function H, and synchrony grows at the rate of the unstable root.

- **Defined:** [Decision 1, §2](tutorial/32_decision_population.md#2-synchronization), the onset of synchrony from the dispersion relation of the reduced population.
- **Derived:** [Decision 1, §5](tutorial/32_decision_population.md#5-running-the-command), the reduction of a unit to g(ω) and H, and K_c; [Decision 1, §7](tutorial/32_decision_population.md#7-the-published-populations), full units in five fields against the growth rate of the reduction. Code: `decision.oscillators.Oscillators.reduce`, `onset.critical_coupling`, `onset.growth_rate`.
- **Original publications:**
  - A. T. Winfree, J. Theor. Biol. 16, 15 (1967), [doi:10.1016/0022-5193(67)90051-3](https://doi.org/10.1016/0022-5193(67)90051-3): the phase response and the synchronization of populations of oscillators.
  - Y. Kuramoto, in International Symposium on Mathematical Problems in Theoretical Physics, Lecture Notes in Physics 39 (Springer, Berlin, 1975), p. 420, [doi:10.1007/BFb0013365](https://doi.org/10.1007/BFb0013365): the synchronization threshold of a population of coupled phase oscillators.
  - H. Sakaguchi and Y. Kuramoto, Prog. Theor. Phys. 76, 576 (1986), [doi:10.1143/PTP.76.576](https://doi.org/10.1143/PTP.76.576): the shift of the threshold and of the frequency by a cosine part of the coupling.
  - S. H. Strogatz and R. E. Mirollo, J. Stat. Phys. 63, 613 (1991), [doi:10.1007/BF01029202](https://doi.org/10.1007/BF01029202): the stability of incoherence and the dispersion relation.
- **Reviews and textbooks:** Y. Kuramoto, Chemical Oscillations, Waves, and Turbulence (Springer, Berlin, 1984), [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3); A. Pikovsky, M. Rosenblum and J. Kurths, Synchronization (Cambridge University Press, 2001), [doi:10.1017/CBO9780511755743](https://doi.org/10.1017/CBO9780511755743); S. H. Strogatz, Physica D 143, 1 (2000), [doi:10.1016/S0167-2789(00)00094-4](https://doi.org/10.1016/S0167-2789(00)00094-4).

### No onset of synchrony

Canonical form: b<sub>1</sub> = 0: the dispersion relation has no root inside the band. The first harmonic of the coupling function has no sine part: the coupling only shifts the frequencies, and no coupling makes the incoherent state unstable.

- **Defined:** [Decision 1, §6](tutorial/32_decision_population.md#6-controls), a coupling whose first harmonic has no sine part.
- **Derived:** [Decision 1, §6](tutorial/32_decision_population.md#6-controls), the overdamped Josephson junction coupled through its supercurrent. Code: `decision.onset.critical_coupling`.
- **Original publications:**
  - Y. Kuramoto, in International Symposium on Mathematical Problems in Theoretical Physics, Lecture Notes in Physics 39 (Springer, Berlin, 1975), p. 420, [doi:10.1007/BFb0013365](https://doi.org/10.1007/BFb0013365): the threshold 2/(π g(0) b1), which needs b1 > 0.
  - H. Sakaguchi and Y. Kuramoto, Prog. Theor. Phys. 76, 576 (1986), [doi:10.1143/PTP.76.576](https://doi.org/10.1143/PTP.76.576): the coupling function with a phase lag.
- **Reviews and textbooks:** Y. Kuramoto, Chemical Oscillations, Waves, and Turbulence (Springer, Berlin, 1984), [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3).

### Follows the bias (swept write)

Canonical form: P = Φ(π<sup>1/4</sup> h<sub>s</sub> h / (D<sub>s</sub><sup>1/2</sup>(ar)<sup>1/4</sup>)), D<sub>s</sub> ∝ 1/N. A population swept through its collective pitchfork selects the state favoured by a weak bias with a probability set by the bias, the sweep rate and the noise of the collective mode, which falls as 1/N.

- **Defined:** [Decision 1, §3](tutorial/32_decision_population.md#3-the-swept-collective-write), the swept collective write with a weak bias and noise of order 1/N.
- **Derived:** [Decision 1, §3](tutorial/32_decision_population.md#3-the-swept-collective-write), the law along the actual passage; the lag of the mean state; [Decision 1, §7](tutorial/32_decision_population.md#7-the-published-populations), five published populations. Code: `decision.collective.Collective.reduce`, `law`, `law_history`, `sweep`.
- **Original publications:**
  - R. J. Glauber, J. Math. Phys. 4, 294 (1963), [doi:10.1063/1.1703954](https://doi.org/10.1063/1.1703954): the kinetic Ising model.
  - D. K. Kondepudi and G. W. Nelson, Phys. Rev. Lett. 50, 1023 (1983), [doi:10.1103/PhysRevLett.50.1023](https://doi.org/10.1103/PhysRevLett.50.1023): the sign selected by a swept pitchfork with a bias.
  - K.-F. Wong and X.-J. Wang, J. Neurosci. 26, 1314 (2006), [doi:10.1523/JNEUROSCI.3733-05.2006](https://doi.org/10.1523/JNEUROSCI.3733-05.2006): the reduced decision network of two neural pools.
  - Y. Saito, T. Sugimori and H. Hyuga, J. Phys. Soc. Jpn. 76, 044802 (2007), [doi:10.1143/JPSJ.76.044802](https://doi.org/10.1143/JPSJ.76.044802): chiral autocatalysis with recycling.
  - D. Martí, G. Deco, M. Mattia, G. Gigante and P. Del Giudice, PLoS ONE 3, e2534 (2008), [doi:10.1371/journal.pone.0002534](https://doi.org/10.1371/journal.pone.0002534): finite-size noise in decision networks, of variance proportional to 1/N.
  - D. Pais, P. M. Hogan, T. Schlegel, N. R. Franks, N. E. Leonard and J. A. R. Marshall, PLoS ONE 8, e73216 (2013), [doi:10.1371/journal.pone.0073216](https://doi.org/10.1371/journal.pone.0073216): value-sensitive choice of a nest site with stop signals.
  - Z. Wang, A. Marandi, K. Wen, R. L. Byer and Y. Yamamoto, Phys. Rev. A 88, 063853 (2013), [doi:10.1103/PhysRevA.88.063853](https://doi.org/10.1103/PhysRevA.88.063853): the coherent Ising machine of degenerate parametric oscillators.

### Set by the sample

Canonical form: P = Φ(h / (σ<sub>th</sub><sup>2</sup> + s<sub>q</sub><sup>2</sup>)<sup>1/2</sup>), s<sub>q</sub> ∝ N<sup>−1/2</sup>. A finite sample of diverse units is not symmetric: its mean carries a frozen bias. When that bias exceeds the thermal spread, the outcome is set by the composition of the sample, and a slower sweep does not average it out.

- **Defined:** [Decision 1, §6](tutorial/32_decision_population.md#6-controls), the frozen bias of a random sample of diverse units.
- **Derived:** [Decision 1, §6](tutorial/32_decision_population.md#6-controls), s_q from the reference profile of the infinite population. Code: `decision.units.Units.reduce`, `law`, `sweep`.
- **Original publications:**
  - C. J. Tessone, C. R. Mirasso, R. Toral and J. D. Gunton, Phys. Rev. Lett. 97, 194101 (2006), [doi:10.1103/PhysRevLett.97.194101](https://doi.org/10.1103/PhysRevLett.97.194101): globally coupled bistable units with a diversity of their parameters.

### Passage from a one-component seed

Canonical form: Λ(τ<sub>90</sub>) − Λ(τ<sub>10</sub>) = ln 13.09. After a step one real eigenvalue leads. The unstable mode grows from a one-component Gaussian seed, and the 10–90% window of passage times is ln 13.09 in the growth exponent Λ = ∫λ dt, whatever the noise; the median moves by 1/2 per factor e in N.

- **Defined:** [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed), the window ln 13.09 of passage times from a one-component seed.
- **Derived:** [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed), the growth exponent along the mean trajectory after a step. Code: `decision.collective.Collective.step_exponent`, `step_times`, `passage.check`.
- **Original publications:**
  - F. Haake, J. W. Haus and R. Glauber, Phys. Rev. A 23, 3255 (1981), [doi:10.1103/PhysRevA.23.3255](https://doi.org/10.1103/PhysRevA.23.3255): passage-time statistics for the decay of unstable states.
  - K.-F. Wong and X.-J. Wang, J. Neurosci. 26, 1314 (2006), [doi:10.1523/JNEUROSCI.3733-05.2006](https://doi.org/10.1523/JNEUROSCI.3733-05.2006): the decision network switched on by a stimulus.
  - Z. Wang, A. Marandi, K. Wen, R. L. Byer and Y. Yamamoto, Phys. Rev. A 88, 063853 (2013), [doi:10.1103/PhysRevA.88.063853](https://doi.org/10.1103/PhysRevA.88.063853): the parametric oscillators pumped above threshold.

### Passage from a two-component seed

Canonical form: Λ(τ<sub>90</sub>) − Λ(τ<sub>10</sub>) = ln 4.675. A complex pair leads: the mode rotates while it grows from a two-component seed, and the window of passage times is ln 4.675 in the growth exponent.

- **Defined:** [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed), the window ln 4.675 of passage times from a two-component seed.
- **Derived:** [Decision 1, §4](tutorial/32_decision_population.md#4-passage-from-a-seed), a macrospin whose field is reversed. Code: `decision.passage.leading_dimension`, `q_ratio`.
- **Original publications:**
  - E. C. Stoner and E. P. Wohlfarth, Phil. Trans. R. Soc. A 240, 599 (1948), [doi:10.1098/rsta.1948.0007](https://doi.org/10.1098/rsta.1948.0007): the uniaxial single-domain particle.
  - W. F. Brown, Phys. Rev. 130, 1677 (1963), [doi:10.1103/PhysRev.130.1677](https://doi.org/10.1103/PhysRev.130.1677): thermal fluctuations of a single-domain particle.
  - F. Haake, J. W. Haus and R. Glauber, Phys. Rev. A 23, 3255 (1981), [doi:10.1103/PhysRevA.23.3255](https://doi.org/10.1103/PhysRevA.23.3255): the passage time of an n-component amplitude.

### Linear-stage write (vacuum seed)

Canonical form: ẋ = (ε<sub>2</sub>(t) − κ/2) x + h + √(2D) ξ, 2D = κ(2n̄ + 1)/4. A parametric oscillator swept through its threshold with a weak bias chooses one of its two states in the linear stage: the probability of the favoured state is Φ(h I<sub>1</sub>/√(σ<sub>0</sub><sup>2</sup> + 2D I<sub>2</sub>)), the classical write law with the noise fixed by the loss and the temperature and no free parameter.

- **Defined:** [Quantum write, §2](tutorial/30_quantum_write.md#2-the-mechanism), the Gaussian stage of a swept parametric oscillator: the amplified quadrature obeys the classical write equation with the noise fixed by the loss and the temperature.
- **Derived:** [Quantum write, §3](tutorial/30_quantum_write.md#3-the-worked-example), the 27-photon oscillator: the exact evolution of the density operator against the law along the protocol; [Quantum write, §4](tutorial/30_quantum_write.md#4-the-results), the thermal control and the crossover between the dissipative and the closed limits; [Quantum write, §6](tutorial/30_quantum_write.md#6-measured-oscillators), two devices with published parameters, the Josephson oscillator of Yamaji et al. and the Kerr-cat resonator of Grimm et al.: both leave the law by 0.04 with frozen wells, the choice made in the nonlinear stage. Code: `quantum.open.derive_quantum_write`, `law_along_protocol`, `evolve`, `prob_positive`.
- **Original publications:**
  - D. K. Kondepudi and G. W. Nelson, Nature 314, 438 (1985), [doi:10.1038/314438a0](https://doi.org/10.1038/314438a0): the selection law of a pitchfork swept with a bias and noise, P = Φ(π^{1/4} h / (D^{1/2} r^{1/4})).
  - A. Grimm et al., Nature 584, 205 (2020), [doi:10.1038/s41586-020-2587-z](https://doi.org/10.1038/s41586-020-2587-z): a Kerr-cat resonator with 2.6 photons per well, its squeezing drive raised along a tanh ramp; the parameters of the second device of §6.
  - C. Roques-Carmes et al., Science 381, 205 (2023), [doi:10.1126/science.adh4920](https://doi.org/10.1126/science.adh4920): bias pulses below one photon set the probabilities of the two states of an optical parametric oscillator.
  - A. Gu et al., Phys. Rev. Research 7, L022056 (2025), [doi:10.1103/PhysRevResearch.7.L022056](https://doi.org/10.1103/PhysRevResearch.7.L022056): the bias-probability relation of a parametric oscillator for a step of the gain, with the initial quantum state and the gain noise.
  - T. Yamaji et al., Phys. Rev. Applied 24, 064052 (2025), [doi:10.1103/PhysRevApplied.24.064052](https://doi.org/10.1103/PhysRevApplied.24.064052): a Josephson oscillator with twelve photons, its pump raised with a one-photon bias, and the probability of the favoured state against the bias.

### Equilibrium write (balance of the wells)

Canonical form: dp/dt = Γ(ε<sub>2</sub>) [P<sub>eq</sub>(ε<sub>2</sub>) − p]. At a few stored photons the two wells are shallow and switch faster than the sweep passes: the probability relaxes to the selection of the biased steady state at the rate of the Lindbladian's gap, below the linear-stage law.

- **Defined:** [Quantum write, §5](tutorial/30_quantum_write.md#5-the-control-calculation), at a few stored photons the switching between the wells outruns the sweep and the probability relaxes to the selection of the biased steady state.
- **Derived:** [Quantum write, §5](tutorial/30_quantum_write.md#5-the-control-calculation), the half-photon oscillator: the exact probability against the biased steady state and the gap of the Lindbladian. Code: `quantum.open.equilibrium`, `derive_quantum_write`.
- **Original publications:**
  - M. Marthaler and M. I. Dykman, Phys. Rev. A 73, 042108 (2006), [doi:10.1103/PhysRevA.73.042108](https://doi.org/10.1103/PhysRevA.73.042108): switching between the two states of a parametrically modulated oscillator by quantum activation.
  - N. E. Frattini et al., Phys. Rev. X 14, 031040 (2024), [doi:10.1103/PhysRevX.14.031040](https://doi.org/10.1103/PhysRevX.14.031040): a few-photon Kerr parametric oscillator and the quantum regime of the Arrhenius law.

### Limit cycle

Canonical form: driven: φ̇ = ν − K sin φ. The preparations settle on a limit cycle whose phase is neutral; a periodic drive locks the phase inside the Adler range.

- **Defined:** [Glossary, Retention](tutorial/memory_glossary.md#retention), phase memory, phase response curve, phase diffusion.
- **Derived:** [Module 6](tutorial/20_memory_phase.md#1-concepts), memory in the phase of an oscillator; [Module 11](tutorial/26_memory_phase_locking.md#1-the-target), phase locking in eight oscillators and the locking ratio. Code: `memory.phase.response_curve`, `hold`, `lock`, `memory.phase_locking.derive`, `adler_law`.
- **Original publications:**
  - H. Poincaré, J. Math. Pures Appl. (3) 7, 375 (1881) and 8, 251 (1882): the limit cycle.
  - B. van der Pol, Phil. Mag. 2, 978 (1926), [doi:10.1080/14786442608564127](https://doi.org/10.1080/14786442608564127): relaxation oscillations of a triode circuit.
  - A. A. Andronov, C. R. Acad. Sci. Paris 189, 559 (1929): self-sustained oscillations as Poincaré's limit cycles.
  - R. Adler, Proc. IRE 34, 351 (1946), [doi:10.1109/JRPROC.1946.229930](https://doi.org/10.1109/JRPROC.1946.229930): the locking of an oscillator to an injected signal (the Adler equation).
  - A. T. Winfree, J. Theor. Biol. 16, 15 (1967), [doi:10.1016/0022-5193(67)90051-3](https://doi.org/10.1016/0022-5193(67)90051-3): the phase response and the synchronization of populations of oscillators.
  - M. Lax, Phys. Rev. 160, 290 (1967), [doi:10.1103/PhysRev.160.290](https://doi.org/10.1103/PhysRev.160.290): the diffusion of the phase of a self-sustained oscillator under noise.
  - J. Guckenheimer, J. Math. Biol. 1, 259 (1975), [doi:10.1007/BF01273747](https://doi.org/10.1007/BF01273747): the isochrons, which give the phase of a state near a limit cycle.
- **Reviews and textbooks:** Y. Kuramoto, Chemical Oscillations, Waves, and Turbulence (Springer, Berlin, 1984), [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3); A. Pikovsky, M. Rosenblum and J. Kurths, Synchronization (Cambridge University Press, 2001), [doi:10.1017/CBO9780511755743](https://doi.org/10.1017/CBO9780511755743).

### Neutral cycles

Canonical form: dI/dt = 0. A conserved quantity fills the plane with closed orbits, none of which attracts its neighbours.

- **Defined:** [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields), neutral cycles.
- **Derived:** [Module 11, §6](tutorial/26_memory_phase_locking.md#6-where-the-derivation-stops), why a drive cannot fix an isolated phase. Code: `memory.phase_locking.floquet`.
- **Original publications:**
  - A. J. Lotka, Proc. Natl. Acad. Sci. USA 6, 410 (1920), [doi:10.1073/pnas.6.7.410](https://doi.org/10.1073/pnas.6.7.410): undamped oscillations in a model of interacting species.
  - V. Volterra, Nature 118, 558 (1926), [doi:10.1038/118558a0](https://doi.org/10.1038/118558a0): the predator-prey cycles and their conserved quantity.

### Exponential loss

Canonical form: SNR ∝ e<sup>−2Mκ<sub>0</sub>t</sup>. Each mode of the field relaxes at a finite rate κ(k) (Law 1): the trace of a write is lost exponentially.

- **Defined:** [Glossary, Structure and transfer](tutorial/memory_glossary.md#structure-and-transfer), non-conserved field.
- **Derived:** [Module 8, §3](tutorial/22_memory_time.md#3-fields-conservation-dimension-and-the-shape-of-the-write), conservation, dimension and the shape of the write. Code: `memory.fields.predicted_law`, `hartree_mass`.
- **Original publications:**
  - P. C. Hohenberg and B. I. Halperin, Rev. Mod. Phys. 49, 435 (1977), [doi:10.1103/RevModPhys.49.435](https://doi.org/10.1103/RevModPhys.49.435): relaxational dynamics without (Model A) and with (Model B) conservation.
  - S. M. Allen and J. W. Cahn, Acta Metall. 27, 1085 (1979), [doi:10.1016/0001-6160(79)90196-2](https://doi.org/10.1016/0001-6160(79)90196-2): the relaxation of a non-conserved order parameter.

### Power-law loss

Canonical form: SNR ∝ t<sup>−d/2−n</sup>. Each mode of the field relaxes at its own rate (Law 1), and for a conserved density the rate κ(k) = Mk² vanishes at long wavelengths: the trace of a write decays as a power of time.

- **Defined:** [Glossary, Structure and transfer](tutorial/memory_glossary.md#structure-and-transfer), conserved field.
- **Derived:** [Module 8, §3](tutorial/22_memory_time.md#3-fields-conservation-dimension-and-the-shape-of-the-write), conservation, dimension and the shape of the write. Code: `memory.fields.predicted_law`, `spectral_snr`, `exponent_check`.
- **Original publications:**
  - A. Fick, Ann. Phys. 170, 59 (1855), [doi:10.1002/andp.18551700105](https://doi.org/10.1002/andp.18551700105): the diffusion of a conserved density.
  - J. W. Cahn, Acta Metall. 9, 795 (1961), [doi:10.1016/0001-6160(61)90182-1](https://doi.org/10.1016/0001-6160(61)90182-1): the relaxation of a conserved composition.
  - P. C. Hohenberg and B. I. Halperin, Rev. Mod. Phys. 49, 435 (1977), [doi:10.1103/RevModPhys.49.435](https://doi.org/10.1103/RevModPhys.49.435): relaxational dynamics without (Model A) and with (Model B) conservation.

### Chaotic loss of the initial state

Canonical form: T(δ) = λ<sub>1</sub><sup>−1</sup> ln(Δ/δ). On a chaotic attractor of size Δ two preparations that differ by δ separate as δe<sup>λ<sub>1</sub>t</sup>: a preparation known to the resolution δ is distinguished from its neighbours only for the time T(δ), and the initial state is lost without noise at λ<sub>1</sub>/ln 2 bits per unit time.

- **Defined:** [Module 16, §1](tutorial/36_memory_chaos_and_blow_up.md#1-two-outcomes-without-a-stable-state), a material without a stored state that loses its initial state without noise, at the largest Lyapunov exponent.
- **Derived:** [Module 16, §2](tutorial/36_memory_chaos_and_blow_up.md#2-chaotic-loss-of-the-initial-state), the Lorenz model of convection and a single-mode laser above its second threshold: λ₁ and the predictability law. Code: `memory.chaos_blowup.chaos`, `lyapunov`, `predictability`.
- **Original publications:**
  - E. N. Lorenz, J. Atmos. Sci. 20, 130 (1963), [doi:10.1175/1520-0469(1963)020<0130:DNF>2.0.CO;2](https://doi.org/10.1175/1520-0469(1963)020<0130:DNF>2.0.CO;2): the three-mode model of convection and its aperiodic motion.
  - E. N. Lorenz, Tellus 21, 289 (1969), [doi:10.1111/j.2153-3490.1969.tb00444.x](https://doi.org/10.1111/j.2153-3490.1969.tb00444.x): the predictability time of a flow and its growth with the resolution of the initial state.
  - H. Haken, Phys. Lett. A 53, 77 (1975), [doi:10.1016/0375-9601(75)90353-9](https://doi.org/10.1016/0375-9601(75)90353-9): the single-mode laser obeys the Lorenz equations.
  - G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, Meccanica 15, 9 (1980), [doi:10.1007/BF02128236](https://doi.org/10.1007/BF02128236): the measurement of Lyapunov exponents by renormalized neighbouring trajectories.

### Blow-up in finite time

Canonical form: x<sub>j</sub> ≈ c<sub>j</sub>(t* − t)<sup>−p<sub>j</sub></sup>. A state of a polynomial drift reaches infinity at a finite time t*. In every equation the dominant terms balance, max<sub>k</sub> m<sub>k</sub>·p = p<sub>i</sub> + 1, which fixes the exponents; the degree of the drift gives them only when the escape runs along its terms of highest degree.

- **Defined:** [Module 16, §1](tutorial/36_memory_chaos_and_blow_up.md#1-two-outcomes-without-a-stable-state), a state that reaches infinity at a finite time, with exponents fixed by the dominant balance.
- **Derived:** [Module 16, §3](tutorial/36_memory_chaos_and_blow_up.md#3-blow-up-in-finite-time), a particle in a cubic potential and hyperbolic population growth: the measured exponents against the balances and the degree. Code: `memory.chaos_blowup.blowup`, `balances`, `escape`.
- **Original publications:**
  - S. Kowalevski, Acta Math. 12, 177 (1889), [doi:10.1007/BF02592182](https://doi.org/10.1007/BF02592182): solutions expanded about a movable singularity, x ~ c (t* - t)^-p.
  - H. von Foerster, P. M. Mora and L. W. Amiot, Science 132, 1291 (1960), [doi:10.1126/science.132.3436.1291](https://doi.org/10.1126/science.132.3436.1291): hyperbolic growth of the world population, with a blow-up date.
  - A. Goriely and C. Hyde, J. Differential Equations 161, 422 (2000), [doi:10.1006/jdeq.1999.3688](https://doi.org/10.1006/jdeq.1999.3688): the dominant balances of a polynomial vector field and finite-time blow-up.

### Stochastic calculus convention

Canonical form: Itô μ − σ<sup>2</sup>/2, Stratonovich μ. The reading of the noise term is part of the closure: it changes the measured growth rate of log X by σ<sup>2</sup>/2.

- **Defined:** [Chapter 10](tutorial/10_stochastic_construction.md), why a change of stochastic coordinate adds a drift.
- **Derived:** [Chapter 10](tutorial/10_stochastic_construction.md#the-convention-changes-a-measurable-consequence), the convention changes a measurable consequence. Code: `verification.verify_construction`.
- **Original publications:**
  - K. Itô, Proc. Imp. Acad. Tokyo 20, 519 (1944), [doi:10.3792/pia/1195572786](https://doi.org/10.3792/pia/1195572786): the Itô integral.
  - E. Wong and M. Zakai, Ann. Math. Stat. 36, 1560 (1965), [doi:10.1214/aoms/1177699916](https://doi.org/10.1214/aoms/1177699916): smooth noise converges to the Stratonovich reading.
  - R. L. Stratonovich, SIAM J. Control 4, 362 (1966), [doi:10.1137/0304028](https://doi.org/10.1137/0304028): the Stratonovich integral.
  - N. G. van Kampen, J. Stat. Phys. 24, 175 (1981), [doi:10.1007/BF01007642](https://doi.org/10.1007/BF01007642): the convention as part of the physical model.
- **Reviews and textbooks:** H. Risken, The Fokker-Planck Equation (Springer, Berlin, 1984), [doi:10.1007/978-3-642-96807-5](https://doi.org/10.1007/978-3-642-96807-5).

## Laws of retention

A stored state is lost by one of three laws, set by the form of the landscape at the state ([Module 4, §1.3](tutorial/18_memory_writing_and_retention.md#13-retention)). Laws 1 and 2 are the loss for the two signs κ > 0 and κ = 0 of the curvature along the written direction; where κ < 0 the information stops decreasing once the expansion outruns the noise, at ½ ln(1 + W), which is how a state is written. Law 3 needs wells separated by a barrier. A field loses a written pattern mode by mode, each mode at its own rate κ(k) ([Module 8, §3](tutorial/22_memory_time.md#3-fields-conservation-dimension-and-the-shape-of-the-write); the mechanisms [exponential loss](#exponential-loss) and [power-law loss](#power-law-loss)).

### Law 1

Relaxation in a curved minimum (κ &gt; 0): the information about the write decreases as e<sup>−2κt</sup>.

- **Defined:** [Module 4, §1.3](tutorial/18_memory_writing_and_retention.md#13-retention), the three laws of retention.
- **Derived:** [Module 8, §2](tutorial/22_memory_time.md#2-one-expression-for-the-three-regimes-of-kappa), Laws 1 and 2 from one expression. Code: `memory.regimes.gaussian_information`.
- **Original publications:**
  - G. E. Uhlenbeck and L. S. Ornstein, Phys. Rev. 36, 823 (1930), [doi:10.1103/PhysRev.36.823](https://doi.org/10.1103/PhysRev.36.823): the relaxation of a Brownian particle bound by a linear force.
  - C. E. Shannon, Proc. IRE 37, 10 (1949), [doi:10.1109/JRPROC.1949.232969](https://doi.org/10.1109/JRPROC.1949.232969): the information carried through Gaussian noise, ½ ln(1 + SNR).

### Law 2

Diffusion along an unwrapped direction with κ = 0: information decreases as 1/t; for an angle modulo 2π, diffusion erases harmonics exponentially.

- **Defined:** [Module 4, §1.3](tutorial/18_memory_writing_and_retention.md#13-retention), the three laws of retention.
- **Derived:** [Module 8, §2](tutorial/22_memory_time.md#2-one-expression-for-the-three-regimes-of-kappa), Laws 1 and 2 from one expression; [Module 6](tutorial/20_memory_phase.md#1-concepts), the phase of a limit cycle. Code: `memory.regimes.gaussian_information`, `memory.phase.hold`.
- **Original publications:**
  - A. Einstein, Ann. Phys. 322, 549 (1905), [doi:10.1002/andp.19053220806](https://doi.org/10.1002/andp.19053220806): free diffusion, ⟨δx<sup>2</sup>⟩ = 2Dt.
  - J. Goldstone, Nuovo Cimento 19, 154 (1961), [doi:10.1007/BF02812722](https://doi.org/10.1007/BF02812722): a zero mode from a broken continuous symmetry.
  - M. Lax, Phys. Rev. 160, 290 (1967), [doi:10.1103/PhysRev.160.290](https://doi.org/10.1103/PhysRev.160.290): the diffusion of the phase of a self-sustained oscillator under noise.

### Law 3

Activation over a barrier ΔV between stored states, at the Kramers rate, proportional to e<sup>−ΔV/k<sub>B</sub>T</sup>.

- **Defined:** [Module 4, §1.3](tutorial/18_memory_writing_and_retention.md#13-retention), the three laws of retention.
- **Derived:** [Module 4, §1.3](tutorial/18_memory_writing_and_retention.md#13-retention), the law named on the memory card; the retention time is calculated. Code: `memory.analysis.hold_time`.
- **Original publications:**
  - S. Arrhenius, Z. Phys. Chem. 4, 226 (1889), [doi:10.1515/zpch-1889-0416](https://doi.org/10.1515/zpch-1889-0416): the rate of a reaction proportional to e<sup>−E/k<sub>B</sub>T</sup>.
  - H. A. Kramers, Physica 7, 284 (1940), [doi:10.1016/S0031-8914(40)90098-2](https://doi.org/10.1016/S0031-8914(40)90098-2): the rate of escape over a barrier by Brownian motion.
  - L. Néel, Ann. Géophys. 5, 99 (1949): the activated loss of the magnetization of fine grains.
- **Reviews and textbooks:** P. Hänggi, P. Talkner and M. Borkovec, Rev. Mod. Phys. 62, 251 (1990), [doi:10.1103/RevModPhys.62.251](https://doi.org/10.1103/RevModPhys.62.251); H. Risken, The Fokker-Planck Equation (Springer, Berlin, 1984), [doi:10.1007/978-3-642-96807-5](https://doi.org/10.1007/978-3-642-96807-5).

## Certified laws

The laws whose constant FieldBridge calculates in every realization that reaches the target, shown on the page under *One mechanism in different fields*. They describe how a state is written, or how a quantum observable rotates, and not how a state is lost.

### Rabi law of the Bloch rotation

Law: f(t) = cos<sup>2</sup>θ + sin<sup>2</sup>θ cos(|Ω|t).

- **Defined:** [Chapter 24, §1](tutorial/24_spin_language.md#1-the-words-of-the-language), Eq. (2).
- **Derived:** [Chapter 24, §5](tutorial/24_spin_language.md#5-co-discovery-one-rotation-in-five-fields), one rotation on carriers from five fields. Code: `quantum.language.rabi_law`.
- **Original publications:**
  - I. I. Rabi, Phys. Rev. 51, 652 (1937), [doi:10.1103/PhysRev.51.652](https://doi.org/10.1103/PhysRev.51.652): the probability of a transition of a moment in a rotating field (the Rabi law).
  - F. Bloch, Phys. Rev. 70, 460 (1946), [doi:10.1103/PhysRev.70.460](https://doi.org/10.1103/PhysRev.70.460): the precession of a nuclear magnetization in a field.

### Swept-write law, constant π<sup>1/4</sup>

Law: P = Φ(π<sup>1/4</sup> h<sub>s</sub> / (D<sub>s</sub><sup>1/2</sup> r<sup>1/4</sup>)).

- **Defined:** [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields), constant of the write law.
- **Derived:** [Module 4, §1.2](tutorial/18_memory_writing_and_retention.md#12-swept-writes), derivation in the linear stage of the sweep; [Module 9, §6](tutorial/23_memory_codiscovery.md#6-two-invariants-of-the-end-point), the constant in every realization. Code: `memory.construct.swept_write_check`, `codiscovery.law_constant`.
- **Original publications:**
  - D. K. Kondepudi and G. W. Nelson, Nature 314, 438 (1985), [doi:10.1038/314438a0](https://doi.org/10.1038/314438a0): the probability that a weak bias selects the state when the bifurcation is crossed at a finite rate.
  - D. K. Kondepudi, F. Moss and P. V. E. McClintock, Physica D 21, 296 (1986), [doi:10.1016/0167-2789(86)90006-0](https://doi.org/10.1016/0167-2789(86)90006-0): this selection measured in a noisy electronic circuit.

### Delay of a switch, constant |a<sub>1</sub>′| = 1.0188

Law: μ<sub>switch</sub> = |a<sub>1</sub>′| r<sup>2/3</sup>.

- **Defined:** [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields), delay of a switch.
- **Derived:** [Module 10, §3](tutorial/25_memory_threshold_write.md#3-the-delay-law), the delay law. Code: `memory.codiscovery.fold_delay_law`, `delay_constant`.
- **Original publications:**
  - R. Haberman, SIAM J. Appl. Math. 37, 69 (1979), [doi:10.1137/0137006](https://doi.org/10.1137/0137006): the delay of a slowly swept fold, given by the Airy function.
  - P. Jung, G. Gray, R. Roy and P. Mandel, Phys. Rev. Lett. 65, 1873 (1990), [doi:10.1103/PhysRevLett.65.1873](https://doi.org/10.1103/PhysRevLett.65.1873): the scaling of hysteresis with the rate of the sweep.

### Locking range of the Adler equation

Law: ψ̇ = Δω − K sin ψ: locked for |Δω| &lt; K.

- **Defined:** [Glossary, Derivations across fields](tutorial/memory_glossary.md#derivations-across-fields), phase locking, locking range, locking ratio.
- **Derived:** [Module 11, §1](tutorial/26_memory_phase_locking.md#1-the-target), the target and its law; [Module 11, §4](tutorial/26_memory_phase_locking.md#4-a-symmetry-sets-the-ratio), a symmetry sets the ratio. Code: `memory.phase_locking.adler_law`, `locked_rate`, `slip_frequency`.
- **Original publications:**
  - R. Adler, Proc. IRE 34, 351 (1946), [doi:10.1109/JRPROC.1946.229930](https://doi.org/10.1109/JRPROC.1946.229930): the locking of an oscillator to an injected signal (the Adler equation).
- **Reviews and textbooks:** A. Pikovsky, M. Rosenblum and J. Kurths, Synchronization (Cambridge University Press, 2001), [doi:10.1017/CBO9780511755743](https://doi.org/10.1017/CBO9780511755743).

## Mechanisms in preparation

Mechanisms that are studied in the tutorial or in the literature on memory and are not yet derivation targets with a certified law ([roadmap](ROADMAP.md)).

### Frustrated loops

Law: excess energy per bond 1 − cos(Φ/N) for N equal rotor bonds with mismatch Φ.

- **Defined:** [Glossary, Structure and transfer](tutorial/memory_glossary.md#structure-and-transfer), holonomy, frustration.
- **Derived:** [Module 3, §4](tutorial/17_memory_predictions.md#4-tests-on-many-loops-and-networks), tests on many loops and networks. Code: `memory.predict`, `memory.networks`, `memory.compose`.
- **Original publications:**
  - F. Harary, Michigan Math. J. 2, 143 (1953), [doi:10.1307/mmj/1028989917](https://doi.org/10.1307/mmj/1028989917): the balance of a signed graph.
  - G. Toulouse, Commun. Phys. 2, 115 (1977): the frustration of a plaquette in spin glasses.
  - J. Villain, J. Phys. C 10, 1717 (1977), [doi:10.1088/0022-3719/10/10/014](https://doi.org/10.1088/0022-3719/10/10/014): frustration without disorder.
  - R. Thomas, in Numerical Methods in the Study of Critical Phenomena, Springer Series in Synergetics 9 (Springer, Berlin, 1981), p. 180, [doi:10.1007/978-3-642-81703-8_24](https://doi.org/10.1007/978-3-642-81703-8_24): positive loops for several steady states, negative loops for oscillation.
  - S. Teitel and C. Jayaprakash, Phys. Rev. B 27, 598 (1983), [doi:10.1103/PhysRevB.27.598](https://doi.org/10.1103/PhysRevB.27.598): rotors with a mismatch around each plaquette.
  - C. Soulé, ComPlexUs 1, 123 (2003), [doi:10.1159/000076100](https://doi.org/10.1159/000076100): the proof of the condition on positive loops.

### Retention against rewriting

Law: the ratio of the retention time to the writing time depends only on the work E<sub>w</sub> of the write: it grows as ln E<sub>w</sub> in a curved minimum (Law 1), linearly along a zero mode (Law 2) and as e<sup>E<sub>w</sub>/k<sub>B</sub>T</sup> behind a barrier (Law 3).

- **Defined:** [Glossary, Retention](tutorial/memory_glossary.md#retention), relation between retention and writing times.
- **Derived:** [Module 4, §1.4](tutorial/18_memory_writing_and_retention.md#14-relation-between-retention-and-writing-times), the relation and the three kinds of protocol not subject to it. Code: `memory.analysis.hold_time`, `write_test`.
- **Original publications:**
  - H. A. Kramers, Physica 7, 284 (1940), [doi:10.1016/S0031-8914(40)90098-2](https://doi.org/10.1016/S0031-8914(40)90098-2): the rate of escape over a barrier by Brownian motion.
  - G. I. Bell, Science 200, 618 (1978), [doi:10.1126/science.347575](https://doi.org/10.1126/science.347575): a force lowers the barrier and accelerates its crossing.
  - S. Fusi, P. J. Drew and L. F. Abbott, Neuron 45, 599 (2005), [doi:10.1016/j.neuron.2005.02.001](https://doi.org/10.1016/j.neuron.2005.02.001): the conflict between the rate of learning and the time of retention in synapses.
  - M. H. Kryder, E. C. Gage, T. W. McDaniel, W. A. Challener, R. E. Rottmayer, G. Ju, Y.-T. Hsia and M. F. Erden, Proc. IEEE 96, 1810 (2008), [doi:10.1109/JPROC.2008.2004315](https://doi.org/10.1109/JPROC.2008.2004315): heating during the write: a landscape changed between writing and retention.
  - M. K. Benna and S. Fusi, Nat. Neurosci. 19, 1697 (2016), [doi:10.1038/nn.4401](https://doi.org/10.1038/nn.4401): memory consolidation in synapses.

### Onset of oscillation (Hopf)

Law: ż = (μ + iω)z − |z|<sup>2</sup>z: an amplitude proportional to √μ; under a slow sweep of μ the onset is delayed (Neishtadt, 1987).

- **Defined:** [Glossary, Writing](tutorial/memory_glossary.md#writing), Hopf bifurcation.
- **Derived:** [Module 4, §1.1](tutorial/18_memory_writing_and_retention.md#11-write-points-and-normal-forms), the kinds of write points; a Hopf bifurcation stops a write. Code: `memory.analysis.locate_writes`.
- **Original publications:**
  - E. Hopf, Ber. Math.-Phys. Kl. Sächs. Akad. Wiss. Leipzig 94, 1 (1942); English translation in J. E. Marsden and M. McCracken, The Hopf Bifurcation and Its Applications (Springer, New York, 1976), [doi:10.1007/978-1-4612-6374-6](https://doi.org/10.1007/978-1-4612-6374-6): a periodic solution that branches from an equilibrium when a complex pair of eigenvalues crosses the imaginary axis.
  - A. I. Neishtadt, Differ. Uravn. 23, 2060 (1987); English translation in Differential Equations 23, 1385 (1987): the delay of the loss of stability under a slow sweep.
  - S. M. Baer, T. Erneux and J. Rinzel, SIAM J. Appl. Math. 49, 55 (1989), [doi:10.1137/0149003](https://doi.org/10.1137/0149003): the delay of a slow passage through a Hopf bifurcation and its dependence on the initial state.
- **Reviews and textbooks:** Y. A. Kuznetsov, Elements of Applied Bifurcation Theory, 3rd edn (Springer, New York, 2004), [doi:10.1007/978-1-4757-3978-7](https://doi.org/10.1007/978-1-4757-3978-7).

### Onset of a pattern

Law: Ȧ<sub>1</sub> = σA<sub>1</sub> + vĀ<sub>2</sub>Ā<sub>3</sub> − g|A<sub>1</sub>|<sup>2</sup>A<sub>1</sub> − h(|A<sub>2</sub>|<sup>2</sup> + |A<sub>3</sub>|<sup>2</sup>)A<sub>1</sub> for three waves at 120°: stripes grow as √(σ/g) for g &gt; 0, and hexagons appear by a jump for v ≠ 0.

- **Defined:** [Glossary, Patterns in space](tutorial/memory_glossary.md#patterns-in-space), onset, amplitude equations, stripes and hexagons.
- **Derived:** [Patterns 1, §2](tutorial/44_patterns_onset.md#2-beside-the-onset), the amplitude equations beside the onset; [Patterns 1, §3](tutorial/44_patterns_onset.md#3-further-from-the-onset), stripes and hexagons of finite amplitude and their stability. Code: `patterns.onset`, `patterns.planforms`, `patterns.simulate`.
- **Original publications:**
  - A. M. Turing, Philos. Trans. R. Soc. Lond. B 237, 37 (1952), [doi:10.1098/rstb.1952.0012](https://doi.org/10.1098/rstb.1952.0012): the instability of a uniform state of reacting and diffusing substances to a stationary wave.
  - F. H. Busse, J. Fluid Mech. 30, 625 (1967), [doi:10.1017/S0022112067001661](https://doi.org/10.1017/S0022112067001661): the stability of rolls and hexagons in convection, and hexagons before the onset.
  - J. Swift and P. C. Hohenberg, Phys. Rev. A 15, 319 (1977), [doi:10.1103/PhysRevA.15.319](https://doi.org/10.1103/PhysRevA.15.319): the equation for a field that becomes unstable at a finite wavelength.
  - B. Peña and C. Pérez-García, Phys. Rev. E 64, 056213 (2001), [doi:10.1103/PhysRevE.64.056213](https://doi.org/10.1103/PhysRevE.64.056213): the amplitude equations and the stability of patterns in the Brusselator.
- **Reviews and textbooks:** M. C. Cross and P. C. Hohenberg, Rev. Mod. Phys. 65, 851 (1993), [doi:10.1103/RevModPhys.65.851](https://doi.org/10.1103/RevModPhys.65.851).
