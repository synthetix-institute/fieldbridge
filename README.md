# FieldBridge

**A computational workbench for discovering and deriving physical mechanisms across scientific fields.**

[Demonstration](#demonstration) · [Tutorial](docs/tutorial/index.md) · [Mechanisms and their sources](docs/mechanisms.md) · [Catalog of materials](docs/materials.md) · [Contributing](CONTRIBUTING.md) · [Data model](docs/DATA_MODEL.md)

> **Paper.** V. A. Baulin, A. Cook and S. Rahman, *Constructing physical mechanisms with artificial intelligence*, [arXiv:2611.31653](https://arxiv.org/abs/2611.31653) (2026). Please cite it when using FieldBridge ([BibTeX](#citation)).
>
> **Examples worked out with FieldBridge.** *Principles of Material Memory*, [arXiv:2611.29774](https://arxiv.org/abs/2611.29774) · *A disordered colloidal layer stores, rewrites and orders hidden memories*, [arXiv:2610.19090](https://arxiv.org/abs/2610.19090) · *A frustrated ring of convection cells in water stores a position and computes with it*, [arXiv:2612.13927](https://arxiv.org/abs/2612.13927).

![FieldBridge: Scientific Mechanism Translation](docs/assets/fieldbridge-hero.svg)

Different fields often study the same physical mechanism in different notation. A single-mode laser at threshold in quantum optics, a genetic toggle switch and a ring of four repressing genes in synthetic biology all reduce to the same pitchfork normal form; oscillators from electronics, neuroscience and superconductivity reduce to the same equation of phase locking.

FieldBridge automates this cross-field translation:
1. **Derivation Chains:** Derives one target mechanism in models from different fields as a sequence of verified transformations, and tests with field-independent invariants whether the end points agree.
2. **Obstruction Identification:** When two models fail to reach the same behavior, FieldBridge identifies the exact mathematical obstruction (such as a broken symmetry, a Hopf bifurcation, or missing feedback).
3. **Material Memory Cards:** For a system of governing equations, it computes a memory card: the stable states, write thresholds, writing protocols, and the law by which a stored state is lost.
4. **Return to a Set Point:** For a model with an input that is stepped and an output that is measured, it finds the integrator that returns the output exactly, or the fraction of the step that remains, and writes a certificate that a reader can check without repeating the search.
5. **Computation by a Driven Body:** For a model driven by an input and measured through a few observables, it calculates the decay, rank and delay profile of the equilibrium linear response and tests for symmetry. Global forgetting of initial states requires a separate argument. For one or two state variables, grid/quadrature calculations estimate capacities over specified degrees and delays at the stated input amplitude and measurement noise.
6. **Inheritance Through a Threshold:** For a body whose order exists only above a critical size and that grows and divides, it finds the threshold and its pitchfork, checks whether division leaves the threshold in place and whether the order survives a generation without noise, and gives the probability that a daughter keeps its parent's sign, against lineages of the full body.
7. **Collective Decisions of Populations:** For a population of units it computes, from their equations, the coupling at which limit-cycle units synchronize and the growth rate of synchrony; the probability that a population swept through its collective threshold follows a weak bias, for N units and a sweep rate, and when the composition of a random sample sets the outcome instead; and the window of times in which a population leaves a state that a step has made unstable.

The calculations require no API key, GPU, cluster, or archive download; every derivation step is checked by symbolic or numerical calculation.

## Why models from different fields reach the same equation

Near a point where a state loses stability, one mode relaxes more and more slowly while all other modes stay fast.
The fast modes follow the slow one, so the model reduces to the amplitude of that mode (centre-manifold reduction),
and a change of variables removes the higher terms that do not alter the motion near the critical point (normal
form). What remains depends on the number of directions that lose stability, on how a symmetry acts on them and on
whether the instability oscillates. It does not depend on the material. The writes of FieldBridge, and its phase
locking, are these forms:

| Slow direction | Symmetry | Reduced form | Mechanism |
| --- | --- | --- | --- |
| one, losing stability | none | ẋ = μ + x<sup>2</sup> | [One-sided write (fold)](docs/mechanisms.md#one-sided-write-fold) |
| one, losing stability | x → −x | ẋ = εx − x<sup>3</sup> + h | [Symmetric write](docs/mechanisms.md#symmetric-write-supercritical-pitchfork) |
| one, losing stability, cubic term of the other sign | x → −x | ẋ = εx + ax<sup>3</sup> − x<sup>5</sup> | [Write to a distant state](docs/mechanisms.md#write-to-a-distant-state-subcritical-pitchfork) |
| two, losing stability together | that of a square | ż = εz − \|z\|<sup>2</sup>z + g z̄<sup>3</sup> | [Write into a degenerate mode](docs/mechanisms.md#write-into-a-degenerate-mode) |
| the phase of a limit cycle, neutral at any distance from the onset | shift in time | φ̇ = ν − K sin φ under a weak drive | [Limit cycle](docs/mechanisms.md#limit-cycle) |

The reduction has the structure of a renormalization-group argument. After rescaling x ∝ ε<sup>1/2</sup>,
t ∝ ε<sup>−1</sup> and h ∝ ε<sup>3/2</sup>, the control and the bias are relevant, while the higher powers and the
fast modes are irrelevant. Noise is relevant too: in a swept write it enters only through the ratio
Γ = D|a<sub>3</sub>|/r of the noise to the sweep rate ([Module 13](docs/tutorial/33_memory_noise_ratio.md)). The
symmetric write is Landau's equation for one order parameter, with noise. A single mode has no spatial fluctuations
that could change its exponents, so this mean-field form holds near the critical point. In an extended system a band
of modes softens together, the amplitude becomes a field, and fluctuations can change the exponents or even the order
of the transition.

The forms are local: they hold while the control is small compared with the relaxation rates of the eliminated modes.
That is enough to decide which state is written, because a weak bias acts only where the landscape is flat. The
barrier that keeps the written state belongs to the full equations, and the memory card computes it from them. A
first-order transition is local only where the occupied state loses stability, at a fold or a subcritical pitchfork;
where the jump lands is decided by the full equations. Several order parameters enter in two ways. If they lose
stability together, they are kept together and their symmetry fixes the form. If one of them stays stable, it is
eliminated, and its coupling to the critical mode shifts the cubic coefficient, whose sign decides between the
symmetric write and the write to a distant state. When a reduction stops at a second critical direction, a cubic term
of the wrong sign, a fold that no symmetry makes two-sided or an oscillatory pair, FieldBridge reports the obstruction
([Module 9, §5](docs/tutorial/23_memory_codiscovery.md#5-where-a-derivation-stops)).

The other mechanisms of FieldBridge need no critical point, because they rest on exact properties of the equations
rather than on an expansion. A spin rotates at one frequency when the commutators of its Hamiltonian terms and the
observable close into the algebra su(2), and an observable that commutes with the Hamiltonian is conserved
([Chapter 24](docs/tutorial/24_spin_language.md)). Return-point memory is guaranteed for any drive amplitude when the
network of couplings, including the drive, is balanced in sign
([Module 12](docs/tutorial/27_memory_return_point.md)). A stepped input is returned exactly when the model contains an
integrator of the error ([Regulation 1](docs/tutorial/28_regulation_set_point.md)), and the linear memory and the
parity rule of a driven body follow from its linear part and its symmetry
([Computation 1](docs/tutorial/29_computation_capacity.md)). Retention uses the whole landscape: a record is lost by
relaxation in a curved minimum, by diffusion along a flat direction, or by activation over the barrier between stored
states, which is computed along the lowest path between them ([laws of retention](docs/mechanisms.md#laws-of-retention)).
The critical point stands out only for writing, because it is the one place where a weak signal can choose among
states.

## Learning From a Failed Reduction

The [constructor-learning tutorial](docs/tutorial/37_constructor_learning.md)
derives missing equation terms and observables from a failed reduction, tests
the result on withheld interventions, and retains the successful move for reuse.
The first backend handles deterministic polynomial equations. Coefficients and
validity are checked again on every model. Recorded equation-level failures can
enter `memory repair`, which retains verified recipes and conditions on their
reuse. A four-way comparison separates enumeration, direct symbolic closure,
stored recipes and family guidance; fewer candidate evaluations alone do not
establish a gain over the direct symbolic solver.

The [stochastic writing tutorial](docs/tutorial/38_stochastic_self_correction.md)
tests a failed basin-probability prediction, retains nonlinear dynamics and
diffusion where they are required, and freezes that correction before applying
it to new rates and another drift family. A separate protocol search chooses a
writing rate from committed predictions and checks the resulting stored pattern
after the force is removed. These numerical calculations use the optional
`stochastic` dependencies; the existing memory commands are unchanged.

The [physical-inquiry tutorial](docs/tutorial/39_physical_inquiry.md) follows
small signed discrepancies even when a prediction passes, and tests physical
questions beyond the requested target. Its worked calculation compares
equal-dose coupling pulses at different stages of writing, with identical final
equations. A source-derived mean-force identity and fresh trajectory comparisons
connect the changed pattern probabilities to the applied interaction.
The same investigation calculates two nearby instability thresholds and uses
the interval between them to construct selective erasure of one stored pattern,
with finite-noise tests and controls on pulse strength and duration.

## Installation

Python 3.10 or newer. From a clone of the repository:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -e '.[memory]'
```

The calculations need no API key, GPU, cluster or archive download.

## Demonstration

The [web page](https://synthetix-institute.github.io/fieldbridge/) opens on the
constructor and its editable equation, dx/dt = εx − x<sup>3</sup>. At ε = 1,
two stable states are separated by an unstable state. Lowering ε below zero
leaves one stable state. The controls change the equation, preparation,
measurement or parameters, and the plots calculate the resulting motion.
The dashed curve retains the previous realization where the two can be
compared.

Start with **Follow a construction**, which follows the normal form through
several changes and explains each result. **Choose a material** opens a list
inside the constructor, initially filtered to the current mechanism. The
mechanism and field filters include magnets, genetic switches, lasers, spins
and the other stored model systems. Selecting one loads its equations and
parameters directly; each entry also links to its source specification and
derivation. The memory gallery remains a separate chapter.
Undo and reset are beside the construction button. The mechanism language,
map, other sequences and catalogues open separately, so they need not all be
read before making a calculation.

Every displayed realization is a specification in `examples/` or a stated
modification of one. The comparisons have different meanings: a component
edit checks a particular change of the supplied equations, an encoding
checks its specified correspondence, and a cross-field comparison checks
that both reductions reach the same canonical form. A shared canonical law
is not a claim that two complete physical models are identical.
These checks are implemented in [site_data.py](fieldbridge/site_data.py).

The result panel separates calculations for the **current browser parameters**
from **stored Python calculations** for the published example parameters.
The browser engines are compared with Python in
[the engine tests](tests/test_site_engines.py). Each mechanism links to its
derivation and original publications; each realization links to its input
and relevant tutorial section. The full source list is in
[docs/mechanisms.md](docs/mechanisms.md).

| Section of the page | Content |
| --- | --- |
| Mechanism constructor | Editable components, parameters, current response, undo and reset; derivation, input and source links |
| Mechanism language and map | Expandable notation, definitions, map and recorded chain of changes |
| Guided sequences | From the pitchfork normal form to other mechanisms; from a spin rotation to a stored magnetization; one rotation on six carriers; writing and retention in magnets, genes and lasers; phase locking in eight oscillators; conservation and the law of loss |
| One mechanism in many fields | The canonical forms and law constants of the four targets, one curve or point per realization |
| Realizations by mechanism and field | Every realization in the row of its mechanism and the group of its field, with its source; a selected realization opens in the instrument |

```bash
python3 -B -m fieldbridge demo --out-dir build/site
```

writes `build/site/index.html` in about ten minutes on a laptop. The law constants (the constants of the swept write
and of the delayed switch, and the half-width of phase locking) take about an hour of simulation, most of it the
25,600 trajectories of each swept write; they are read from
[docs/site/law_constants.json](docs/site/law_constants.json), which `demo --law --save-law-record` recomputes, and are
shown only for specifications that have not changed since.

## Materials and contributions

The [catalog of materials](docs/materials.md) lists every material
specification in the repository with its calculated memory. A material is
added as one JSON file with its equations, parameters, control parameter,
closure, observable, assumptions and source:

```bash
python3 -B -m fieldbridge memory new my_material --carrier orthant
python3 -B -m fieldbridge memory check examples/memory/my_material.json
python3 -B -m fieldbridge memory card examples/memory/my_material.json --out-dir build/my_material
```

`memory new` writes a template that loads and runs; `memory check` reports
which required fields are still placeholders, whether the structural
predictions agree with a quick calculation, and which materials of the catalog
are written by the same mechanism; `memory card` writes the card and its
figure. In a pull request the same check and card appear in the summary of the
"material card" check, so a contributor sees what the material stores and which
materials from other fields it connects to. The
[list of wanted materials](docs/wanted_materials.md) names classic models from
fields the catalog does not cover yet. [CONTRIBUTING.md](CONTRIBUTING.md) describes each field and the
pull request. A material can also be proposed through the
[material proposal form](https://github.com/synthetix-institute/fieldbridge/issues/new?template=material.yml)
with the source of its equations.

## Commands

| Task | Command | Result |
| --- | --- | --- |
| Web page | `demo` | The realizations of the examples, the single-component changes between them and their mechanisms |
| Memory in a material | `memory predict`, `memory card`, `memory attach`, `memory design`, `memory complete`, `memory phase` | What the structure excludes or allows before simulation; stable states, write points, the law of loss and writing protocols; the properties a known memory keeps on another carrier ([tutorial](docs/tutorial/15_memory_first_card.md)) |
| The record of a specification ([docs/DATA_MODEL.md](docs/DATA_MODEL.md)) | `memory record` | Every quantity the rules measure on a drift specification, in one schema: the write targets with their law constants, the write points with their normal forms, the completions with their classes and retention, and the motion of a realization without a stable state (chaotic, cycle, quasi-periodic, drift, converges, unbounded), each step in its own process |
| The constructor: a rule, its index, its reference and the excess ([docs/constructor.md](docs/constructor.md)) | `memory counterpart`, `memory order`, `quantum closure`, `memory predictions` | A structural rule turned into a measurement: the smallest edit that restores the rule, the unique reference, the excess of the material over it, and the rule's prediction for every specification in a directory; implemented for the return to a turning point of hysterons, for the order of writes in bistable networks and, for drift equations and networks, for the three write targets with the completion rung at an obstructed symmetric write (the quantum-computing elements of [examples/quantum/semiclassical](examples/quantum/semiclassical/README.md) are run this way) |
| Return to a turning point of a slow drive | `memory hysterons`, `memory counterpart`, `memory predictions` | Whether interacting hysterons return exactly to their state at a turning point, from the signs of their couplings and of the drive, against subloops of the quasi-static dynamics; for a material given by equations, its transition graph under the slow drive, the exact return test on it and the hysteron model it reduces to; the ferromagnetic reference and the balanced counterpart of a frustrated network, the states the network gains over them, and the rule's prediction for every hysteron specification in a directory ([tutorial](docs/tutorial/27_memory_return_point.md)) |
| One mechanism in models from different fields | `memory codiscover` | For a symmetric write, a threshold write or phase locking: the derivation in each model, the step at which a derivation stops, and field-independent invariants of the end point ([tutorial](docs/tutorial/23_memory_codiscovery.md)) |
| Audit of a derived law | `memory audit` | Each specific way the symmetric-write law of a specification could be wrong (window of the fit, one sign of the bias, the element's own noise, time step, few quanta, published sign), settled by its own test; the verdict is ready for review or the list of confirmed errors ([docs/constructor.md](docs/constructor.md)) |
| Changes of a published model | `memory changes` | Every removal of a term, choice of another parameter as the control and extension of the range of the control, judged by the symmetric and threshold writes; with `--pairs`, the pairs of changes that do what neither change does alone ([tutorial](docs/tutorial/34_memory_changes.md)) |
| Quantum-computing hardware | `examples/quantum/semiclassical/survey/survey.py`, `examples/quantum/semiclassical/survey/report.py` | The 31 hardware models of a census of quantum-computing elements: the three derivations with their laws, the law at every obstruction and the single changes of each model ([tutorial](docs/tutorial/35_memory_quantum_hardware.md), [report](examples/quantum/semiclassical/survey/REPORT.md)) |
| A material without a stable state | `memory dynamics` | Whether its motion is chaotic, with the largest Lyapunov exponent and the predictability law, or reaches infinity in finite time, with the exponent of the dominant balance of its drift ([Module 16](docs/tutorial/36_memory_chaos_and_blow_up.md)) |
| Claims of a manuscript | `review check` | Four checks of each claim: computed for the system it is claimed for, independent of the protocol (a thermodynamic statement from a kinetic observable, a fitted divergence against the observation window), theorems used inside their hypotheses, and a recorded search for prior art ([tutorial](docs/tutorial/40_review_checks.md), [example](examples/review/ideal_glass_2404.07492.json)) |
| Adding a material | `memory new`, `memory check`, `memory catalog` | A template specification, the checks it must pass, and the catalog of materials |
| Return to a set point after a step of an input | `regulation card`, `regulation survey`, `regulation check` | Whether the output returns exactly, part of the way or not at all; the integrator that returns it, or the variable whose clamp shows the remaining fraction; a certificate checked against the specification without the search ([tutorial](docs/tutorial/28_regulation_set_point.md)) |
| Functions of an input history that a driven body represents | `computation predict`, `computation card`, `computation survey` | Local linear decay, response rank and delay profile; sampled symmetry tests; numerical capacities over specified degrees and delays, at a stated amplitude and measurement noise ([tutorial](docs/tutorial/29_computation_capacity.md)) |
| Inheritance of an order through growth and division | `heredity predict`, `heredity card`, `heredity survey` | The threshold along the size and its reduction; the dip, the gain of the order over a generation and whether division moves the threshold; the probability P = Φ(φ_c/σ_c) that a daughter keeps its parent's sign, and with `--simulate` lineages of the full body against it ([tutorial](docs/tutorial/31_heredity_threshold.md)) |
| Collective decisions of a population | `decision predict`, `decision card`, `decision survey` | The onset of synchrony from the reduction of limit-cycle units to the density of their frequencies and their coupling function; the probability that a swept population follows a weak bias, P = Φ(π^(1/4) h_s h / (D_s^(1/2) (ar)^(1/4))) with D_s ∝ 1/N, along the actual passage, or set by the sample of a diverse population; the window of passage times after a step; with `--simulate` full units or replicas against them ([tutorial](docs/tutorial/32_decision_population.md)) |
| The quantum write on an open carrier | `quantum write` | A parametric oscillator swept through its threshold with a bias: the probability of the favoured state against the law with the vacuum as the seed, or the balance of its two shallow wells |
| Photon storage behind a transmon | `quantum network` | Open networks of resonators and multilevel systems with exchange couplings switched in time, the loss of every element, and single photons or coherent pulses that arrive and leave through transmission lines; the photons in the output mode and the excitations each loss removes ([tutorial](docs/tutorial/41_quantum_network.md), [example](examples/quantum/network/transmon_storage.json)) |
| Quantum mechanisms on different carriers | `quantum detach`, `quantum attach`, `quantum codiscover`, `quantum closure` | The Bloch rotation on spins, atoms in two wells, exchange chains and Cooper pairs, or the term that obstructs it; the closure rule as a construction, with the terms whose removal restores one rotation and the spread of the signal they cause ([tutorial](docs/tutorial/24_spin_language.md)) |
| Derivation from supplied equations | `verify-construction` | An exact local stochastic transformation or a finite quantum closure |
| Interaction design | `design-spin-cancellation` | Coupling constraints, the predicted polarization and the comparison with a restricted interaction |
| Calculation from a retrieved record | `construct --calculate` | A source-bound specification and its calculated consequence |
| Retrieval | `fingerprint`, `extract`, `search`, `compare`, `translate`, `construct` | Rule-based mechanism descriptions, ranked candidates and proposed conditions to test |
| Field pack from a paper collection | `build-field-adapter` | Source passages, field records and a relation graph |
| Evaluation of retrieval and continuation | `validate-zero-shot`, `validate-continuation` | Held-out-paper comparisons with baselines |

`construct` proposes a correspondence from stored target examples;
`construct --calculate` and `verify-construction` verify a stated
correspondence by calculation; `design-spin-cancellation` solves for an
interaction that meets a requirement.

## Calculation from supplied equations

```bash
python3 -m pip install -e '.[construction]'
python3 -B -m fieldbridge verify-construction \
  examples/construction/ito_square.json --out-dir build/ito_square
```

`build/ito_square/calculation.md` contains the result. The input supplies a
stochastic equation for a positive coordinate and the map $Y=X^2$. The
program derives

$$
dX_t=\left[\frac{\theta+1/2}{X_t}-\alpha X_t\right]dt+dW_t
\quad\longrightarrow\quad
dY_t=(2\theta+2-2\alpha Y_t)dt+2\sqrt{Y_t}\,dW_t .
$$

Brownian quadratic variation contributes one unit of drift. The program checks
both coefficients of the transformed generator and tests an incomplete
candidate that omits that unit:

| Saved result | Expected value | Physical meaning |
| --- | --- | --- |
| `residual_coefficients` | `["0", "0"]` | Corrected drift and variance satisfy the local generator identity |
| `candidate.passes_local_identity` | `false` | The incomplete equation fails |
| `omission_control.residual_d_phi` | `"1"` | The missing drift changes the predicted mean |

[The derivation step by step](docs/tutorial/10_stochastic_construction.md).

## Retrieval and calculation

The bundled demonstration index contains an authored radial-diffusion record.
This command retrieves it, binds the supplied map to that record, and
calculates the squared-coordinate dynamics:

```bash
python3 -B -m fieldbridge --data-dir examples/calculated_transfer/data \
  construct 'radial Brownian Ito diffusion' --to stochastic_dynamics \
  --no-hyperion --calculate \
  --correspondence examples/calculated_transfer/squared_signal.json \
  --out-dir build/calculated_transfer
```

`transfer.md` explains the result. `construction_spec.json` contains the source
equation and correspondence actually used; `calculation.json` contains the
derived coefficients and tests. [The source binding](docs/tutorial/13_retrieval_to_calculation.md).

```mermaid
flowchart LR
    Q["Equation or physical question"] --> R["Retrieve related records"]
    R --> S["Select an annotated source equation"]
    M["Supplied map or observable"] --> C["Calculate"]
    S --> C
    C --> E["Target equation or closed observable dynamics"]
    E --> T["Residual, omission control, predicted response"]
```

The calculation supports scalar Itô transformations and finite closed-system
Hamiltonian dynamics. The first checks interior generator expressions;
boundary behavior is an additional physical question. The second derives an
invariant linear span of observables.

## Interaction design

This example solves for the Ising couplings that preserve collective phase
evolution when exchange bonds vary independently, predicts an end-spin
cancellation time, and compares the result with direct Hamiltonian evolution
and a nearest-neighbour restriction:

```bash
python3 -B -m fieldbridge design-spin-cancellation \
  examples/construction/spin_cancellation_design.json \
  --out-dir build/spin_cancellation
```

For three spins it derives `q_01 = q_02 = q_12`. With collective coupling
5/4, the first collective zero occurs at `pi/5` in units with hbar=1, even
when the exchange bonds change. Restricting the Ising interaction to neighbours
leaves no nonzero solution within this commuting construction.
[Chapter 14](docs/tutorial/14_inverse_construction.md) gives the equations,
controls, expected output and open questions. The example uses known physics
to demonstrate inverse construction; it does not assert a new law.

## Field packs from paper collections

```bash
python3 -m pip install -e '.[pdf]'
python3 -B -m fieldbridge build-field-adapter /path/to/papers \
  --field-id active_matter --label "Active Matter" \
  --out-dir build/active_matter

python3 -B -m fieldbridge --data-dir build/active_matter \
  construct examples/brownian_probability_flow.tex \
  --to active_matter --no-hyperion
```

The folder may contain text-layer PDFs, TeX, Markdown or plain text. Scanned
PDFs need OCR. The generated passages supply evidence for retrieval; source
annotations for exact calculation are checked and added separately.
[Folder walkthrough](docs/tutorial/07_pdf_field_adapter.md) · [Adding a field](docs/NEW_FIELD.md)

An optional public atlas snapshot can be downloaded with
`python3 scripts/fetch_atlas.py`. It is unnecessary for the tutorial
calculations. The small route-and-fiber fingerprint used here is not the
192-feature V2.1 representation or its learned codebooks.

## Tutorial

The [tutorial](docs/tutorial/index.md) starts from seven entry points: the
language of mechanisms on quantum carriers, memory in materials (twelve
modules, from a first memory card to one mechanism derived in models from
different fields and the return to a turning point of a slow drive), and the
return of an output to its set point after a step of an input, the functions of an
input history that a driven body represents, the quantum write of a parametric
oscillator swept through its threshold, the inheritance of an order by daughters
born below a critical size, and the collective decisions of populations. Further reading paths cover the construction from specified
equations (an Itô correction, an interacting spin), paper collections, and the
evaluation of the code. Worked calculations include an input, the expected
output, a change to try, and the functions and tests responsible for the
result.

## Citation

FieldBridge is described in

```bibtex
@article{baulin2026constructing,
  title         = {Constructing physical mechanisms with artificial intelligence},
  author        = {Baulin, Vladimir A. and Cook, Austin and Rahman, Shagor},
  year          = {2026},
  eprint        = {2611.31653},
  archivePrefix = {arXiv},
  primaryClass  = {cs.AI}
}
```

Studies that use it as examples:

| Paper | Subject | In this repository |
|---|---|---|
| V. A. Baulin, *Principles of Material Memory*, [arXiv:2611.29774](https://arxiv.org/abs/2611.29774) | Memory cards, writes and laws of loss across materials | [examples/memory/](examples/memory/), [catalog of materials](docs/materials.md) |
| V. A. Baulin, *A disordered colloidal layer stores, rewrites and orders hidden memories*, [arXiv:2610.19090](https://arxiv.org/abs/2610.19090) | Memories written into a colloidal layer | [colloid_patch.json](examples/memory/colloid_patch.json), [dipole_patch.json](examples/memory/dipole_patch.json) |
| V. A. Baulin, *A frustrated ring of convection cells in water stores a position and computes with it*, [arXiv:2612.13927](https://arxiv.org/abs/2612.13927) | A ring of convection cells as a memory | [convection_roll.json](examples/memory/convection_roll.json) |

## Repositories and implementation

[MorphWiki](https://github.com/synthetix-institute/morphwiki) organizes a
field's explanations, equations and source evidence, and packages these
calculations as a companion to its quantum book. Both repositories are
standalone.

| Code | Responsibility |
| --- | --- |
| [memory/](fieldbridge/memory/) | Material specifications, structural predictions, memory cards, transfer, co-discovery and the contribution checks |
| [quantum/](fieldbridge/quantum/) | The language of mechanisms on quantum carriers: detachment, attachment and co-discovery |
| [regulation/](fieldbridge/regulation/) | Return to a set point: static gains, clamps, integrators, step responses and certificates |
| [heredity/](fieldbridge/heredity/) | Inheritance through a threshold: bodies that grow and divide (equations, fields on cells, elastic chains), the threshold and its reduction, the law and lineages |
| [decision/](fieldbridge/decision/) | Collective decisions of populations: limit-cycle units reduced to phases (the onset and growth of synchrony), collectives with a noise that falls as 1/N and diverse units (the swept write and the frozen bias of a sample), the passage from a seed after a step |
| [computation/](fieldbridge/computation/) | Computation by a driven body: specifications (equations or networks of springs), local linear response and symmetry, grid/quadrature capacities from the driven Markov chain, the capacity estimator |
| [core/](fieldbridge/core/) | Provenance and writing of reports for the families added after memory and quantum; the list of module families mounted on the command line |
| [site_registry.py](fieldbridge/site_registry.py), [site_data.py](fieldbridge/site_data.py), [web/](fieldbridge/web/) | The web page: realizations, the checked changes between them, and the browser engines |
| [routes.py](fieldbridge/routes.py), [extract.py](fieldbridge/extract.py) | Textual cues and heuristic mechanism descriptions |
| [search.py](fieldbridge/search.py), [database.py](fieldbridge/database.py) | Loading and ranking records; target examples |
| [constructor.py](fieldbridge/constructor.py) | Proposals, or the calculation adapter |
| [calculation_adapter.py](fieldbridge/calculation_adapter.py) | Binding a retrieved source to a correspondence |
| [verification.py](fieldbridge/verification.py) | Coefficients, residuals and quantum closure |
| [pdf_sparse_builder.py](fieldbridge/pdf_sparse_builder.py) | Source-indexed field packs |
| [zero_shot.py](fieldbridge/zero_shot.py), [continuation.py](fieldbridge/continuation.py) | Evaluation of retrieval and written-sequence prediction |

## Tests

```bash
python3 -m pip install -e '.[construction,memory]' pytest
python3 -B -m pytest -q -p no:cacheprovider
```

The tests also run `memory check` on every material specification, so a
specification with placeholders or without a source does not pass.

[PolyForm Noncommercial License 1.0.0](LICENSE): free for research, teaching and other non-commercial use; commercial use
needs a separate license. The third-party molecular structures named in
[yamaki_geometries.py](examples/ptsb/molecules/yamaki_geometries.py) keep the license stated there. Developed within the
[Synthetix Institute](https://synthetix.institute).
