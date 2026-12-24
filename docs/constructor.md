# The constructor: from a structural rule to a prediction

FieldBridge states structural rules: a property of a material follows from the signs or the algebra of its
equations. A rule on its own classifies. The constructor turns a rule into a measurement and a prediction in four
steps, the same for every rule.

1. **Index.** Count the smallest edit of the material that makes the rule's hypothesis hold: edges whose signs
   must change, writes that must be removed from a node, couplings that must be cut. The index is zero when the
   hypothesis holds and grows with the distance from it.
2. **Reference.** Build the material with that edit, keeping everything else: the graph, the magnitudes, the
   fields, the thresholds, the writes. Where the minimal edit is not unique, build the unique reference that
   removes the whole effect instead (every coupling cooperative; every coupling removed) and keep the minimal edit
   as a second comparison.
3. **Excess.** Measure the same quantity on the material and on its reference. The difference is the consequence
   of the violated rule in a unit an experiment can compare: bits, a failure rate, a number of distinguishable
   states.
4. **Law and prediction.** Measure the excess over an ensemble to get the typical value as a function of the
   index, then name the published systems in which the index is not zero and the excess has not been measured.

Three rules are implemented this way, and the write point as a construction.

## Return to a turning point (rule R8)

Hysterons under a scalar drive return to every turning point when the signed network of couplings with the drive
as a node is balanced. Index: the frustration index F of that network. Reference: the ferromagnetic reference, every
coupling positive and every element driven upward, unique; the balanced counterpart, the F unsatisfiable edges
reversed, as the minimal edit. Excess: the number of distinguishable states, the deep memory and the failures of the
exact return test, measured by exhaustive enumeration of the transition graph. Law, from the sequence-memory study
on random networks of up to 64 elements: the gain over the reference is about 0.11 to 0.17 bit per unsatisfiable
edge above a threshold that grows with the degree, almost all of the added states need three or more reversals of
the drive, and the first switching fields of a descending sweep identify them.

```bash
python3 -B -m fieldbridge memory counterpart examples/counterpart/frustrated_network.json --out-dir out/counterpart
python3 -B -m fieldbridge memory predictions examples/memory/hysterons --out-dir out/memory_predictions
```

`examples/counterpart/platforms_R8.md` lists eight published platforms, what each paper measured and what the rule
asks to measure. The rule is sufficient and not necessary: antiferromagnetic chains of 12 elements return exactly in
three of four cases with F = 6, gaining states over the reference without deep memory, because a chain has no
avalanches to lock; the return test, not the gain, decides whether a memory is beyond return-point.

## The order of writes (the holonomy rule)

Two writes leave a record of their order only where they fail to commute on the coordinates that retain the
state; non-commutation is necessary and not sufficient, since a device that overwrites records only the last
write. Material: bistable coordinates coupled through the Laplacian of a graph, written by force pulses on supports
and released. Index: the smallest number of edits, writes removed from a node or couplings cut, after which every
write acts on an independent component and all writes commute, H. Reference: the uncoupled network with the same
writes, in which each element records the last write that moved it, unique. Excess: the number of distinct final
states over all orders of the writes and the split, the number of last writes after which the final state still
depends on the earlier order. Law, from the composition census over every connected graph with three to seven
nodes: with attractive couplings the share of graphs that record the order falls from 91 % for trees to 16 % for
dense graphs, with antiferromagnetic couplings it is 26 to 27 % for trees, sparse and medium graphs and 63 % for
dense ones.

```bash
python3 -B -m fieldbridge memory order examples/counterpart/order/ring8.json --out-dir out/order
python3 -B -m fieldbridge memory predictions examples/counterpart/order --out-dir out/order_predictions
```

The four examples under `examples/counterpart/order/` show the measurement. The ring of eight (writes on five nodes,
coupling 0.13) reproduces the census control state for state: four distinct final states over the six orders and the
order retained after each of the three last writes, with the uncoupled reference at four states and two retained
orders, so the ring's record is that of its elements. The star of seven with attractive couplings records the order
(four states, three retained, one bit over its reference). The complete graph of six with attractive couplings ends
every order in the same state: consensus erases the order and the last write, one bit below the reference. The same
graph with antiferromagnetic couplings keeps all six orders apart, 1.6 bits over the reference. The index H is 10 to
12 edits in each case; it says that a record is possible, and the couplings' sign decides whether it is kept.

With `"material": "equations"` the material is a network given by its drift equations (a specification of kind
`equations`, inline or a path): every node names its variables, a readout variable, a control parameter and a bias
parameter, and the couplings are the parameters that the reference sets to zero. A write either ramps the control of
its support from rest through the write point with the bias of its sign (a pump ramp, the anneal of one qubit: the
initialization or readout of one node after another) or, with every control at work, applies a bias pulse of its sign
(a flux pulse). The graph of the index is read from the equations; a node at rest holds no state and reads 0. With
`noise` the same protocol is integrated with the network's noise, and the record is the capacity of the channel from
the order to the final pattern, with a permutation test against the hypothesis that the order is not recorded.

```bash
python3 -B -m fieldbridge memory order SPEC.json --out-dir out/order_equations   # --deterministic skips the noise
```

## The write point (construction and verification)

A write needs a point along the control where the stable state loses stability. The counterpart holds the control
short of that point: `write_point_counterpart` cuts the control's range by a margin on the side of the write point,
and `write_point_check` verifies that the derivation of the symmetric write finds write points on the realization and
none on the counterpart. The excess is the selection probability of the written state, the law constant that
`codiscover` measures on the realization, against one half on the counterpart; that measurement uses the existing
`memory codiscover` command on both specifications.

## The write rules over a directory of drift specifications

`memory predictions DIRECTORY` applies the rules to every specification of the directory (its subfolders with
`--recursive`). For hysteron networks it is rule
R8, for bistable networks of kind `order` the holonomy of the writes, and for drift equations and networks (kind
`equations` or `network`) the three write targets of `memory codiscover`: the symmetric write, the threshold write
and phase locking, each derived under a time budget (`--budget`, 120 s by default), with the law constant where the
law is checked. Where the symmetric write is obstructed, the completion rung of `memory complete` runs on the same
specification: it keeps what the obstruction names (a second parameter that cancels a bias, the full critical space,
the next order, the distant branch) and derives the law of the completed model with its certificate. Where the
certificate deviates, a hold at the end value of the control tells an equilibrium write (the noise exchanges the
choice between shallow written states) from a failure in the nonlinear stage. The law of a sweep through a cusp found by
the second parameter is refused when the sweep is not a pitchfork; with `--curvature`, `memory complete` also finds the curvature
of the sweep at which its intrinsic offset vanishes (tutorial Module 15). The report lists, per specification,
the status of each target and the completion with its law, class, response constant and offset; `--workers` runs
the specifications in parallel processes.

The coefficients of the reduced drift at a write point are not fitted. `analysis.series_reduction` closes the centre
manifold of the critical direction order by order at the point, to order 7, in the truncated-series arithmetic of
`memory/series.py`, which runs through the compiled drift, and the kind of the write point is read from that series. It
covers one critical direction and every function of a specification; several critical directions, and a drift without a
power series at the point (`abs` at a kink), are reported as not covered in `nf["series"]`, and the kind is then read from
the cubic fitted on the window, which is kept beside the series as `nf["fit"]`. The coefficient $a_2$ does not depend on
the coordinate along the slow manifold, and $a_3$ does not where $a_2$ vanishes; at a fold, $a_3$ is that of the
coordinate $s = w \cdot (x - q)$ and is not an invariant of the write point.

Where several directions become critical together, `analysis.critical_plane` eliminates only the directions that relax
and takes the quadratic and cubic terms along every direction of the critical space. `nf["a2"]` is then the largest
quadratic coefficient over the directions, and `nf["a3"]` the cubic coefficient of largest magnitude, neither of which
depends on the basis; `nf["critical_plane"]` gives the range of the cubic coefficient. A cubic that vanishes in every
direction is reported as such, with the order and the coefficient of the leading term, and `nf["a3"]` is then zero. The
noise at which `memory complete` derives a law is set from this coefficient (tutorial Module 13).

The first set run this way is the thirty-one elements of quantum-computing hardware written as semiclassical drift
equations in [examples/quantum/semiclassical](../examples/quantum/semiclassical/README.md). Their records
(`memory record`, below) are kept in [docs/records/quantum_semiclassical.jsonl](records/quantum_semiclassical.jsonl), and
the table of their write targets and completions, read off the records by `memory record --from-records`, in
[docs/predictions/quantum_semiclassical.md](predictions/quantum_semiclassical.md).

## The directions that take part in a write

The continuation counts the directions that become critical together at a write point to its own resolution. A write
swept at rate r makes its choice over a time of order 1/sqrt(r) around the crossing, so a direction whose rate at the
point is below sqrt(r) relaxes less than once while the choice is made and takes part in it, whether or not the
continuation counts it as critical. The record keeps the eight slowest rates at every write point and the rate of the
slowest direction that is not critical (the splitting of the critical rates), and the completion rung runs its linear
stage and outcome map in the directions that take part (`dynamical_critical_dimension`), with a note `slow_modes` when
these exceed the critical ones. Found on the rf-SQUID triangle: a weak asymmetry of one bond splits the two critical
rates by 0.018 against sqrt(r) = 0.14, the swept write then responds to the bias with about half the constant of the
one-dimensional law, and the two-dimensional linear stage with the outcome map is the law that describes it.

The linear stage of the completion is taken about the state the sweep really follows. Along the directions that relax, that state is the deterministic flow of the drift. Along the directions that cross, it is the unwritten branch, followed by Newton from a secant predictor through the crossing, so that it does not slide onto a written state where the Jacobian is singular. The hold along the crossing directions begins 1.5 passage times before the crossing. A constant lag only delays the crossing. A lag that changes along the sweep changes the rate at which the critical rate grows, and the constant of the swept write scales as that rate to the power -1/4. In the coherent Ising machine of two oscillators the critical rate grows 19 % below the declared rate at r = 0.02, and the constant is about 1.40. The record reports both numbers as `lag_at_crossing` and `rate_at_crossing`.

The moments are stepped to second order. The forcing of a moving branch enters the mean once: the outcome map takes out of a sample the part of the forcing that falls after the mapping time, since the drift applies it again on the way forward.

A sweep starts on the unwritten branch, followed back from the write point, wherever that branch is stable at the start. A sweep whose start lies on another stable state never comes to the write point, and it is reported as such, with no law. A start that does not relax at all is also reported.

The stable states at the end of the sweep, among which the write chooses, are searched for in two ways. Damped Newton runs
from the states that the sweep reaches and from 40 random states, and then from the ends of noise-free relaxations of
further random states, 40 at a time, until every known state has been reached ten times (at most 320 relaxations). Newton
alone prefers saddles where they are many: on the rf-SQUID triangle at β = 1.5, 2 of 300 Newton searches end at one of the
eight stable states, while 60 relaxations reach all of them. The final states of the full dynamics are checked as well. If
Newton from one of them converges to a stable state that is not in the list and lies nearer to it than every listed one, this
state is added, the law is derived again with the complete list, and `states_found_from_trajectories` counts such states.

The class of a completed write reads the hold first: a choice that the noise exchanges during a hold is an equilibrium write, even where the law agrees with its certificate.

The outcome map of the completion starts one e-fold after the crossing (the mapping time). In two or more directions
the Gaussian of the linear stage is carried back to that time by the linear propagator of the critical space, so that
each sample has there the size and the direction the linear stage gives it, and its direction keeps turning toward the
fastest mode for as long as the dynamics is linear. In any number of directions two regimes follow, told apart by the
pulled-back spread against the written amplitude at the mapping time (`map_regime`, `spread_at_map`,
`written_amplitude_at_map`). Where the spread is still a small fraction of that amplitude, the full nonlinear drift
carries each sample forward and stops the turning at its own saturation. Where the deviation has already reached the
written amplitude, as it has for every pitchfork under the noise rule of the rung, the choice is made there, and each
sample goes to the written state nearest in direction: the sector law of the critical space at the mapping time
(`sector_law`, `sector_certified`), in one direction the sign of the sample. A flow from samples of that size does not
keep the sign: on the phase-locked oscillator, with a spread four times the amplitude, it crosses along the Kerr
rotation to the other state, 60 % of the samples above two written amplitudes and none below, and reads a response of
0.79 at a bias of one noise floor where the full dynamics gives 1.29. In one direction the flow, where it is the map,
therefore starts from samples rescaled to a small size, which keeps the sign (at a quarter of that Kerr rate, where no
written amplitude is defined at the mapping time, the unscaled flow read 1.18 at two floors against 1.34). Written
states in the same direction from the unwritten one have no sector law, and the flow is the map there (past a fold
with a slow second direction, on the rf-SQUID phase qubit with a damping of 0.1, the sector law gave a deviation of 1.0
from the full dynamics and the flow none). On populations of two, three and four pitchforks coupled at a third of the passage
scale this law holds to a few percent, where the sector law read at the end of the linear stage misses by a tenth
(the slow modes decay for another three e-folds there) and a flow from samples rescaled to a small size misses by a
quarter (it lengthens the nonlinear stage). On the frustrated triangles with one asymmetric part the law holds where the
splitting of the critical rates is smallest (the coherent Ising machine, splitting below 0.015, three to four errors)
and deviates by six to twenty-five errors on the rf-SQUID parts (splitting 0.017 to 0.09), where the pulled-back spread
is between a quarter and two thirds of the written amplitude at the mapping time and the direction still turns during
the nonlinear stage: that intermediate regime has no law yet, and the rung reports it as the nonlinear stage. The window of the sweep ends four scaled times after
the crossing, and at very weak noise (Gamma below about 1.4e-4) the fluctuation has not saturated by then. In two or more
directions the rung then runs the sweep one scaled time past the saturation time, which it reports as
`sweep_extended_for_saturation`. Where more than 5% of the final states are still at the unwritten state, `unsettled_at_end`
is set, the class says so and nothing is certified: their labels come from where the noise left them, and a law and a
certificate can agree on such labels while both are wrong. `unsettled_in` gives the fraction for the samples of the law and
for the trajectories of the full dynamics separately: where the outcome map is a flow without noise, samples near the
unwritten state leave it more slowly than the trajectories do.

The full dynamics of the certificate are integrated by the Euler-Maruyama scheme. This scheme amplifies a fast rotation, and
where the rotation becomes faster with the amplitude, as under a Kerr shift, a large fluctuation can diverge although the
model keeps it bounded. Where more than 1 % of the trajectories of one bias diverge, all biases are integrated again by
Heun's scheme, and the step is halved until the probabilities no longer change (by more than four standard errors and more
than 0.02). The amplification can also weaken the damping of a written state without a divergence. The program therefore
follows every stable state back along the sweep, and where the Euler-Maruyama step would remove more than 10 % of its
damping, the full dynamics are integrated by Heun's scheme from the start. `certificate_scheme` gives the reason for the
change of scheme, the step, the largest change under the last halving and the fraction that still diverged. The noise of every specification is one constant number, so that both schemes converge to the same solution. A
bias at which more than 1 % still diverge, or at which the probabilities keep changing, is not a test of the law. Its
deviation is not given and `not_tested` states the reason. `certified` is then null, unless another bias contradicts the
law. The check of the law constant follows the same rule: a trajectory that diverged is not counted as a wrong choice, and
the constant is not measured where more than 1 % are lost.

The certificate compares probabilities with a tolerance of 0.02, so that it cannot test a law whose response is close to
zero: at a constant of 0.04 every probability lies within 0.02 of one half. The rung has no such law. The linear stage
with this map gives the constant of the pitchfork at a bias of one noise floor, a probability of 0.84, and where the full
dynamics lose that response the difference is far above the tolerance and the hold names the class. On the Kerr-cat qubit
the law is 1.30 and the full dynamics 0.12, with 50 % of the trajectories changing state during a hold: an equilibrium
write. No separate test near zero response is therefore applied. A future law that can predict such a response needs one.

## The record of a specification

`memory record PATH` writes, for a drift specification or a directory of them, every quantity the rules measure, in one
schema (`fieldbridge-record/1`, [docs/DATA_MODEL.md](DATA_MODEL.md)): the three write targets with their law constants;
the write points along the control with their normal forms, obstructions and the completion a rung would make; the
completion rung at every write point with its law, certificate, write class after a hold (linear-stage write,
equilibrium write, nonlinear stage) and the fraction of states that change during the hold, which is the retention;
and, for a realization without a stable state, the kind of motion (chaotic, cycle, quasi-periodic, drift, converges,
unbounded) with the laws of chaotic loss and blow-up where they apply. Each step runs in a process of its own under a
wall-clock limit (`--budget`, `--completion-budget`, `--attractor-budget`), so that a slow or failing step costs its own
entry and not the record; `--steps` restricts a run to some steps, `--workers` records several specifications at a
time. The outputs are `records.json`, `records.jsonl`, `records.md` and the table of the write targets and completions
(`predictions.md`, `predictions.json`), which is a view of the records; `memory record --from-records FILE` writes that
table from an existing records file without a derivation.

## Audit of a derived law

`memory audit SPEC` derives the symmetric write of a specification with its law and then asks, for each assumption
that the derivation does not test, what error would follow if the assumption failed, and runs the one test that
decides it. Six checks are implemented: the class of the reduced equation read on half the window; the law
measured with the bias toward either state, so that an offset of the write separates from the response; the noise
ratio at the element's own noise, where the constant is c(Γ) of the noise-ratio law rather than π^(1/4); the law
measured again with half the time step; for a semiclassical description of a quantum element, the number of quanta
that separate the written states from the unwritten one (below ten the description is not reliable); and the signs of
the control and of a second parameter at the write point against their published values; a parameter defined modulo
2π, such as an external flux phase that a shift of the loop's phase compensates, is compared at its value nearest the
published one. Each check ends as confirmed, qualified (the law holds under a stated condition, such as a range of
sweep rates), refuted, not applicable or not testable. The verdict is "ready for review" when no error is confirmed and
the law was measured: the law then goes to a person or to the literature, and the audit does not certify it. A write
whose law was not measured is "not testable".

```bash
python3 -B -m fieldbridge memory audit examples/memory/pitchfork.json --out-dir out/audit_pitchfork
```

On the canonical pitchfork the audit finds no error and one condition (π^(1/4) applies at its own noise for sweeps
faster than 0.08); on the cusp of a driven Kerr resonator it confirms the offset of a straight sweep and that the
written states are a few quanta apart; on a model written only at a negative rate it confirms the sign error.

## Changes of a specification and the closure of their pairs

`memory changes SPEC` changes one part of a drift specification at a time and lets the write rules judge the result
([tutorial Module 14](tutorial/34_memory_changes.md)). Four kinds of change are applied: one additive term of one
equation removed; another parameter made the control and swept from a quarter to four times its value; the range of
the control extended by ten times its width below it, above it or on both sides; and, with `--donor`, one term of a
donor specification added to the equation in the same position, in the specification's own variables, with the
donor's parameters set to one and a new coefficient. A changed specification is kept only when its states stay
bounded: short integrations from large amplitude, with the control at both ends of its range, must not run away or
still be growing at the end. The test rejects a loss rate made negative and a saturating term removed, and keeps a
widened detuning; it integrates because a static radial test fails both ways (a Kerr oscillator above threshold has
an outward radial drift and is bounded by its rotation; a frustrated triangle without one cubic term has an inward
drift on average over directions and runs away along one axis).

Each kept specification is derived for the symmetric and the threshold write, every derivation in a child process of
its own under a wall-clock limit (`--budget`), so that an exception inside a solver's callback costs one derivation
and not the run. A change is a step when it reaches a write the specification does not reach, or changes the class of
the reason why a derivation stops (a one-sided write, several critical directions, a vanishing cubic term, a distant
branch, an oscillation). With `--pairs`, the first changes are combined with every change of the changed
specification, and a pair is tested for closure: it closes when its outcome equals the outcome of the specification or
of a single change, or combines classes that single changes produce, and it is open when it reaches a write that no
single change reaches or a class that no single change produces. On the quantum-computing elements the open pairs
were of three kinds: a second control that the specification did not declare (the detuning of a Kerr oscillator,
swept past the parametric threshold), a lifted degeneracy (unequal losses on a frustrated triangle), and changes
without a physical realization, which the boundedness test now rejects. The first two are known physics; the changes
locate where a mechanism appears and do not decide whether it is new.

```bash
python3 -B -m fieldbridge memory changes examples/quantum/semiclassical/kpo_pair.json --pairs --out-dir out/changes_kpo
python3 -B -m fieldbridge memory changes examples/memory/pitchfork.json --donor examples/memory/laser.json --out-dir out/changes_pitchfork
```

## The frequencies of an observable (the closure rule)

Under a Hamiltonian the expectation of an observable moves inside the closure of the observable, the smallest space
of operators that contains it and is invariant under the commutator with the Hamiltonian (tutorial Module 24, §6).
The generator of that closure has pairs of eigenvalues ±iω, and these ω are the only frequencies the signal can show
from any prepared state. The rule is sufficient and not necessary: a frequency of the closure appears with the
amplitude the prepared state gives it, which can be zero. Index: the smallest number of terms of the Hamiltonian, as
the specification writes them, whose removal leaves a closure of two or three operators with a rotation frame.
Reference: the Hamiltonian without those terms, the closed counterpart, which rotates with one frequency and follows
the Rabi law. Excess, from a top eigenstate of the observable: the spread of the signal's lines, the weighted
standard deviation of its Bohr frequencies, which the counterpart's single line lacks; the shift of their weighted
mean from the counterpart's frequency; the weight outside the line that continues the counterpart's rotation; and
the closure frequencies the prepared state leaves silent. For a realization of index 0 the excess is the amplitude
offset of the signal from sin²θ, zero when the prepared state lies along the observable in the closure. Comparison:
with the removed terms scaled by λ the spread falls as λ^p; p = 1 when the terms split the frequency at first order.

```bash
python3 -B -m fieldbridge quantum closure --out-dir out/closure
python3 -B -m fieldbridge memory predictions examples/quantum --out-dir out/quantum_predictions
```

Over the thirteen quantum examples and controls every line of every signal lies in the closure spectrum. Eight
realizations rotate (index 0). The nitrogen-vacancy centre has a closure of seven operators with three frequencies;
removing the anisotropy D J_z² leaves a rotation at the Larmor rate, and the signal's three lines spread over 6.5
times that rate, falling as λ^0.9 when the anisotropy is scaled down. The Bose–Josephson junction with interaction
has a closure of 21 operators and ten frequencies; removing the interaction leaves the Josephson rotation, and the
ten lines spread over 0.31 of its frequency. The exchange chain of Module 14 and the control with a field on both
spins have index 1 with two lines each; two nuclear spins of different species need both Zeeman terms removed
(index 2). The control with a weighted observable has index 0 and one line, with an amplitude offset of 0.10: the
rule's necessary direction fails there, as the language reports.

`fieldbridge.memory.counterpart.RULES` lists the four rules with their indices, constructions, excesses and commands.

## What the constructor does not do

It does not establish that a model describes a physical system, and it does not establish novelty; both need a
comparison with experiment and with the literature. The ensemble laws are typical values in the ensembles in which
they were measured, and the reports quote them as comparisons, never as predictions for a lattice or a designed
network. A positive index makes the consequence possible; the measurement decides.
