# Module 15. Mechanisms of quantum-computing hardware

**Learning objectives.** After this module you can

1. describe an element of quantum-computing hardware by the classical image of its Lindbladian, with the noise of
   its vacuum;
2. read which known laws of the memory language the hardware carries and where a derivation stops;
3. derive the law at an obstruction with `memory complete`, and read the intrinsic offset of a sweep through a cusp
   and the write into a critical plane;
4. find with `memory changes` which term of a device makes its mechanism.

**Prerequisites.** [Module 9](23_memory_codiscovery.md), [Module 10](25_memory_threshold_write.md),
[Module 13](33_memory_noise_ratio.md) and [Module 14](34_memory_changes.md); the
[quantum write](30_quantum_write.md) for the exact dynamics of one oscillator.
**Time.** About 45 minutes of reading; the full survey of the 31 models takes about 29 core-hours, 12 of them for one model.

## 1. The question

Quantum computers are built from driven, damped and nonlinear elements: resonators that measure qubits, parametric
oscillators, flux and phase qubits, trapped ions, Rydberg ensembles, optomechanical and magnonic elements. Many of them are
operated by sweeping a drive through an instability, so that a weak signal, often the state of a qubit, decides
which of two states the element ends in. Which mechanisms of the memory language does this hardware carry, and
which laws appear where a derivation stops?

## 2. The elements and their models

The elements were not chosen by hand. A census of reviews of superconducting, semiconductor, trapped-ion,
neutral-atom, photonic and optomechanical platforms lists 60 hardware elements (`examples/quantum/semiclassical/survey/census.json`). Of
these, 21 have a classical write, 15 have one in part, and 24 have none: gates, error-correcting codes and linear
amplifiers store or process information without a write. A search of the abstracts of quantum-computing papers added
two classes that the reviews omit, cavity magnonics and spin ensembles in a cavity. Every element ends as a model, as
a gap with its reason (equations not in the sources, a rate model, a chaotic image, a running state), or as an
element without a classical write.

Each of the 31 models in `examples/quantum/semiclassical/` is the classical image of the element's Lindbladian: the equations of
the mean field, with the noise of the vacuum of each loss channel, $D = \kappa(2\bar n + 1)/8$ per quadrature, and
the parameters of the source named in its provenance. The image holds when the stored states contain many photons;
it leaves out the quantum dynamics of a few photons, which [the quantum write](30_quantum_write.md) computes for one
oscillator.

## 3. Running the survey

```bash
python3 -B examples/quantum/semiclassical/survey/survey.py examples/quantum/semiclassical/jba_resonator.json --out results/hardware
python3 -B examples/quantum/semiclassical/survey/report.py --results results/hardware
```

For each model, `survey.py` runs the three derivations of Modules 9–11 with their law constants
(`memory codiscover`), the law at every obstruction (`memory complete`, with 8 000 samples of the linear stage and a
certificate of 4 000 trajectories per bias), and the single changes of Module 14 (`memory changes`). Each of the
three derivations can be stopped after a time limit and is then recorded as not derived. The results of the full survey are
saved in [examples/quantum/semiclassical/survey/results](../../examples/quantum/semiclassical/survey/results), each with the stamp of the code that
produced it (they were computed with the default limit of 300 s per change and no limit per derivation,
`--derive-budget 0`, where the default is 2 hours; about 29 core-hours in all, 12 of them for the bistable
optomechanical element), and `report.py` collects them into [REPORT.md](../../examples/quantum/semiclassical/survey/REPORT.md), whose table this module reads. The
[records](../records/quantum_semiclassical.md) of `memory record` measure the same quantities at another seed, and the laws at the obstructions with
fewer trajectories; this module says so where they are the source. The records date from November 2026, before the
search for write points was corrected, and five of the 31 records together lack seven write points that the survey now
has: the two at $a = 0.7$ of the coherent-Ising triangle and the two at $\beta = 1.177$ of the rf-SQUID triangle
(section 5), and one fold each of fluxonium, the phase qubit and the spin ensemble. Each step is also a command of its
own:

```bash
python3 -m fieldbridge memory codiscover examples/quantum/semiclassical/jba_resonator.json --target threshold-write --out-dir results/jba
python3 -m fieldbridge memory complete examples/quantum/semiclassical/jba_resonator.json --out-dir results/jba_complete
python3 -m fieldbridge memory changes examples/quantum/semiclassical/cim_triangle.json --out-dir results/cim_changes
```

## 4. Known laws carried to the hardware

In most models a derivation of Modules 9–11 reaches its mechanism, and the law carries its constant. The symmetric
write is reached in 19 of the 31 models. In 14 of them its constant lies within three standard errors or 3 % of
$\pi^{1/4}$, among them the persistent-current flux qubit, the rf-SQUID annealer qubit, the quantum flux parametron
latch and the SNAIL parametric oscillator. These constants carry standard errors of 0.11 to 0.21 at the default 400
trajectories and 8 replicates, so the count cannot see a deviation of a few per cent. The driven trapped ion gives
$0.90 \pm 0.14$ at the seed of the survey and lies outside the count; ten seeds give a mean of 1.34 with a scatter of 0.20,
and the seed of the survey gives the lowest of the ten. The threshold write is reached
in 23 models, and in 20 of them the derivation measures the Airy constant $1.019$. Two of the other three, the
Kerr-cat qubit and the triangle of Kerr parametric oscillators, carry that constant in the records: the
derivation starts from a random state, and from some starts the branch of its slowest sweep does not end at the fold.
In the third, the Jaynes-Cummings resonator at high power, no stable state exists at the start of that sweep.

Phase locking is reached in the three self-sustained oscillators: the trapped-ion phonon laser, the quantum van der
Pol oscillator and the optomechanical self-oscillator. The first two have the half-width $1.000$. In the third the
fit is not a measurement, because the slip frequency outside the locking range cannot be read and the fitted centre
lies outside the range, and no constant is recorded. The phase-locking derivations of the driven Jaynes-Cummings
resonator at high power and of the spin ensemble were run without the limit (`--derive-budget 0`), and both find no
oscillation at any of their 11 drive strengths. At a strong drive the stable state of both is a fast spiral, and the
error of the integration keeps the drift above the threshold that marks a settled state; the search for a cycle
therefore also tests for a stable state next to the end of each stretch of integration. With that test the spin
ensemble takes 9 minutes instead of 5 hours on the shared machine, and the resonator 3 hours instead of 20, the time
its stiff integration at a strong drive takes.

These results are expected. A universal law returns its constant on every carrier whose dynamics reduce to its
normal form; what the survey adds is the device's own scales, which set how weak a signal the element can write.

The law record (`docs/site/law_constants.json`), with 25,600 trajectories, resolves the symmetric write to about 0.015.
Fourteen of the 15 models stay within 2.4 standard errors of $\pi^{1/4}$ there. The largest of these deviations is that
of fluxonium, $1.298 \pm 0.014$; four more runs bring its mean to $1.314 \pm 0.007$, against 1.325 from the linear
stage of a phase particle, whose noise acts on the phase as well as on its velocity. The fifteenth model is the
dissipative cat qubit, at $1.217 \pm 0.017$. The quadrature that its write does not choose relaxes at 0.05 at the
write point, more slowly than $\sqrt{r} = 0.14$, and it loses stability itself 0.05 below the write point, beyond
which the sweep of the check starts. At slower sweeps the constant returns to the law: 1.24, 1.26 and 1.28 at
$r = 0.02$, 0.005 and 0.00125, and $1.325 \pm 0.014$ and $1.318 \pm 0.014$ at 0.0003 and 0.00015, once $\sqrt{r}$ is
below 0.05 ([dissipative_cat_rate.py](../../examples/quantum/semiclassical/survey/dissipative_cat_rate.py)).

The check starts every element from rest, with the bias and the noise on, and a weakly damped element then rings. A
phase particle with the damping $\gamma = 0.2$ of the rf-SQUID phase qubit rings for a time $2/\gamma = 10$, which is
not short against the time $4/\sqrt{r} = 28$ before the crossing at which the check used to start. The constant then
depends on the phase of that ringing. With that start the phase qubit gave $1.307 \pm 0.006$ over seven runs, 4.2
standard errors low, and the linear stage integrated exactly from the same start gives 1.311. At $\gamma = 0.1$ the
check gave $1.154 \pm 0.008$ against 1.169 from the linear stage, a value that does not change when the noise ratio
falls from 0.05 to 0.0008. The check now waits until a ringing at the start of the sweep has decayed by six e-folds:
it starts 60 time units before the crossing for the phase qubit and 40 for fluxonium, and every other element starts
as before. The phase qubit then gives $1.333 \pm 0.014$ in the law record and $1.324 \pm 0.006$ over six further runs,
and at $\gamma = 0.1$ the check gives $1.327 \pm 0.009$. At $\gamma \geq 0.5$ the start makes no difference
([phase_qubit_start.py](../../examples/quantum/semiclassical/survey/phase_qubit_start.py)).

## 5. Laws where a derivation stops

Where a derivation stops, `memory complete` keeps what the obstruction names and derives the law of the completed
model from the sweep itself, with a certificate from the full stochastic dynamics. Four kinds of law appear.

**A sweep through a cusp writes with an offset of its own.** The driven Kerr resonator of a Josephson bifurcation
amplifier, the strongly driven transmon and the driven trapped ion lose their state at a fold: the write is
one-sided. A second
parameter (the dispersive shift, the detuning or the anharmonicity) unfolds the fold at a cusp, and a sweep through
the cusp writes symmetrically. Its response to a bias keeps the constant of the pitchfork, 1.33 to 1.39 in the full
dynamics, but the sweep also writes with an intrinsic offset, in units of the smallest bias that the noise lets the
write resolve. Two write points of an element unfold at the same cusp and give the two numbers of a row:

| Element | Offset, full dynamics | Offset, law |
| --- | ---: | ---: |
| Kerr resonator of a bifurcation amplifier | 0.79, 0.79 | 0.78, 0.79 |
| strongly driven transmon | 0.78, 0.76 | 0.76, 0.80 |
| driven trapped ion | 0.82, 0.83 | 0.78, 0.77 |

The three elements share the Kerr normal form and therefore the size of the offset and the state it favours: averaged
over the two signs of a bias of one noise floor, the state of smaller amplitude is written with probability 0.68 to
0.69 in all three. The report prints these offsets with a sign, which follows the orientation of the critical direction (its largest
component, the first of near-equal ones, is taken positive) and has no physical meaning of its own. When the resonator measures a qubit, the dispersive shift
of the qubit is the bias of this write, so the offset is a systematic error of the measurement that the shape of the
sweep must cancel. On these resonators the second quadrature relaxes slowly against the drift at the written
states, so the reduced law of one coordinate does not hold and is withdrawn; the law is the linear stage with its
outcome map, carried beyond first order in the deviation from the path of the sweep: the curvature of the drift pushes
the critical coordinate through the fluctuations, and the statistic of the write is shifted by the mean of that push
among the samples that the first order leaves undecided; without it the law put the offset
about 0.2 too far (0.98 to 1.01). With it the law is certified on all three. One order further, the push depends on where a sample is and varies among the undecided ones. The part of it that does not depend on where a sample is, a pump from a variable that does not follow the critical one, is kept whole: the probability of the write is that of a quadratic form in the first-order deviation, and with it the response to a bias depends on the strength of the bias. The part that does depend on it is expanded, and where that expansion reaches a tenth of the statistic the law says that it is not claimed. The phonon laser of a trapped ion, where a
spiral becomes a node only shortly before the crossing, is an equilibrium write: the noise exchanges its states during
the hold, and its law (response 0.68, offset 0.86 against 0.72 and 0.80) is not certified and not claimed: the terms
of the next order change its statistic by 0.18 per noise floor. Other cusps have offsets of
their own: 2.1 to 2.3 for the dynamically polarised nuclear-spin bath, where the law is certified, and 0.07 for the
Rydberg ensemble, where the law gives 0.08 in the survey and 0.11 in the record and is certified in both; with the
stationary drift of the fluctuations in place of the second-order shift it gave 0.14 and 0.18 and was not certified. The magnonic element has
an offset of 1.03 toward its state of smaller amplitude. The sweep through its cusp moves the unwritten branch by more
than the distance to the written states, so the sign of a sample is read against the branch; read from the write
point, both states lie on one side and the law wrote the same state whatever the bias. Its law gives a response of
1.28 and 1.33 at the two write points of the survey and 1.28 in the record, where the full dynamics give 1.30 and 1.24
and 1.26. Its offset is 1.04 at both write points of the survey and 1.03 in the record, against 1.04, 1.03 and 1.02 in
the full dynamics. It is certified in both.
To second order alone its offset was 0.06 to 0.09 beyond the full dynamics; the next order closes most of that at
this noise, and not at a noise four times weaker or stronger. Both of its write points along the drive are folds and unfold at the same cusp; in the
record the cusp search from the first of them found no cusp. In the bistable optomechanical element the law departs
from the full dynamics by up to 0.31: three directions relax slowly during the passage, and 15 % of the final states
have not yet left the unwritten branch at the end of the sweep, so the write is not settled there.

The spin ensemble in a microwave cavity is driven on resonance and has two folds along the drive, at $\eta = 0.157$
and $0.345$ in units of the cavity loss. A detuning of the cavity or of the spins unfolds the lower fold, and in both
cases at the same drive, $\eta = 0.373$: the stationary state depends on the two detunings in the same way when each
is measured in the relaxation rate of its own amplitude, and the cusp lies at 13.2 of these units, a cavity detuning
of 6.62 or a spin detuning of 13.2. The two folds approach each other as the detuning grows and merge at this cusp.
The survey lists it for the lower fold only, and for the cavity detuning at its mirror image, a detuning of −6.62. The
search then followed a fold only until the second parameter had changed by about four times its starting value, or by
about four units where that value is zero, as it is here, and from the upper fold it stopped before the cusp. It now
continues to a hundred of these units where no cusp has been reached, and finds the cusp at the positive detuning from
both folds. The response to a bias is that of the pitchfork, 1.25 to 1.30 in the full dynamics with
the cavity detuned and 1.29 to 1.33 with the spins detuned, but the offset is not that of the law: 0.58 to 0.61
against 0.92 to 0.96, and 0.04 to 0.08 against 0.29 to 0.34. The written states do not retain the choice, since 19 %
and 17 % of the trajectories change state during a hold at the end of the sweep, so both are equilibrium writes and
neither law is certified.

The flux-biased rf-SQUID phase qubit shows the case without an offset. Along the flux it loses a well at folds, where
$\cos\varphi = -\ell$, and it carries the threshold write there. The inductance ratio $\ell$ unfolds each fold at a
cusp at $\ell = 1$ and a flux of an odd multiple of $\pi$. The reflection of the potential about that flux makes the
sweep through the cusp a pitchfork, so the offset in the full dynamics stays at 0.04 or less, with a response of 1.30
to 1.37. The reduced law of one coordinate does not hold here: the two eigenvalues of the phase particle are complex
for all but the last 2.5 time units before the crossing, no single coordinate describes that motion, and the law is
the linear stage. It gives 1.30, 1.33 and 1.30 at the three equivalent cusps of the survey and 1.26 and 1.28 at the two
of the record, certified at all of them; the reduced law gave 0.23 at one cusp of the survey.

**The curvature of the sweep that cancels the offset.** `memory complete --curvature` curves the sweep through the
cusp, p = cusp + t d + c2 t² n with n normal to the sweep direction d in the plane of the two parameters, reads the
offset from the full dynamics at five curvatures, places its zero between the curvatures that bracket it, and refines
it by secant steps until the offset is below 0.1 or three standard errors:

```bash
python3 -m fieldbridge memory complete examples/quantum/semiclassical/jba_resonator.json --curvature --out-dir results/jba_curvature
```

For the resonator of the bifurcation amplifier the offset vanishes at c2 = −0.129 to −0.131, −0.121 to −0.123, −0.102
to −0.106, −0.070 to −0.072, and −0.018 and −0.025 for noise ratios Γ = 0.0125, 0.025, 0.05, 0.1 and 0.2 (the two
numbers are its two write points), with the response staying at 1.28 to 1.36. The curvature has a
part that does not depend on the noise, the curvature of the line on which the two written states are mirror images,
and a part that grows with the noise ratio, which compensates the drift that the quadratic term of the reduced
equation draws from the fluctuations away from the cusp. The transmon and the trapped ion are cancelled at 0.083 to
0.086 and at 0.068 to 0.074 in the coordinates of their own second parameters, and the magnon element at 0.205, where
an offset of $0.07 \pm 0.03$ remains. For the nuclear-spin bath no curvature cancels the offset: at both write points
its zero, placed at c2 = 0.46 and 0.48 by the curvatures tried, lies beyond the curvatures that the sweep can reach. The equation of this
element near the cusp differs from the Kerr form. These runs are collected in
[curvature.json](../../examples/quantum/semiclassical/survey/curvature.json).

**Frustrated triangles write into a critical plane.** Three coherent-Ising-machine nodes, three Kerr parametric
oscillators or three rf-SQUID annealer qubits on an antiferromagnetic triangle have two directions that lose
stability together. The law of the plane, the linear-stage write applied in both directions and read as the sector
in which the state lands, gives the probabilities of the frustrated configurations to within 0.026 of the full
dynamics on the coherent Ising machine and on the rf-SQUID triangle, whose eight written states include the two
configurations of equal phases (0.4 % of its trajectories change state during a hold), and to within 0.039 and 0.044 at the two upper write points of the
parametric-oscillator triangle. Only where the coherent Ising machine leaves the state of zero amplitude does the
difference stay within the statistical error, and the law is certified there; the record, at another seed, does not
certify it.

The coherent Ising machine and the rf-SQUID triangle have two more write points of this kind, at $a = 0.7$ and at
$\beta = 1.177$. The two states of equal phases are stable above them, and as the control falls through them each of
these states gives way to the frustrated configurations. There the law is not certified. In the survey it differs from
the full dynamics by 0.035 and 0.032 on the Ising machine, and by 0.26 and 0.23 on the rf-SQUID triangle, where up to
17 % and 31 % of the samples of the law or of the trajectories have not settled at the end of the sweep. These differences belong to the noise at which
the survey was run, which is not the intended one at these four write points and at the two upper ones of the
parametric-oscillator triangle. The noise is meant to give the noise ratio 0.05, and it was set from a cubic
coefficient that the program read along one direction of the critical plane while it let every other direction relax.
The second critical direction does not relax at the write point. Where the reduced equation has a quadratic term, as it
has here, this term couples the two directions, and the number read depended on the direction chosen, although the cubic
coefficient itself is the same in all of them. The two write points of the rf-SQUID triangle, which are mirror images,
were therefore computed at noise strengths that differ by a factor of 1.9. Where a triangle leaves the state of zero
amplitude the quadratic term vanishes by symmetry and does not enter the noise.

The program now takes the quadratic and the cubic term on the whole critical plane, as described in Module 13, and
mirror-image write points get the same noise. The six write points were recomputed with the settings of the survey. The
survey itself has not been repeated yet, so its results and its report still contain the earlier values.

| Write points | Cubic coefficient | Noise, survey | Noise, recomputed | $q$ | Largest difference, survey | Largest difference, recomputed |
| --- | --- | --- | --- | --- | --- | --- |
| coherent Ising machine, $a = 0.7$ | 2.5 | $3.1\times10^{-5}$ (both) | $4.0\times10^{-4}$ | 1.13 | 0.035, 0.032 | 0.16, 0.17 |
| rf-SQUID triangle, $\beta = 1.177$ | 0.59 | $1.5\times10^{-4}$, $0.8\times10^{-4}$ | $3.4\times10^{-4}$ | 0.98 | 0.26, 0.23 | 0.56, 0.55 |
| parametric oscillators, $p = 2.305$ | −67.5 | $1.2\times10^{-6}$ (both) | $1.5\times10^{-6}$ | 2.30 | 0.039, 0.044 | 0.034, 0.038 |

The law is certified at none of the six. The ratio $q$ of Module 13 is about one or larger, so the quadratic term acts
no later than the cubic one, and it prefers some configurations to others. The state that loses stability has three
equal phases, and the quadratic term favours the three configurations in which one element is reversed over the three in
which two are. On the rf-SQUID triangle the full dynamics reach each configuration of the first kind with a probability
of 0.29 and each of the second kind with 0.04, averaged over the biases, and these numbers are now the same at both
write points. The law gives the second kind 42 % of the outcomes in all, and the full dynamics 12 %. On the Ising
machine the shares are 7 % and 0.5 %. The preference is therefore stronger than the law of the linear stage
contains, and it shows more clearly at the corrected noise, which is larger. On the parametric-oscillator triangle only
three of the six configurations occur, in the law as in the full dynamics. The written states of this triangle turn twelve
times faster than they relax, and the Euler-Maruyama step would remove 18 % of their damping. The program now follows every
written state along the sweep and integrates by Heun's scheme where this fraction exceeds 10 %. The largest differences
are then 0.037 and 0.049, which is the same result within the statistical error.

At the first of the two write points of the rf-SQUID triangle the survey listed only five of the six frustrated
configurations, and the 4 % of the trajectories that ended in the sixth were counted in the others. The program looked for
the stable states by Newton's method from 40 random starts. This method converges to unstable states as readily as to
stable ones, and each stable state was reached from between 0 and 10 of the 40 starts. The program now also follows
random starts along the equations without noise, which lead only to stable states, and it goes on until every known
state has been reached ten times. It finds the six configurations at both write points, and the full dynamics give the
three configurations of each kind the same probability to within 0.002.

The law at these two points still has the class "not settled at the end of the sweep". This belongs to the law and not to
the missing state. At a bias of half a noise floor 8 % of the samples of the law are still near the state of zero
amplitude when the sweep ends. In the full dynamics at most about 4 % of the trajectories are, because the noise keeps
moving them. The program now reports the two fractions separately.

At the write point where the parametric-oscillator triangle leaves the state of zero amplitude, at $p = 0.5$, the
detuning of the critical modes, $\Delta + J$, is zero, and the cubic coefficient vanishes with it: the Kerr term rotates
the amplitude and does not limit it, and the leading term is of fifth order. The survey did not recognise this. It set
the noise strength, 2.26, from the small remainder that a fit leaves in place of the cubic coefficient, and it reports
that the full dynamics end in none of the six configurations. An earlier version of this module attributed that to a
resonance of the uniform mode. The cause is numerical: at such a noise the Kerr rotation is too fast for the time step,
and every trajectory of the run diverged. The detuning of the uniform mode, $\Delta - 2J = 1.5$, grows with the
amplitude, so the Kerr shift moves this mode away from resonance, and the six frustrated configurations are the only
stable states up to the end of the sweep.

The program now recognises that the cubic term vanishes in every direction and uses the noise of the material, the
vacuum noise $\kappa/8 = 0.125$. At this noise the Euler-Maruyama scheme cannot follow the trajectories: nearly all of
them diverge at the declared time step of 0.005, and up to 17 % still did at a quarter of it. The program therefore
integrates such a write point by Heun's scheme, which is of second order in the rotation, and halves the step until the
probabilities no longer change. No trajectory diverges. The states are too shallow to retain a choice: 83 % of the
trajectories change state during a hold, and the full dynamics give each of the six configurations a probability between
0.14 and 0.20, an equilibrium write. In a separate run at a bias of one noise floor, with 8000 trajectories for each of
four directions, the probabilities at the steps 0.0025 and 0.00125 differ by at most 0.007, about one standard error. If
trajectories still diverge after these steps, the program reports that the full dynamics do not test the law. At weaker
noise the law of the plane holds. At a noise strength of $10^{-4}$
(option `--noise` of `memory complete`) it agrees with the full dynamics to within 0.025 at a bias of one noise floor and 0.019 at two, fewer than 0.1 % of the
trajectories change state during the hold, and the law is certified.

**A jump to a distant branch keeps the law of the linear stage.** A parametric oscillator that measures a qubit
through its amplitude loses its state through a subcritical pitchfork and jumps to a distant branch. The choice is
made while the deviation still grows linearly, before the jump, so the response keeps the constant of the
pitchfork: 1.35 from the law and 1.32 from the full dynamics, certified. Module 13 explains why a first-order switch obeys the same law.
On the distant branch the state turns 15 times faster than it relaxes, and the Euler-Maruyama step of the survey made this
state unstable: the trajectories circled around it at a finite distance, with their choice unchanged. By Heun's scheme,
which the program now uses here, the full dynamics give 1.33 and the law is certified as before.

**Where the cubic term vanishes, the vacuum decides.** The Kerr-cat qubit at zero detuning, and the in-phase mode of
two coupled Kerr parametric oscillators, have no cubic term in the reduced equation, and the leading term is of fifth
order. The full dynamics give a response of only 0.04 and 0.09, against 1.33 for the pitchfork, and about half of the
trajectories change state during a hold at the end of the sweep (50 % in both): with the noise of the vacuum the
written states do not retain the choice. In this survey 3.5 to 4.9 % of the trajectories had diverged at these two
write points, for the numerical reason described above. Recomputed without a divergence, the responses at the same bias of one
noise floor are 0.11 and 0.05, and the classification is the same. The law keeps the pitchfork's sign rule and
gives 1.35 for the Kerr-cat qubit, so it is not certified and the class is an equilibrium write. For the pair the terms
of the next order, through the coupling to the other oscillator, change the statistic by 0.47 per noise floor: the law
gives 1.98, and it says that it is not claimed there. The
[records](../records/quantum_semiclassical.md), with fewer samples and one bias, read the same (1.30 against 0.05, and
1.95 against 0.06). Here the classical image is not enough, and the quantum dynamics decide
([the quantum write](30_quantum_write.md)).

The phase-locked parametric oscillator used to measure qubits has the same form of equations, with a vanishing cubic
term and the leading term $-5.76 \times 10^{-4}\, s^5 = -K^2 s^5/\kappa$, but with a much smaller Kerr coefficient,
K = 12 `gnl` = 0.024, and many photons. Its full dynamics keep the constant of the pitchfork at every bias (1.34, 1.33
and 1.33 at 0.5, 1 and 2 noise floors) and its states retain the choice. The law gives 1.33, 1.35 and 1.31, certified
(the record, at one bias, 1.30 against 1.27). At the mapping time the spread of the linear stage is 3.7 times the
written amplitude there: the deviation has saturated, and the sign of each sample decides. Changing `gnl` in the
specification shows where the law ends, with the settings of the survey:

| K = 12 `gnl` | 0.006 | 0.012 | 0.024 | 0.048 | 0.096 | 0.19 | 0.6 | 1.2 | 5 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Full dynamics | 1.33 | 1.34 | 1.33 | 1.33 | 1.26 | 0.90 | 0.35 | 0.19 | 0.02 |
| Law | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 |
| Certified | yes | yes | yes | yes | yes | no | no | no | no |

The law does not depend on K, since K does not enter the linear stage. From K = 0.19 the certificate rejects it and the
class is an equilibrium write, as for the Kerr-cat qubit at K = 5. Between K ≈ 0.1 and K = 5 the full dynamics lose
the response while the law keeps 1.33 to 1.35; what law the response follows there is an open question, which the
classification as an equilibrium write records and does not answer.

In all, 32 laws at obstructions are certified and 17 are derived but not certified (the distant branch of the rf-SQUID pair, an
equilibrium write, moves across the threshold of the certificate by 0.002 on one of its six rows); the remaining
write points have no cusp, a continuous family of written states (the non-degenerate parametric converter) or an
oscillation.

## 6. Single changes of the hardware

The single changes of Module 14 show which term of a device makes its mechanism. In 10 of the 31 models a single
change reaches a write the device does not have.

- Removing one coupling of a frustrated triangle (coherent Ising machine, Kerr parametric oscillators, rf-SQUID
  qubits) reaches the symmetric write: without the symmetry of the triangle the two critical directions separate, and
  the first one to lose stability does so alone.
- Removing the loss of the parametric amplifier below threshold reaches the threshold write: the amplifier is then
  above its threshold. Extending the range of the pump or sweeping the loss reaches it as well, without a change of
  the equations.
- Removing a loss term or the coupling of two Kerr parametric oscillators reaches the symmetric write that the
  vanishing cubic of the in-phase mode prevents.
- Removing one coupling term of the non-degenerate parametric converter, whose written states form a continuous
  family of phases, reaches the symmetric write: the change breaks the phase symmetry that made every phase
  equivalent, and two states remain.
- Removing the Kerr term or the pump from one equation of the parametric oscillator that measures through its
  amplitude reaches the symmetric write.

## 7. What the survey does not compute

The models are classical images. Where a device holds only a few photons, the noise of the vacuum still acts after
the linear stage and the quantum dynamics can differ from the image; the Kerr-cat qubit at zero detuning is such a
case, and [the quantum write](30_quantum_write.md) treats it exactly. The survey computes laws of writing, not the
fidelity of a measurement or the weights with which an annealer samples its ground states. A law derived at an
obstruction is a calculated statement about the model, and whether it is new is decided by the literature of the
device.

## 8. Exercises

1. Choose an element of the survey that measures a qubit and convert its law into a measurement error for a given
   dispersive shift, sweep rate and loss.
2. Remove the coupling of one edge of the Kerr-parametric-oscillator triangle with `memory changes --save`, and run
   `memory complete` on the changed model. Which of the six configurations survive as written states?
3. Add an element of your own platform as a classical image, with the vacuum noise of its loss channels, and run the
   survey on it.
