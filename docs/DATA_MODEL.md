# FieldBridge Data Model

FieldBridge has five public data objects: mechanism sheets, constructor
transfers, field packs, field adapters, and mechanism records.

## Constructor Transfer

A constructor transfer records the proposed identity change rather than only a
similarity score:

```text
I_op=(Omega, Xi; C, R, P) -> I'_op=(Omega, Xi'; C', R', P')
preserved contract
changed carrier and realization
required C/R/P attachments
candidate equations and predictions
falsifying controls and validation gates
```

The public tool reports interpretable route/fiber proxies for `Omega` and `Xi`.
It does not claim access to private learned token assignments. A structurally
complete constructor record is a testable proposal, not a validated transfer.

## Mechanism Sheet

A mechanism sheet is extracted from one paper or fragment. It is the intermediate
object used by `extract`, `compare`, and `translate`.

```text
state q
input u
boundary B
output y
candidate equations
measurements
falsifying controls
route/fiber fingerprint
```

This is intentionally smaller than a full paper parser. The public tool only needs
enough structure to compare mechanisms and produce testable translations.

## Field Pack

A field pack names how a field talks about the same operational roles.

```json
{
  "field_id": "material_intelligence",
  "label": "Material intelligence",
  "description": "...",
  "state_words": ["retained material state m(x,t)", "..."],
  "input_words": ["thermal writing protocol", "..."],
  "boundary_words": ["sample boundary B", "..."],
  "output_words": ["transport", "..."],
  "validation_words": ["no-write baseline", "..."],
  "protocol_words": ["preparation protocol", "ordered pulse sequence", "..."]
}
```

Use field packs to add a new scientific community without changing the engine.
For example, a neuroscience pack might call the state a membrane potential,
synaptic trace, latent policy, or cortical state; a patent pack might call it
an internal technical state.

## Field Adapter

A field adapter is generated from a folder of PDFs or text files. It is the
reviewable layer between the public Hyperion route grammar and a field's own
experimental language.

See [`FIELD_ADAPTERS.md`](FIELD_ADAPTERS.md) for the full corpus workflow,
review criteria, and interpretation guide.

```json
{
  "artifact_type": "fieldbridge_field_adapter",
  "field_id": "neuroscience",
  "route_profile": {"spectral_operator_route": 0.31},
  "constructor_role_profile": {
    "state_or_carrier": 0.44,
    "operator_apparatus": 0.28,
    "admissibility_logic": 0.24
  },
  "substrate_profile": {
    "coordinate_domain": 0.22,
    "probability_space": 0.19,
    "graph_topology": 0.15
  },
  "field_native_receivers": {
    "state_or_carrier": ["...evidence phrase..."],
    "operator_apparatus": ["...evidence phrase..."],
    "readout_rule": ["...evidence phrase..."]
  }
}
```

The adapter keeps two layers separate:

- constructor roles: carrier, operator, update, admissibility, readout, protocol,
  falsifier;
- substrate evidence: coordinate domain, metric manifold, inner-product space,
  phase space, probability space, graph topology, lattice, bundle/gauge space,
  configuration quotient, or stoichiometric space.

Field-specific nouns are retained as evidence phrases, not as final substrate
classes. This prevents a neuroscience, biology, or chemistry corpus from
fragmenting into many local labels when the relevant transferable substrate may
be graph topology, probability space, coordinate domain, or stoichiometric
space.

## Record of a drift specification (`fieldbridge-record/1`)

The unit the constructor judges and reports, written by `memory record PATH` for a specification or a directory
(`records.json`, `records.jsonl`, `records.md`). Every quantity the rules measure on the specification, in one schema,
assembled from six steps that run in processes of their own under time limits, so that a slow or failing step costs
its own entry and not the record.

| Key | Content |
| --- | --- |
| `schema`, `name`, `field`, `kind`, `source`, `spec_sha256` | identity of the specification |
| `carrier` | `kind` (euclid, torus, orthant) and `dimension` |
| `control`, `material` | the swept parameter with its range (null, with a `note`, when none is declared), the parameters a design can change |
| `targets` | `symmetric-write`, `threshold-write`, `phase-locking`: `status` (reached, reached after unfolding, reached by a write field, obstructed, not derived), `obstruction`, `obstruction_short`, `word`, `class`, `law_constant` {constant, stderr, expected, and for the symmetric write the intrinsic offset of the write point in probit units with its error and whether it was resolved}, `seconds` |
| `write_points` | `symmetry_order` of the drift, `stable_states_at_declared_parameters`, and `points`: for every loss or gain of stability along the control its `control_value`, `state`, `kind`, `critical_dimension`, `coefficients` of the reduced drift, `bias_along_mode`, `kappa_slope`, the `spectrum` of the eight slowest rates at the point, the `second_rate` (the rate of the slowest direction that is not critical, the splitting of the critical rates), the `critical_block_rank` of a degenerate critical mode (zero: semisimple, as an equivariant degeneracy; k minus one: nilpotent, Bogdanov-Takens), the `dynamical_critical_dimension` (the directions that take part in a write swept at the default rate: the critical ones and those with a rate below the square root of the sweep rate, which relax less than once during the passage), the `obstruction` terms and the `completion` a rung would make |
| `completion` | the completion rung at every write point: `completion` kind, `law` {status, law_kind, critical_dimension, dynamical_critical_dimension (the law's linear stage and outcome map run in that many directions; `slow_modes` says why when it exceeds the critical dimension), sweep_extended_for_saturation {from, to, saturation_time} (only where a given weak noise needed a longer sweep), states_found_from_trajectories (only where the full dynamics ended in stable states that the search had missed), unsettled_at_end (only where more than 5% of the final states had not left the unwritten state; nothing is then certified), unsettled_in {law, full_dynamics} (the same fraction for the samples of the law and for the trajectories of the full dynamics; the larger one is `unsettled_at_end`), map_regime (at the mapping time, one e-fold after the crossing: "linear", the flow of the pulled-back Gaussian is the map, in one direction from samples rescaled to a small size; or "saturated", the deviation has reached the written amplitude and the sector law there is the map, in one direction the sign; the rows carry `regime`, `spread_at_map`, `written_amplitude_at_map` and `sector_law`), certified (null where the full dynamics do not test the law), sector_certified, not_tested (the reason, only then), certificate_scheme {scheme, dt, diverged, change_under_halving, steps_agree, because, euler_damping_lost} (only where the certificate was integrated by Heun's scheme, because trajectories diverged under Euler-Maruyama, `because` = "divergence", or because its step would remove more than 10% of the damping of a written state, `because` = "damping"; `euler_damping_lost` is that fraction), write_class, hold {hold_time, switching_fraction, diverged}, one_direction {law, certificate: response_constant, offset} for one direction}, or `unfoldings` along a second parameter with the same law fields |
| `retention` | per completed write point: `write_class` and the `switching_fraction` of states that change during a hold as long as the sweep |
| `attractor` | for a realization without a stable state at its declared parameters: `motion` {kind: chaotic, cycle, quasi-periodic, drift, converges, unbounded; lyapunov, tolerance, recurrence, spectrum} and `laws` (chaotic loss, blow-up) where they apply; otherwise the count of stable states |
| `summary` | one line: the targets reached, the completions with their classes, the motion |
| `implementation_sha256`, `versions` | the code and the libraries that produced the record |

Two records are comparable only when their implementation hashes agree. A record states what the rules find on the
supplied model; it does not establish that the model describes a physical system or that a result is new.

The table of the write targets and completions (the drift section of `memory predictions`) is a view of the records:
every run of `memory record` writes it beside them as `predictions.md` and `predictions.json`, and
`memory record --from-records FILE` writes it from an existing records file without a derivation. `--steps` restricts a
run to some of the six steps; the others are recorded as not run.

## Specification of fields in space (`fieldbridge-patterns/1`)

The input of `patterns onset` and `patterns survey`: partial differential equations
∂**u**/∂t = reaction(**u**) + transport(∇²)**u** for a number of fields, with a local reaction and a transport that is
linear in the fields. The files of [examples/patterns](../examples/patterns) are complete examples.

| Key | Content |
| --- | --- |
| `schema`, `name`, `field`, `question` | identity of the model and the question it answers |
| `fields.variables` | the names of the fields |
| `fields.reaction` | one expression for every field, in the fields and the parameters |
| `fields.transport` | one expression for every field, a polynomial in the Laplacian `lap` that is linear in the fields: `D*lap*Y`, or `-(1 + lap)**2*u` |
| `fields.uniform` | a starting value of every field, from which the uniform state is solved |
| `parameters` | every constant with its value |
| `control` | the `name` of the parameter that is varied and its `range` |
| `assumptions`, `provenance` | the modelling choices and the source of the equations |

The report (`NAME.json`, `NAME.md`) contains

| Key | Content |
| --- | --- |
| `onsets` | for every parameter value at which the uniform state loses stability: `control`, the side on which it is `unstable`, the `kind` of perturbation that grows, its wavenumber `k` and `frequency`; for a stationary pattern also `pattern` (the coefficients `v`, `g`, `h` of the amplitude equations and what follows from them) and `planforms` (stripes and hexagons of finite amplitude, with the ranges in which they are stable) |
| `at_supplied_value` | the growth rates at the parameter value of the file, the `band` of growing wavenumbers and the shortest interval that holds one of them |
| `intervals` | with `--length`: the onset on an interval with walls that let nothing through, and its number of half waves |
| `covered` | the part of the range over which the uniform state was followed |
| `provenance` | the hashes of the input and of the code, the versions of the libraries, and the limits of the calculation |

## Mechanism Record

A mechanism record is a concrete analogy target. It has equations, variables,
measurements, controls, references, keywords, and an explicit route/fiber
profile.

```json
{
  "record_id": "mat_droplet_interface_001",
  "title": "Active droplet interfacial memory",
  "field_id": "material_intelligence",
  "summary": "...",
  "invariant": "...",
  "equations": ["partial_t Gamma = ..."],
  "variables": ["Gamma(s,t): interfacial coverage state"],
  "measurements": ["surface-tension map"],
  "controls": ["fresh droplet in written bath"],
  "references": ["doi/arxiv/community reference"],
  "keywords": ["droplet", "marangoni", "interface"],
  "routes": {
    "transport_flow": 0.96,
    "constraint_closure": 0.82,
    "spectral_operator": 0.16,
    "boundary_weak_form": 0.94,
    "commutator_incompatibility": 0.34,
    "discrete_protocol": 0.20
  },
  "fibers": {
    "structure": 0.84,
    "spectral": 0.14,
    "geometry": 0.82,
    "syntax": 0.60,
    "entropy": 0.18
  }
}
```

## Optional Full Fingerprint Database

The starter repo uses route/fiber records. A larger installation can add:

- high-dimensional fingerprint vectors;
- nearest-neighbor vector indexes;
- equation witnesses and arXiv identifiers;
- validated analogy records;
- learned embeddings or other coordinates.

The public rule is simple: if the database is not present, FieldBridge must say
that it is returning a deterministic starter fingerprint, not a full embedding.
