# Module 18: Two copies that exchange one variable

Two identical copies of a material that exchange one variable can become different from each other: two reactors
that share a reagent, two oscillators coupled through one coordinate. Turing's condition says when their equal state
is lost. This module calculates what holds the two apart afterwards.

When the copies differ by `d = (u_a - u_b)/2`, their shared state `m = (u_a + u_b)/2` moves by an amount proportional
to `d^2`, the same whichever copy is high, and the moved shared state acts back on the difference. The amplitude of
the difference obeys `dA/dt = lam A + g A^3` with two parts in `g`:

- `g_own`, the copy's own cubic term;
- `g_shared`, the back-action of the shared state, `-w . H(J^{-1} H(v, v), v)/2`.

With `g < 0` the copies settle apart at `|u_a - u_b| = 2 (lam/|g|)^(1/2)`. Holding the shared state fixed removes
`g_shared`: the held difference is `2 (lam/|g_own|)^(1/2)`, or there is none near the equal state when `g_own > 0`.

```bash
python3 -B -m fieldbridge memory pair examples/memory/shared_state/second_variable_limit.json \
    --exchange y --rate 3 --control 1 --out-dir /tmp/pair_limit
python3 -B -m fieldbridge memory pair examples/memory/shared_state/fitzhugh_nagumo_units.json \
    --exchange v --rate 3 --control 0.6125 --out-dir /tmp/pair_fhn
```

The first unit has no cubic term: its only nonlinearity is a quadratic coupling to a relaxing variable `s`. The
whole limit comes from the shared state (`g_own = 0`, `g_shared = -1.00`); the free pair settles apart at 1.458
(predicted 1.455), and with the shared state held the copies run apart.

In two FitzHugh-Nagumo units exchanging their inhibitor the units' own cubic term holds the difference
(`g_own = -0.90`) and the shared state pushes it outward (`g_shared = +0.38`). Holding the shared state lowers the
difference from 1.63 to 1.56 (predicted 1.55). The free prediction, 2.03, is less accurate here, because the
difference grows (0.54) almost as fast as the shared state relaxes (0.63).

The calculation is local. It does not see an unequal state far from the equal one, an oscillating difference, or how
long an unequal state survives noise; the integration of the pair, which the command also runs, does.

## Three or more copies

With `--copies N` every copy exchanges the variable with every other copy at the rate `k`. The equal state is then lost
at a lower rate, because all differences grow with the Jacobian `J - N k E_j`, but the condition is the same as for two
copies. What changes is the way the copies separate.

Two copies can be interchanged, so the difference `d` and `-d` are equivalent and no term in `d^2` can appear. The two
copies separate continuously whatever the material. Three copies split into one against two, and interchanging copies does
not turn this split into its opposite. A quadratic term is then allowed. With `r = n/(N - n)` for `n` copies against
`N - n`, the amplitude `x` of the split obeys

```text
lam + q x + c x^2 = 0,      q = Q (1 - r),      Q = w . H(v, v)/2,
c = (g_own + h_diff)(1 - r + r^2) + (h_shared - h_diff) r,
```

where `h_shared` is the back-action of the shared state and `h_diff` that of the other differences. An even split has
`q = 0` and follows the law of two copies. An uneven split with `q` not zero and `c < 0` jumps. At the onset the copies
already differ by `|q/c| (1 + r)`, and the unequal state exists below the onset, down to `lam = -q^2/(4|c|)`. Between
these two rates the equal state is stable, and where the unequal one is stable too, the state of the copies depends on
their history.

```bash
python3 -B -m fieldbridge memory pair examples/memory/shared_state/fitzhugh_nagumo_units.json \
    --exchange v --rate 0.518 --control 0.6125 --copies 3 --out-dir /tmp/three_fhn
python3 -B -m fieldbridge memory pair examples/memory/shared_state/second_variable_limit.json \
    --exchange y --rate 0.51 --control 1 --copies 4 --out-dir /tmp/four_limit
```

Three FitzHugh-Nagumo units have `Q = -0.365`, and the equal state is lost at `k = 0.5285`. The command solves the full
equations of the split beside the expansion. At the onset the units already differ by 0.558 (predicted 0.713), and the
unequal state is stable down to `k = 0.5102` (predicted 0.5069). At `k = 0.518` units that start equal remain equal, while
units that differ enough settle at a difference of 0.468. The expansion is approximate here because the jump is large. Its
error falls as `Q^2`: at `b = 0.005` instead of 0.05, where `Q = -0.038`, the predicted jump agrees with the solved one
to 0.2%.

The unit limited through a second variable has `Q = 0`. Along the growing direction, which involves only `x` and `y`,
its quadratic terms act only on `s`, and `s` does not feed back on the difference at that order. Three and four copies of it separate continuously. Close to the onset the
four copies settle two against two, whereas four FitzHugh-Nagumo units settle one against three.

This is a known property of identical units coupled all to all, which generically divide into groups by a jump (Stewart,
Elmhirst and Cohen, 2003). Hysteresis of the same kind is seen in activator-inhibitor systems on networks (Nakao and
Mikhailov, 2010), and in extended systems the corresponding quadratic term puts hexagons before stripes
([The onset of a pattern](44_patterns_onset.md)). The command
computes the coefficients, the jump and the last rate for a given material from the equations of one copy.

The calculation covers the exchange of every copy with every other, not a ring or a chain. Splits into more than two groups
appear only in the integration from the equal state, which the command also runs. A split that is solved need not be stable;
the report gives the stability against perturbations of all `N` copies.

- H. Nakao and A. S. Mikhailov, Nat. Phys. 6, 544 (2010), [doi:10.1038/nphys1651](https://doi.org/10.1038/nphys1651).
- I. Stewart, T. Elmhirst and J. Cohen, Symmetry-breaking as an origin of species, in *Bifurcation, Symmetry and Patterns*,
  edited by J. Buescu, S. Castro, A. P. Dias and I. Labouriau (Birkhäuser, 2003), pp. 3-54.
