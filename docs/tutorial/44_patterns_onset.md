# The onset of a pattern

In a thin layer of the Brusselator, a model of a chemical reaction with two intermediates X and Y, both concentrations
are uniform while the feed B is small. Above a certain feed the uniform state becomes unstable and X and Y vary in
space with a definite wavelength. Three quantities can be measured at this onset: the feed and the wavelength at which it
occurs, whether the variation grows gradually from zero or appears with a finite amplitude, and whether it forms stripes
or a hexagonal array of spots. This module calculates them from the equations. It treats partial
differential equations in which the reaction is local and the transport is linear in the fields, such as
reaction–diffusion equations and the Swift–Hohenberg equation.

## 1. The uniform state

A perturbation proportional to exp(i k x) of a uniform state **u**<sub>s</sub> grows at a rate that is an eigenvalue of
**L**(k) = **J** + **T**(k), where **J** is the Jacobian of the reaction and **T**(k) the transport, −k²**D** for
diffusion. The uniform state is stable while every eigenvalue has a negative real part for every k. The module follows the
uniform state along one parameter and finds each value at which the largest real part, taken over all k, crosses zero.
Four cases occur:

| Growing perturbation | Eigenvalue at the crossing | Example |
| --- | --- | --- |
| a stationary pattern | real, k<sub>c</sub> > 0 | the Brusselator with A = 4.5, D = 8 |
| a uniform change | real, k = 0 | a switch between two uniform states |
| a uniform oscillation | complex, k = 0 | the Brusselator with A = 2, D = 2, at B = 1 + A² |
| a wave | complex, k<sub>c</sub> > 0 | |

The rest of the module applies to the first case.

## 2. Beside the onset

Near the onset only waves with a wavenumber close to k<sub>c</sub> grow, and all other perturbations follow them. For three
waves at 120 degrees to each other, whose wavevectors add to zero, the amplitudes obey

dA<sub>1</sub>/dt = σA<sub>1</sub> + v A<sub>2</sub>\*A<sub>3</sub>\* − g|A<sub>1</sub>|²A<sub>1</sub>
− h(|A<sub>2</sub>|² + |A<sub>3</sub>|²)A<sub>1</sub>,

with σ the growth rate of one wave. The coefficients follow from the second and third derivatives of the reaction, and
each answers a question about the pattern:

- If g > 0, stripes grow gradually, as (σ/g)<sup>1/2</sup>. If g < 0, they appear with a finite amplitude and exist
  already before the onset.
- If v ≠ 0, two of the waves drive the third. Hexagons then appear by a jump, at σ = −v²/4(g + 2h), and stripes close to
  the onset are unstable to hexagons. The coefficient v vanishes only when the equations have a symmetry between maxima
  and minima or when a parameter is adjusted.

## 3. Further from the onset

These equations hold while σ is much smaller than the rates at which the other perturbations decay, and in many models
that range is narrow. The module therefore also computes stripes and hexagons of finite amplitude. It expands the fields
in the waves of a hexagonal lattice, solves the stationary equations by Newton's method, and follows each pattern along
the parameter, also around turning points. The stability of a pattern is the largest growth rate among all perturbations
on the same lattice, which include the change from stripes to hexagons and back.

## 4. Running the command

```bash
python3 -B -m fieldbridge patterns onset examples/patterns/brusselator_pena2001.json \
    --simulate --plot --length 3 --out-dir /tmp/brusselator
```

The onset is at B = 6.7132 with the wavelength 4.98. Stripes grow gradually there, but they are not the first pattern:

| Pattern | Stable for B |
| --- | --- |
| hexagons with minima of X | 6.6603 to 8.2424 |
| stripes | 6.979 to 14, the end of the range |
| hexagons with maxima of X | 9.446 to 10.424 |

Between 6.6603 and 6.7132 the uniform state and the hexagons are both stable, so the pattern appears by a jump as B
increases and disappears at a lower B than the one at which it appeared. Between 6.979 and 8.242 stripes and hexagons are
both stable, and the pattern observed depends on the history.

![Growth rates of the uniform state, amplitudes of stripes and hexagons against B, and two integrated fields](figures/patterns/brusselator.png)

*Left: largest growth rate against the wavenumber below, at and above the onset. Second panel: amplitude of X in stripes
and hexagons, with thick lines where the pattern is stable; circles mark the end states of the integrations. Right: X at
the end of two integrations that started from small noise.*

With `--simulate` the equations are integrated in a periodic cell with the same lattice. At B = 6.687, below the onset,
small noise decays, while the calculated hexagons remain. At B = 6.779 and 6.98 noise grows into hexagons. Their
amplitudes agree with the calculated ones to 10<sup>−5</sup>.

## 5. Comparison with published results

The thresholds B<sub>c</sub> = (1 + Aη)² and k<sub>c</sub>² = Aη with η = D<sup>−1/2</sup>, and the coefficients v and g
at the onset, agree with those of Peña and Pérez-García (2001) to the accuracy of the calculation. Their h agrees where
v = 0, at Aη = 1. Elsewhere it differs: for A = 4.5 and D = 8 their expressions give g − h = −0.246 and the module gives
−0.1676. The difference can be tested on the stripes themselves. Two of the perturbations at 60 degrees to a stripe of
amplitude S grow at rates whose mean is (g − h)S² for small S, and on the computed stripes this mean divided by S² tends to
−0.1676.

Their amplitude equations also contain the change of v with B, and for these parameters they give hexagons from 0.9 % below
the onset and stable stripes from 4.3 % above it. The computed patterns give 0.8 % and 4.0 %. In their simulations
hexagons appear 4 % above the onset, stripes at 30 % and hexagons of the other kind at 98 %. The module gives stable
hexagons at 4 %, and stripes as the only stable pattern at 30 %. At 98 % the hexagons are unstable at the critical
wavelength and stable at a wavelength 1.15 times shorter:

```bash
python3 -B -m fieldbridge patterns onset examples/patterns/brusselator_pena2001.json --wavenumber 1.4505
```

Far from the onset the wavelength therefore belongs to the question, and the option `--wavenumber` sets it. Stripes are
stable there too, so the calculation does not decide which of the two develops from noise.

For the Swift–Hohenberg equation with a quadratic term b u² the coefficients are v = 2b, g = 3 − 38b²/9 and h = 6 − 5b², and
the module reproduces them. Stripes appear by a jump when b² > 27/38, the known condition. In the Lengyel–Epstein model of the
chlorite–iodide–malonic acid reaction the module reproduces the closed expression for the threshold, b = 0.23083 for the
parameters of the example. The pattern forms there when b decreases.

## 6. Intervals and strips

On an interval of length L with walls that let nothing through, only the wavenumbers nπ/L are possible, and the onset is
later than in an unbounded medium unless one of them equals k<sub>c</sub>. The option `--length` gives the threshold and
the number of half waves; for L = 3 in the example, B = 6.936 with one half wave. The report also gives the shortest
interval that holds a growing wave at the supplied value of the parameter.

A strip narrower than 2π/(3<sup>1/2</sup>k<sub>c</sub>) has no wave at 60 degrees to stripes that lie across it. Close to
the onset such a strip can keep stripes that a wider layer replaces by hexagons.

## 7. A model from your field

```json
"fields": {
  "variables": ["X", "Y"],
  "reaction":  {"X": "A - (B + 1)*X + X**2*Y", "Y": "B*X - X**2*Y"},
  "transport": {"X": "lap*X", "Y": "D*lap*Y"},
  "uniform":   {"X": "A", "Y": "B/A"}
},
"parameters": {"A": 4.5, "B": 6.98, "D": 8.0},
"control": {"name": "B", "range": [4.0, 14.0]}
```

`lap` stands for the Laplacian. A transport may contain several fields and powers of `lap`, for example `-(1 + lap)**2*u`.
`uniform` is a starting point; the uniform state itself is solved for. Copy a file from `examples/patterns`, replace the
equations, and state the source in `provenance`. `fieldbridge patterns survey` tabulates the first instability of every
file in a folder.

## 8. What is not calculated

Stability is tested on the hexagonal lattice of one wavelength. A pattern reported as stable can still be unstable to a
change of its wavelength, to slow bending or to squares. Patterns that move or oscillate are identified at their onset and not
followed. Advection and transport that depends on the fields are refused, and so are equations with a conserved quantity,
because its slow diffusion changes the amplitude equations. Noise is not included. When the module cannot follow the
uniform state over the whole range of the parameter, the report gives the range that was covered.

## Exercises

1. Set D = 20.25 in the Brusselator, so that Aη = 1. What happens to v, and what does this change in the table of section 4?
2. Set b = 0.9 in the Swift–Hohenberg example. From which r do stripes exist, and is that before the onset?
3. Lower D in the Brusselator with A = 2 from 10. At which D does the uniform oscillation come before the pattern? Compare
   with (1 + Aη)² = 1 + A².

## Reference

`fieldbridge.patterns`: `spec` (the equations), `onset` (growth rates, onsets, amplitude equations, intervals),
`planforms` (stripes and hexagons of finite amplitude and their stability), `simulate` (time integration), `check` (the
integrations beside the calculated ranges), `plot`, `cli`. Tests: `tests/test_patterns.py`. Sources: B. Peña and
C. Pérez-García, Phys. Rev. E 64, 056213 (2001); J. Swift and P. C. Hohenberg, Phys. Rev. A 15, 319 (1977); I. Lengyel and
I. R. Epstein, Science 251, 650 (1991); I. Prigogine and R. Lefever, J. Chem. Phys. 48, 1695 (1968); M. C. Cross and
P. C. Hohenberg, Rev. Mod. Phys. 65, 851 (1993).
