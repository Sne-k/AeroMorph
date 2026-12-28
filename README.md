# AeroMorph

A compiler that understands aerodynamics. You describe a wing shape and the air
flowing past it in a small language called AeroLang. AeroMorph checks that the
request makes physical sense, then calculates the lift and plots the pressure.

It also has an app, in the spirit of [XFLR5](https://www.xflr5.tech), for comparing
airfoils and designing simple planes without writing any code.

```text
let foil = naca("0012")
solve foil at { mach: 0.1, alpha: 5deg }
output CL, CP
```

```text
foil (NACA 0012) at mach 0.1, alpha 5.00 deg
  CL = 0.6060
  CP plot saved to demo-cp.svg
```

![Pressure along the upper and lower surfaces of a NACA 0012 airfoil at 5 degrees, with low pressure peaking near the nose of the upper surface](docs/pressure-plot.svg)

At supersonic speed, AeroMorph switches to a different method and can also give
the drag caused by shock waves:

```text
let wing = diamond(0.1)
solve wing at { mach: 2, alpha: 5deg }
output CL, CD, CP
```

```text
wing (10% diamond) at mach 2, alpha 5.00 deg
  CL = 0.2059
  CD = 0.0417 (from shock waves only; friction is not included)
  CP plot saved to supersonic-cp.svg
```

![Pressure on a 10% thick diamond airfoil at Mach 2 and 5 degrees, constant on each face with a jump halfway along](docs/supersonic-plot.svg)

Just below the speed of sound, air can go supersonic over part of a wing and end in a
shock wave. AeroMorph notices this and switches to a third method, which takes a few
seconds:

```text
let foil = naca("0012")
solve foil at { mach: 0.8, alpha: 1.25deg }
output CL, CD, CP
```

```text
foil (NACA 0012) at mach 0.8, alpha 1.25 deg
  CL = 0.36
  CD = 0.023 (from shock waves only; friction is not included)
  CP plot saved to transonic-cp.svg
```

![Pressure on a NACA 0012 airfoil at Mach 0.8 and 1.25 degrees, with a sudden jump at a strong shock wave 64% of the way along the upper surface and a weak one a third of the way along the lower surface](docs/transonic-plot.svg)

A sweep tries many angles at once and charts the lift:

```text
let foil = naca("0012")
sweep a in -4deg..10deg step 1deg {
    solve foil at { mach: 0.1, alpha: a }
    output CL
}
```

![Lift coefficient of a NACA 0012 airfoil rising in an almost straight line from -0.49 at -4 degrees to 1.21 at 10 degrees](docs/sweep-plot.svg)

Put several wings in one sweep to compare them on the same chart:

```text
let symmetric = naca("0012")
let curved = naca("2412")
let very_curved = naca("4412")

sweep a in -4deg..10deg step 1deg {
    solve symmetric at { mach: 0.1, alpha: a }
    output CL
    solve curved at { mach: 0.1, alpha: a }
    output CL
    solve very_curved at { mach: 0.1, alpha: a }
    output CL
}
```

![Lift of three airfoils against angle: three nearly parallel lines, with the more curved airfoils lifting more at every angle](docs/compare-plot.svg)

## Try it

You need a recent version of [Rust](https://rustup.rs). Then:

```sh
git clone https://github.com/Sne-k/AeroMorph.git
cd AeroMorph
cargo run                          # opens the app
cargo run -- run demo.aero
cargo run -- run supersonic.aero
cargo run -- run transonic.aero
cargo run -- run sweep.aero
cargo run -- run compare.aero
```

`cargo run -- parse demo.aero` shows how AeroMorph understands a file, and
`cargo test` runs the tests.

## The app

`cargo run` opens a window with two tabs:

- **Airfoil:** compare up to four airfoils. Shows their shape, pressure, lift,
  friction drag and lift-to-drag ratio at a chosen Reynolds number.
- **3D plane:** set the size and shape of a wing and an optional tail and fin, the
  balance point (centre of gravity) and the weight. Shows whether the plane is stable,
  the speed and angle at which it flies by itself, how well it glides, whether it points
  itself back into the wind and pushes a low wing back up when it slips sideways, and a
  3D view.

Save keeps a plane as a small file, including any airfoil file it uses, and Open brings
it back. The Examples menu has a two-seat trainer, a glider and a model plane to start
from; they are the files in [`planes`](planes).

**Improve**, next to each airfoil, searches for a similar shape with more lift for its
drag. It takes a few seconds, and the result can be saved or used in the 3D plane tab.
A slider then **morphs** the original into the new shape. The charts follow, and another
shows the best lift-to-drag ratio along the way, for a clean and for a dirty or wet wing.
Any shape in between can be saved or used too.

Airfoils and wings take a NACA code or an airfoil file: the small text files of coordinates,
usually ending in `.dat`, that airfoil collections publish. The Selig and Lednicer
layouts both work. `joukowski.dat` is a sample to try.

The window is a web page served by AeroMorph to your own computer only. Nothing is
sent over the internet. Close the terminal, or press Ctrl+C in it, to stop.

## The language

| Statement | Meaning |
|---|---|
| `let foil = naca("2412")` | Name a wing shape, using a NACA four-digit code |
| `let wing = diamond(0.1)` | Name a diamond shape, here 10% as thick as it is long |
| `solve foil at { mach: 0.1, alpha: 5deg }` | Set the air speed and the angle of attack (`deg` or `rad`) |
| `output CL, CD, CP` | Ask for lift, shock drag (from Mach 0.5) or the pressure plot |
| `sweep a in -4deg..10deg step 1deg { ... }` | Repeat the `solve` lines inside for each angle, using `alpha: a`. Up to eight wings share one chart |

Requests that make no sense are rejected, with the place in the file:

```text
demo.aero:2:23: error: `mach` cannot be negative
demo.aero:2:7: error: NACA 0012 has a round nose, so at mach 2 its shock wave stands
off in front of the wing; the supersonic solver needs the shock attached to a sharp
nose, such as diamond(0.1)
```

## How it works

1. **Syntax:** a hand-written lexer and parser turn the text into a syntax tree.
2. **Semantic analysis:** units, ranges and names are checked, producing a
   solver-independent description of each case (AeroIR).
3. **Solver:** chosen by speed. Below Mach 1, a vortex panel method (Kuethe and
   Chow) with 200 panels and a Prandtl-Glauert correction for compressibility.
   Where that finds air faster than sound over part of the wing, the Euler equations
   instead (see below). Above Mach 1, shock-expansion theory.
4. **Plot:** pressure and lift are drawn as SVGs.

Most of the subsonic work depends only on the wing's shape, so each shape is
prepared once and reused for every angle and speed in the file. For the 15 angles
above, that took about 25 ms instead of 370 ms on the author's computer, roughly
15 times as fast with identical answers. To measure it on yours:

```sh
cargo run --release -- time sweep.aero
```

For partly supersonic air, the space around the wing is divided into rings of cells, 256
around by 96 outwards, reaching about 50 chords away. The mass, momentum and energy that
cross the sides of each cell are added up until nothing changes any more (the scheme of
Jameson, Schmidt and Turkel, with multigrid). Each case is also solved with half as many
cells each way. AeroMorph gives no answer if the flow does not settle, or if the finer
grid changes CL by more than 0.01 or CD by more than 0.001. Angles in a sweep are solved
up to four at a time.

The app uses the same panel method and adds two more:

- **Friction drag:** the thin layer of slowed air is followed along the surface with
  Thwaites' method, Michel's transition rule and Head's method, and the
  Squire-Young formula turns the result into drag. On small, slow wings the smooth
  layer lifts off, turns turbulent in mid-air and usually settles again. This bubble
  adds drag, and is followed with the momentum and energy equations and the growth of
  the ripples that break the smooth layer up (Drela and Giles). In the Airfoil tab and in Improve,
  the layer also bends the flow, which costs some lift.
- **3D planes:** a vortex lattice of 8 by 24 cells on each half of the wing and 8 by
  12 on each half of the tail, solved together so that the tail feels the air the
  wing pushes down. Each strip lifts like its airfoil does in the Airfoil tab, at the
  speed flown: thickness adds a little lift, and slowed air takes some away. On full-size
  planes the two nearly cancel. On small models lift comes out 5 to 10% lower than for thin
  sheets, so they have to fly a little faster. Friction is added strip by strip.
- **Slipping sideways:** a fin of 8 by 12 cells joins the lattice, and the change in
  side force, roll and yaw for a small slip is worked out from the opposite changes on
  the two halves. It includes dihedral, sweep, the lift being carried, the wake drifting
  sideways, and the way the wing, tail and fin affect each other.

Coordinates in airfoil files are rounded, which would make the pressure jagged. So
the outline is redrawn as the smoothest curve that stays, on average, within that
rounding (a Reinsch smoothing spline). Larger bumps are kept and reported, and a
slightly open back edge is closed.

The Improve button comes from a separate research project,
[airfoil-geometry-optimization](https://github.com/Sne-k/airfoil-geometry-optimization).
Its neural network learned from about 10,000 designs analysed with XFOIL, so it can judge
a shape at once. AeroMorph searches with it (differential evolution on the 14 weights of
a CST shape), then works out the 20 most promising shapes with its own methods. The new
shape may not be thinner, have more waves in its surface, or tip nose-down much more.
By AeroMorph's own calculation, it may not lose out in disturbed air either.
Airfoils too unlike the 24 that the network learned from are refused.

There are no dependencies beyond the Rust standard library.

## Accuracy and limits

The subsonic solver is tested against a Karman-Trefftz airfoil, which has an exact
solution. Lift agrees to within 0.02%. The pressure coefficient differs by 0.006
on average and by 0.06 at worst, at the nose.

The supersonic solver is tested against the shock and expansion tables in NACA
Report 1135, and against linear theory for thin wings at small angles.

The solver for partly supersonic air (transonic flow) was checked on a NACA 0012 with a
closed back edge:

| Check | AeroMorph | Expected |
|---|---|---|
| Drag at Mach 0.5, 0 and 1.25 degrees, where there are no shocks | below 0.0001 | 0 |
| CL at Mach 0.5, 1.25 degrees | 0.179 | 0.176 in [1] |
| CL at Mach 0.8, 1.25 degrees | 0.360 | 0.328 to 0.365 in [2], 0.333 in [1] |
| CD at Mach 0.8, 1.25 degrees | 0.0230 | 0.0220 to 0.0255 in [2], 0.0214 in [1] |
| Shocks at Mach 0.85, 2 degrees, as a share of the chord | 0.93 above, 0.55 below | around 0.925 to 0.945 and 0.535 to 0.555 in [3] |
| Pressure jump across the strong upper shock, on the surface | within 2% | normal-shock relations |

These are published calculations without friction, not measurements:
[1] [arXiv:2007.06840](https://arxiv.org/abs/2007.06840), [2] the seven results in Table 4 of
[arXiv:2612.12354](https://arxiv.org/abs/2612.12354), and
[3] [arXiv:2009.07096](https://arxiv.org/abs/2009.07096). They differ partly because lift
depends on how far away the outer edge of the grid is. AeroMorph corrects for that, so
moving the edge from 12.5 to 100 chords changes its lift at Mach 0.8 by 0.3%. Each doubling of the
cells still lowers CL at Mach 0.8 a little (0.366, 0.360, 0.357). So lift near strong
shocks is about 0.01 too high, and the last of the two decimals shown can be off by one.
Weak shocks are blurred over about six cells. Where there are no shocks, seven NACA shapes
gave a drag between -0.0001 and 0.0003 instead of 0, so CD has three decimals.

The friction estimate matches the exact flat-plate solution to within 1.5%, and gives
a drag of 0.0060 for a NACA 0012 at a Reynolds number of six million, where wind
tunnels measure about 0.0058. The 3D wing solver, with thin sheets, is tested against slender-wing theory, and is
within 8% of lifting-line theory for lift and 6% for wake drag. The moment of a curved
airfoil is within 6% of thin airfoil theory, and the air pushed down onto a distant
tail is within 4% of a separate calculation. Refining the grid moves the neutral
point by about 0.4% of the chord.

For sideways slips, solving a whole plane at a small real slip gives the same answers as
the shortcut of solving half of it, to within 1% for the two-seat trainer and for flat
wings. With strong sweep, twist and a curved airfoil together, the wing's own small side
force and yaw differ by about 15%, and its roll by 1%. The push on a fin by itself is 2
to 7% below Helmbold's formula for aspect ratios from 1 to 4. The roll caused by dihedral
is below lifting-line theory, by 14% at an aspect ratio of 6 and 4% at 20, because that
theory ignores the front-to-back spread of lift. The roll caused by lift on a straight
wing is within 10% of an estimate after Weissinger for aspect ratios from 2 to 6. For
longer wings, where this roll is small, the two drift apart: at 10 it is 0.036 against
0.025 per unit of lift coefficient. The yaw of the wing itself is about twice what a
simple formula gives. In the examples it is 0.003 to 0.006, against 0.06 to 0.09 from
the fin.

Drag at low Reynolds numbers was compared with XFOIL at equal lift, from -5 to 12 degrees.
A handful of numbers were set with nine airfoils, including when to give no drag. These are
the results for 19 others, leaving out angles where XFOIL shows stall. The last column is
for the same cases as the first:

| Reynolds number | Average error | 9 in 10 within | Drag given for | Average error without bubbles |
|---|---|---|---|---|
| 500,000 | 10% | 23% | 98% of cases | 15% |
| 200,000 | 7% | 18% | 93% | 13% |
| 100,000 | 11% | 24% | 69% | 14% |
| 70,000 | 14% | 28% | 51% | 16% |

XFOIL is a calculation too. The next table is for wind tunnel measurements of four airfoils
(E387, SD7062, RG15 and SG6043) from the
[UIUC Low-Speed Airfoil Tests](https://m-selig.ae.illinois.edu/pd.html), volumes 1, 3 and 4.
They were not used while the method was made. The errors are for the Airfoil tab at the same
angle:

| Reynolds number | Drag given for | Average error | Too high or low on average | Worst |
|---|---|---|---|---|
| 300,000 to 500,000 | 46 of 46 | 6% | 3% too low | 19% |
| 200,000 | 22 of 24 | 9% | 4% too low | 34% |
| 100,000 | 15 of 24 | 21% | 14% too low | 55% |
| 60,000 | 3 of 9 | 29% | too few to say | 42% |

So at 100,000 and below, treat drag as a rough guide: real drag is usually higher. The error
in lift there is about 0.1. For a tripped NACA 0012 at 6,000,000 (Ladson, NASA TM-4074, 1988, from
NASA's [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val.html)),
drag is within 2% on average from 0 to 12 degrees, and lift within 0.023.

Near stall, drag is often much too low, more so on planes than in the Airfoil tab. At 100,000
and below, results for strongly curved airfoils such as the E423, S1223 or NACA 6412 can be
badly wrong: the air may lift off for good where AeroMorph says it settles.

From a Reynolds number of 1,000,000 up, bubbles are not counted, because the method was
matched to XFOIL without them.

The loss of lift to the slowed air was set by comparison with XFOIL, which AeroMorph
itself does not use, on half of 30 airfoils and checked on the other half. It removes more
than half of the average error in lift, which is still slightly high. 3D planes do not
include it.

The Improve button was tried on the same 30 airfoils and the results analysed with XFOIL.
It offered 20 new shapes. Nineteen were better, with an average of the best lift-to-drag
ratios in clean and in disturbed flow 17 to 53% higher, and XFOIL gave no consistent answer
for the other. In disturbed flow alone, two of them were about 6% worse. For nine airfoils
it found nothing that passed its own checks, although better shapes exist for some of them,
such as the Clark Y. One was too unlike those the network knows.

Morphing a NACA 2412 into a design from the research project follows the same trend as the
XFOIL results published there, but AeroMorph's ratios for a clean wing are about 15 to 20%
lower. Morphing says nothing about how to build a wing that bends, or the force it takes.

- Improve works at a Reynolds number of 1,000,000 and low speed only. A better airfoil
  does not always make a better plane: the plane may need its tail angle or balance
  point changed to fly where the new airfoil is at its best.
- Planes are a wing, a horizontal tail and a fin only. A body or propeller is left out;
  a body usually makes a plane less stable, both in pitch and in pointing into the wind.
- The sideways results only say which way the plane is pushed when it starts to slip.
  Whether it then rocks from side to side (Dutch roll) or slowly tightens into a turn
  (spiral) is not calculated. That also needs the forces from turning and rolling, and
  how the weight is spread out.
- Where the tail touches the fin, the help it gives the fin is slightly underestimated,
  by roughly 5 to 10% of the fin's push. The balance point is taken to be level with the middle
  of the wing.
- Drag needs a Reynolds number of at least 70,000, or 40,000 on small parts such as the
  tail of a model (about 70,000 × speed in m/s × chord in m). It is also withheld where
  the air lifts off for good on more than a fifth of the plane's area, which is common
  on small, slow planes. Their lift, balance and stability are still shown.

NACA shapes saved to files and loaded again give the same lift as their codes to
within 0.002. Drag is usually within 2%, and 6% at worst.

Eleven published airfoil files, in both layouts, were loaded and compared with XFOIL. All of
them work. One, the FX 63-137, has a slightly wavy outline and is reported as bumpy.

- Shapes with an extremely thin back edge are less accurate: lift is 2 to 3% high on
  a Joukowski airfoil, which has an exact solution.
- Angles are measured from the horizontal of the airfoil file.
- The app withholds drag where the air would lift off the surface, but it does not
  predict stall: real lift is lower there than shown. It also ignores the effect of
  Mach number on friction, and of compressibility on 3D planes.
- In AeroLang files, friction is ignored, so there is no friction drag and no stall. Below Mach 1,
  angles above 10 degrees give a warning and angles above 20 degrees are rejected.
- Partly supersonic air is only calculated in AeroLang files, from Mach 0.5 to 0.85, up
  to 4 degrees either way, for NACA shapes up to 18% thick and 4% curved. Cases near those
  limits may still be refused, and so may very thin wings at 4 degrees.
  Round-nosed wings above that speed are not supported, nor are shock waves that stand off
  in front of a wing.
- Leaving out friction matters most there. Real shock waves are weaker and further forward,
  and lift is lower. Air breaking away behind a strong shock, and the shaking this can cause
  (buffet), are not calculated.
- Air without friction can sometimes settle in more than one way at the same speed and
  angle. Starting from different flows gave the same answer in all 96 cases tried on eight
  NACA shapes with a grid half as fine (one of the 384 starts did not settle), but that does
  not rule it out for others.
- Where the methods take over from each other, lift takes a small step, because the
  Prandtl-Glauert correction is too low close to the speed of sound. Over seven
  NACA shapes the step was 2 to 5% at Mach 0.5, 3 to 10% at Mach 0.6 and up to 16% above that.
- Subsonic shapes are NACA four-digit sections from 5% to 30% thick, or in the app,
  files with shapes from 3% to 35% thick. Supersonic
  shapes are symmetric diamonds from 1% to 30% thick, up to Mach 5.
- AeroLang files are two-dimensional. 3D planes are only in the app.

This is a hobby project. Do not use it to design anything that has to fly safely.

## Ideas for later

- Sweeps over speed as well as angle
- Partly supersonic air in the app's Airfoil tab

## Licence

[MIT](LICENSE)
