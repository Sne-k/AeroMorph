# AeroMorph

A compiler that understands aerodynamics. You describe a wing shape and the air
flowing past it in a small language called AeroLang. AeroMorph checks that the
request makes physical sense, then calculates the lift and plots the pressure.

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
cargo run -- run demo.aero
cargo run -- run supersonic.aero
cargo run -- run sweep.aero
cargo run -- run compare.aero
```

`cargo run -- parse demo.aero` shows how AeroMorph understands a file, and
`cargo test` runs the tests.

## The language

| Statement | Meaning |
|---|---|
| `let foil = naca("2412")` | Name a wing shape, using a NACA four-digit code |
| `let wing = diamond(0.1)` | Name a diamond shape, here 10% as thick as it is long |
| `solve foil at { mach: 0.1, alpha: 5deg }` | Set the air speed and the angle of attack (`deg` or `rad`) |
| `output CL, CD, CP` | Ask for lift, shock drag (supersonic only) or the pressure plot |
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
   Above Mach 1, shock-expansion theory.
4. **Plot:** pressure and lift are drawn as SVGs.

Most of the subsonic work depends only on the wing's shape, so each shape is
prepared once and reused for every angle and speed in the file. For the 15 angles
above, that took about 25 ms instead of 370 ms on the author's computer, roughly
15 times as fast with identical answers. To measure it on yours:

```sh
cargo run --release -- time sweep.aero
```

There are no dependencies beyond the Rust standard library.

## Accuracy and limits

The subsonic solver is tested against a Karman-Trefftz airfoil, which has an exact
solution. Lift agrees to within 0.02%. The pressure coefficient differs by 0.006
on average and by 0.06 at worst, at the nose.

The supersonic solver is tested against the shock and expansion tables in NACA
Report 1135, and against linear theory for thin wings at small angles.

- Friction is ignored, so there is no friction drag and no stall. Below Mach 1,
  angles above 10 degrees give a warning and angles above 20 degrees are rejected.
- Mixed flow is not supported: the air must be slower than sound everywhere on the
  airfoil, or faster than sound everywhere with shocks attached to the nose.
- Subsonic shapes are NACA four-digit sections from 5% to 30% thick. Supersonic
  shapes are symmetric diamonds from 1% to 30% thick, up to Mach 5.
- Everything is two-dimensional.

This is a hobby project. Do not use it to design anything that has to fly safely.

## Ideas for later

- Sweeps over speed as well as angle
- Transonic flow through [SU2](https://su2code.github.io)

## Licence

[MIT](LICENSE)
