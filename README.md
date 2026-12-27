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

## Try it

You need a recent version of [Rust](https://rustup.rs). Then:

```sh
git clone https://github.com/Sne-k/AeroMorph.git
cd AeroMorph
cargo run -- run demo.aero
```

`cargo run -- parse demo.aero` shows how AeroMorph understands a file, and
`cargo test` runs the tests.

## The language

| Statement | Meaning |
|---|---|
| `let foil = naca("2412")` | Name a wing shape, using a NACA four-digit code |
| `solve foil at { mach: 0.1, alpha: 5deg }` | Set the air speed and the angle of attack (`deg` or `rad`) |
| `output CL, CP` | Ask for the lift coefficient, the pressure plot, or both |

Requests that make no sense are rejected, with the place in the file:

```text
demo.aero:2:23: error: `mach` cannot be negative
```

## How it works

1. **Syntax:** a hand-written lexer and parser turn the text into a syntax tree.
2. **Semantic analysis:** units, ranges and names are checked, producing a
   solver-independent description of each case (AeroIR).
3. **Solver:** a vortex panel method (Kuethe and Chow) with 200 panels, plus a
   Prandtl-Glauert correction for compressibility.
4. **Plot:** the pressure is drawn as an SVG.

There are no dependencies beyond the Rust standard library.

## Accuracy and limits

The solver is tested against a Karman-Trefftz airfoil, which has an exact
solution. Lift agrees to within 0.02%. The pressure coefficient differs by 0.006
on average and by 0.06 at worst, at the nose.

- Friction is ignored, so there is no drag and no stall. Angles above 10 degrees
  give a warning, and angles above 20 degrees are rejected.
- The flow must stay below the speed of sound everywhere on the airfoil.
- Only two-dimensional NACA four-digit sections from 5% to 30% thick are supported.

This is a hobby project. Do not use it to design anything that has to fly safely.

## Ideas for later

- Supersonic flow by shock-expansion theory
- Sweeps over many angles and speeds
- Transonic flow through [SU2](https://su2code.github.io)

## Licence

[MIT](LICENSE)
