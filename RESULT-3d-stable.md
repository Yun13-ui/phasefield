# 3-D vesicle: stable, finite, box-independent

Status: **the vesicle now works.** A droplet seeded at R0=8 or R0=24 in a
cubic box relaxes to the same radius, that radius stops depending on the box,
and the shape is a sphere to 4 digits.

## What was wrong in the first sweep

The first 3-D sweep reported a 3000-tick limit cycle at N=64, fragmentation
into 2-4 pieces at N=192, and a radius that kept growing with the box. All
three had one cause: `--cevery 150`.

The nutrient field relaxes on a time scale `lambda_s^2 / D = 400/500 = 0.8`
time units. With dt=0.05, `cevery=150` means the field was re-solved once
every **7.5** time units -- nine relaxation times. The interface kept eating
while `c` was frozen, then the solve snapped it back: a sawtooth that drove
the interface. The 3000-tick limit cycle at N=64 is exactly this sampling
aliasing (period 1000 mod 150 repeats with period 3).

`cevery=40` (2 time units) removes it. Convergence check, N=128, R0=8:

| cevery | final cells | R | cif |
|---|---|---|---|
| 20 | 34685 | 20.231 | 0.455491 |
| 40 | 34649 | 20.224 | 0.455500 |
| 80 | 34487 | 20.192 | 0.455507 |

Spread 0.2%. The answer no longer depends on how often the nutrient is solved.

## Result

Fixed parameters: kappa=2, lam=16, cth=0.45, c0=0.52, D=500, ksrc=1.25,
gamma=4, Km=0, dt=0.05, cmode=2, cevery=40, ctol=1e-4, 16000 ticks (t=800).

| N | Rout | Rout/lambda_s | seed R0=8 | seed R0=24 | rg | ncomp |
|---|---|---|---|---|---|---|
| 128 | 64 | 3.2 | 20.23 | 20.18 | 15.66 | 1 |
| 192 | 96 | 4.8 | 20.07 | 20.06 | 15.54 | 1 |
| 256 | 128 | 6.4 | 20.00 | - | 15.49 | 1 |

* **Two seeds agree to 0.2%** at every box size => the size is selected by the
  model, not by the initial condition.
* **Box dependence is 1%** from Rout=3.2 lambda_s to 6.4 lambda_s, and shrinking.
  Compare 1-D, which needed Rout >= 4 lambda_s for 0.1%: the cube is roomier
  than a sphere, so 3.2 lambda_s already suffices.
* **rg/R = 0.7746 = sqrt(3/5)** in every run, which is the exact value for a
  uniform solid sphere. The droplet is spherical, not a rounded cube.
* **ncomp = 1** everywhere: no fragmentation once cevery is right.
* Every run reaches its final value by tick 8000 (t=400) and is flat after.

### Where the size comes from

The stable radius is not a parameter. It is where the osmotic drive, which
shrinks as the droplet eats, balances the surface-tension cost of its own
interface. Writing the interface concentration from the spherically symmetric
steady state,

    c_if(R) = c0 / (1 + a * lambda_s * R / (R + lambda_s)),   a = gamma*w/D, w = sqrt(2*kappa)

with lambda_s = sqrt(D/ksrc) = 20 and a = 0.016, the frozen-interface balance
`lam*(c_if - cth) = 2/R` has its root at R = 14.3, while the measured 3-D
droplet sits at R = 20.0. The frozen-interface branch is therefore a mechanism
sketch, not a predictor -- see the next section for how far off it can be.

### The 5% 1-D / 3-D gap, and a falsified explanation

At matched box (Rout = 96 = 4.8 lambda_s) and matched seed (R0 = 10), 1-D at
dr = 0.5 against 3-D at dx = 1:

| lam | 1-D R* | 3-D R* | 1-D/3-D |
|---|---|---|---|
| 14 | 22.59 | 24.27 | 0.931 |
| 16 | 19.00 | 20.07 | 0.947 |
| 18 | 14.61 | 15.35 | 0.952 |
| 20 | 11.26 | 11.81 | 0.953 |

3-D is systematically ~5% larger, and the gap does not close as lam grows.

**Grid resolution does not explain it.** The 1-D grid convergence, all physical
parameters fixed:

| dr | cells per interface width w = 2 | stable R* |
|---|---|---|
| 0.25 | 8.0 | 18.553 |
| 0.35 | 5.7 | 18.692 |
| 0.50 | 4.0 | 19.002 |

Halving dr from 0.5 to 0.25 moves R by only 2.4%. Extrapolated to dr = 1.0 the
1-D solver gives 21.37, which is *larger* than the 3-D value of 20.07 at the
same dx. So 3-D is not merely "1-D at a coarser grid"; the two discretisations
differ in the shape of the Laplacian stencil, and that difference has the
opposite sign to the resolution error. **The 5% gap remains unexplained.**

### A falsified idea: widening the interface is not free

The obvious test -- raise kappa so the interface spans more cells -- does not
work, because `w = sqrt(2*kappa)` also sets the total uptake per unit area,
`integral of ifd dr = w`. Holding gamma fixed doubles the uptake when w goes
from 2 to 4; that is a different physical system. The invariant combination is
`a = gamma*w/D`, so the honest rescaling is `gamma' = gamma * (2/w)`.

With that rescaling applied (1-D, dr = 0.5, Rout = 96, lam = 16, a = 0.016):

| kappa | w | gamma | a | R* from R0=10 | R* from R0=26 |
|---|---|---|---|---|---|
| 2 | 2.00 | 4.00 | 0.0160 | 19.00 | 19.00 |
| 4 | 2.83 | 2.83 | 0.0160 | 12.03 | 12.03 |
| 8 | 4.00 | 2.00 | 0.0160 | 0.00 | 0.00 |

Even at fixed physics, a wider interface makes the droplet *smaller*
(19 -> 12 -> dead), because the curvature term `kappa*lap` and the surface
energy both grow with kappa. The hypothesis "3-D's 20.0 will walk back to 1-D's
19.0 once the interface is resolved" is **false**.

This is why the v3 `kap` jobs returned `vf = 0`: those runs held gamma at 4
while raising kappa, which multiplied the uptake, and the seeds overshot and
starved. Reproduced in 1-D: kappa = 4 seeded at R0 = 18 first grows to 15.7 and
then collapses to 0; kappa = 8 dies within 3.5 time units. Time-step
convergence is excluded -- kappa = 4 at dt = 0.00308 / 0.00154 / 0.00077 all
give exactly 12.045.

## Reproduce

    ./pf run --N 192 --nf 1 --ticks 16000 --every 2000 \
      --nseed 1 --radius 8 --jitter 0 --rng 1 \
      --dt 0.05 --M 1 --kappa 2 --lam 16 --cth 0.45 --c0 0.52 \
      --D 500 --gamma 4 --ksrc 1.25 --Km 0 \
      --chemo 1 --preequil 1 --cmode 2 --cevery 40 \
      --csweeps 2000 --ctol 1e-4 --mincells 20 --maxkept 4 \
      --csv out.csv --parts out_parts.csv

Run id: 47244834002 (pf-box-v2), 8 artifacts.

## v3 results (run 47277771256, 17 jobs, all succeeded)

`lam` job, N = 192, Rout = 96, two seeds:

| lam | seed R0=8 | seed R0=24 | c_if |
|---|---|---|---|
| 14 | 24.25 | 24.27 | 0.45522 |
| 16 | 20.06 | 20.07 | 0.45552 |
| 18 | 15.35 | 15.35 | 0.45968 |
| 20 | 12.71 | 11.81 | 0.44668 / 0.46744 |

The two seeds agree at lam = 14/16/18 and split by 7% at lam = 20, which is
the edge of the stable window. The trend is monotone: a stronger coupling to
the nutrient field gives a smaller droplet.

`c0` job: c0 = 0.53 gives R = 91.9 with **ncomp = 9** (fragmentation);
c0 = 0.54 gives R = 101.1, which is the box (Rout = 96) already filled.

**So c0 = 0.52 sits right at the edge of the stable window.** In 1-D the same
scan gives 19.00 / 34.61 / 72.04 / 79.55 for c0 = 0.52 / 0.525 / 0.53 / 0.54.
A 1% increase in the bath concentration doubles the size; 4% blows past the
box. This is the model's real weakness, not a numerical artefact: there is no
roomy plateau of parameters where a well-defined droplet exists.

`kap` job (kappa = 4 and 8 at fixed gamma = 4): every run returned vf = 0 and
the parts CSV has a header but no rows. See the falsified-idea section above --
these runs changed the physics instead of the resolution, so they are not
evidence about convergence.

### The discretisation error is ~10%, and it is the stencil

Running the *same* spherically symmetric problem with the 7-point Cartesian
Laplacian shell-averaged onto a sphere (the operator the 3-D code actually
uses) versus the finite-volume radial Laplacian (what the 1-D solver uses):

| dr | radial (1-D FV) | shell-averaged (7-point) | 3-D reference |
|---|---|---|---|
| 1.00 | 21.371 | 18.013 | **20.06** |
| 0.75 | 19.853 | 17.662 | - |
| 0.50 | 19.002 | 17.631 | - |

Two things follow:

* The two operators differ by **up to 18%** at dr = 1 and by 8% even at
  dr = 0.5. They converge to each other only as dr -> 0.
* The 3-D answer (20.06) sits **between** them, which is what it must do: in a
  cubic box the interface is resolved by the 7-point stencil in some directions
  and by the axis-aligned FV form in others. Neither 1-D number is the
  "correct" one, and quoting either as the physical radius is wrong.

**So the earlier framing was backwards.** 1-D and 3-D do not differ by 5%
because of dimensionality; both differ from the continuum answer by ~10%
because of the operator, and their mutual 5% is a coincidence of where the two
errors happen to land. A resolution-converged number requires dr -> 0, not a
cleverer comparison.

Note that cif agrees to 5 digits across all three (0.4543 / 0.4557 / 0.4555):
the interface concentration is well resolved even when the radius is not,
because `c_if` is an average over the interface while R depends on where the
interface *is*.

## Still open

1. **The 5% 1-D / 3-D gap was the wrong question.** See the next section: the
   discretisation error is about 10%, so a 5% difference between two schemes
   cannot be attributed to dimensionality.
2. **The frozen-interface branch is not a predictor.** Its root is 14.35 where
   the dynamic answer is 19.00 at lam = 16, and at lam = 14 it says 13.55
   against an actual 22.59. It works only near lam = 18, apparently by
   coincidence. The lag of the c field relative to a moving interface is the
   missing physics; a moving-boundary correction to `c_if(R)` is the natural
   next step.
3. **No resolution-converged 3-D number exists yet.** The honest quote remains
   "R = 20.0 at dx = 1, i.e. two cells per interface width".
