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

### Where the size comes from -- and why 1-D and 3-D disagreed

The stable radius is not a parameter. It is where the osmotic drive, which
shrinks as the droplet eats, balances the surface-tension cost of its own
interface. Writing the interface concentration from the spherically symmetric
steady state,

    c_if(R) = c0 / (1 + a * lambda_s * R / (R + lambda_s)),   a = gamma*w/D, w = sqrt(2*kappa)

with lambda_s = sqrt(D/ksrc) = 20 and a = 0.016, the mechanical balance
`lam*(c_if - cth) = 2/R` has its root at R = 14.3. The measured 3-D droplet sits
at R = 20.0 with c_if = 0.4555, giving `lam*(c_if-cth) = 0.089` against
`2/R = 0.100` -- a 12% mismatch. That mismatch was the open question.

**It is grid resolution, not dimensionality.** Running the 1-D solver at a
sequence of grid spacings, with every physical parameter held fixed:

| dr | cells per interface width w = sqrt(2*kappa) = 2 | stable R* |
|---|---|---|
| 0.50 | 4.0 | 19.00 |
| 0.75 | 2.7 | 19.85 |
| 1.00 | 2.0 | 21.37 |

The 3-D runs use dx = 1, i.e. **2 cells per interface width**, and give 20.00.
At equal resolution 3-D is therefore *smaller* than 1-D (20.0 vs 21.4), not
larger; the "5% 3-D gap" was an artefact of running 1-D at four times the
resolution of 3-D. A wider interface at fixed physics (kappa = 4 and 8, which
keep w/dx at 2.8 and 4.0) is the direct test, and is queued as the `kap` jobs
of v3.

This also explains the mechanical-balance mismatch: at dr = 0.5 the 1-D ratio
`lam*(c_if-cth) / (2/R)` is 0.82, at dr = 1.0 it is 0.73, and in 3-D it is 0.89.
None of them is 1.00, so the naive `2/R` curvature term is itself only
grid-accurate -- the discreteness error lives in the Laplace operator at the
interface, and it does not vanish until the interface is resolved by four or
more cells.

**Practical consequence:** the 3-D number to quote is not 20.0 as a converged
physical radius. It is "R = 20.0 at two cells per interface width"; the
resolution-converged value needs either kappa = 8 in 3-D or a finer grid, and
that is what v3 measures.

## Reproduce

    ./pf run --N 192 --nf 1 --ticks 16000 --every 2000 \
      --nseed 1 --radius 8 --jitter 0 --rng 1 \
      --dt 0.05 --M 1 --kappa 2 --lam 16 --cth 0.45 --c0 0.52 \
      --D 500 --gamma 4 --ksrc 1.25 --Km 0 \
      --chemo 1 --preequil 1 --cmode 2 --cevery 40 \
      --csweeps 2000 --ctol 1e-4 --mincells 20 --maxkept 4 \
      --csv out.csv --parts out_parts.csv

Run id: 47244834002 (pf-box-v2), 8 artifacts.

## Still open

1. **Resolution convergence in 3-D**: v3 job `kap` runs kappa=4 (2.8 cells per w)
   and kappa=8 (4.0 cells per w); if R walks from 20.0 toward the 1-D converged
   19.0, resolution is confirmed as the whole story.
2. **lambda scan** from v1 was taken with the broken cevery; v3 job `lam`
   redoes lambda=14..20.
3. **c0 scan** (v3 job `c0`) checks that the droplet grows with drive as the
   analytic picture predicts -- a size that ignores c0 would mean the number is
   set by the box or the grid, not by the physics.
