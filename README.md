# Visco-piezoelectricity in soft polymer networks

Representative-volume-element simulations of time-dependent piezo- and
flexoelectric response in elastomers built from two populations of
viscoelastic strands. The code accompanies the manuscript *Visco-piezo-
electricity and visco-flexoelectricity in soft polymer networks* and
reproduces every numerical figure in it.

The physical claim the code supports is that a centrosymmetric network can be
made piezoelectric by a **kinetic** asymmetry rather than a crystallographic
one: give two otherwise identical strand populations different relaxation
behavior and the cell acquires a frequency-dependent polarization response.

---

## Contents

| File | Role |
|---|---|
| `coarsening_rve.py` | The model. One RVE, one loading protocol, one trajectory. Importable and runnable from the command line. |
| `rve_studies.py` | The paper. Six parameter studies built on `coarsening_rve.py`, each producing a publication figure and its data file. |

---

## Requirements

Python 3.8 or later with NumPy and Matplotlib. Nothing else.

```bash
pip install numpy matplotlib
```

Figures are written as PDF with Type 42 (TrueType) fonts embedded, so text
remains editable in Illustrator or Inkscape.

---

## Quick start

Reproduce the full figure set:

```bash
python rve_studies.py --study all --outdir out
```

Run a single trajectory and inspect it:

```bash
python coarsening_rve.py --m 4 --eq-frac 1.0 --outdir out --prefix coarse_m4
```

Note the default `--eq-frac 0.0` is the **pure Maxwell fluid**, which has no
equilibrium stiffness and therefore no static piezoelectric response. For a
viscoelastic *solid* pass `--eq-frac 1.0`. All studies in `rve_studies.py` use
the solid.

---

## The model

**Geometry.** Eight strands connect a shared central junction to the corners of
a cube,

    X_a = (r_e / sqrt(3)) (±1, ±1, ±1),    r_e = b sqrt(n),

in the Arruda–Boyce eight-chain arrangement. The four corners with `X_3 > 0`
carry the **modified** strands; the four with `X_3 < 0` carry the **reference**
strands.

**Strand rheology.** Each strand is a standard linear solid: an equilibrium
spring of stiffness `k_eq = eta k` in parallel with a Maxwell branch (spring
`k` in series with a dashpot `c = k tau`),

    q' = r' - q / tau,    f = k_eq r + k q,    r = x_end - x_J.

`eta = 0` recovers a Maxwell fluid; `eta > 0` gives a solid with a non-relaxing
equilibrium branch. The parameter is exposed as `--eq-frac` and is interpreted
loosely as a degree of cure.

**Two independent design knobs.** Gaussian elasticity gives
`k_ref = 3 kT / (n b^2)`. The modified strands differ from the reference
strands through

- *segmental coarsening* by a factor `m` — fewer, larger Kuhn segments at fixed
  contour length, so `k -> k/m` and `tau -> m tau` with the dashpot drag `c`
  invariant;
- *excess drag* by a factor `d` — `tau -> d tau`, i.e. `c -> d c`, at fixed
  stiffness.

Together `k_top = k_ref / m` and `tau_top = d m tau_ref`. The two limits that
matter are `d = 1, m > 1` (**segmental coarsening**: stiffness contrast) and
`m = 1, d > 1` (the **sluggish** design: matched stiffness, asymmetric
dissipation).

> **A note on terminology.** The sluggish design is a *longitudinal
> quadrupole*, and the manuscript introduces it that way. In the code and in
> the output filenames it is called `sluggish` throughout, because bare
> "quadrupole" is reserved in the paper for the network multipole tensor of
> the formal theory, which is a different object.

**Boundary condition.** Affine Dirichlet on *every* strand end,
`x_end(t) = F(t) X_a`, with `F = diag(lam^-1/2, lam^-1/2, lam)` so that
`det F = 1`. No end is pinned. The junction is then free to find force balance,
and the polarization measures only the **non-affine** junction displacement.
Clamping a subset of ends is not an affine boundary condition and injects a
spurious polarization; the `--junction affine` option clamps the junction (not
the ends) and exists purely as a diagnostic, to isolate how much response the
non-affine relaxation removes.

**Loading.** `--load piezo` oscillates the homogeneous stretch,
`lam(t) = lam0 + A sin(wt)`. `--load flexo` oscillates the strain *gradient*,
`dlam/dX3 = A sin(wt)`, so the local stretch `lam(X3,t) = lam0 + A sin(wt) X3`
is evaluated pointwise at each end.

**Polarization.** Each strand dipole is slaved to its end-to-end vector,
`p_a = (mu/b) r_a`, so

    P(t) = (mu / (b V0)) sum_a r_a(t).

Results are reported as `P_3 / P*` with the geometric scale

    P* = 4 mu r_e / (sqrt(3) b V0),

which is O(1) and independent of the arbitrary choices of `mu`, `b`, `n`
and `V0`.

**Integration.** Classical RK4 from a force-balanced initial junction (the
`k`-weighted centroid of the ends), which is off-center whenever `m != 1`.

**Built-in sanity checks.** `--m 1 --drag-factor 1` is centrosymmetric and
`P_3` vanishes identically. `--m 1 --drag-factor d>1` holds the static null
while the AC response turns on with the drag contrast.

---

## `coarsening_rve.py` — options

| Option | Default | Meaning |
|---|---|---|
| `--m` | `4.0` | coarsening factor |
| `--drag-factor` | `1.0` | `c_top / c_ref`; `>1` adds drag independently of stiffness |
| `--eq-frac` | `0.0` | `k_eq / k`; `0` is a Maxwell fluid, `>0` a solid |
| `--load` | `piezo` | `piezo` (homogeneous stretch) or `flexo` (strain gradient) |
| `--junction` | `free` | `free` (force balance) or `affine` (clamped; diagnostic only) |
| `--dynamics` | `overdamped` | `overdamped` or `inertial` |
| `--corner-span` | `cube` | `cube` seats all corners at `r_e`; `rms` seats coarsened corners at `sqrt(m) r_e` |
| `--n`, `--b`, `--kT` | `100`, `1`, `1` | monomers per reference chain, monomer length, thermal energy |
| `--mu`, `--V0` | `1`, cube from `n,b` | monomer dipole, RVE volume |
| `--tau` | `1.0` | reference relaxation time |
| `--lam0`, `--A` | `1.0`, `0.3` | mean stretch and amplitude; requires `A < lam0` |
| `--omega` | `0.5` | drive angular frequency |
| `--dt`, `--periods`, `--t-end` | `0.01`, `8`, — | time step and run length |
| `--snapshots` | `6` | RVE configurations drawn over the final period |
| `--outdir`, `--prefix` | `.`, `rve` | output location and filename stem |
| `--no-plots` | off | write the CSV only |

At the default `lam0 = 1.0` the cycle spans compression and tension,
`1 - A <= lam <= 1 + A`, about the undeformed state.

Outputs: `<prefix>_timeseries.csv`, `<prefix>_timeseries.pdf` (stretch,
polarization, junction displacement, and the steady `P_3`–`lam` loop) and
`<prefix>_snapshots.pdf`.

---

## `rve_studies.py` — studies

```bash
python rve_studies.py --study {verify,coarsening,incompatibility,sluggish,frequency,headtohead,all} --outdir out
```

Every study writes `fig_<key>.pdf` and `data_<key>.csv`, so the study name, the
figure and the data file always carry the same stem.

| Study | Question | Outputs |
|---|---|---|
| `verify` | Does the code recover the known low-frequency limit? Symmetric null, then a drag sweep confirming the loss `∝ (d−1)`. | `fig_verify.pdf`, `data_verify.csv` |
| `coarsening` | What does a stiffness contrast produce? Spontaneous polarization, static piezoelectricity and an AC response emerge together with `m`; the DC is checked against the closed-form equilibrium result. | `fig_coarsening.pdf`, `data_coarsening.csv` |
| `incompatibility` | Can the static response be tuned away? No — it is independent of `eta` for *any* solid. Only the pure fluid removes it, at the cost of all equilibrium stiffness. | `fig_incompatibility.pdf`, `data_incompatibility.csv` |
| `sluggish` | What does a drag contrast alone produce? The static null is held exactly while the AC response grows with `d`. | `fig_sluggish.pdf`, `data_sluggish.csv` |
| `frequency` | How do the two designs separate in frequency? The flat DC branch separates cleanly from the loss peak near `w tau ~ 1`. | `fig_frequency.pdf`, `data_frequency.csv` |
| `headtohead` | The two designs side by side at matched `tau_top`, at `w = 0.5` and `w = 1`: off-axis versus centered Lissajous figures. | `fig_headtohead_w{0.5,1}.pdf`, `data_headtohead_w{0.5,1}.csv` |

Each study prints a quantitative check to stdout — the magnitude of the
symmetric null, the `(d−1)` fit residual, the DC-versus-closed-form error, the
variation of the static response over `eta`, and the static-to-AC ratio in the
quadrupole limit.

**Steady-state statistics.** Every study discards a settling window of at least
`12 tau_max` and averages over an integer number of drive periods, so the
sinusoid integrates to zero and does not bias the DC. The time step adapts as
`dt = clip(min(T/150, tau/20), 1e-3, 0.05)`. The reported quantities are the DC
level, the in-phase amplitude `a_in` (reactive) and the quadrature amplitude
`a_out` (dissipative).

---

## Reproducing the manuscript figures

```bash
python rve_studies.py --study all --outdir figures
```

Runtime is a few minutes on a laptop; the frequency sweep dominates. The run is
deterministic — there is no stochastic forcing — so the figures are
bit-reproducible for a given NumPy version.

---

## Citation

> M. Grasinger et al., *Visco-piezoelectricity and visco-flexoelectricity in
> soft polymer networks* (in preparation).

Please cite the paper if you use this code.
