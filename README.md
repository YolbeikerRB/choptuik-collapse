# Gravitational Collapse of a Scalar Field

This project numerically studies the gravitational collapse of a real, massless
scalar field minimally coupled to gravity in spherical symmetry. It can be
used to explore field dispersal and the formation of trapped regions as the
amplitude of the initial data varies, as in Choptuik's critical collapse problem.

The code is written in C; the main project source is in [`codes/`](codes/).
It provides three executables:

| Executable | Coordinates | Grid |
|---|---|---|
| `mkge-1-grid` | Polar-areal | One uniform grid |
| `mkge-fmr` | Polar-areal | Fixed mesh refinement (FMR) |
| `mkge-pg` | Painlevé–Gullstrand (PG) | One uniform grid |

## Physics and formulation

The Einstein–Klein–Gordon equations are solved in geometrized units with
$G=c=1$:

$$
G_{ab}=8\pi T_{ab},\qquad \nabla^a\nabla_a\phi=0,\qquad
T_{ab}=\nabla_a\phi\nabla_b\phi
-\tfrac12g_{ab}\nabla^c\phi\nabla_c\phi.
$$

In the following expressions, $d=\texttt{Dim}$ is the dimension of the
angular sphere, and the total spacetime dimension is $d+2$. The usual
physical case in 3+1 dimensions corresponds to `Dim = 2`. The code uses
$\Phi=\partial_r\phi$ and a momentum $\Pi$ whose definition depends on
the chosen metric.

### Polar-areal coordinates

The metric and variables are

$$
ds^2=-\alpha^2dt^2+a^2dr^2+r^2d\Omega_d^2,\qquad
\Phi=\partial_r\phi,\qquad
\Pi=\frac{a}{\alpha}\partial_t\phi.
$$

The field evolution equations used are

$$
\partial_t\Phi=\partial_r\left(\frac{\alpha}{a}\Pi\right),\qquad
\partial_t\Pi=\frac{1}{r^d}\partial_r
 \left(r^d\frac{\alpha}{a}\Phi\right).
$$

The compactness is $\mu=1-a^{-2}$. Polar-areal coordinates become
unsuitable near a horizon; the code stops the evolution when the maximum
compactness approaches 1.

### Painlevé–Gullstrand coordinates

The PG implementation uses flat spatial slices and a radial shift:

$$
ds^2=-\alpha^2dt^2+(dr+\alpha\zeta\,dt)^2+r^2d\Omega_d^2,\qquad
\Pi=\frac{\partial_t\phi-\alpha\zeta\Phi}{\alpha}.
$$

With $\mu=\zeta^2=2m/r^{d-1}$, the apparent horizon is located at
$\mu=1$. The evolution equations are

$$
\begin{aligned}
\partial_t\phi &= \alpha(\Pi+\zeta\Phi),\\
\partial_t\Phi &= \partial_r[\alpha(\Pi+\zeta\Phi)],\\
\partial_t\Pi &= r^{-d}\partial_r[r^d\alpha(\Phi+\zeta\Pi)].
\end{aligned}
$$

The constraints determining $\mu$ and $\alpha$ are integrated radially:

$$
\partial_r\mu=\frac{8\pi r}{d}
 (\Pi^2+\Phi^2+2\zeta\Phi\Pi)-\frac{d-1}{r}\mu,\qquad
\partial_r\ln\alpha=-\frac{8\pi r}{d\zeta}\Pi\Phi.
$$

The lapse is normalized to $\alpha=1$ at the outer boundary. The PG metric
is regular at the horizon and allows evolution to continue after its detection,
although this does not avoid the physical singularity or guarantee numerical
stability.

### Initial data and numerical method

Two families of profiles are provided, with amplitude `po`, center $r_0=20$
and width $\sigma=3$:

$$
\begin{aligned}
\text{A:}\quad &\phi(0,r)=p_0r^3e^{-((r-r_0)/\sigma)^2},\\
\text{B:}\quad &\phi(0,r)=\tfrac12p_0
 [1-\tanh((r^2-r_0^2)/\sigma^2)].
\end{aligned}
$$

Initially, $\Phi=\partial_r\phi$ is computed from the sampled profile using
the fourth-order `libfd` first derivative on each grid; regularity sets
$\Phi=0$ at the origin, and the outer boundary condition is applied separately.
Thus the initial derivative depends on resolution. Initially $\Pi=0$.
Near a collapse threshold, this discretization difference can affect the
outcome; check convergence before interpreting results.
Although the same profiles
are used in both formulations, the data are defined on different spatial
slices: the same amplitude does not necessarily represent the same physical
data or the same critical amplitude.

The evolution uses fourth-order Runge–Kutta integration in time and centered
finite differences in the interior. Regularity is imposed at the origin and a
no-incoming-mode condition at the outer boundary. PG also applies numerical
dissipation. The radial domain and time step are fixed in the code:
$r_{\min}=10^{-20}$, $r_{\max}=50$, $\Delta r=(r_{\max}-r_{\min})/np$
and $\Delta t=0.5\Delta r$. FMR uses four additional levels with refinement
factor 2, time subcycling, and refinement radii 6, 5, 4 and 2.

## Building

Requirements are `make`, a C compiler, and the HDF5 development library with
the `h5cc` compiler wrapper available on the `PATH`. For example, on
Debian/Ubuntu:

```bash
sudo apt install build-essential libhdf5-dev
make
```

Executables are created in `build/bin/`, the shared library in `build/lib/`,
and object files in `obj/`. Individual programs can also be built:

```bash
make 1-grid
make fmr
make pg
```

`make clean` removes `build/` and `obj/`.

The independent finite-difference library [`libfd/`](../libfd/) is required by
all three executables. It must be located next to this project's directory
at `../libfd`; `make` builds it automatically. For a fresh checkout, place it
there, for example:

```bash
git clone https://github.com/YolbeikerRB/libfd.git ../libfd
```

The solvers use its
second-order first-derivative operator in the interior. PG also uses its
fourth-order derivative at the outer boundary and its second-order KO filter,
with parity at the origin. The polar-areal characteristic boundary retains
its specialized sixth-order stencil. Run `make test` for the integration and
library tests.

## Running

From the project root, all three programs accept:

```text
build/bin/<executable> po np tmax Dim typeF saveD [tsave]
```

| Parameter | Meaning |
|---|---|
| `po` | Positive amplitude of the initial profile. |
| `np` | Number of intervals in the base grid; there are `np + 1` points. `1-grid` requires at least 6 and PG at least 10. |
| `tmax` | Initial number of iterations, **not** the final physical time; see the warning below. |
| `Dim` | Angular dimension `d`; use `2` for 3+1 dimensions. `1-grid` requires `Dim > 0`, and PG requires `Dim >= 1`. |
| `typeF` | Initial family: `A` or `B`. |
| `saveD` | `T` saves HDF5 snapshots; `F` does not. A log is written in both cases. |
| `tsave` | Snapshot interval in steps; optional, defaults to `10`. |

Examples:

```bash
build/bin/mkge-1-grid 1e-6 1000 100 2 A F
build/bin/mkge-fmr    1e-6 1000 100 2 A F
build/bin/mkge-pg     1e-6 1000 100 2 A T 50
```

FMR requires refinement radii to be aligned with the grids and their buffer
zones to be covered; low resolutions may be rejected. `1-grid` and PG share
argument parsing in [`parameters.c`](codes/common/parameters.c), while FMR
retains its own parser.

**Stopping:** `tmax` is generally not an effective execution limit: the code
may extend it while no horizon is detected. In polar-areal coordinates, it
stops near $\mu=1$; there are also step limits and a dispersal criterion.
PG attempts to continue for 2 units of coordinate time after detecting
$\mu\geq1$, but may stop earlier due to non-finite values, $\mu\geq1000$,
or the `5*np` step limit. PG checks for a horizon after the first step.

## Output

Output paths are relative to the directory from which the program is run:

- With `saveD=T`, polar-areal runs write to `Data/hdf5/CCA_2.0d_1.000e-06_1000.hdf5`
  for family A, `Dim=2`, `po=1e-6`, and `np=1000`. Family B uses `CCB`;
  PG uses `CCPGA` or `CCPGB`. The file contains `grid`, `Acop`, and per-step
  groups such as `000000`, with `time`, `sfield`, `fi`, `pi`, `aData`, and `alfa`.
- Each run appends a line to `Data/logs/fA-ac_2.000.dat` (or `fB...`) for
  polar-areal coordinates, or `Data/logs/fPGA-ac_2.000.dat` (or `fPGB...`)
  for PG. Each line contains a flag, amplitude, `np`, steps, and the maximum compactness reached;
  a position is added if the maximum is at least 0.85.
  **The `True` flag means maximum ≥ 0.85; it does not by itself confirm a
  horizon.** In PG the position is the outer horizon radius at the end if
  one is found; otherwise it is the position of the maximum reached.
- New runs do not create per-run directories or metadata. Previously created
  `Data/runs/` directories are left untouched. Generated data, build products,
  objects and Python caches are ignored by Git; this does not remove previously
  tracked files.

**HDF5 precautions:**

- **Saved output is overwritten when the filename already exists.** In
  particular, `1-grid` and FMR use the same filename for identical parameters.
  Filenames round `Dim` and `po`, so distinct inputs can also collide. Do not
  run simulations that use the same output paths concurrently; move or copy
  results you need to preserve before running again. `saveD=F` does not write
  HDF5, but still appends to the log.
- In PG, `aData` contains $\zeta$, not the polar-areal metric factor $a$.
  Therefore, tools that calculate $1-a^{-2}$ from `aData` are not directly
  compatible with PG; in PG the compactness is `aData²`.
- In `mkge-1-grid`, `sfield` contains `aData`, not the scalar field. FMR and
  PG save the field in `sfield`.

Visualization scripts are available in [`tools/plot/`](tools/plot/); check
their dependencies and assumptions before using them with each format.
The default paths match new polar-areal output. To select a previously created
isolated run, use
`python tools/plot/NewPlot_Data.py 1e-6 1000 2 A fi --run Data/runs/run-XXXXXX`.
For `Qtest`, also supply `--run2` and `--run4` for the runs at twice and
four times `np`; their parameters and method must match. These three runs must use
the same executable fingerprint and snapshot interval, and the snapshots
used by the test must have matching physical times. This script's derived
polar-areal quantities are not valid for PG data.

## Limitations and validation

Results are exploratory: check convergence with resolution, constraints,
and mass conservation before drawing physical conclusions. In preliminary
PG tests, the horizon radius in a strong-collapse case changed considerably
when the resolution was doubled; post-horizon evolution has not been
conclusively validated. Numerically detecting an apparent horizon also does
not by itself locate the global event horizon.

The lapse normalization on refined FMR levels is pending review. Existing
plotting tools also have dependencies or assumptions that may require
adaptation.
