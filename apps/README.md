# Browser apps

**Live: <https://akihiko-shimura.github.io/ndispers/>**

Two [marimo](https://marimo.io) notebooks that run entirely in the browser —
no server, no install. ndispers is a pure-Python wheel, numpy ships with Pyodide, and plotly installs from PyPI as a pure-Python wheel, so
the whole calculation happens client-side.

| app | what it does |
|---|---|
| `explorer.py` | plot any of n, n_g, GVD, TOD, dn/dT or walk-off against any of wavelength, temperature or angle, for every medium |

The explorer sweeps each medium over its own wavelength range, not a fixed
window: a 250-2000 nm sweep is empty for Ge or ZnGeP2. The range spans both
the Sellmeier validity range and the transparency range, since a crystal is
used well past the end of its fit (quartz: fit to 710 nm, transparent to
4 µm). The part outside the validity range is an extrapolation: the plot
shades it grey and a warning appears when the held wavelength lies there.
| `phasematching.py` | collinear SFG: phase-matching angles, acceptance bandwidths, walk-off, effective nonlinearity |

## Run locally

```
uv sync --group notebook
uv run marimo edit apps/explorer.py
```

## Build the static site

```
uv run marimo export html-wasm apps/explorer.py -o site/explorer --mode run
uv run marimo export html-wasm apps/phasematching.py -o site/phasematching --mode run
```

Each export is self-contained and can be served by any static host. Measured
on the explorer: about 3.7 s from page load to first result (Pyodide plus the
scientific stack is ~28 MB, cached by the browser afterwards), then ~60 ms to
redraw a 400-point dispersion curve and ~0.6 s when switching crystal, since
that rebuilds the symbolic derivatives.

## Notes on the physics

`phasematching.py` computes acceptance bandwidths as the full width of
sinc²(ΔkL/2) at a chosen threshold, solved with Brent's method rather than by
stepping to the first zero. Cross-checked against the step-and-`fullWidth`
implementation in `opt-workspace/notebooks/pmbandwidth_calc.py`, it agrees to
better than 0.1%.

The spectral acceptance is reported two ways, because they differ by exactly a
factor of two and only one matches published tables. Holding λ₂ at its stated
value and tuning λ₁ alone is what SNLO reports: β-BBO Type-I SHG of 800 nm
gives 1.00 nm·cm against the ~0.9 nm·cm in the literature. Tuning λ₁ and λ₂
together makes Δk move twice as fast — Δk depends on them only through 1/λ₁ and
1/λ₂ with equal weight — so that width is half, 0.50 nm·cm. It is the relevant
one when a single broadband beam supplies both photons. At 1.064 µm the two are
4.23 and 2.12 nm·cm.

Lengths default to 10 mm, so the tabulated ×L products read directly in
per-centimetre units. The units of the acceptance table are selectable —
wavelength in pm, nm or µm and angle in mdeg, mrad, µrad or deg — because the
values span decades across crystals and interactions; the defaults are pm and
mdeg.

The azimuthal cut φ is a control rather than a fixed value. A refractive index
in a uniaxial crystal does not depend on φ — which is why ndispers reports
`phi_rad` as `'arb'` — but d_eff does, through a sin(3φ) or cos(3φ) factor. At
φ = 0 the d22 term of a 3m crystal vanishes entirely: β-BBO Type-I SHG gives
0.018 pm/V there against 1.96 pm/V at the conventional φ = 30° cut. For a
principal plane of a biaxial crystal (LBO, KTP) the plane fixes one angle, so
there is no φ slider. d_eff is available for every non-centrosymmetric crystal
in the package since ndispers 0.10; the table under the plot lists the tensor
components, their reference measurement, and the Miller-rule value at the
chosen wavelengths.

## What the apps list

Every medium in the package except parameterisations kept only to reproduce
earlier calculations: the LBO sets other than `LBO_KK2018_*` and the
deprecated `AGS_Takaoka1999` are hidden
(`_HIDDEN` at the top of each app; the reasons are in the validation page's
*Module status* table).

## After a deploy

GitHub Pages sits behind a CDN that keeps the previous page for a few minutes.
Before judging a deploy in the browser, confirm the new code is being served:

```
curl -s "https://akihiko-shimura.github.io/ndispers/phasematching/?x=$RANDOM" | grep -c "<some new string>"
```
