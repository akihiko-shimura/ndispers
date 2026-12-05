# /// script
# requires-python = ">=3.11"
# dependencies = ["ndispers==0.18.0", "numpy", "plotly"]
# ///
"""Refractive index explorer — browse ndispers media interactively.

Runs in the browser via marimo's WASM export; see apps/README.md.
"""
import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium", app_title="ndispers refractive index explorer")


@app.cell(hide_code=True)
def _():
    import marimo as mo
    return (mo,)


@app.cell(hide_code=True)
def _():
    import time

    _t0 = time.perf_counter()
    import numpy as np
    import plotly.graph_objects as go
    import ndispers as nd
    import ndispers.media.crystals as _C
    import ndispers.media.glasses as _G

    # Parameterisations kept in the package only to reproduce earlier
    # calculations are not offered in the apps: every LBO set except KK2018,
    # and the deprecated AGS_Takaoka1999 (see docs/validation.md, "Module status").
    _HIDDEN = lambda name: ((name.startswith("LBO_") and not name.startswith("LBO_KK2018"))
                            or name == "AGS_Takaoka1999")
    MEDIA = {}
    for _mod in (_C, _G):
        for _name in sorted(n for n in dir(_mod) if not n.startswith("_")):
            _obj = getattr(_mod, _name)
            if isinstance(_obj, type) and not _HIDDEN(_name):
                MEDIA[_name] = _obj
    IMPORT_S = time.perf_counter() - _t0
    return IMPORT_S, MEDIA, go, nd, np, time


@app.cell(hide_code=True)
def _(np):
    # method -> (label, unit, post-processing from ndispers' native unit)
    QUANTITIES = {
        "n": ("refractive index n", "", lambda v: v),
        "ng": ("group index n_g", "", lambda v: v),
        "GVD": ("GVD", "fs²/mm", lambda v: v),
        "TOD": ("TOD", "fs³/mm", lambda v: v),
        "dndT": ("dn/dT", "1/K", lambda v: v),
        "woa_theta": ("walk-off angle", "deg", np.degrees),
    }
    # variable -> (label, unit, fallback sweep when the docstring says nothing)
    VARIABLES = {
        "wl": ("wavelength", "nm", (250.0, 2000.0)),
        "T": ("temperature", "°C", (-50.0, 300.0)),
        "angle": ("angle", "deg", (0.0, 90.0)),
    }

    def wl_ranges_nm(medium):
        """(validity, transparency, sweep) of a medium, in nm.

        validity is where the Sellmeier fit was made and transparency is where
        the medium can be used; either is None when the docstring gives no
        figures. The sweep spans both: a fixed 250-2000 nm window is useless
        for Ge or ZnGeP2, and the validity range alone stops quartz at 710 nm
        although it is used to 4 µm. Outside the validity range the result is
        an extrapolation, which the plot shades and the controls warn about.
        """
        import re
        doc = type(medium).__doc__ or ""
        found = []
        for pattern in (r"Validity range\s*\n\s*-+\s*\n(.{0,600}?)(?:\n\s*\n|$)",
                        r"Transparency range\s*:([^\n]*)"):
            m = re.search(pattern, doc, re.S)
            got = m and re.search(
                r"(\d+\.?\d*)\s*(?:µm|um)?\s*(?:to|-|–)\s*(\d+\.?\d*)", m.group(1))
            lo, hi = (float(got.group(1)) * 1e3, float(got.group(2)) * 1e3) if got else (0, 0)
            found.append((lo, hi) if hi > lo else None)
        # the package's own figure is the one its ValidityWarning uses; the
        # docstring section is prose and its first span can be a sub-range
        rng = getattr(medium, "_wl_range", None)
        if rng:
            found[0] = (rng[0] * 1e3, rng[1] * 1e3)
        validity, transparency = found
        spans = [r for r in found if r]
        sweep = ((min(r[0] for r in spans), max(r[1] for r in spans))
                 if spans else VARIABLES["wl"][2])
        return validity, transparency, sweep

    return QUANTITIES, VARIABLES, wl_ranges_nm


@app.cell(hide_code=True)
def _(IMPORT_S, MEDIA, mo, nd):
    mo.md(
        f"""
    # ndispers explorer

    Refractive index and its derived quantities for {len(MEDIA)} media, computed
    in your browser — no server, no install. Powered by
    [ndispers {nd.__version__}](https://github.com/akihiko-shimura/ndispers).

    <sub>import took {IMPORT_S:.2f} s</sub>
    """
    )
    return


@app.cell(hide_code=True)
def _(MEDIA, mo):
    medium = mo.ui.dropdown(
        options=list(MEDIA), value="BetaBBO_Eimerl1987", label="Medium"
    )
    pol = mo.ui.radio(options=["o", "e"], value="o", inline=True)
    T = mo.ui.number(-50, 300, value=25, step=1)
    angle = mo.ui.number(0, 90, value=0, step=0.1)
    medium
    return T, angle, medium, pol


@app.cell(hide_code=True)
def _(MEDIA, T, angle, medium, np, pol):
    x = MEDIA[medium.value]()
    IS_ISOTROPIC = len(x.symbols) == 2

    def call(meth, wl):
        """Media differ in signature: isotropic ones take no angle or pol."""
        f = getattr(x, meth)
        if IS_ISOTROPIC:
            return f(wl, T.value)
        return f(wl, np.radians(angle.value), T.value, pol=pol.value)

    return IS_ISOTROPIC, call, x


@app.cell(hide_code=True)
def _(mo, x):
    # the docstring is preformatted, but its reference lines are long; render it
    # in a wrapping block rather than a code fence so it does not scroll sideways
    mo.md(
        '<div style="white-space:pre-wrap; overflow-wrap:anywhere; '
        'font-family:ui-monospace,monospace; font-size:0.82em; line-height:1.5">'
        + (x.__doc__ or "").strip().replace("&", "&amp;").replace("<", "&lt;")
        + "</div>"
    )
    return


@app.cell(hide_code=True)
def _(IS_ISOTROPIC, mo, pol, x):
    _pols = ["o"] if IS_ISOTROPIC else [pol.value]
    _md = "\n\n".join(
        f"$$n_{{{_p}}} = {x.n_latex(_p)}$$" for _p in _pols
    )
    mo.accordion({
        "Sellmeier equation as evaluated": mo.md(
            "What ndispers differentiates and evaluates, with the coefficients "
            "already substituted — not a quotation from the paper. **λ is in µm "
            "and T in °C in this expression.**\n\n" + _md
        )
    })
    return


@app.cell(hide_code=True)
def _(mo, wl_ranges_nm, x):
    VALID, TRANSP, (WL_LO, WL_HI) = wl_ranges_nm(x)
    # start inside the fit: 1064 nm when the fit covers it (within the 1 % the
    # warning below allows), else its middle
    _lo, _hi = VALID or (WL_LO, WL_HI)
    _default = 1064.0 if 0.99 * _lo <= 1064.0 <= 1.01 * _hi else round(0.5 * (_lo + _hi), 1)
    wl0 = mo.ui.number(WL_LO, WL_HI, value=_default, step=0.1)
    return TRANSP, VALID, WL_HI, WL_LO, wl0


@app.cell(hide_code=True)
def _(IS_ISOTROPIC, QUANTITIES, VARIABLES, mo):
    quantity = mo.ui.dropdown(
        options={v[0]: k for k, v in QUANTITIES.items()},
        value="refractive index n", label="Plot",
    )
    _vars = {v[0]: k for k, v in VARIABLES.items()
             if not (IS_ISOTROPIC and k == "angle")}
    variable = mo.ui.dropdown(options=_vars, value="wavelength", label="against")
    return quantity, variable


@app.cell(hide_code=True)
def _(IS_ISOTROPIC, T, TRANSP, VALID, angle, mo, pol, quantity, variable, wl0):
    # held values in the order the methods take them: n(wl, angle, T, pol)
    def _box(label, widget, width="5.5rem"):
        return mo.vstack(
            [mo.md(f"<sub>{label}</sub>"),
             mo.Html(f'<div style="width:{width}">{widget}</div>')],
            gap=0,
        )

    _boxes = [_box("λ (nm)", wl0)]
    if not IS_ISOTROPIC:
        _boxes += [_box("θ or φ (deg)", angle), _box("T (°C)", T),
                   _box("pol", pol, "5rem")]
    else:
        _boxes += [_box("T (°C)", T)]

    # the same 1 % grace band as the package's ValidityWarning, so 1064 nm in a
    # fit that ends at 1060 nm stays quiet here as it does in Python
    _warn = []
    if VALID and not 0.99 * VALID[0] <= wl0.value <= 1.01 * VALID[1]:
        _warn.append(f"λ = {wl0.value:g} nm is outside the Sellmeier validity range "
                     f"{VALID[0]:g}-{VALID[1]:g} nm: the values are an extrapolation of the fit.")
    if TRANSP and not TRANSP[0] <= wl0.value <= TRANSP[1]:
        _warn.append(f"λ = {wl0.value:g} nm is outside the transparency range "
                     f"{TRANSP[0]:g}-{TRANSP[1]:g} nm: the medium absorbs here.")

    mo.vstack([
        mo.hstack(_boxes, justify="start", gap=0.5),
        mo.hstack([quantity, variable], justify="start", gap=0.75),
    ] + [mo.callout(mo.md("  \n".join(_warn)), kind="warn")] * bool(_warn), gap=0.4)
    return


@app.cell(hide_code=True)
def _(
    IS_ISOTROPIC, QUANTITIES, T, VALID, VARIABLES, WL_HI, WL_LO, angle, go, mo,
    np, pol, quantity, time, variable, wl0, x,
):
    _q, _v = quantity.value, variable.value
    _qlabel, _qunit, _post = QUANTITIES[_q]
    _vlabel, _vunit, (_lo, _hi) = VARIABLES[_v]
    if _v == "wl":                          # this medium's range, not a fixed window
        _lo, _hi = WL_LO, WL_HI

    _sweep = np.linspace(_lo, _hi, 400)
    if _v == "angle":                       # keep off the exact 0 and 90 poles
        _sweep = np.linspace(0.02, 89.98, 400)

    # hold the two variables that are not being swept at their control values
    _held = {"wl": wl0.value, "T": T.value, "angle": angle.value}
    _held[_v] = _sweep
    _held["wl"] = np.asarray(_held["wl"]) * 1e-3          # nm on screen, µm inside

    _t0 = time.perf_counter()
    _f = getattr(x, _q)
    if IS_ISOTROPIC:
        _y = _post(_f(_held["wl"], _held["T"]))
    else:
        _y = _post(_f(_held["wl"], np.radians(_held["angle"]), _held["T"], pol=pol.value))
    _elapsed = time.perf_counter() - _t0

    # a held variable that is not swept is fixed; say so in the subtitle
    # symbols, as in the phase-matching app's plot titles: λ, T, and θ or φ
    # (whichever angle this medium varies)
    _angle_name = "φ" if getattr(x, "phi_rad", None) == "var" else "θ"
    _fixed = ", ".join(
        f"{sym} = {v:g}{u}"
        for k, sym, v, u in (("wl", "λ", wl0.value, " nm"), ("angle", _angle_name, angle.value, "°"),
                             ("T", "T", T.value, " °C"))
        if k != _v and not (IS_ISOTROPIC and k == "angle")
    )

    _ylab = _qlabel + (f" ({_qunit})" if _qunit else "")
    _fig = go.Figure(
        go.Scatter(
            x=_sweep, y=np.broadcast_to(_y, _sweep.shape), mode="lines",
            hovertemplate=f"{_vlabel} %{{x:.4g}} {_vunit}<br>"
                          f"{_qlabel} %{{y:.6g}} {_qunit}<extra></extra>",
        )
    )
    _fig.update_layout(
        title=dict(
            text=f"{type(x).__name__}   {_fixed}"
                 + ("" if IS_ISOTROPIC else f", pol = {pol.value}"),
            font_size=11, x=0, xanchor="left", y=0.97, yanchor="top",
        ),
        xaxis_title=f"{_vlabel} ({_vunit})",
        yaxis_title=_ylab,
        width=560,
        margin=dict(l=60, r=20, t=58, b=45),
        height=310,
        font_size=11,
        template="plotly_white",
        showlegend=False,
        modebar=dict(orientation="v"),
    )
    # grey where the curve is an extrapolation of the Sellmeier fit
    _shaded = [(a, b) for a, b in ((WL_LO, VALID[0]), (VALID[1], WL_HI)) if b > a] \
        if _v == "wl" and VALID else []
    for _a, _b in _shaded:
        _fig.add_vrect(x0=_a, x1=_b, fillcolor="rgba(0,0,0,0.08)", line_width=0,
                       layer="below")

    # a flat curve is usually physics, not a bug: say which
    _yy = np.asarray(_y)
    _flat = _yy.ndim == 0 or np.ptp(_yy) <= 1e-12 * max(abs(np.max(_yy)), 1e-30)
    if _flat and _v == "angle":
        _note = ("  ·  flat because the ordinary index of a uniaxial crystal "
                 "has no angle dependence — switch to pol = e"
                 if pol.value == "o" else
                 "  ·  this quantity does not depend on the angle here")
    elif _flat and _v == "T":
        _note = "  ·  flat because this medium's Sellmeier equation has no temperature term"
    elif IS_ISOTROPIC:
        _note = "  ·  isotropic medium: angle and polarization ignored"
    else:
        _note = ""
    if _v == "wl":
        _note += f"  ·  swept over this medium's own range, {WL_LO:g}-{WL_HI:g} nm"
        if _shaded:
            _note += (f"  ·  grey: outside the Sellmeier validity range "
                      f"{VALID[0]:g}-{VALID[1]:g} nm, extrapolated")

    mo.vstack([
        _fig,
        mo.md(f"<sub>400 points: {1e3 * _elapsed:.0f} ms{_note}</sub>"),
    ])
    return


@app.cell(hide_code=True)
def _(call, mo, time, wl0):
    _rows = []
    _t0 = time.perf_counter()
    for _label, _meth, _unit in [
        ("n", "n", ""),
        ("dn/dλ", "dn_wl", "1/nm"),
        ("group index n_g", "ng", ""),
        ("group velocity", "GV", "µm/fs"),
        ("GVD", "GVD", "fs²/mm"),
        ("TOD", "TOD", "fs³/mm"),
        ("dn/dT", "dndT", "1/K"),
        ("walk-off θ", "woa_theta", "deg"),
    ]:
        try:
            _v = float(call(_meth, wl0.value * 1e-3))   # nm -> µm
            if _meth == "woa_theta":
                _v = _v * 180 / 3.141592653589793
            elif _meth == "dn_wl":
                _v = _v * 1e-3                       # per µm -> per nm
            _rows.append(f"| {_label} | {_v:.6g} | {_unit} |")
        except Exception as _e:                       # medium may not define it
            _rows.append(f"| {_label} | — | {type(_e).__name__} |")
    _derived_s = time.perf_counter() - _t0

    mo.md(
        "| quantity | value | unit |\n|---|---|---|\n"
        + "\n".join(_rows)
        + f"\n\n<sub>all eight quantities: {1e3 * _derived_s:.0f} ms"
        " (the first call on a medium loads its pre-generated functions)</sub>"
    )
    return


if __name__ == "__main__":
    app.run()
