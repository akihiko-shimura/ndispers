"""
Generate docs/materials/: one page per material, with the numbers, figures
and code samples computed from the package itself, plus an index page.

    uv run python tools/gen_material_pages.py

Run it after adding or editing a medium, and after editing this file
(test_material_pages_are_current fails until you do).

Every medium in ndispers.catalog() gets a page without being listed here:
classes are grouped by the part of the class name before the first
underscore (`LBO_KK2018_xy` -> LBO). MATERIALS below only adds what the
class names cannot say: a display name, the preferred source, the
quasi-phase-matching geometry and a note on which source to use.
"""
import contextlib
import hashlib
import inspect
import io
import re
import sys
import textwrap
import warnings
from math import ceil, floor, log10, pi, radians
from pathlib import Path

import numpy as np

import ndispers as nd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / 'docs' / 'materials'
T = 20                      # degC, used for every number on the pages
PLANES = ('xy', 'yz', 'zx')
STD_NM = (213, 266, 355, 400, 515, 532, 633, 800, 1030, 1064, 1550, 2000, 3000, 4000, 5000, 8000, 10600)
SHG_NM = (532, 800, 1030, 1064, 1550, 2000, 3000, 4000, 5000, 8000, 10600)
REF_UM = (1.064, 0.532, 1.55, 0.8, 0.633, 2.0, 4.0, 10.6)
MAX_SHG = 6                 # fundamentals listed in a phase-matching table

# keys: slug, name, anchor (section of the catalog page), primary (source
# part of the class name), qpm (class, angle argument as code, polarization),
# range (when the catalog has none), note (which source to use; statements
# taken from docs/validation.md)
MATERIALS = {
    'BetaBBO': dict(slug='beta-bbo', primary='Tamosauskas2018', anchor='beta-bbo',
                    note='`BetaBBO_Tamosauskas2018` for broadband, infrared and femtosecond work; '
                         '`BetaBBO_KK2010` for phase matching in the ultraviolet.'),
    'AlphaBBO': dict(slug='alpha-bbo', anchor='alpha-bbo'),
    'LBO': dict(primary='KK2018',
                note='`LBO_KK2018_*` is the recommended set: the only one that reproduces the observed '
                     'temperature of noncritical phase matching. The other four are kept to reproduce '
                     'earlier calculations.'),
    'KTP': dict(qpm=('KTP_xy', '0', 'o')),
    'AGS': dict(slug='aggas2', primary='Kato1996',
                note='`AGS_Kato1996` is recommended; `AGS_Takaoka1999` is deprecated.'),
    'AGSe': dict(slug='aggase2'),
    'ZGP': dict(primary='Das2003',
                note='`ZGP_Das2003` is recommended. `ZGP_Zelmon2001` is valid over 2–9 µm and should '
                     'not be used near 10.6 µm.'),
    'DKDP': dict(anchor='kdp'),
    'LB4': dict(name='LB4'),
    'Calcite': dict(name='Calcite'),
    'CLN': dict(slug='lithium-niobate-congruent', name='LiNbO₃ (congruent)', primary='Zelmon1997',
                qpm=('CLN_Jundt1997', 'pi / 2', 'e'),
                note='`CLN_Jundt1997` for quasi-phase matching (extraordinary ray, temperature-dependent, '
                     'to 5 µm); `CLN_Edwards1984` where the ordinary ray must depend on temperature '
                     '(to 3.4 µm); `CLN_Zelmon1997` for both rays at 21 °C.'),
    'MgOLN': dict(slug='lithium-niobate-mgo', name='MgO:LiNbO₃', qpm=('MgOLN_Zelmon1997', 'pi / 2', 'e'),
                  note='`MgOLN_Zelmon1997` has no temperature term (fitted at 21 °C). For '
                       'temperature-tuned quasi-phase matching in MgO-doped lithium niobate use `SLN`.'),
    'SLN': dict(slug='lithium-niobate-stoichiometric', name='SLN', qpm=('SLN', 'pi / 2', 'e')),
    'SLT': dict(slug='lithium-tantalate-stoichiometric', name='SLT', qpm=('SLT', 'pi / 2', 'e')),
    'FusedSilica': dict(slug='fused-silica', name='Fused silica'),
    'NBK7': dict(slug='n-bk7'),
    'Si': dict(slug='silicon'),
    'Ge': dict(slug='germanium'),
    'Diamond': dict(range=(0.226, 0.644)),
}


# --- figures: inline SVG, styled by docs/stylesheets/materials.css ----------

def nice_ticks(lo, hi, n=5):
    step0 = (hi - lo) / n
    mag = 10 ** floor(log10(step0))
    step = min((1, 2, 2.5, 5, 10), key=lambda m: abs(m * mag - step0)) * mag
    first, last = ceil(lo / step - 1e-9), floor(hi / step + 1e-9)
    digits = max(0, -floor(log10(step))) + (1 if round(step / mag, 6) == 2.5 else 0)
    return [round(i * step, 10) for i in range(first, last + 1)], step, digits


def line_chart(series, xlabel, ylabel, label, ylim=None, yticks=None):
    """series: [(name, [(xs, ys), ...])], up to four; each (xs, ys) is one
    unbroken stretch of the curve. Returns an inline <svg>."""
    W, H, ml, mr, mt, mb = 720, 380, 64, 28, 40, 50
    pw, ph = W - ml - mr, H - mt - mb
    allx = np.concatenate([np.asarray(xs, float) for _, segs in series for xs, _ in segs])
    ally = np.concatenate([np.asarray(ys, float) for _, segs in series for _, ys in segs])
    x0, x1 = float(allx.min()), float(allx.max())
    if ylim is None:
        pad = (ally.max() - ally.min()) * 0.05 or 0.01
        _, step, _ = nice_ticks(ally.min() - pad, ally.max() + pad)
        ylim = (floor((ally.min() - pad) / step) * step, ceil((ally.max() + pad) / step) * step)
    y0, y1 = ylim
    auto, _, ydig = nice_ticks(y0, y1)
    yticks = yticks or auto
    xticks, _, xdig = nice_ticks(x0, x1)

    def X(x): return ml + (x - x0) / (x1 - x0) * pw
    def Y(y): return mt + (y1 - y) / (y1 - y0) * ph

    o = [f'<svg class="nd-chart" viewBox="0 0 {W} {H}" role="img" aria-label="{label}">']
    for t in yticks:
        o.append(f'<line class="nd-grid" x1="{ml}" x2="{W - mr}" y1="{Y(t):.1f}" y2="{Y(t):.1f}"/>')
        o.append(f'<text class="nd-tick" x="{ml - 8}" y="{Y(t) + 4:.1f}" text-anchor="end">{t:.{ydig}f}</text>')
    o.append(f'<line class="nd-axis" x1="{ml}" x2="{W - mr}" y1="{mt + ph}" y2="{mt + ph}"/>')
    for t in xticks:
        o.append(f'<line class="nd-axis" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{mt + ph}" y2="{mt + ph + 5}"/>')
        o.append(f'<text class="nd-tick" x="{X(t):.1f}" y="{mt + ph + 20}" text-anchor="middle">{t:.{xdig}f}</text>')
    o.append(f'<text class="nd-label" x="{ml + pw / 2}" y="{H - 8}" text-anchor="middle">{xlabel}</text>')
    o.append(f'<text class="nd-label" x="{ml - 48}" y="{mt - 16}">{ylabel}</text>')
    lx = ml + 7.2 * len(ylabel) + 4
    for i, (name, segs) in enumerate(series, 1):
        for xs, ys in segs:
            pts = ' '.join(f'{X(x):.1f},{Y(y):.1f}' for x, y in zip(xs, ys))
            o.append(f'<polyline class="nd-line nd-s{i}" points="{pts}"/>')
        if len(series) > 1:
            o.append(f'<line class="nd-line nd-s{i}" x1="{lx}" x2="{lx + 22}" y1="{mt - 20}" y2="{mt - 20}"/>')
            o.append(f'<text class="nd-legend" x="{lx + 30}" y="{mt - 16}">{name}</text>')
            lx += 46 + 7.2 * len(name)
    o.append('</svg>')
    return ''.join(o)


def figure(svg, caption):
    return f'<figure class="nd-figure">{svg}<figcaption>{caption}</figcaption></figure>'


# --- small helpers ---------------------------------------------------------

def table(header, rows):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
    out += ['| ' + ' | '.join(str(c) for c in r) + ' |' for r in rows]
    return '\n'.join(out)


def run(snippet):
    """Execute a code sample and return what it prints."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(snippet, {})
    return buf.getvalue().rstrip()


def sample(snippet):
    return f'```python\n{snippet}```\n\n```text\n{run(snippet)}\n```'


def md(text):
    """Docstring prose -> one markdown paragraph."""
    return ' '.join(text.split()).replace('*', r'\*')


def sub(sym, ray):
    return f'{sym}<sub>{ray}</sub>' if ray else sym


def doc_sections(cls):
    """(lines before the first section, {section title: body}) of a class
    docstring; a section is a title line underlined with dashes."""
    lines = inspect.cleandoc(cls.__doc__).splitlines()
    head, secs, cur, i = [], {}, None, 0
    while i < len(lines):
        if lines[i].strip() and i + 1 < len(lines) and re.fullmatch(r'-{3,}', lines[i + 1].strip()):
            cur = lines[i].strip()
            secs[cur] = []
            i += 2
            continue
        (secs[cur] if cur else head).append(lines[i])
        i += 1
    return head, {k: textwrap.dedent('\n'.join(v)).strip('\n') for k, v in secs.items()}


def title_of(description):
    """'β-BBO (β-BaB₂O₄, barium borate) crystal' -> 'β-BBO (β-BaB₂O₄, barium borate)'"""
    depth, end = 0, len(description)
    for i, ch in enumerate(description):
        depth += (ch == '(') - (ch == ')')
        if depth == 0 and (description.startswith(', ', i) or description.startswith(' crystal', i)):
            end = i
            break
    full = description[:end]
    return full[0].upper() + full[1:] if 'a' <= full[0] <= 'z' else full


def source_file(cls):
    """The file that defines cls (same rule as tools/compile_media.py):
    crystals/__init__.py re-stamps __module__ on the classes it exports under
    an alias, so for those inspect.getsourcefile names the package, not the
    module holding the coefficients."""
    mod = sys.modules[cls.__module__]
    if hasattr(mod, '__path__'):
        mod, = (m for name, m in sys.modules.items()
                if name.startswith(cls.__module__ + '.') and any(v is cls for v in vars(m).values()))
    return Path(mod.__file__)


def constant(v):
    """A coefficient as text: a literal as written, a computed float tidied,
    a sequence item by item."""
    if isinstance(v, (tuple, list)):
        return ', '.join(constant(x) for x in v)
    return repr(v) if len(repr(v)) <= 12 else f'{v:.10g}'


def range_of(cls_name):
    return next(e['wl_range'] for e in nd.catalog() if e['name'] == cls_name)


# --- the media -------------------------------------------------------------

class Source:
    """One parameterisation of a material: a class, or the three
    principal-plane classes of a biaxial crystal."""

    def __init__(self, entries):
        self.entries = entries                                  # {plane or None: catalog entry}
        self.entry = next(iter(entries.values()))
        self.module = 'glasses' if self.entry['kind'] == 'glass' else 'crystals'
        self.objs = {p: getattr(getattr(nd.media, self.module), e['name'])() for p, e in entries.items()}
        self.obj = next(iter(self.objs.values()))
        self.names = [e['name'] for e in entries.values()]
        if None in entries:
            self.label = f'`{self.names[0]}`'
            self.kind = 'isotropic' if self.module == 'glasses' else 'uniaxial'
        else:
            self.label = f"`{self.names[0][:-2]}{{{','.join(entries)}}}`"
            self.kind = 'biaxial'
        self.range = self.entry['wl_range']
        self.rays = [r for r in {'isotropic': [''], 'uniaxial': ['o', 'e'], 'biaxial': ['x', 'y', 'z']}[self.kind]
                     if self._has(r)]

    def val(self, ray, method, wl, temp=T):
        """A dispersion quantity of a principal ray."""
        if self.kind == 'isotropic':
            return getattr(self.obj, method)(wl, temp)
        if self.kind == 'uniaxial':
            return getattr(self.obj, method)(wl, 0 if ray == 'o' else pi / 2, temp, pol=ray)
        plane = {'x': 'yz', 'y': 'zx', 'z': 'xy'}[ray]          # the o-ray of that plane
        return getattr(self.objs[plane], method)(wl, 0, temp, pol='o')

    def _has(self, ray):
        try:
            self.val(ray, 'n', 1.0)
            return True
        except ValueError:
            return False

    def covers(self, *wls):
        return self.range is not None and all(self.range[0] <= w <= self.range[1] for w in wls)

    def has_temperature_term(self, wl):
        return any(abs(self.val(r, 'n', wl, 120) - self.val(r, 'n', wl, 20)) > 0 for r in self.rays)

    def files(self):
        return {source_file(type(o)) for o in self.objs.values()}


class Material:
    def __init__(self, stem, sources):
        cfg = MATERIALS.get(stem, {})
        self.stem, self.cfg = stem, cfg
        self.sources = {k: Source(v) for k, v in sources.items()}
        self.primary = self.sources[cfg['primary']] if 'primary' in cfg else next(iter(self.sources.values()))
        if self.primary.range is None:
            self.primary.range = cfg['range']
        self.kind = self.primary.kind
        self.full = title_of(self.primary.entry['description'])
        self.name = cfg.get('name') or self.full.split(' (')[0].removesuffix(' glass')
        self.slug = cfg.get('slug', stem.lower())
        api = 'glasses' if self.kind == 'isotropic' else 'crystals'
        self.anchor = f'../api/{api}.md' + ('' if api == 'glasses' else '#' + cfg.get('anchor', stem.lower()))
        self.d = self.primary.entry['d_components']
        self.pm = bool(self.d) and len(self.primary.rays) > 1
        self.qpm = cfg.get('qpm')
        common = [u for u in REF_UM if all(t.covers(u) for t in self.sources.values())]
        own = [u for u in REF_UM if self.primary.covers(u)]
        self.ref = (common or own or [round(sum(self.primary.range) / 2, 2)])[0]

    def source_hash(self):
        files = {Path(__file__), ROOT / 'ndispers' / '_baseclass.py', *(ROOT / 'ndispers' / 'groups').glob('*.py')}
        files |= {f for s in self.sources.values() for f in s.files()}
        # sorted by content digest, so the result does not depend on where
        # the checkout or the installed package lives
        digests = sorted(hashlib.sha256(f.read_bytes()).hexdigest() for f in files)
        return hashlib.sha256(''.join(digests).encode()).hexdigest()[:16]


def materials():
    groups = {}
    for e in nd.catalog():
        parts = e['name'].split('_')
        plane = parts[-1] if parts[-1] in PLANES else None
        source = '_'.join(parts[1:-1] if plane else parts[1:])
        groups.setdefault(parts[0], {}).setdefault(source, {})[plane] = e
    return [Material(stem, sources) for stem, sources in groups.items()]


# --- page sections ---------------------------------------------------------

def quick_start(m):
    s, wl = m.primary, m.ref
    head = 'import ndispers as nd\n'
    if m.kind == 'isotropic':
        return head + f'''
m = nd.media.glasses.{s.names[0]}()
print(m)                                     # what it is and where it is valid

wl = {wl:g}                                   # µm
print(round(m.n(wl, {T}), 5))                 # refractive index at {T} degC
print(round(m.ng(wl, {T}), 5))                # group index
print(round(m.GVD(wl, {T}), 2), 'fs²/mm')     # group-velocity dispersion
'''
    head += 'from math import radians\n'
    if m.kind == 'uniaxial' and s.rays == ['e']:
        return head + f'''
m = nd.media.crystals.{s.names[0]}()         # extraordinary ray only
print(m)

wl = {wl:g}                                   # µm
print(round(m.n(wl, radians(90), {T}, pol='e'), 5))               # principal n_e at {T} degC
print(round(m.GVD(wl, radians(90), {T}, pol='e'), 2), 'fs²/mm')   # group-velocity dispersion
'''
    if m.kind == 'uniaxial':
        return head + f'''
m = nd.media.crystals.{s.names[0]}()
print(m)

wl = {wl:g}                                   # µm
print(round(m.n(wl, 0, {T}, pol='o'), 5))                # ordinary index at {T} degC
print(round(m.n(wl, radians(90), {T}, pol='e'), 5))      # principal extraordinary index
print(round(m.n(wl, radians(45), {T}, pol='e'), 5))      # e-ray at theta = 45 deg
print(round(m.GVD(wl, 0, {T}, pol='o'), 2), 'fs²/mm')    # group-velocity dispersion, o-ray
'''
    xy = s.objs['xy']
    assert abs(xy.n(wl, 0, T, pol='e') - s.val('y', 'n', wl)) < 1e-12       # the comments below
    assert abs(xy.n(wl, pi / 2, T, pol='e') - s.val('x', 'n', wl)) < 1e-12
    return head + f'''
xy = nd.media.crystals.{s.entries['xy']['name']}()   # one class per principal plane
print(xy)

wl = {wl:g}                                   # µm
print(round(xy.n(wl, 0, {T}, pol='o'), 5))               # o-ray of the xy plane: n_z at {T} degC
print(round(xy.n(wl, radians(0), {T}, pol='e'), 5))      # e-ray at phi = 0: n_y
print(round(xy.n(wl, radians(90), {T}, pol='e'), 5))     # e-ray at phi = 90 deg: n_x
'''


RAY_NAME = {'': 'n', 'o': 'ordinary (o)', 'e': 'extraordinary (e)', 'x': 'x axis', 'y': 'y axis', 'z': 'z axis'}


def dispersion(m):
    s = m.primary
    lo, hi = s.range
    wls = np.linspace(lo, hi, 240)
    cls = s.label.replace('`', '')
    fig = figure(line_chart([(RAY_NAME[r], [(wls, s.val(r, 'n', wls))]) for r in s.rays],
                            'Wavelength (µm)', 'Refractive index',
                            f'Refractive index of {m.name} from {lo:g} to {hi:g} micrometres'),
                 (f'Principal refractive indices of {m.name}' if len(s.rays) > 1 else f'Refractive index of {m.name}')
                 + f' at {T} °C, <code>{cls}</code>.')
    cols = [('n', '.4f'), ('GVD', '.1f')] if m.kind == 'biaxial' else [('n', '.4f'), ('ng', '.4f'), ('GVD', '.1f')]

    def head(meth, r):
        if meth == 'ng':
            return f'n<sub>g{"," + r if r else ""}</sub>'
        return sub(meth, r) + (' (fs²/mm)' if meth == 'GVD' else '')

    header = ['λ (nm)'] + [head(meth, r) for meth, _ in cols for r in s.rays]
    rows = [[w] + [f'{s.val(r, meth, w / 1000):{fmt}}' for meth, fmt in cols for r in s.rays]
            for w in STD_NM if s.covers(w / 1000)]
    return fig, table(header, rows)


def coefficients(s):
    by_ray, common = {}, []
    for key, v in s.obj.constants.items():
        v = constant(v)
        hit = re.fullmatch(r'_?(.+)_([oexyz])', key)
        if hit and s.kind != 'isotropic':
            by_ray.setdefault(hit[1], {})[hit[2]] = v
        else:
            common.append((key.lstrip('_'), v))
    out = []
    if by_ray:
        rays = [r for r in 'oexyz' if any(r in d for d in by_ray.values())]
        out.append(table(['Coefficient'] + rays,
                         [[k] + [d.get(r, '–') for r in rays] for k, d in by_ray.items()]))
    if common:
        out.append(table(['Coefficient', 'Value'], common))
    return '\n\n'.join(out)


def sellmeier(m):
    out, multi = [], len(m.sources) > 1
    rows = [(s.label, 'see the docstring' if s.entry['wl_range'] is None else '{:g}–{:g}'.format(*s.entry['wl_range']),
             'yes' if s.has_temperature_term(m.ref if s.covers(m.ref) else sum(s.range) / 2) else 'none',
             ', '.join(f'[{d}](https://doi.org/{d})' for d in s.entry['dois']) or 'see the docstring')
            for s in m.sources.values()]
    out.append(table(['Class', 'Validity (µm)', 'Temperature term', 'Sources (DOI)'], rows))
    if multi:
        if 'note' in m.cfg:
            out.append('Which one to use: ' + m.cfg['note'])
        rays = m.primary.rays
        cmp_rows = [[s.label] + [f"{s.val(r, 'n', m.ref):.5f}" if r in s.rays and s.covers(m.ref) else '–' for r in rays]
                    for s in m.sources.values()]
        out.append(f'The spread between sources is often the real uncertainty of a result. At {m.ref * 1e3:g} nm '
                   f'and {T} °C they give:')
        out.append(table(['Class'] + [sub('n', r) for r in rays], cmp_rows))
        out.append('The [module status table](../validation.md#module-status) says which sources are '
                   'recommended and why.')
    for s in m.sources.values():
        _, secs = doc_sections(type(s.obj))
        if multi:
            out.append(f'### {s.label.replace("`", "")}')
        eq = secs['Sellmeier equation']
        if 'Thermo-optic coefficient' in secs:
            eq += '\n\nThermo-optic coefficient:\n' + secs['Thermo-optic coefficient']
        out.append(f'As written in the class docstring (wavelength in µm):\n\n```text\n{eq}\n```')
        out.append(coefficients(s))
        out.append('Validity: ' + md(secs['Validity range']))
    return '\n\n'.join(out)


def pm_object_rows(m, o, plane):
    """Phase-matched SHG and SFG points of one class, with their properties."""
    s = m.primary
    var = 'theta' if o.theta_rad == 'var' else 'phi'
    woa = getattr(o, f'woa_{var}')
    rows = []
    for a, b in [(w, w) for w in SHG_NM] + [(1064, 532)]:
        w1, w2 = a / 1000, b / 1000
        w3 = 1 / (1 / w1 + 1 / w2)
        if not s.covers(w1, w2, w3):
            continue
        res = o.pmAngles_sfg(w1, w2, T, deg=True)
        for pols in ('ooe', 'eeo', 'eoe', 'oeo') if a == b else ('ooe', 'eeo'):
            for ang in res[pols][var]:
                rad = radians(ang)
                w_e = min(w for w, p in zip((w1, w2, w3), pols) if p == 'e')
                r = dict(a=a, b=b, plane=plane, pols=pols, var=var, ang=ang, cls=type(o).__name__, w_e=w_e,
                         title=f'SHG of {a} nm' if a == b else f'SFG {a} + {b} nm',
                         type='I' if pols[0] == pols[1] else 'II',
                         woa=woa(w_e, rad, T, pol='e') * 1e3, phi=None)
                if plane is None:
                    cand = [(abs(o.deff_sfg(w1, w2, rad, radians(p), T, *pols)), p) for p in range(0, 91, 15)]
                    r['deff'], r['phi'] = max(cand, key=lambda c: (round(c[0], 9), -c[1]))
                    if max(c[0] for c in cand) - min(c[0] for c in cand) < 1e-9:
                        r['phi'] = 'any'
                else:
                    r['deff'] = abs(o.deff_sfg(w1, w2, *((None, rad) if var == 'phi' else (rad, None)), T, *pols))
                for key, param, scale in (('acc_wl', 'wl', 1e3), ('acc_ang', 'theta', 1e3), ('acc_T', 'T', 1)):
                    if param == 'wl' and not (a == b and pols[0] == pols[1]):
                        r[key] = '–'
                        continue
                    v = o.acceptance_sfg(w1, w2, rad, T, *pols, 10, param) * scale
                    r[key] = '∞' if np.isinf(v) else f'{v:.3g}' if v < 1000 else f'{v:.0f}'
                rows.append(r)
    return rows


def pm_curves(m, o):
    """SHG phase-matching angle against fundamental wavelength, one series
    per polarization combination, split wherever a solution appears or ends."""
    var = 'theta' if o.theta_rad == 'var' else 'phi'
    lo, hi = m.primary.range
    series = []
    for pols in ('ooe', 'eeo', 'eoe', 'oeo'):
        segs, live = [], {}
        for wl in np.linspace(2 * lo, hi, 110):
            sols = sorted(o.pmAngles_sfg(wl, wl, T, deg=True)[pols][var])
            for j in [j for j in live if j >= len(sols)]:
                segs.append(live.pop(j))
            for j, ang in enumerate(sols):
                xs, ys = live.setdefault(j, ([], []))
                xs.append(wl)
                ys.append(ang)
        segs = [sg for sg in [*segs, *live.values()] if len(sg[0]) > 1]
        if segs:
            series.append((f"{'I' if pols[0] == pols[1] else 'II'} ({pols})", segs))
    return var, series


def phase_matching(m):
    s, out = m.primary, []
    objs = [(None, s.obj)] if m.kind == 'uniaxial' else [(p, s.objs[p]) for p in PLANES]
    for plane, o in objs:
        var, series = pm_curves(m, o)
        if series:
            where = f' in the {plane} plane' if plane else ''
            sym = 'θ' if var == 'theta' else 'φ'
            out.append(figure(line_chart(series, 'Fundamental wavelength (µm)', f'Phase-matching angle {sym} (deg)',
                                         f'Phase-matching angle of second-harmonic generation in {m.name}{where} '
                                         'against fundamental wavelength', ylim=(0, 90), yticks=(0, 30, 60, 90)),
                              f'Phase-matching angle of second-harmonic generation in {m.name}{where} at {T} °C, '
                              f'<code>{type(o).__name__}</code>. I and II are the phase-matching types; the letters '
                              'are the polarizations of the two fundamental waves and the harmonic.'))
    rows = [r for plane, o in objs for r in pm_object_rows(m, o, plane) if r['deff'] >= 0.005]
    if not rows:
        out.append('No birefringent phase matching with a non-zero effective nonlinearity was found for '
                   f'second-harmonic generation of the common laser lines within the validity range of {s.label}.')
        return '\n\n'.join(out), None
    keep = [w for w in SHG_NM if any(r['a'] == r['b'] == w for r in rows)][:MAX_SHG]
    rows = sorted((r for r in rows if r['a'] != r['b'] or r['a'] in keep),
                  key=lambda r: (r['a'] != r['b'], r['a'], PLANES.index(r['plane']) if r['plane'] else 0, r['type'], r['pols']))

    def lead(r):
        angle = f"{r['ang']:.2f}°"
        if r['plane']:
            return [r['title'], r['plane'], f"{r['type']} ({r['pols']})",
                    f"{'θ' if r['var'] == 'theta' else 'φ'} = {angle}"]
        return [r['title'], f"{r['type']} ({r['pols']})", angle]

    biax = m.kind == 'biaxial'
    deff = r'\|d<sub>eff</sub>\|'
    lead_head = ['Interaction', 'Plane', 'Type', 'Angle'] if biax else ['Interaction', 'Type', 'θ<sub>pm</sub>']
    out.append(f'Common interactions, from {s.label}. Angles are internal. The walk-off is that of the '
               'extraordinary wave with the shortest wavelength, signed as the package returns it '
               '(see [Conventions](../conventions.md#walk-off)). Combinations whose effective nonlinearity '
               'vanishes are left out.'
               + ('' if biax else f' {deff} is given at the azimuth φ that maximises it.'))
    out.append(table(lead_head + ['Walk-off (mrad)', f'{deff} (pm/V)'] + ([] if biax else ['at φ']),
                     [lead(r) + [f"{r['woa']:.1f}", f"{r['deff']:.2f}"]
                      + ([] if biax else [r['phi'] if r['phi'] == 'any' else f"{r['phi']}°"]) for r in rows]))
    out.append('Acceptances are full widths at half maximum of sinc²(ΔkL/2) for a 10 mm crystal, so they read '
               'directly as per-centimetre products. Δλ is the width when both fundamental photons are tuned '
               'together, as for one broadband beam; tuning one wave alone, which is what SNLO reports, gives '
               'twice this value.')
    out.append(table(lead_head + ['Δλ·L (nm·cm)', 'Δ(angle)·L (mrad·cm)', 'ΔT·L (K·cm)'],
                     [lead(r) + [r['acc_wl'], r['acc_ang'], r['acc_T']] for r in rows]))
    first = next((r for r in rows if r['a'] == r['b'] == 1064 and r['type'] == 'I'), rows[0])
    return '\n\n'.join(out), first


def pm_code(r):
    p = "', '".join(r['pols'])
    v = r['var']
    if r['plane'] is None:
        phi = 0 if r['phi'] == 'any' else r['phi']
        deff = f"m.deff_sfg(wl, wl, radians({v}), radians({phi}), {T}, '{p}')"
    else:
        deff = f"m.deff_sfg(wl, wl, {'None, radians(phi)' if v == 'phi' else 'radians(theta), None'}, {T}, '{p}')"
    return f'''import ndispers as nd
from math import radians

m = nd.media.crystals.{r['cls']}()
wl = {r['a'] / 1000:g}                                    # µm, fundamental
{v} = m.pmAngles_sfg(wl, wl, {T}, deg=True)['{r['pols']}']['{v}'][0]    # Type-{r['type']} SHG
print(round({v}, 2), 'deg')
print(round(m.woa_{v}({r['w_e']:g}, radians({v}), {T}, pol='e') * 1e3, 1), 'mrad walk-off')
print(round(abs({deff}), 2), 'pm/V')
print(round(m.acceptance_sfg(wl, wl, radians({v}), {T}, '{p}', 10, 'theta') * 1e3, 2), 'mrad for 10 mm')
'''


def quasi_phase_matching(m):
    cls, angle, pol = m.qpm
    o = getattr(nd.media.crystals, cls)()
    rad = eval(angle, {'pi': pi})
    lo, hi = range_of(cls)
    tdep = abs(o.n(1.0, rad, 120, pol=pol) - o.n(1.0, rad, 20, pol=pol)) > 0
    temps = (20, 100) if tdep else (20,)
    rows = [[f'SHG of {w} nm'] + [f'{o.qpm_period_sfg(w / 1e3, w / 1e3, rad, t, pol, pol, pol):.2f}' for t in temps]
            + [f"{abs(o.d_sfg('d33', w / 1e3, w / 1e3, T)):.1f}"]
            for w in SHG_NM if lo <= w / 2000 and w / 1000 <= hi]
    code = f'''import ndispers as nd
from math import pi

m = nd.media.crystals.{cls}()
# first-order period for SHG of 1064 nm, all three waves polarized along z
print(round(m.qpm_period_sfg(1.064, 1.064, {angle}, {T}, '{pol}', '{pol}', '{pol}'), 3), 'µm')
'''
    text = ('First-order poling periods for second-harmonic generation with all three waves polarized along the '
            f'z axis (d<sub>33</sub>), from `{cls}`'
            + ('' if tdep else ', which has no temperature term') + '. This is the geometry of periodically poled '
            'crystals (PPLN, PPLT, PPKTP). For first-order quasi-phase matching the '
            'effective coefficient is (2/π)·d<sub>33</sub>.')
    head = ['Interaction'] + [f'Period at {t} °C (µm)' for t in temps] + ['d<sub>33</sub> (pm/V)']
    return '\n\n'.join([text, table(head, rows), sample(code)])


def nonlinear(m):
    o = m.primary.obj
    shg = [w for w in SHG_NM if m.primary.covers(w / 1000, w / 2000)]
    at = sorted({shg[0], shg[-1]}) if shg else []
    rows = [[f'd<sub>{k[1:]}</sub>', f'{v[0]:g}',
             f'{v[1] * 1e3:g} nm SHG' if v[1] == v[2] else f'{v[1] * 1e3:g} + {v[2] * 1e3:g} nm']
            + [f"{o.d_sfg(k, w / 1e3, w / 1e3, T):.3g}" for w in at]
            for k, v in o._d_ref.items()]
    out = ['ndispers stores one measured value for each independent d-tensor component and scales it to the '
           "working wavelengths with Miller's rule:",
           table(['Component', 'Reference value (pm/V)', 'Measured at'] + [f'At SHG of {w} nm (pm/V)' for w in at], rows)]
    if getattr(o, '_d_note', None):
        out.append('> ' + md(o._d_note))
    return '\n\n'.join(out)


# --- pages -----------------------------------------------------------------

def page(m):
    s = m.primary
    n_src = len(m.sources)
    head, _ = doc_sections(type(s.obj))
    props = [md(ln.strip()[2:]) for ln in head if ln.strip().startswith('- ')]
    fig_n, tab_n = dispersion(m)
    pm_text, pm_first = phase_matching(m) if m.pm else (None, None)
    topics = ', refractive index and phase matching' if m.pm or m.qpm else ' and refractive index'
    covers = 'Refractive index, group-velocity dispersion' + (
        ', phase-matching angles, walk-off and d_eff' if m.pm else '') + (
        ', quasi-phase-matching periods' if m.qpm else '')
    eqs = 'equation' if n_src == 1 else 'equations'
    tterm = s.has_temperature_term(m.ref)

    out = [f'''---
title: "{m.full}: Sellmeier {eqs}{topics} in Python"
description: "{covers} of {m.full}, computed in Python with ndispers from {'a' if n_src == 1 else n_src} published Sellmeier {eqs}."
---

<!-- generated by tools/gen_material_pages.py; do not edit. source-hash: {m.source_hash()} -->

# {m.full}''']
    if props:
        out.append('\n'.join(f'- {p}' for p in props))
    out.append(f"ndispers implements {'one' if n_src == 1 else n_src} published Sellmeier "
               f"{'parameterisation' if n_src == 1 else 'parameterisations'} of {m.name}. This page lists what "
               f"{'it gives' if n_src == 1 else 'they give'} and the code that reproduces each number.")
    out.append(f'Every value below was computed by ndispers with `T_degC = {T}`.'
               + ('' if tterm else f' {s.label} has no temperature term, so the values are those of its fit '
                  'temperature (see the validity statement below).'))
    out.append('## Quick start\n\n```text\npip install ndispers\n```\n\n' + sample(quick_start(m)))
    out.append(f'## Refractive index and dispersion\n\n{fig_n}\n\n'
               f'Values at common laser wavelengths, from {s.label} (n<sub>g</sub>: group index; '
               f'GVD: group-velocity dispersion):\n\n{tab_n}')
    out.append(f"## Sellmeier {eqs}\n\n{sellmeier(m)}\n\nThe full docstrings, with complete references, are in the "
               f"[media catalog]({m.anchor}).")
    if m.pm:
        out.append('## Phase matching\n\n' + pm_text + (('\n\n' + sample(pm_code(pm_first))) if pm_first else ''))
    if m.qpm:
        out.append('## Quasi-phase matching\n\n' + quasi_phase_matching(m))
    if m.d:
        out.append('## Nonlinear coefficients\n\n' + nonlinear(m))
    apps = '[refractive index explorer](https://akihiko-shimura.github.io/ndispers/explorer/)' + (
        ' and [phase-matching calculator](https://akihiko-shimura.github.io/ndispers/phasematching/)' if m.d else '')
    out.append(f'## In the browser\n\nThe same calculations run without installing anything: {apps}.')
    out.append(f'''## See also

- [All materials](index.md)
- [Media catalog]({m.anchor}): the class docstrings, as implemented
- [Validation](../validation.md): what has been checked against the source papers
- [Conventions](../conventions.md): units, angles and polarization labels
''')
    return '\n\n'.join(out)


def index_hash(ms):
    return hashlib.sha256(''.join(sorted(m.slug + m.source_hash() for m in ms)).encode()).hexdigest()[:16]


def index(ms):
    def rows(kinds):
        return [(f'[{m.name}]({m.slug}.md)', m.full, ', '.join(s.label for s in m.sources.values()),
                 '{:g}–{:g}'.format(*m.primary.range),
                 ', '.join(['dispersion'] + ['phase matching'] * m.pm + ['quasi-phase matching'] * bool(m.qpm)))
                for m in sorted(ms, key=lambda m: m.name.lstrip('αβ-').lower()) if m.kind in kinds]

    head = ['Material', 'Full name', 'Classes', 'Range (µm)', 'On the page']
    return f'''---
title: "Materials: Sellmeier equations, refractive index and phase matching by material"
description: "One page per crystal and glass in ndispers: refractive index, dispersion, phase-matching angles and the Sellmeier equations behind them, with the Python code that reproduces each number."
---

<!-- generated by tools/gen_material_pages.py; do not edit. source-hash: {index_hash(ms)} -->

# Materials

One page per material. Each lists the refractive index and dispersion at
common laser wavelengths, the Sellmeier equations ndispers implements, and
for nonlinear crystals the phase-matching angles, walk-off, effective
nonlinearity and acceptance widths, together with the code that reproduces
every number. The class docstrings themselves are in the
[media catalog](../api/crystals.md).

## Crystals

{table(head, rows(('uniaxial', 'biaxial')))}

## Glasses and isotropic media

{table(head, rows(('isotropic',)))}
'''


def recorded_hash(path):
    hit = re.search(r'source-hash: (\w+)', path.read_text(encoding='utf-8')) if path.exists() else None
    return hit[1] if hit else None


def expected_hashes():
    """{file name: source hash} of every page that should exist."""
    ms = materials()
    return {**{f'{m.slug}.md': m.source_hash() for m in ms}, 'index.md': index_hash(ms)}


if __name__ == '__main__':
    warnings.simplefilter('ignore')     # TemperatureWarning of media without a temperature term
    OUT.mkdir(exist_ok=True)
    ms = materials()
    wanted = {f'{m.slug}.md' for m in ms} | {'index.md'}
    assert len(wanted) == len(ms) + 1, 'two materials share a slug'
    for old in OUT.glob('*.md'):
        if old.name not in wanted:
            old.unlink()
            print('removed', old.name)
    for m in ms:
        (OUT / f'{m.slug}.md').write_text(page(m), encoding='utf-8')
        print('wrote', f'{m.slug}.md')
    (OUT / 'index.md').write_text(index(ms), encoding='utf-8')
    print(f'wrote index.md ({len(ms)} materials)')
