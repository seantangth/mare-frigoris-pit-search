"""Synthetic lunar pits for injection into finished 8-bit NAC tiles. Needs numpy and scipy.

render() builds the relief of a pit (steep wall, sloping funnel, talus, rubble floor), casts the shadows for the
sun of the image, shades it, and gives two small rasters on the tile grid:
  light  brightness relative to flat ground at the same sun (0 = shadow), after blurring to NAC sharpness
  cover  share of each pixel that is new surface (inside the inner rim)
inject() puts them into a tile. Tile grey values are a straight-line stretch of I/F, so they are turned back
into I/F with the stretch limits of the image, changed there, and stretched again with the same limits."""
import math
import numpy as np
from scipy import ndimage as nd

SUB = 4            # fine cells per tile pixel, each way; 2 for pits of 80 m and more
PSF_PX = 0.9       # Gaussian sigma in tile pixels; set on the shadow edge of the real South Marius Hills Pit
SUN_R = 0.267      # angular radius of the sun, degrees


def outline(rng, amp):
    """Irregular outline: factor on the radius as a function of angle."""
    k = np.arange(2, 16); a = rng.normal(0, amp / (k - 1) ** .8, len(k)); p = rng.uniform(0, 2 * math.pi, len(k))
    return lambda t: 1 + sum(ai * np.cos(ki * t + pi) for ai, ki, pi in zip(a, k, p))


def shape(rng, inner_m, depth_m, axis_ratio=None, funnel_ratio=None):
    """Parameters that the size and depth leave open, drawn from the range of the known mare pits."""
    return dict(inner_m=inner_m, depth_m=depth_m,
                axis_ratio=float(rng.uniform(.65, 1) if axis_ratio is None else axis_ratio),       # Atlas 0.5-1.0
                funnel_ratio=float(rng.uniform(1.1, 2.0) if funnel_ratio is None else funnel_ratio),  # Atlas 1.1-3.1
                funnel_depth_frac=float(rng.uniform(.05, .3)), wall_from_vertical=float(rng.uniform(0, 20)),
                talus_frac=float(rng.uniform(0, .35)), rubble_m=float(rng.uniform(.02, .15)),
                shadow_frac=float(rng.uniform(.01, .05)), wear=float(rng.uniform(0, 1)), shape_seed=int(rng.integers(2 ** 31)))


def lunar_lambert(mu0, mu, inc):
    a = inc; L = 1 - .019 * a + 2.42e-4 * a * a - 1.46e-6 * a ** 3          # McEwen 1991, phase = incidence at nadir
    return 2 * L * mu0 / np.maximum(mu0 + mu, 1e-3) + (1 - L) * mu0


def relief(p, h, half):
    """Heights in metres on a grid with x towards the sun. inner_m = mean of the two inner diameters."""
    rng = np.random.default_rng(p["shape_seed"]); n = int(math.ceil(half / h)); x = np.arange(-n, n + 1) * h
    X, Y = np.meshgrid(x, x); r = np.hypot(X, Y); t = np.arctan2(Y, X); turn = rng.uniform(0, math.pi)
    q = p["axis_ratio"]; a = p["inner_m"] / (1 + q); b = a * q                # half axes, mean diameter = inner_m
    ell = a * b / np.hypot(b * np.cos(t - turn), a * np.sin(t - turn))
    Ri = ell * outline(rng, .025)(t); Ro = Ri + np.maximum(ell * (p["funnel_ratio"] - 1) * outline(rng, .10)(t), h)
    d = p["depth_m"]; width = p["inner_m"] / 2 * (p["funnel_ratio"] - 1)
    df = min(p["funnel_depth_frac"] * d, width * math.tan(math.radians(30)))
    out = -df * np.clip((Ro - r) / (Ro - Ri), 0, 1) ** 1.5
    w = min((d - df) * math.tan(math.radians(p["wall_from_vertical"])), .3 * p["inner_m"] / 2)
    inside = np.clip((Ri - r) / max(w, h), 0, None); talus = p["talus_frac"] * (d - df)
    floor = -d + np.maximum(0, talus - np.maximum(Ri - r - w, 0) * math.tan(math.radians(32)))
    rough = nd.gaussian_filter(rng.standard_normal(r.shape), 2.0 / h); rough *= p["rubble_m"] / rough.std()
    floor = floor + rough
    z = np.where(inside > 0, np.maximum(-df + (floor + df) * np.minimum(inside, 1), floor), out)
    if p["wear"] > .05: z = nd.gaussian_filter(z, p["wear"] * 2.5 / h)          # worn rim, up to about 6 m wide
    return z, (r < Ri).astype(float), float(Ro.max())


def shadow(z, h, elev):
    """True where the sun, along +x at the given elevation, is hidden by the relief."""
    g = z - np.arange(z.shape[1]) * h * math.tan(math.radians(elev))
    m = np.maximum.accumulate(g[:, ::-1], axis=1)[:, ::-1]
    return m > g + .02


def render(p, inc, sun_az, m_per_px=1.5, frac=(0., 0.)):
    """sun_az: degrees clockwise from north, on a north-up tile. frac: position of the centre inside its pixel."""
    sub = SUB if p["inner_m"] < 80 else 2; h = m_per_px / sub; big = p["inner_m"] * max(p["funnel_ratio"], 1) * .8 / min(1, 2 * p["axis_ratio"]) + 12
    z, cov, ro = relief(p, h, big)
    zy, zx = np.gradient(z, h); nz = 1 / np.sqrt(1 + zx ** 2 + zy ** 2); e = 90 - inc
    mu0 = np.maximum((-zx * math.cos(math.radians(e)) + math.sin(math.radians(e))) * nz, 0)
    lit = np.mean([~shadow(z, h, e + SUN_R * f) for f in (-.8, -.4, 0, .4, .8)], axis=0)
    L = np.clip(lunar_lambert(mu0, nz, inc) / lunar_lambert(math.sin(math.radians(e)), 1., inc), 0, 2.0); L = np.where(L > 1, 1 + (L - 1) * (1 - .8 * p["wear"]), L) * lit   # worn or overhanging walls show less bright rock
    s = PSF_PX * sub; L = nd.gaussian_filter(L, s, mode="nearest"); cov = nd.gaussian_filter(cov, s, mode="nearest")
    dark = nd.gaussian_filter(1 - lit, s, mode="nearest")
    n = int(math.ceil(big / m_per_px)); a = math.radians(sun_az)
    r, c = np.mgrid[-n:n + 1, -n:n + 1].astype(float); E = (c - frac[1]) * m_per_px; N = -(r - frac[0]) * m_per_px
    u = E * math.sin(a) + N * math.cos(a); v = E * math.cos(a) - N * math.sin(a)   # u towards the sun
    k = [(v / h + (z.shape[0] - 1) / 2), (u / h + (z.shape[1] - 1) / 2)]
    f = lambda q, fill: nd.map_coordinates(q, k, order=1, cval=fill)
    return dict(light=f(L, 1.), cover=f(cov, 0.), dark=f(dark, 0.), n=n, outer_m=2 * ro)


def inject(tile, px, py, p, inc, sun_az, lo, hi, m_per_px=1.5, seed=0, as_float=False):
    """Change the tile (uint8 grey values, or I/F when as_float) in place. Returns a small dict about the place."""
    iy, ix = int(round(py)), int(round(px)); q = render(p, inc, sun_az, m_per_px, (py - iy, px - ix)); n = q["n"]
    H, W = tile.shape; y0, y1, x0, x1 = max(iy - n, 0), min(iy + n + 1, H), max(ix - n, 0), min(ix + n + 1, W)
    s = np.s_[y0 - iy + n:y1 - iy + n, x0 - ix + n:x1 - ix + n]; old = tile[y0:y1, x0:x1]
    valid = old != 0 if not as_float else np.isfinite(old)
    I = old.astype(float) if as_float else lo + old / 255. * (hi - lo)
    ring = valid & (q["cover"][s] < .02); ref = I[ring] if ring.sum() > 50 else I[valid]
    bg = float(np.median(ref)); d = np.diff(I, axis=1)[valid[:, 1:] & valid[:, :-1]]
    noise = 1.4826 * float(np.median(np.abs(d - np.median(d)))) / math.sqrt(2) if d.size else 0.
    rng = np.random.default_rng(seed); grain = nd.gaussian_filter(rng.standard_normal(I.shape), .5); grain *= noise / max(grain.std(), 1e-9)
    c, L = q["cover"][s], q["light"][s]
    new = L * ((1 - c) * I + c * (bg + grain)) + q["dark"][s] * p["shadow_frac"] * bg
    touched = valid & ((np.abs(L - 1) > .004) | (c > .004))
    if as_float: old[touched] = new[touched]
    else: old[touched] = np.clip(np.floor((new[touched] - lo) / (hi - lo) * 255 + .5), 0, 255).astype(np.uint8)
    return dict(outer_m=round(q["outer_m"], 1), bg_iof=round(bg, 5), valid_share=round(float(valid.mean()), 3),
                cut_by_tile_edge=int(min(ix, iy, W - 1 - ix, H - 1 - iy) * m_per_px < q["outer_m"] / 2))
