"""Building axes of Bagan compared with celestial events, about AD 1050-1300.

Rerun:  python celestial.py            (reads data/bagan_monuments.csv, else data/joined_types_directions.csv)

DECLARED BEFORE THE FIRST RUN
Primary set    temples whose main entrance is on the east side, dated 11th-14th century or undated.
Comparison     temples entered from north or west (east end of the axis), monasteries, stupas, all buildings.
Statistic      for each event, the number of axes whose east-end declination lies within WIN of the event.
Null A         smooth local layout: square means drawn from a normal law with the observed mean and
               between-square spread, residuals resampled inside each 500 m square.
Null B         cardinal east plus local layout: as A, with the mean set to due east.
Correction     p of the largest standardised excess over all events (max statistic), per set and null.
Drift          slope of turn on century within squares and overall, against the slope of New Year sunrise.
Clusters       normal mixtures of 1-5 components chosen by BIC, on buildings and on square means.
Both ends      (added 22 Dec 2026, declared before its first run) front = direction the entrance faces, rear = the
               opposite direction, seen behind the building from in front of the entrance. Risings are used
               for eastern ends, settings for western ends, each with its own terrain horizon. Primary: east-
               entrance temples, front and rear. Comparison: west-entrance temples, front and rear. Statistic,
               window and nulls as above; p corrected by the maximum over all events at both ends together.
               Both ends move with the same simulated axis, so their dependence is kept. North and south
               entrances: declination ranges and bright stars listed, no test.
Light path     where a plan is available: horizontal angle open from the image position through the entrance, and
               the number of days on which the sun rises or sets inside it. Descriptive, no test.
Exploratory    everything else. No event list entry was added or removed after seeing results.
"""
import json, os, sys, warnings, urllib.request
from pathlib import Path
import numpy as np, pandas as pd, erfa
warnings.filterwarnings("ignore")
ROOT = Path("/home/claude/bagan-orientations")
if not ROOT.exists(): ROOT = Path(__file__).resolve().parents[1]
DATA, SITE = ROOT/"data", ROOT/"site"
CACHE = Path(os.environ.get("CS_WORKDIR", "/tmp"))/".cache"/"dem"
WIN, SQ, NSIM, REF, PHI = 1.5, 0.5, 4000, 1175, 21.17     # degrees, km, draws, year, latitude
rng = np.random.default_rng(1175)
sin, cos, asin, acos, D = np.sin, np.cos, np.arcsin, np.arccos, np.pi/180

# ---------------------------------------------------------------- data
def load():
    f = DATA/"bagan_monuments.csv"
    if not f.exists(): f = DATA/"joined_types_directions.csv"
    d = pd.read_csv(f).rename(columns={"turn_from_east": "turn", "source": "turn_source", "N_km": "N", "E_km": "E"})
    for c in ("num", "plan_type", "entrance", "size", "century", "N", "E", "lon", "lat", "turn"):
        if c not in d: d[c] = np.nan
    if "arrow" in d and not os.environ.get("KEEP_UNLABELLED"): d = d[d.arrow.fillna("") != "no figure"].copy()   # vertical arrows without a figure: see README
    if "type" not in d: d["type"] = np.nan
    t = (d["type"].fillna("") + " " + d.plan_type.fillna("")).str.lower()
    d["kind"] = np.select([t.str.contains("monast"), t.str.contains("stupa"), t.str.contains("temple|shrine")],
                          ["monastery", "stupa", "temple"], "other")
    d["entrance"] = d.entrance.fillna("").astype(str).str.strip().str.upper().str[:1]
    for c in ("N", "E", "lon", "lat", "turn", "century"): d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d.turn.notna() & (d.turn.abs() <= 45)].copy()
    both = d[["N", "E", "lon", "lat"]].dropna()
    if len(both) > 30:                                   # grid <-> longitude, latitude, fitted robustly
        def fit(a, b):
            X = np.c_[a, np.ones(len(a))]; k = np.ones(len(a), bool)
            for _ in range(6):
                m = np.linalg.lstsq(X[k], b[k], rcond=None)[0]; r = np.hypot(*((b - X@m)*[104000, 110700]/([1, 1])).T) if b[:, 0].mean() > 50 else np.hypot(*((b - X@m)*1000).T)
                k = r < max(60, 3*np.median(r))
            return m
        g, w = both[["E", "N"]].values, both[["lon", "lat"]].values
        m1, m2 = fit(g, w), fit(w, g)
        i = d.lon.isna() & d.N.notna() & d.E.notna(); d.loc[i, ["lon", "lat"]] = np.c_[d.loc[i, ["E", "N"]].values, np.ones(i.sum())]@m1
        j = d.N.isna() | d.E.isna(); j &= d.lon.notna(); d.loc[j, ["E", "N"]] = np.c_[d.loc[j, ["lon", "lat"]].values, np.ones(j.sum())]@m2
    d["sq"] = np.where(d.N.notna() & d.E.notna(), np.floor(d.N/SQ).astype("Int64").astype(str) + "_" + np.floor(d.E/SQ).astype("Int64").astype(str), "")
    return d.reset_index(drop=True), f.name

# ---------------------------------------------------------------- horizon
def dem():
    """Copernicus GLO-30 surface model, public AWS bucket copernicus-dem-30m."""
    import rasterio
    CACHE.mkdir(parents=True, exist_ok=True); T = {}
    for la, lo in [(a, b) for a in (20, 21) for b in (93, 94, 95)] + [(22, 94)]:
        if True:
            n = f"Copernicus_DSM_COG_10_N{la}_00_E{lo:03d}_00_DEM"; p = CACHE/f"{n}.tif"
            if not p.exists(): urllib.request.urlretrieve(f"https://copernicus-dem-30m.s3.amazonaws.com/{n}/{n}.tif", p)
            with rasterio.open(p) as r: T[la, lo] = r.read(1)
    return T
def height(T, la, lo):
    z = np.full(la.shape, np.nan)
    for (a, b), A in T.items():
        m = (np.floor(la) == a) & (np.floor(lo) == b)
        z[m] = A[np.clip(((a+1-la[m])*A.shape[0]).astype(int), 0, A.shape[0]-1), np.clip(((lo[m]-b)*A.shape[1]).astype(int), 0, A.shape[1]-1)]
    return z
def skyline(T, la, lo, az, start=300.):
    """Apparent altitude (deg) of the land horizon; curvature with refraction coefficient 0.13; eye 2 m."""
    s = np.geomspace(start, 100000, 700)[None, :]; az = np.asarray(az)[:, None]*D
    La = la[:, None] + s*cos(az)/110700; Lo = lo[:, None] + s*sin(az)/(111320*cos(la[:, None]*D))
    z0 = height(T, la.copy(), lo.copy()) + 2; z = height(T, La, Lo)
    return np.nanmax(np.degrees(np.arctan((z - z0[:, None] - s**2*(1-.13)/(2*6371000))/s)), axis=1)
def refr(h): h = np.maximum(h, -1.); return 1.02/np.tan((h + 10.3/(h + 5.11))*D)/60      # Saemundsson, true from apparent used as symmetric
def to_dec(turn, h, lat=PHI, az0=90):
    A = (az0 + np.asarray(turn, float))*D; t = (np.asarray(h) - refr(np.asarray(h)))*D
    return asin(sin(lat*D)*sin(t) + cos(lat*D)*cos(t)*cos(A))/D
def to_turn(dec, h, lat=PHI, par=0.):
    t = (h - refr(h) + par)*D; c = (sin(dec*D) - sin(lat*D)*sin(t))/(cos(lat*D)*cos(t))
    return acos(np.clip(c, -1, 1))/D - 90 if abs(c) <= 1 else np.nan

# ---------------------------------------------------------------- sky
def jd(y, m=1, day=1.): return sum(erfa.dtf2d("TT", y, m, int(day), 0, 0, 0)) + day % 1        # proleptic Gregorian
def sun(j):
    """Apparent longitude and declination of the sun, date j (TT)."""
    pvh, pvb = erfa.epv00(2400000.5, j - 2400000.5); p = -np.array(pvh["p"]); p = p/np.linalg.norm(p)
    q = erfa.pnm06a(2400000.5, j - 2400000.5)@p; e = erfa.obl06(2400000.5, j - 2400000.5)
    ra, de = np.arctan2(q[1], q[0]), asin(q[2]); la = np.arctan2(sin(ra)*cos(e) + np.tan(de)*sin(e), cos(ra))
    return (la/D - 20.5/3600) % 360, de/D
def obliquity(y): return erfa.obl06(2400000.5, jd(y) - 2400000.5)/D
def new_year(y):
    """Mean New Year instant (thingyan atat) of the Burmese year beginning in AD y, Surya Siddhanta year length."""
    return 365.2587564814815*(y - 638) + 1954168.050623
def star_dec(ra, de, pmra, pmde, y):
    n = y - 2000; de1 = de + pmde*n/3.6e6; ra1 = ra + pmra*n/3.6e6/cos(de*D)
    v = np.array([cos(de1*D)*cos(ra1*D), cos(de1*D)*sin(ra1*D), sin(de1*D)]); return asin((erfa.pmat06(2400000.5, jd(y) - 2400000.5)@v)[2])/D
# name, RA and Dec J2000 (deg), proper motion RA*cos(Dec) and Dec (mas/yr); nakshatra junction stars and first-magnitude stars
STARS = [("Alcyone (Krittika)", 56.871, 24.105, 19, -44), ("Aldebaran (Rohini)", 68.980, 16.509, 63, -189), ("Betelgeuse (Ardra)", 88.793, 7.407, 27, 11),
 ("Pollux (Punarvasu)", 116.329, 28.026, -627, -46), ("Delta Cancri (Pushya)", 131.171, 18.154, -17, -229), ("Regulus (Magha)", 152.093, 11.967, -249, 6),
 ("Delta Leonis (Purva Phalguni)", 168.527, 20.524, 143, -130), ("Denebola (Uttara Phalguni)", 177.265, 14.572, -498, -114), ("Delta Corvi (Hasta)", 187.466, -16.515, -210, -139),
 ("Spica (Chitra)", 201.298, -11.161, -42, -31), ("Arcturus (Svati)", 213.915, 19.182, -1093, -1999), ("Alpha Librae (Visakha)", 222.720, -16.042, -106, -69),
 ("Delta Scorpii (Anuradha)", 240.083, -22.622, -10, -36), ("Antares (Jyeshtha)", 247.352, -26.432, -12, -23), ("Lambda Scorpii (Mula)", 263.402, -37.104, -9, -30),
 ("Delta Sagittarii (Purva Ashadha)", 275.249, -29.828, 33, -26), ("Sigma Sagittarii (Uttara Ashadha)", 283.816, -26.297, 14, -53), ("Altair (Shravana)", 297.696, 8.868, 536, 385),
 ("Beta Delphini (Dhanishtha)", 309.387, 14.595, 118, -48), ("Lambda Aquarii (Shatabhisha)", 343.154, -7.580, 19, 33), ("Markab (Purva Bhadrapada)", 346.190, 15.205, 60, -41),
 ("Algenib (Uttara Bhadrapada)", 3.309, 15.184, 2, -9), ("Zeta Piscium (Revati)", 18.433, 7.575, 145, -56), ("Beta Arietis (Ashvini)", 28.660, 20.808, 99, -110), ("41 Arietis (Bharani)", 42.496, 27.261, 66, -117),
 ("Sirius", 101.287, -16.716, -546, -1223), ("Canopus", 95.988, -52.696, 20, 23), ("Rigel", 78.634, -8.202, 1, 0), ("Procyon", 114.825, 5.225, -715, -1037),
 ("Vega", 279.235, 38.784, 201, 286), ("Capella", 79.172, 45.998, 75, -427), ("Orion's belt (Epsilon)", 84.053, -1.202, 1, -1)]
def events(h):
    e = obliquity(REF); ny = sun(new_year(REF))[1]; L = []
    f = lambda y: sun(new_year(y))[1]; tn = lambda x: to_turn(x, h)
    L += [("Sunrise, June solstice", "sun", e, tn(e), ""), ("Sunrise, December solstice", "sun", -e, tn(-e), ""), ("Sunrise, equinoxes", "sun", 0., tn(0.), ""),
          ("Sunrise, days of zenith sun", "sun", PHI, tn(PHI), "sun overhead at noon, two days a year"),
          ("Sunrise, Burmese New Year", "sun", ny, tn(ny), f"drifts from {abs(tn(f(1050))):.1f} deg in 1050 to {abs(tn(f(1300))):.1f} deg in 1300, both north of east")]
    par = .95                                             # lunar parallax lowers the risen moon
    for nm, x in (("Moonrise, major standstill, north", e+5.145), ("Moonrise, minor standstill, north", e-5.145), ("Moonrise, minor standstill, south", -e+5.145), ("Moonrise, major standstill, south", -e-5.145)):
        t = to_turn(x, h, par=par); L.append((nm, "moon", float(to_dec(t, h)), t, "every 18.6 years"))
    for n, *p in STARS:
        x = star_dec(*p, REF); t = tn(x)
        if np.isfinite(t): L.append((n + ", rising", "star", x, t, f"moves {abs(tn(star_dec(*p,1300))-tn(star_dec(*p,1050))):.1f} deg over 1050-1300"))
    return pd.DataFrame(L, columns=["label", "kind", "dec", "turn", "note"])
def sunrise_days(dec):
    """Two days of the year (Gregorian, year REF) on which the sun has this declination."""
    j0 = jd(REF); j = j0 + np.arange(0, 366); de = np.array([sun(x)[1] for x in j]) if not hasattr(sunrise_days, "t") else sunrise_days.t; sunrise_days.t = de
    if abs(dec) > np.abs(de).max(): return []
    k = np.flatnonzero(np.diff(np.sign(de - dec)) != 0); M = "January February March April May June July August September October November December".split()
    o = []
    for i in k[:2]: y, m, dd, _ = erfa.jd2cal(j[i], .5); o.append(f"{int(dd)} {M[int(m)-1]}")
    return o

# ---------------------------------------------------------------- statistics
def codes(sq):
    s = np.asarray(sq, dtype=object).copy(); i = s == ""; s[i] = [f"single{k}" for k in range(i.sum())]
    return pd.factorize(s)[0]
def sim(turn, c, mu, n):
    """Square means ~ N(mu, tau^2); residuals resampled within squares (pooled for squares of fewer than 3)."""
    k = c.max()+1; nn = np.bincount(c); m = np.bincount(c, turn)/nn; r = turn - m[c]
    s2 = (r**2).sum()/max(1, len(turn)-k); tau2 = max(0., np.var(m, ddof=1) - np.mean(s2/nn)) if k > 2 else 0.
    infl = np.sqrt(nn/np.maximum(nn-1, 1)); pool = (r*infl[c])[nn[c] > 1]
    out = np.empty((n, len(turn)))
    idx = [np.flatnonzero(c == i) for i in range(k)]
    for q in range(n):
        x = (mu + np.sqrt(tau2)*rng.standard_normal(k))[c]; e = rng.choice(pool, len(turn))
        for i in idx:
            if len(i) > 2: e[i] = r[rng.choice(i, len(i))]*infl[c[i[0]]]
        out[q] = x + e
    return out, np.sqrt(tau2), np.sqrt(s2)
def boot(x, c, f=np.mean, n=2000):
    ix = [np.flatnonzero(c == i) for i in range(c.max()+1)]; k = len(ix)
    v = [f(x[np.concatenate([ix[i] for i in rng.integers(0, k, k)])]) for _ in range(n)]; return np.percentile(v, [2.5, 97.5])
def gmean(x, c):
    """Mean of all turns, squares given random-effect weights so that dense squares do not dominate."""
    nn = np.bincount(c); m = np.bincount(c, x)/nn; r = x - m[c]; s2 = (r**2).sum()/max(1, len(x)-len(nn)); t2 = max(0, np.var(m, ddof=1)-np.mean(s2/nn)); w = 1/(t2+s2/nn); return (w*m).sum()/w.sum()
def excess_ends(dt, ends, mode):
    """ends: list of (name, azimuth at turn 0, horizon altitudes, events). One simulated axis serves all ends."""
    x, c = dt.turn.values, codes(dt.sq); mu = gmean(x, c) if mode == "A" else 0.; S = sim(x, c, mu, NSIM)[0]
    cnt = lambda T: np.concatenate([np.stack([(np.abs(to_dec(T, h, az0=a) - e) <= WIN).sum(-1) for e in q.dec], -1) for _, a, h, q in ends], -1)
    K, O = cnt(S), cnt(x); m, sd = K.mean(0), np.maximum(K.std(0), .5); z, mx = (O-m)/sd, ((K-m)/sd).max(1)
    return pd.DataFrame({"label": np.concatenate([q.label for *_, q in ends]), "end": np.concatenate([[n]*len(q) for n, _, _, q in ends]), "observed": O, "expected": m.round(1), "z": z.round(2),
                         "p_single": ((K >= O).sum(0)+1)/(NSIM+1), "p_max": [((mx >= q).sum()+1)/(NSIM+1) for q in z]})
def settings(ev, h):
    """The same events at the western horizon. turn is that of an axis whose west end points at the event."""
    w = ev.copy(); w["label"] = [l.replace("Sunrise", "Sunset").replace("Moonrise", "Moonset").replace("rising", "setting") for l in ev.label]
    w["turn"] = [-to_turn(e, h) for e in ev.dec]      # lunar parallax is already in dec
    w["note"] = [n if "drifts" not in n else "" for n in ev.note]; return w
POLAR = [("Polaris", 37.955, 89.264, 44, -12), ("Kochab", 222.676, 74.156, -33, 11), ("Dubhe", 165.932, 61.751, -134, -35), ("Merak", 165.460, 56.382, 81, 33), ("Alioth", 193.507, 55.960, 112, -8), ("Mizar", 200.981, 54.925, 119, -26),
         ("Alkaid", 206.885, 49.313, -121, -15), ("Capella", 79.172, 45.998, 75, -427), ("Canopus", 95.988, -52.696, 20, 23), ("Achernar", 24.429, -57.237, 87, -38), ("Alpha Centauri", 219.902, -60.834, -3679, 474), ("Hadar", 210.956, -60.373, -33, -23),
         ("Acrux", 186.650, -63.099, -36, -15), ("Gacrux", 187.791, -57.113, 28, -265)]

def plans():
    """num -> list of rings in metres, x east and y south on the page. data/bagan_plans.json, else site/plans.json."""
    import re
    f = next((q for q in (DATA/"bagan_plans.json", SITE/"plans.json") if q.exists()), None)
    if f is None: return {}, None
    j = json.load(open(f)); j = j.get("plans", j) if isinstance(j, dict) else j; o = {}
    if isinstance(j, dict): j = [dict(v, num=k) if isinstance(v, dict) else [k, v] for k, v in j.items()]
    for q in j:
        n = q.get("num", q.get("n")) if isinstance(q, dict) else q[0]; v = list(q.values()) if isinstance(q, dict) else q
        d = next((w for w in v if isinstance(w, str) and w.startswith("M")), None)
        if d is None: continue
        R = [np.array([float(w) for w in re.findall(r"-?\d+\.?\d*", t)]) for t in d.split("Z")]; R = [t.reshape(-1, 2) for t in R if len(t) >= 6 and len(t) % 2 == 0]
        if R: o[int(n)] = R
    return o, f.name
def light(rings, side):
    """Open horizontal angles (deg, clockwise from the axis, as seen from the image looking out) and the distance to the entrance."""
    k = {"E": 0, "S": 1, "W": 2, "N": 3}[side]                        # turn the page until the entrance is on +x
    for _ in range(k): rings = [np.c_[r[:, 1], -r[:, 0]] for r in rings]
    A = np.vstack(rings); B = np.vstack([np.roll(r, -1, 0) for r in rings]); x1 = A[:, 0].max() + .5; mid = (A[:, 1].min() + A[:, 1].max())/2
    def hit(p, u):                                                   # nearest wall along a ray
        e = B - A; den = u[0]*e[:, 1] - u[1]*e[:, 0]; w = A - p
        with np.errstate(all="ignore"): t = (w[:, 0]*e[:, 1] - w[:, 1]*e[:, 0])/den; v = (w[:, 0]*u[1] - w[:, 1]*u[0])/den
        g = (np.abs(den) > 1e-9) & (t > 1e-6) & (v >= 0) & (v <= 1); return t[g].min() if g.any() else np.inf
    c = np.arange(mid-1.6, mid+1.61, .05); dp = np.array([hit(np.array([x1, q]), np.array([-1., 0.])) for q in c]); dp[~np.isfinite(dp)] = 0
    good = dp >= np.median(np.sort(dp)[-5:]) - .6; i = np.flatnonzero(good)
    if not len(i): return None
    run = max(np.split(i, np.flatnonzero(np.diff(i) > 1)+1), key=len); y = c[run].mean(); dist = np.median(dp[run]) - .5
    if len(run)*.05 > 3 or dist < 1.5: return None
    p = np.array([x1 - dist, y]); an = np.arange(-60, 60.1, .25); op = np.array([not np.isfinite(hit(p, np.array([cos(q*D), sin(q*D)]))) for q in an])
    z = int(np.argmin(np.abs(an)))
    if not op[z]: return None
    lo = z - np.argmax(~op[z::-1]) + 1 if (~op[z::-1]).any() else 0; hi = z + np.argmax(~op[z:]) - 1 if (~op[z:]).any() else len(an)-1
    return float(an[lo]), float(an[hi]), float(dist - .5)

def excess(dt, ev, mode):
    """dt: turn, hor, sq. Returns per-event table and max-statistic p."""
    x, h, c = dt.turn.values, dt.hor.values, codes(dt.sq); mu = gmean(x, c) if mode == "A" else 0.
    cnt = lambda T: np.stack([(np.abs(to_dec(T, h) - e) <= WIN).sum(-1) for e in ev.dec], -1)
    S, tau, s = sim(x, c, mu, NSIM); K = cnt(S); O = cnt(x); m, sd = K.mean(0), np.maximum(K.std(0), .5)
    z, Z = (O-m)/sd, (K-m)/sd; mx = Z.max(1)
    return pd.DataFrame({"label": ev.label, "observed": O, "expected": m.round(1), "z": z.round(2), "p_single": ((K >= O).sum(0)+1)/(NSIM+1),
                         "p_max": [((mx >= q).sum()+1)/(NSIM+1) for q in z]}), (tau, s, mu)
def mixture(x, kmax=5):
    best = None; n = len(x)
    for k in range(1, kmax+1):
        if n < 8*k: break
        top = None
        for _ in range(12 if k > 1 else 1):
            m = np.sort(rng.choice(x, k, replace=False)); s = np.full(k, x.std()/k**.5+.3); w = np.full(k, 1/k); L0 = -1e99
            for _ in range(500):
                p = w*np.exp(-.5*((x[:, None]-m)/s)**2)/s/2.50662827; t = p.sum(1)+1e-300; L = np.log(t).sum(); g = p/t[:, None]; nk = g.sum(0)+1e-9
                w, m = nk/n, (g*x[:, None]).sum(0)/nk; s = np.sqrt((g*(x[:, None]-m)**2).sum(0)/nk + .25)      # 0.5 deg floor: reading error
                if L-L0 < 1e-7*abs(L): break
                L0 = L
            if top is None or L > top[0]: top = (L, w, m, s, g)
        b = -2*top[0] + (3*k-1)*np.log(n)
        if best is None or b < best[0]: best = (b, k, *top[1:])
        mixture.bic = getattr(mixture, "bic", {}); mixture.bic[k] = round(float(b), 1)
    o = np.argsort(best[3]); return best[1], best[2][o], best[3][o], best[4][o], best[5][:, o]

def main():
    d, src = load(); warn = ""
    try:
        T = dem(); d["hor"] = np.nan; k = d.lon.notna()
        d.loc[k, "hor"] = skyline(T, d.lat[k].values, d.lon[k].values, 90 + d.turn[k].values); measured = True
        d["hor"] = d.hor.fillna(d.hor.median())
    except Exception as e:
        measured = False; d["hor"] = 0.; warn = f"flat horizon used ({type(e).__name__})"
    h0 = float(d.hor.median()); d["dec"] = to_dec(d.turn, d.hor); ev = events(h0)
    d["dec_entrance"] = np.nan
    for q, a in {"E": 90, "S": 180, "W": 270, "N": 0}.items():
        k = (d.entrance == q) & (d.kind == "temple"); hh = d.hor[k]
        if q != "E" and measured and k.any():
            kk = k & d.lon.notna(); hh = pd.Series(h0, d.index[k]); hh[d.index[kk]] = skyline(T, d.lat[kk].values, d.lon[kk].values, a + d.turn[kk].values)
        d.loc[k, "dec_entrance"] = to_dec(d.turn[k], hh, az0=a)
    old = d.century.isna() | d.century.between(11, 14); tem = d.kind == "temple"
    sets = {"temples, east entrance": tem & old & (d.entrance == "E"), "temples, north or west entrance": tem & old & d.entrance.isin(["N", "W"]),
            "monasteries": (d.kind == "monastery") & old, "stupas": (d.kind == "stupa") & old, "all buildings, 11th-14th c. or undated": old}
    rows, tests, info = [], [], {}
    print(f"{src}: {len(d)} directions; horizon median {h0:.2f} (5-95% {d.hor.quantile(.05):.2f} to {d.hor.quantile(.95):.2f}); {warn or 'terrain horizon'}")
    for nm, k in sets.items():
        s = d[k]
        if len(s) < 30: continue
        c = codes(s.sq); x = s.turn.values; m = x.mean(); ci = boot(x, c); g = gmean(x, c); info[nm] = dict(n=len(s), mean=m, ci=ci, g=g, squares=c.max()+1)
        for mode in "AB":
            t, (tau, sg, mu) = excess(s, ev, mode); t.insert(0, "null", {"A": "smooth local layout", "B": "cardinal east plus local layout"}[mode]); t.insert(0, "set", nm); t.insert(1, "n", len(s)); rows.append(t)
            i = t.z.idxmax(); info[nm][mode] = t.loc[i]
        print(f"\n{nm}: n {len(s)}, squares {c.max()+1}, mean turn {m:.2f} ({ci[0]:.2f} to {ci[1]:.2f}), square-weighted {g:.2f}, between-square sd {tau:.1f}, within {sg:.1f}")
        for mode in "AB": print("  null", mode, "largest excess:", info[nm][mode][["label", "observed", "expected", "z", "p_single", "p_max"]].tolist())
    R = pd.concat(rows, ignore_index=True)
    # which events lie inside the interval of the mean
    P = info["temples, east entrance"]; inci = ev[(ev.turn >= P["ci"][0]) & (ev.turn <= P["ci"][1])]
    tw = np.arange(-35, 20.01, .1); near = np.array([(np.abs(ev.turn - q) <= WIN).sum() for q in tw]); cover, meann = (near > 0).mean(), near.mean()
    # drift
    z = d[old & d.century.between(11, 14)].copy(); z["y"] = z.century*100 - 50; dr = {}
    ny = lambda y: to_turn(sun(new_year(y))[1], h0); nys = (ny(1300)-ny(1050))/2.5
    for nm, q in (("all dated buildings", z), ("east-entrance temples", z[(z.kind == "temple") & (z.entrance == "E")])):
        if q.century.nunique() < 2 or len(q) < 40: continue
        c = codes(q.sq); y = q.y.values/100; x = q.turn.values; sl = lambda i: np.polyfit(y[i], x[i], 1)[0]
        ix = [np.flatnonzero(c == i) for i in range(c.max()+1)]; dm = lambda v: v - (np.bincount(c, v)/np.bincount(c))[c]
        yw, xw = dm(y), dm(x); wi = lambda i: (yw[i]*xw[i]).sum()/max((yw[i]**2).sum(), 1e-9)
        bs = np.array([(lambda i: (sl(i) if np.ptp(y[i]) > 0 else np.nan, wi(i)))(np.concatenate([ix[j] for j in rng.integers(0, len(ix), len(ix))])) for _ in range(2000)])
        dr[nm] = (len(q), sl(np.arange(len(q))), np.nanpercentile(bs[:, 0], [2.5, 97.5]), wi(np.arange(len(q))), np.nanpercentile(bs[:, 1], [2.5, 97.5]), (min(1, 2*min((bs[:, 1] <= nys).mean(), (bs[:, 1] >= nys).mean()))))
        print(f"\ndrift, {nm}: n {len(q)}, {dr[nm][1]:+.2f} per century ({dr[nm][2][0]:+.2f} to {dr[nm][2][1]:+.2f}); within squares {dr[nm][3]:+.2f} ({dr[nm][4][0]:+.2f} to {dr[nm][4][1]:+.2f}); New Year sunrise {nys:+.2f}; p of agreement {dr[nm][5]:.3f}")
    # clusters
    a = d[old]; c = codes(a.sq); x = a.turn.values; mixture.bic = {}; k, w, m, s, g = mixture(x); bic_b = dict(mixture.bic); lab = g.argmax(1); clusters = []
    big = a[a.sq != ""].groupby("sq").turn.agg(["mean", "size"]); big = big[big["size"] >= 3]; mixture.bic = {}; ks, ws, ms, ss, _ = mixture(big["mean"].values) if len(big) >= 8 else (0, [], [], [], None); bic_s = dict(mixture.bic)
    print("\nclusters on buildings: k", k, "BIC", bic_b, "| weights", w.round(2), "means", m.round(1), "sd", s.round(1)); print("clusters on square means: k", ks, "BIC", bic_s, np.round(ws, 2), np.round(ms, 1), np.round(ss, 1), "squares", len(big))
    for i in range(k):
        j = lab == i
        if j.sum() < 5: continue
        # interval: refit weights by resampling squares, posterior weights held
        ix = [np.flatnonzero(c == q) for q in range(c.max()+1)]; v = []
        for _ in range(1500):
            u = np.concatenate([ix[q] for q in rng.integers(0, len(ix), len(ix))]); v.append((g[u, i]*x[u]).sum()/g[u, i].sum())
        de = float(to_dec(m[i], h0)); lo, hi = np.percentile(v, [2.5, 97.5])
        clusters.append(dict(label=f"Group {len(clusters)+1}", n=int(j.sum()), mean_turn=round(float(m[i]), 1), ci=[round(lo, 1), round(hi, 1)], sd=round(float(s[i]), 1), share=round(float(w[i]), 2), declination=round(de, 1), sunrise_dates=sunrise_days(de),
                             events_within=[str(q) for q in ev.label[(ev.turn-m[i]).abs() <= WIN]]))
    # dated foundation
    fd = []; w0 = d[d.num == 1589]
    s0 = float(to_turn(sun(1721423.5 + 0 if False else sum(erfa.cal2jd(1131, 5, 24)))[1], h0))      # 17 May 1131 Julian = 24 May Gregorian
    if len(w0): fd = [float(w0.turn.iloc[0]), s0]
    # sensitivity to horizon
    sens = [round(float(to_dec(P["mean"], q)), 2) for q in (0, 1, 2)]
    # ---- output
    names = lambda q: ", ".join(q.str.replace("Sunrise, ", "sunrise at ").str.replace("Moonrise, ", "moonrise at ")) or "none"
    deg = lambda v: f"{abs(v):.1f}° {'north' if v < 0 else 'south'} of east"
    pA, pB = P["A"], P["B"]; nyr = R[(R.label == "Sunrise, Burmese New Year") & (R.set == "temples, east entrance")].set_index("null")
    tests.append(dict(hypothesis="Any event attracts east-entrance temples beyond a smooth local layout", statistic=f"largest excess: {pA.label}, {int(pA.observed)} observed, {pA.expected} expected", p=round(float(pA.p_max), 3), reading="supported" if pA.p_max < .05 else "not supported"))
    tests.append(dict(hypothesis="Any event attracts east-entrance temples beyond cardinal east plus local layout", statistic=f"largest excess: {pB.label}, {int(pB.observed)} observed, {pB.expected} expected", p=round(float(pB.p_max), 3), reading="excess present, but it follows from the general turn to the north" if pB.p_max < .05 else "not supported"))
    q = nyr.loc["smooth local layout"]; tests.append(dict(hypothesis="New Year sunrise attracts east-entrance temples (smooth layout null)", statistic=f"{int(q.observed)} observed, {q.expected} expected within {WIN}°", p=round(float(q.p_max), 3), reading="supported" if q.p_max < .05 else "not supported"))
    for nm in ("temples, north or west entrance", "monasteries", "stupas"):
        if nm in info: q = info[nm]["A"]; tests.append(dict(hypothesis=f"Any event attracts {nm} beyond a smooth local layout", statistic=f"largest excess: {q.label}, {int(q.observed)} observed, {q.expected} expected", p=round(float(q.p_max), 3), reading="supported" if q.p_max < .05 else "not supported"))
    for nm, v in dr.items(): tests.append(dict(hypothesis=f"Turn follows the drift of New Year sunrise by century, {nm}", statistic=f"{v[3]:+.1f}° per century within squares ({v[4][0]:+.1f} to {v[4][1]:+.1f}), New Year {nys:+.1f}°", p=round(float(v[5]), 3), reading="drift differs from New Year" if v[5] < .05 else "cannot be separated from New Year or from no drift" if v[4][0] <= 0 <= v[4][1] else "compatible with New Year"))
    if fd: tests.append(dict(hypothesis="Shwegugyi (1589) faces sunrise on its start day, 17 May 1131", statistic=f"axis {deg(fd[0])}, sunrise {deg(fd[1])}", p=None, reading="rejected for this building"))
    H = np.arange(-40, 30, 1); hist = [dict(turn_from=int(t), turn_to=int(t+1), n=int(((x >= t) & (x < t+1)).sum())) for t in H]
    out_all = [n for n in ev.label if abs(float(ev.turn[ev.label == n].iloc[0])) > 15]
    txt = [f"{len(d)} axes were converted to declination with {'the terrain horizon (Copernicus 30 m)' if measured else 'a flat horizon'} and refraction. The median horizon altitude is {h0:.1f}°.",
           f"East-entrance temples (n = {P['n']}) turn on average {deg(P['mean'])}, 95% range {deg(P['ci'][0])} to {deg(P['ci'][1])}.",
           f"Events inside that range: {names(inci.label)}. {len(ev)} events were tested; a random direction between 35° north and 20° south lies within {WIN}° of {meann:.1f} of them on average, and {cover*100:.0f}% of directions match at least one.",
           f"No event shows a concentration of east-entrance temples beyond the local layout (largest-excess p = {pA.p_max:.2f})." if pA.p_max >= .05 else f"{pA.label} shows a concentration of east-entrance temples beyond the local layout (corrected p = {pA.p_max:.3f}).",
           f"New Year sunrise lay {deg(ny(1050))} in 1050 and {deg(ny(1300))} in 1300." + (f" It moves {abs(nys):.1f}° to the north per century; dated buildings change by {dr['all dated buildings'][3]:+.1f}° per century within neighbourhoods (positive = towards the south), 95% range {dr['all dated buildings'][4][0]:+.1f} to {dr['all dated buildings'][4][1]:+.1f}." if "all dated buildings" in dr else ""),
           "Solstice and zenith-day sunrises and the lunar standstills lie more than 15° from east and are not the direction of most buildings.",
           "Full-moon festivals were not tested: their date moves over 29 days, so no single rising point exists. Compass bearings were not tested."]
    txt.insert(3, f"A mixture model separates the buildings into {k} overlapping group{'s' if k > 1 else ''}; the means of the 500 m squares support {ks}." + (" The nearest one to east lies at " + deg(min((c["mean_turn"] for c in clusters), key=abs)) + ", compatible with the equinox or with a plain cardinal rule." if min(abs(c["mean_turn"]) for c in clusters) <= 1.5 else ""))
    back = both_ends(d, ev, old, tem, T if measured else None, h0, deg)
    J = dict(clusters=clusters, histogram=hist, events=[dict(label=r.label, azimuth_turn=round(float(r.turn), 1), kind=r.kind, note=r.note) for r in ev.itertuples()], tests=tests, text=txt, back=back["json"])
    SITE.mkdir(exist_ok=True); json.dump(J, open(SITE/"celestial.json", "w"), ensure_ascii=False, indent=1)
    R = R.merge(ev[["label", "kind", "dec", "turn"]].round(2), on="label"); R.insert(3, "end", "east end only")
    pd.concat([R, back["table"]], ignore_index=True).to_csv(DATA/"celestial_tests.csv", index=False)
    d[["num", "entrance", "turn", "hor", "dec", "dec_entrance", "hor_west", "dec_west"]].round(2).to_csv(DATA/"celestial_axes.csv", index=False)
    print("\nevents in the 95% range of the primary mean:", inci.label.tolist(), f"| random direction: {meann:.2f} events within {WIN}, {cover:.0%} have one"); print("New Year 1050, 1175, 1300:", [round(ny(y), 2) for y in (1050, REF, 1300)], "slope", round(nys, 2)); print("declination of primary mean at horizon 0, 1, 2 deg:", sens); print("Shwegugyi", fd)
    print(pd.DataFrame(clusters).to_string()); print(pd.DataFrame(tests).to_string()); print(ev.round(2).to_string())
    figure(d, ev, sets, P); notes(src, d, ev, info, dr, clusters, tests, txt, h0, measured, bic_b, bic_s, sens, ks, ms, fd, back)
    return J

def both_ends(d, ev, old, tem, T, h0, deg):
    """Front and rear of the entrance axis. Adds hor_west and dec_west to d."""
    d["hor_west"] = np.nan
    if T is not None: k = d.lon.notna(); d.loc[k, "hor_west"] = skyline(T, d.lat[k].values, d.lon[k].values, 270 + d.turn[k].values)
    d["hor_west"] = d.hor_west.fillna(d.hor_west.median() if T is not None else 0.); hw = float(d.hor_west.median()); d["dec_west"] = to_dec(d.turn, d.hor_west, az0=270)
    es = settings(ev, hw); es = es[es.turn.notna()].reset_index(drop=True); evE, tests, tab, md, txt = ev, [], [], [], []
    ws = lambda v: f"{abs(v):.1f}° {'south' if v < 0 else 'north'} of west"
    for q, nm in (("E", "east-entrance temples"), ("W", "west-entrance temples")):
        s = d[tem & old & (d.entrance == q)]
        if len(s) < 20: continue
        ends = [("front", 90, s.hor.values, evE), ("rear", 270, s.hor_west.values, es)] if q == "E" else [("front", 270, s.hor_west.values, es), ("rear", 90, s.hor.values, evE)]
        for mode in "AB":
            t = excess_ends(s, ends, mode); nn = {"A": "smooth local layout", "B": "cardinal east plus local layout"}[mode]
            j = t.merge(pd.concat([evE, es])[["label", "kind", "dec", "turn"]].round(2), on="label"); j.insert(0, "null", nn); j.insert(0, "n", len(s)); j.insert(0, "set", nm); tab.append(j)
            i = t.loc[t.z.idxmax()]
            tests.append(dict(hypothesis=f"Any event at either end attracts {nm} (n = {len(s)}), null: {nn}", statistic=f"largest excess: {i.label}, {i.end}, {int(i.observed)} observed, {i.expected} expected", p=round(float(i.p_max), 3), reading="supported" if i.p_max < .05 and mode == "A" else "excess present, may follow from the general turn" if i.p_max < .05 else "not supported"))
            if mode == "A":
                for e in ("front", "rear"):
                    w = t[t.end == e]; w = w.loc[w.z.idxmax()]; tests.append(dict(hypothesis=f"{nm[0].upper()+nm[1:]}, {e} only, null: {nn}", statistic=f"largest excess: {w.label}, {int(w.observed)} observed, {w.expected} expected", p=round(float(w.p_max), 3), reading="supported" if w.p_max < .05 else "not supported"))
        m = s.turn.mean(); ci = boot(s.turn.values, codes(s.sq)); de = float(to_dec(m, hw, az0=270)); W = es[(es.turn >= ci[0]) & (es.turn <= ci[1])]
        if q == "E":
            hE = s.turn.values; dates = sunrise_days(de)
            txt.append(f"For a viewer in front of an east entrance the axis continues to the western horizon, on average {ws(m)} (95% range {ws(ci[0])} to {ws(ci[1])}), declination {de:.1f}°. The sun sets there on {' and '.join(dates)}.")
            txt.append(f"The median western horizon altitude is {hw:.1f}°. Setting events inside the range: {', '.join(W.label) or 'none'}.")
            up = [(a, float(asin(sin(PHI*D)*sin(a*D)+cos(PHI*D)*cos(a*D)*cos((270+m)*D))/D)) for a in (10, 20, 30)]
            txt.append("If the roof hides the horizon, the sun is on the axis above the building at a higher altitude and on other dates: " + "; ".join(f"{a}°, {' and '.join(sunrise_days(v)) or 'no date'}" for a, v in up) + ". Building heights are not in the data, so this was not tested.")
        else: txt.append(f"West-entrance temples (n = {len(s)}) face {ws(m)} (95% range {ws(ci[0])} to {ws(ci[1])}); the rear axis points {deg(m)}.")
    i = tests[0] if tests else None
    if i: txt.append(f"No rising or setting event at either end shows a concentration of east-entrance temples beyond the local layout (p = {i['p']:.2f}, corrected over {len(evE)+len(es)} events)." if i["p"] >= .05 else f"East-entrance temples: {i['statistic']}, corrected p = {i['p']:.3f}.")
    txt.append("The east and west ends belong to one axis and are not independent evidence.")
    # north and south entrances, descriptive
    for q, a in (("N", 0), ("S", 180)):
        s = d[tem & old & (d.entrance == q)]
        if len(s) < 5: continue
        for e, az in (("front", a), ("rear", (a+180) % 360)):
            h = skyline(T, s.lat.fillna(d.lat.median()).values, s.lon.fillna(d.lon.median()).values, az + s.turn.values) if T is not None else np.zeros(len(s)); v = to_dec(s.turn.values, h, az0=az); lo, hi = np.percentile(v, [5, 95])
            st = [n for n, *p_ in POLAR if lo-.5 <= star_dec(*p_, REF) <= hi+.5]
            txt.append(f"{'North' if q == 'N' else 'South'}-entrance temples (n = {len(s)}), {e}, {'northern' if az == 0 else 'southern'} horizon: declination {lo:.0f}° to {hi:.0f}°. The sun and moon never reach it. Listed bright stars in the range: {', '.join(st) or 'none'}.")
    # light path
    PL, pf = plans(); L = []; dd = d.drop_duplicates("num").set_index("num"); allp = []
    for n, r in PL.items():
        e = dd.entrance.get(n, "") if n in dd.index else ""
        for side in ([e] if e else []):
            v = light(r, side)
            if v is None: continue
            t = float(dd.turn[n]); az = {"E": 90, "S": 180, "W": 270, "N": 0}[side] + t; days = None
            if side in "EW":
                sunrise_days(0.); h = float(dd.hor[n] if side == "E" else dd.hor_west[n]); X = np.array([to_turn(q, h) for q in sunrise_days.t[:365]]); A = 90 + X if side == "E" else 270 - X; days = int(((A >= az+v[0]) & (A <= az+v[1])).sum())
            L.append(dict(num=n, entrance=side, open_from=round(v[0], 1), open_to=round(v[1], 1), distance_m=round(v[2], 1), days=days))
    if L:
        q = pd.DataFrame(L); q.to_csv(DATA/"celestial_light_path.csv", index=False); w = q[q.days.notna()]; wd = (q.open_to-q.open_from)
        if len(w): txt.append(f"Light path, {len(q)} plans with a known direction and entrance: the image position sees a horizontal angle of {wd.median():.0f}° through the entrance (median; range {wd.min():.0f}° to {wd.max():.0f}°). In the {len(w)} with an east or west entrance the sun rises or sets inside it on {w.days.median():.0f} days a year (median; range {w.days.min():.0f} to {w.days.max():.0f}). The image is assumed to stand 0.5 m from the wall facing the entrance; vestibule doors, screens and later walls are not included.")
    H = np.arange(-40, 30, 1); x = d.turn[tem & old & (d.entrance == "E")].values
    J = dict(histogram=[dict(turn_from=int(t), turn_to=int(t+1), n=int(((x >= t) & (x < t+1)).sum())) for t in H], events=[dict(label=r.label, azimuth_turn=round(float(r.turn), 1), kind=r.kind, note=(r.note+"; " if r.note else "")+"axis turn whose west end points at the event; positive is north of west") for r in es.itertuples()], tests=tests, text=txt)
    md = ["", "### Front and rear of the entrance axis", "", "Settings use the western terrain horizon. Turns are those of the axis: negative means north of east at the east end and south of west at the west end.", ""] + ["- "+t for t in txt] + ["", "| Hypothesis | Statistic | p | Reading |", "|---|---|---|---|"] + [f"| {t['hypothesis']} | {t['statistic']} | {t['p']} | {t['reading']} |" for t in tests]
    if L: md += ["", f"Light path per plan: `data/celestial_light_path.csv` (plans from {pf})."]
    print("\nBOTH ENDS"); print("\n".join(txt)); print(pd.DataFrame(tests).to_string()); print(pd.DataFrame(L).to_string() if L else "no plan with turn and entrance"); print(es.loc[es.kind != "star", ["label", "turn"]].round(1).to_string())
    return dict(json=J, table=pd.concat(tab, ignore_index=True) if tab else pd.DataFrame(), md=md)

def figure(d, ev, sets, P):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 300})
    G = [("temples, east entrance", "Temples, east entrance"), ("temples, north or west entrance", "Temples, north or west entrance"), ("monasteries", "Monasteries"), ("stupas", "Stupas")]
    fig, ax = plt.subplots(5, 1, figsize=(7.2, 6.6), sharex=True, gridspec_kw=dict(height_ratios=[1.75, 1, 1, 1, 1], hspace=.32)); b = np.arange(-40, 32.1, 1)
    a = ax[0]; a.set_ylim(-.6, 3); a.set_yticks([.4, 1.4, 2.4]); a.set_yticklabels(["Stars", "Moon", "Sun"]); a.spines["left"].set_visible(False); a.tick_params(left=False)
    for r in ev.itertuples():
        if -40 < r.turn < 32: a.plot([r.turn]*2, [{"star": 0, "moon": 1, "sun": 2}[r.kind], {"star": 0, "moon": 1, "sun": 2}[r.kind]+.8], color="#222222" if r.kind == "sun" else "#8a8a8a", lw=1.6 if r.kind == "sun" else 1)
    for r in ev[ev.kind == "sun"].itertuples():
        s = {"Sunrise, June solstice": "June\nsolstice", "Sunrise, December solstice": "December\nsolstice", "Sunrise, equinoxes": "Equinox", "Sunrise, days of zenith sun": "Zenith\nsun", "Sunrise, Burmese New Year": "New\nYear"}[r.label]
        L = r.label in ("Sunrise, June solstice", "Sunrise, Burmese New Year"); a.text(r.turn-.5 if L else r.turn+.5, 2.42, s, ha="right" if L else "left", va="center", fontsize=7)
    for q, (k, t) in zip(ax[1:], G):
        s = d[sets[k]].turn; q.hist(s, b, color="#b5b5b5", edgecolor="white", lw=.4); q.axvline(0, color="#8a8a8a", lw=.8)
        if len(s): q.axvline(s.mean(), color="#222222", lw=1.4)
        q.set_title(f"{t} (n = {len(s)})", loc="left", fontsize=8); q.set_ylabel("Buildings")
    ax[-1].set_xlim(-40, 32); ax[-1].set_xticks(range(-40, 31, 10)); ax[-1].set_xticklabels(["40° north", "30°", "20°", "10°", "East", "10°", "20°", "30° south"]); ax[-1].set_xlabel("Turn of the axis from due east")
    # Shows: Turn of building axes from due east as histograms for four groups, above the rising points of solar, lunar and stellar events around AD 1175 on the same axis.
    # Methods:
    # 1. Axes come from satellite outlines and surveyed plans; buildings dated after the 14th century are left out.
    # 2. Rising points use precession, refraction and the median terrain horizon.
    # 3. The dark line in each histogram is the mean; the grey line is due east.
    (ROOT/"figures").mkdir(exist_ok=True); fig.savefig(ROOT/"figures/celestial.png", bbox_inches="tight"); plt.close(fig)

def notes(src, d, ev, info, dr, clusters, tests, txt, h0, measured, bb, bs, sens, ks, ms, fd, back):
    o = ["# Axes and celestial events", "", f"Generated by `code/celestial.py` from `data/{src}`. Do not edit by hand.", "", "## Method", "",
         f"- {len(d)} axes. Turn is measured from due east; negative is north. The east end of each axis is used in all tests; `data/celestial_axes.csv` also gives the declination along the entrance.",
         f"- Horizon: {'Copernicus GLO-30 surface model, rays from 300 m to 100 km, curvature and terrestrial refraction (k = 0.13)' if measured else 'flat'}. Median altitude {h0:.2f}°. The surface model includes trees and buildings.",
         f"- Sky for AD {REF}: ERFA (IAU 2006 precession, nutation), linear proper motion for stars, lunar parallax 0.95°. The solar disc centre is on the horizon; first gleam shifts sunrise about 0.1° to the north.",
         "- Burmese New Year: mean solar year 365.2587565 days from the epoch used in the modern algorithm for the Burmese calendar. Whether Bagan used exactly this reckoning is an assumption.",
         f"- An event is matched when the declination differs by {WIN}° or less. Nulls: (A) square means normal around the observed mean; (B) the same around due east. Residuals are resampled within 500 m squares. Correction by the largest standardised excess over {len(ev)} events, {NSIM} draws.",
         "", "## Results", ""] + ["- "+t for t in txt] + ["", "| Set | n | Mean turn | 95% range | Largest excess, null A | p | Largest excess, null B | p |", "|---|---|---|---|---|---|---|---|"]
    for k, v in info.items(): o.append(f"| {k} | {v['n']} | {v['mean']:.1f} | {v['ci'][0]:.1f} to {v['ci'][1]:.1f} | {v['A'].label} | {v['A'].p_max:.3f} | {v['B'].label} | {v['B'].p_max:.3f} |")
    o += ["", "### Orientation groups", "", f"BIC by number of components, buildings: {bb}. Square means: {bs}, {ks} chosen, means {[round(float(q),1) for q in ms]}.", "", "| Group | n | Mean turn | 95% range | Declination | Sunrise dates (Gregorian) | Events within 1.5° |", "|---|---|---|---|---|---|---|"]
    for c in clusters: o.append(f"| {c['label']} | {c['n']} | {c['mean_turn']} | {c['ci'][0]} to {c['ci'][1]} | {c['declination']} | {', '.join(c['sunrise_dates'])} | {'; '.join(c['events_within']) or 'none'} |")
    o += ["", "Groups are components of overlapping normal distributions, not separate populations. The assignment of one building to a group is uncertain.", "", "### Tests", "", "| Hypothesis | Statistic | p | Reading |", "|---|---|---|---|"] + [f"| {t['hypothesis']} | {t['statistic']} | {t['p'] if t['p'] is not None else '-'} | {t['reading']} |" for t in tests]
    o += back["md"]
    o += ["", "## Limits", "", f"- The declination of the primary mean changes with the horizon: {sens} at 0°, 1° and 2°.", "- Pichard does not say which north he used. Magnetic north was about 0.7° west of true during his fieldwork.", "- Satellite outlines may follow post-1995 rebuilding.", "- Null A assumes normally distributed square means; a skewed local layout can produce excesses without any celestial cause.",
          "- Most dates are estimates by the survey. The drift test inherits their error.", "- Full moons of Kason and Tazaungmon were not tested, since the festival date moves over a lunar month and the moon's latitude by 10°.",
          "- Dated inscriptions: only Shwegugyi (1589) has a start day that can be converted. The others record dedications or completions.", "- With this many stars, some match is expected for almost any direction. A match alone is not evidence.",
          "", "## Sources", "", "- Copernicus DEM GLO-30, https://registry.opendata.aws/copernicus-dem/", "- ERFA, https://github.com/liberfa/erfa", "- Burmese calendar: https://en.wikipedia.org/wiki/Burmese_calendar and the references there (Irwin 1909; Eade 1989, 1995), not checked in the originals", "- Dated inscriptions: `notes/sweep2_astronomy_calendar.md`"]
    (ROOT/"notes/celestial.md").write_text("\n".join(o)+"\n")

if __name__ == "__main__": main()
