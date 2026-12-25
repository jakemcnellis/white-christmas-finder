# White Christmas Finder: hourly HRRR + RRFS refresh.
# Usage: python3 -I refresh.py [--seed DIR]   (run from anywhere)
# Reads and writes only under $WC_BASE (default /mnt/project-files/white-christmas): site/data/ and refresh/cache/.
# Free NOAA open data on AWS only (byte-range downloads using .idx files).
import sys, os, json, base64, datetime as dt, urllib.request, urllib.error, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, rd
from fetch import fetch

BASE = os.environ.get('WC_BASE', '/mnt/project-files/white-christmas')
SITE = BASE + '/site/data/'
CACHE = BASE + '/refresh/cache/'
TMP = '/tmp/wc_refresh/'
os.makedirs(CACHE, exist_ok=True); os.makedirs(TMP, exist_ok=True)
UTC = dt.timezone.utc
T0 = dt.datetime(2026, 12, 24, 20, tzinfo=UTC)          # hour index k=0 is 3 PM ET Dec 24 (page JS assumes this)
NK = 41                                                  # k = 0..40 -> 3 PM ET Dec 24 .. 7 AM ET Dec 26
EVE = slice(0, 17); DAY = slice(17, 41)                  # Eve: 3 PM Dec 24 - 7 AM Dec 25 ET; Day: 8 AM Dec 25 - 7 AM Dec 26 ET
X25 = dt.datetime(2026, 12, 25, 12, tzinfo=UTC)          # 7 AM ET Christmas morning
X26 = dt.datetime(2026, 12, 26, 12, tzinfo=UTC)
M2IN = 39.3701
NOW = dt.datetime.now(UTC)

def grid():
    lons = np.arange(-125.0, -66.5 + 1e-9, 0.05); lats = np.arange(49.6, 24.3 - 1e-9, -0.05)
    return np.meshgrid(lons, lats)
LO, LA = grid(); SH = LO.shape

MODELS = {
  'hrrr': dict(url=lambda R, f: f'https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{R:%Y%m%d}/conus/hrrr.t{R:%H}z.wrfsfcf{f:02d}.grib2',
               maxf=lambda R: 48 if R.hour % 6 == 0 else 18),
  'rrfs': dict(url=lambda R, f: f'https://noaa-rrfs-ops-pds.s3.amazonaws.com/rrfs.{R:%Y%m%d}/{R:%H}/rrfs.t{R:%H}z.2dfld.3km.f{f:03d}.conus.grib2',
               maxf=lambda R: 84 if R.hour % 6 == 0 else 18),
}
_exists = {}
def exists(url):
    if url in _exists: return _exists[url]
    try:
        req = urllib.request.Request(url + '.idx', method='HEAD'); urllib.request.urlopen(req, timeout=30); ok = True
    except urllib.error.HTTPError: ok = False
    except Exception: ok = False
    _exists[url] = ok; return ok

def runs_back(hours=12):
    t = NOW.replace(minute=0, second=0, microsecond=0)
    return [t - dt.timedelta(hours=h) for h in range(0, hours + 1)]

def newest_run(model, valid, minf=1):
    """Newest run R (searching back 12 h) whose file for `valid` exists, with minf <= f <= maxf."""
    M = MODELS[model]
    for R in runs_back():
        f = int((valid - R).total_seconds() // 3600)
        if f < minf or f > M['maxf'](R): continue
        if exists(M['url'](R, f)): return R, f
    return None, None

def get(model, R, f, pats, tag):
    out = TMP + f'{model}_{R:%Y%m%d%H}_f{f:03d}_{tag}.grb'
    if not (os.path.exists(out) and os.path.getsize(out) > 0):
        got = fetch(MODELS[model]['url'](R, f), pats, out)
        if not got: os.remove(out); raise Exception(('nothing matched', model, R, f, pats))
    return rd.read(out)

def field(L, name, step=None, pdt=None):
    for d in L:
        if d['name'] == name and (step is None or str(d['step']) == str(step)) and (pdt is None or d['pdt'] == pdt) and 'pct' not in d:
            return rd.sample(d, LO, LA)
    raise Exception(('missing', name, step, [(d['name'], d['step']) for d in L]))

# ---------- cache of hourly "snow falling" grids ----------
def load_cache(model):
    p = CACHE + model + '.npz'
    if os.path.exists(p):
        z = np.load(p); bits = z['bits']; runs = list(z['runs'])
        S = np.unpackbits(bits, axis=1)[:, :SH[0] * SH[1]].reshape(NK, *SH).astype(bool)
        return S, [str(r) for r in runs]
    return np.zeros((NK, *SH), bool), [''] * NK
def save_cache(model, S, runs):
    bits = np.packbits(S.reshape(NK, -1), axis=1)
    np.savez_compressed(CACHE + model + '.npz', bits=bits, runs=np.array(runs))

def snowing(L):
    cs = field(L, (0, 1, 36)); pr = field(L, (0, 1, 7))
    return (cs >= 0.5) & (pr >= 2e-5)            # categorical snow AND >= 0.07 mm/h falling

HOURLY_PATS = [r':CSNOW:surface:\d+ hour fcst:', r':PRATE:surface:\d+ hour fcst:']

def update_hours(model):
    S, runs = load_cache(model); changed = []
    for k in range(NK):
        V = T0 + dt.timedelta(hours=k)
        if V < NOW - dt.timedelta(hours=1) and runs[k]:
            continue                               # past hour already filled
        R, f = newest_run(model, V)
        if R is None: continue
        iso = f'{R:%Y-%m-%dT%H:00Z}'
        if runs[k] and runs[k] >= iso: continue      # cache already from this run or newer
        try:
            S[k] = snowing(get(model, R, f, HOURLY_PATS, 'hr')); runs[k] = iso; changed.append((k, iso))
        except Exception as e:
            print('  skip', model, k, R, f, e)
    save_cache(model, S, runs)
    return S, runs, changed

def seed(dirpath):
    """One-time: build caches from the 18z HRRR (h_FF.grb, f02-f42) and 12z RRFS (r_FFF.grb, f08-f48) files."""
    for model, pat, R in (('hrrr', 'h_{f:02d}.grb', dt.datetime(2026, 12, 24, 18, tzinfo=UTC)),
                          ('rrfs', 'r_{f:03d}.grb', dt.datetime(2026, 12, 24, 12, tzinfo=UTC))):
        S = np.zeros((NK, *SH), bool); runs = [''] * NK
        for k in range(NK):
            f = int((T0 + dt.timedelta(hours=k) - R).total_seconds() // 3600)
            p = os.path.join(dirpath, pat.format(f=f))
            if os.path.exists(p): S[k] = snowing(rd.read(p)); runs[k] = f'{R:%Y-%m-%dT%H:00Z}'
        save_cache(model, S, runs); print('seeded', model, sum(1 for r in runs if r))

# ---------- encoding (must match the page's decoder) ----------
def rle(a):
    a = a.ravel(); n = len(a)
    idx = np.flatnonzero(np.diff(a)) + 1; starts = np.r_[0, idx]; ends = np.r_[idx, n]
    b = bytearray()
    for s, e in zip(starts, ends):
        v = int(a[s]); c = int(e - s)
        while c > 0:
            k = min(c, 65535); b += bytes([v, k & 255, k >> 8]); c -= k
    return base64.b64encode(bytes(b)).decode()
def q_in(x, step):
    return np.where(np.isnan(x), 255, np.clip(np.rint(x / step), 0, 254)).astype(np.uint8)
def unrle(s):
    a = np.frombuffer(base64.b64decode(s), np.uint8).reshape(-1, 3)
    return np.repeat(a[:, 0], a[:, 1].astype(int) + a[:, 2].astype(int) * 256).reshape(SH)

def accum(model, start, end):
    """Snowfall (inches) from `start` to `end` using the newest run that reaches `end`; start clipped to run time."""
    R, fe = newest_run(model, end, minf=1)
    if R is None: return None, None
    Le = get(model, R, fe, [r':ASNOW:surface:0-\d+ (hour|day) acc'], 'asn')
    tot = field(Le, (0, 1, 29), pdt=8)
    fs = int((start - R).total_seconds() // 3600)
    if fs >= 1:
        Ls = get(model, R, fs, [r':ASNOW:surface:0-\d+ (hour|day) acc'], 'asn')
        tot = tot - field(Ls, (0, 1, 29), pdt=8)
    return np.fmax(tot, 0) * M2IN, f'{R:%Y-%m-%dT%H:00Z}'

def main():
    if '--seed' in sys.argv:
        seed(sys.argv[sys.argv.index('--seed') + 1]); return
    meta = json.load(open(SITE + 'grid_meta.json')); runs = meta['runs']
    co = json.load(open(SITE + 'co.json'))
    new = {}
    Sh, rh_runs, ch_h = update_hours('hrrr'); print('hrrr hours updated:', ch_h)
    Sr, rr_runs, ch_r = update_hours('rrfs'); print('rrfs hours updated:', ch_r)
    for nm, S in (('h', Sh), ('r', Sr)):
        new[nm + 'he'] = S[EVE].sum(0).astype(np.uint8); new[nm + 'hd'] = S[DAY].sum(0).astype(np.uint8)
        new[nm + 'h0'] = np.where(S.any(0), S.argmax(0), 255).astype(np.uint8)
    for m, rl in (('hrrr', rh_runs), ('rrfs', rr_runs)):
        fut = [r for k, r in enumerate(rl) if r and T0 + dt.timedelta(hours=k) >= NOW - dt.timedelta(hours=1)]
        if fut:
            key = 'hrrr_hrly' if m == 'hrrr' else 'rrfs'
            runs[key] = max(fut); runs[key + '_all'] = sorted(set(fut))
    # accumulations: Eve = run time .. 7 AM Christmas, Day = 7 AM Christmas .. 7 AM Dec 26
    if NOW < X25:
        he, rH = accum('hrrr', T0, X25)
        if he is not None: new['he'] = q_in(he, 0.05)
        re_, rR = accum('rrfs', T0, X25)
        if re_ is not None: new['re'] = q_in(re_, 0.05)
    hd, rH2 = accum('hrrr', X25, X26)
    if hd is not None: new['hd'] = q_in(hd, 0.05); runs['hrrr_day_run'] = rH2
    rdd, rR2 = accum('rrfs', X25, X26)
    if rdd is not None: new['rdd'] = q_in(rdd, 0.05)
    # snow depth now (newest HRRR analysis), and at 7 AM Christmas (HRRR, RRFS)
    for back in range(0, 4):
        Rn = NOW.replace(minute=0, second=0, microsecond=0) - dt.timedelta(hours=back)
        if exists(MODELS['hrrr']['url'](Rn, 0)):
            new['now'] = q_in(field(get('hrrr', Rn, 0, [r':SNOD:surface:anl:'], 'snod'), (0, 1, 11)) * M2IN, 0.5)
            runs['hrrr_now'] = f'{Rn:%Y-%m-%dT%H:00Z}'; break
    R, f = newest_run('hrrr', X25, minf=0)
    t2 = None
    if R is not None:
        L = get('hrrr', R, f, [r':SNOD:surface:\d+ hour fcst:', r':TMP:2 m above ground:\d+ hour fcst:', r':SNOD:surface:anl:', r':TMP:2 m above ground:anl:'], 'x25')
        new['hx'] = q_in(field(L, (0, 1, 11)) * M2IN, 0.5); runs['hrrr_xmas_run'] = f'{R:%Y-%m-%dT%H:00Z}'
        t2 = field(L, (0, 0, 0))
    R, f = newest_run('rrfs', X25, minf=1)
    if R is not None:
        L = get('rrfs', R, f, [r':SNOD:surface:\d+ hour fcst:'], 'x25')
        new['rx'] = q_in(field(L, (0, 1, 11)) * M2IN, 0.5)
    if t2 is not None:
        any_snow = (new['hhe'].astype(int) + new['hhd'] + new['rhe'] + new['rhd']) > 0
        F = (t2 - 273.15) * 1.8 + 32
        new['ht'] = np.where(any_snow & ~np.isnan(F), np.clip(np.rint(F + 40), 0, 254), 255).astype(np.uint8)
    # write
    for k, v in new.items():
        co[k] = rle(v)
    tmp = SITE + 'co.json.tmp'; json.dump(co, open(tmp, 'w'), separators=(',', ':')); os.replace(tmp, SITE + 'co.json')
    runs['built'] = f'{NOW:%Y-%m-%dT%H:%MZ}'
    json.dump(meta, open(SITE + 'grid_meta.json', 'w'))
    # summary for the report
    nj = (LO > -75.6) & (LO < -73.9) & (LA > 38.9) & (LA < 41.4)
    pw = unrle(co['pw']); land = nj & (pw != 255)
    hh = new['hhe'].astype(int) + new['hhd']; rr = new['rhe'].astype(int) + new['rhd']
    print('fields updated:', sorted(new))
    print('runs:', {k: runs[k] for k in ('hrrr_hrly', 'rrfs', 'hrrr_now', 'hrrr_xmas_run', 'hrrr_day_run', 'built') if k in runs})
    print('NJ-box land share with falling snow: HRRR %.0f%%, RRFS %.0f%%' % (100 * (hh[land] > 0).mean(), 100 * (rr[land] > 0).mean()))
    print('REFRESH_OK')

if __name__ == '__main__':
    main()
