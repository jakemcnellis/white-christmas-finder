# White Christmas Finder: refresh the National Blend of Models fields (lower 48 + Alaska).
# Usage: python3 -I nbm.py      prints NBM_OK (files rewritten) or NBM_SAME (no newer run).
import sys, os, json, datetime as dt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, rd
from fetch import fetch
from refresh import rle, exists, MODELS, TMP, SITE, NOW, X25, X26, UTC

M2IN = 39.3701
REG = {'co': dict(lon=(-125.0, -66.5), lat=(24.3, 49.6), res=0.05),
       'ak': dict(lon=(-179.9, -129.5), lat=(51.0, 71.6), res=0.1)}
URL = lambda R, f, r: f'https://noaa-nbm-grib2-pds.s3.amazonaws.com/blend.{R:%Y%m%d}/{R:%H}/core/blend.t{R:%H}z.core.f{f:03d}.{r}.grib2'

def grid(r):
    R = REG[r]; lons = np.arange(R['lon'][0], R['lon'][1] + 1e-9, R['res']); lats = np.arange(R['lat'][1], R['lat'][0] - 1e-9, -R['res'])
    return np.meshgrid(lons, lats)
def q_in(x, step): return np.where(np.isnan(x), 255, np.clip(np.rint(x / step), 0, 254)).astype(np.uint8)
def q_p(x): return np.where(np.isnan(x), 255, np.clip(np.rint(x), 0, 100)).astype(np.uint8)
hrs = lambda a, b: int((a - b).total_seconds() // 3600)

def newest():
    t = NOW.replace(minute=0, second=0, microsecond=0)
    for h in range(0, 9):
        R = t - dt.timedelta(hours=h)
        f26 = hrs(X26, R)
        if exists(URL(R, f26, 'co')) and exists(URL(R, f26, 'ak')): return R
    return None

def get(R, f, r, pats):
    out = TMP + f'nbm_{R:%Y%m%d%H}_f{f:03d}_{r}.grb'
    if not (os.path.exists(out) and os.path.getsize(out) > 0):
        if not fetch(URL(R, f, r), pats, out):
            if os.path.exists(out): os.remove(out)
            raise Exception(('nothing matched', R, f, r))
    return rd.read(out)

def pick(L, step, pdt, thr=None, name=(0, 1, 29)):
    for d in L:
        if d['name'] != name or str(d['step']) != str(step) or d['pdt'] != pdt or 'pct' in d: continue
        if thr is not None and abs(d.get('thr', -1) - thr) > 1e-6: continue
        return d
    raise Exception(('missing', step, pdt, thr))

def win_pats(a, b):
    return [rf':ASNOW:surface:{a}-{b} hour acc fcst:$', rf':ASNOW:surface:{a}-{b} hour acc fcst:prob >0\.00254:', rf':ASNOW:surface:{a}-{b} hour acc fcst:prob >0\.0254:']

def main():
    meta = json.load(open(SITE + 'grid_meta.json')); runs = meta['runs']
    R = newest()
    if R is None or f'{R:%Y-%m-%dT%H:00Z}' <= runs.get('nbm', ''):
        print('newest blend run:', R, 'on map:', runs.get('nbm')); print('NBM_SAME'); return
    f25, f26 = hrs(X25, R), hrs(X26, R)
    eve = [(e - 6, e) for e in range(f25, 5, -6)] if f25 >= 6 else []     # 6 h windows ending 7 AM Christmas, back to the run
    day = [(e - 6, e) for e in (f26, f26 - 6, f26 - 12, f26 - 18)]
    out = {}
    for r in ('co', 'ak'):
        LO, LA = grid(r); S = lambda d: rd.sample(d, LO, LA)
        new = {}
        if f25 >= 1:
            L = get(R, f25, r, [rf':SNOD:surface:{f25} hour fcst:$', rf':SNOD:surface:{f25} hour fcst:prob >0\.0254:'] + (win_pats(f25 - 6, f25) if f25 >= 6 else []))
            new['pw'] = q_p(S(pick(L, f25, 5, 0.0254, name=(0, 1, 11))))
            new['dx'] = q_in(S(pick(L, f25, 0, name=(0, 1, 11))) * M2IN, 0.5)
        if eve:
            Ls = [(get(R, b, r, win_pats(a, b)), f'{a}-{b}') for a, b in eve]
            new['ne'] = q_in(sum(S(pick(L, s, 8)) for L, s in Ls) * M2IN, 0.2)
            new['pn'] = q_p(np.fmax.reduce([S(pick(L, s, 9, 0.0254)) for L, s in Ls]))
            new['fe'] = q_p(np.fmax.reduce([S(pick(L, s, 9, 0.00254)) for L, s in Ls]))
        Ld = [(get(R, b, r, win_pats(a, b)), f'{a}-{b}') for a, b in day]
        new['cd'] = q_in(sum(S(pick(L, s, 8)) for L, s in Ld) * M2IN, 0.2)
        new['pc'] = q_p(np.fmax.reduce([S(pick(L, s, 9, 0.00254)) for L, s in Ld]))
        out[r] = new
    for r, new in out.items():
        js = json.load(open(SITE + f'{r}.json'))
        for k, v in new.items(): js[k] = rle(v)
        tmp = SITE + f'{r}.json.tmp'; json.dump(js, open(tmp, 'w'), separators=(',', ':')); os.replace(tmp, SITE + f'{r}.json')
        print(r, 'updated', sorted(new))
    runs['nbm'] = f'{R:%Y-%m-%dT%H:00Z}'; runs['built'] = f'{NOW:%Y-%m-%dT%H:%MZ}'
    json.dump(meta, open(SITE + 'grid_meta.json', 'w'))
    pw = out['co'].get('pw')
    if pw is not None:
        m = pw != 255; print('lower-48 land with >=50%% white-Christmas chance: %.0f%%' % (100 * (pw[m] >= 50).mean()))
    print('NBM_OK', runs['nbm'])

if __name__ == '__main__':
    main()
