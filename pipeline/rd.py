import eccodes, numpy as np
from pyproj import Proj
def read(path):
    out=[]; geo=None
    with open(path,'rb') as f:
        while True:
            h=eccodes.codes_grib_new_from_file(f)
            if h is None: break
            g=lambda k: eccodes.codes_get(h,k) if eccodes.codes_is_defined(h,k) else None
            pdt=g('productDefinitionTemplateNumber')
            d=dict(name=(g('discipline'),g('parameterCategory'),g('parameterNumber')),step=g('stepRange'),pdt=pdt)
            if pdt in (5,9):
                for a in ('Lower','Upper'):
                    sf=g('scaleFactorOf%sLimit'%a); sv=g('scaledValueOf%sLimit'%a)
                    if sf is not None and 0<=sf<20 and sv is not None and sv<10**9: d['thr']=sv/10**sf
            if pdt in (6,10): d['pct']=g('percentileValue')
            if geo is None:
                gt=g('gridType'); R=6371229.0
                if g('shapeOfTheEarth') in (1,):
                    R=g('scaledValueOfRadiusOfSphericalEarth')/10**g('scaleFactorOfRadiusOfSphericalEarth')
                if gt=='lambert':
                    p=Proj(proj='lcc',lat_1=g('Latin1InDegrees'),lat_2=g('Latin2InDegrees'),lat_0=g('LaDInDegrees'),lon_0=g('LoVInDegrees'),R=R)
                    nx,ny=g('Nx'),g('Ny'); dx,dy=g('DxInMetres'),g('DyInMetres')
                elif gt=='polar_stereographic':
                    p=Proj(proj='stere',lat_0=90,lat_ts=g('LaDInDegrees'),lon_0=g('orientationOfTheGridInDegrees'),R=R)
                    nx,ny=g('Nx'),g('Ny'); dx,dy=g('DxInMetres'),g('DyInMetres')
                elif gt=='mercator':
                    p=Proj(proj='merc',lat_ts=g('LaDInDegrees'),lon_0=0,R=R)
                    nx,ny=g('Ni'),g('Nj'); dx,dy=g('DiInMetres'),g('DjInMetres')
                else: raise Exception(gt)
                x0,y0=p(g('longitudeOfFirstGridPointInDegrees'),g('latitudeOfFirstGridPointInDegrees'))
                geo=dict(p=p,x0=x0,y0=y0,dx=dx,dy=dy,nx=nx,ny=ny,scan=g('scanningMode'))
            v=eccodes.codes_get_values(h); miss=g('missingValue')
            v=np.where(v==miss,np.nan,v).reshape(geo['ny'],geo['nx'])
            if geo['scan'] & 0x10: v[1::2]=v[1::2,::-1].copy()
            d['v']=v; d['geo']=geo
            out.append(d); eccodes.codes_release(h)
    return out
def sample(d, lon, lat):
    """nearest-neighbour sample at lon/lat arrays"""
    G=d['geo']; x,y=G['p'](lon,lat)
    i=np.rint((x-G['x0'])/G['dx']).astype(int); j=np.rint((y-G['y0'])/G['dy']).astype(int)
    ok=(i>=0)&(i<G['nx'])&(j>=0)&(j<G['ny'])
    out=np.full(lon.shape,np.nan)
    out[ok]=d['v'][j[ok],i[ok]]
    return out
if __name__=='__main__':
    import sys
    for f in sys.argv[1:]:
        for d in read(f):
            if 'pct' in d: continue
            print(f, {k:d[k] for k in d if k not in('v','geo')}, d['v'].shape, round(float(np.nanmax(d['v'])),3), d['geo']['scan'])
