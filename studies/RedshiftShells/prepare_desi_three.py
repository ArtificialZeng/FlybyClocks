"""Prepare the catalog moments for the Gemini study. No velocity fit."""
from pathlib import Path
import hashlib
import numpy as np
from astropy.io import fits

sources = {'QSO_SGC_clustering.dat.fits': '875c67fe9ef5c03c1daf9fe5606f254b3ab6e91c4fb01ef304f6fa9a7a2c1bc4', 'QSO_NGC_clustering.dat.fits': '9d01efdc6dc3c2a403369e5a8e0f7129a8ff08b5e503d9b0c6b91b7bc589f784', 'LRG_SGC_clustering.dat.fits': 'ae478557d9ef70257cc689197052515f5ebbc0b23359c81159a8ad3289332e69', 'LRG_NGC_clustering.dat.fits': '84548c4ea5208232f1c2f04416ddf272c72fa31313e3bbb60e67d134f186a027', 'ELG_LOPnotqso_SGC_clustering.dat.fits': '0314f6ffb8a13e68b43dcfaf96c23fd5f8cfac611977cd6a87aae9f2d87a1c9f', 'ELG_LOPnotqso_NGC_clustering.dat.fits': '3c5cf1bc18867d63d11390ad7a375fa84ddeaa7323d75bb573fe999dba1221d5'}

def unit_vector(lon,lat):
    x,y = np.deg2rad(lon),np.deg2rad(lat)
    return np.stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)),axis=-1)

# Equatorial to Galactic direction cosine matrix (J2000 convention).
rotation = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                     [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
                     [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]])
assert np.allclose(rotation @ rotation.T,np.eye(3),atol=1e-14)

def moment_row(label, shift, key, inside):
    idx = np.floor((key-lo)*nb/(hi-lo)).astype(int)
    take = ((idx>=3)&(idx<nb-3)) if inside else np.ones(len(key),dtype=bool)
    j = idx[take] + 8
    assert min(j)>=0
    v, w, sky = (1 + shift[take]), weight[take], n[take]
    def by_bin(array):
        return np.bincount(j,weights=array,minlength=nb+16)[j]
    norm = by_bin(w)
    a = by_bin(w*v)/norm
    b = np.column_stack([by_bin(w*v*t)/norm for t in sky.T])
    q = w*w/by_bin(w*w)
    sym = np.column_stack([b[:,i]*sky[:,h]+(b[:,h]*sky[:,i] if h!=i else 0)
                           for i,h in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]])
    block = np.column_stack((v-a,a,b-a[:,None]*sky,sym))
    m = block.T @ (q[:,None]*block)
    vals = ' '.join(format(t,'.14g') for t in m[np.triu_indices(11)])
    return f'{label} {len(j)} {len(np.unique(j))} {vals}'


lines = []
for k,cat,lo,hi,nb,expected in [('L','LRG',.4,1.1,280,2138627),('E','ELG_LOPnotqso',.8,1.6,240,2432072),('Q','QSO',.8,2.1,390,856831)]:
    rows=[]
    for cap in ('NGC','SGC'):
        p = Path(f'{cat}_{cap}_clustering.dat.fits')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sources[str(p)]
        with fits.open(p) as h:
            rows.append(np.column_stack([h[1].data[u] for u in ('RA','DEC','Z','WEIGHT')]))
    ra,dec,z,weight=np.vstack(rows).T
    take=(z>=lo)&(z<hi)
    ra,dec,z,weight=[v[take]for v in (ra,dec,z,weight)]
    assert len(z)==expected and np.all(weight>0) and np.isfinite(weight).all()
    n = unit_vector(ra,dec) @ rotation.T
    axis = unit_vector(264.021,48.253)

    for sign,tag in [(1,'P'),(-1,'M')]:
        shifted = (1+z)*(1-sign*(369.82/299792.458)*(n@axis))-1
        lines.append(moment_row(k+tag+'OBS',shifted,shifted,True))
        lines.append(moment_row(k+tag+'FIX',shifted,z,True))
        lines.append(moment_row(k+tag+'ALL',shifted,shifted,False))
Path('DZ02.txt').write_text('\n'.join(lines)+'\n')
