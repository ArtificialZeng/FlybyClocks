"""Prepare the catalog moments for the Gemini study. No velocity fit."""
from pathlib import Path
import hashlib
import numpy as np
from astropy.io import fits

sources = {
    'NGC': 'b67e8e3ee579d9673089f2c9c6930b793a2bf1895f85198472fb7fc5aa392825',
    'SGC': '4daf878cc5bfce71c3ee67f91882bd70179643033741af1f1324bdf655c5d98f',
}
rows = []
for cap, sha in sources.items():
    p = Path(f'BGS_BRIGHT-21.5_{cap}_clustering.dat.fits')
    assert hashlib.sha256(p.read_bytes()).hexdigest() == sha
    with fits.open(p) as hdus:
        rows.append(np.column_stack([hdus[1].data[k] for k in ('RA','DEC','Z','WEIGHT')]))
ra, dec, z, weight = np.vstack(rows).T
assert len(z) == 300043 and np.all(weight>0) and np.all((z>0.1)&(z<0.4))
def unit_vector(lon,lat):
    x,y = np.deg2rad(lon),np.deg2rad(lat)
    return np.stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)),axis=-1)

# Equatorial to Galactic direction cosine matrix (J2000 convention).
rotation = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                     [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
                     [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]])
assert np.allclose(rotation @ rotation.T,np.eye(3),atol=1e-14)
n = unit_vector(ra,dec) @ rotation.T
axis = unit_vector(264.021,48.253)

def moment_row(label, shift, key):
    idx = np.floor((key - 0.1)*10000).astype(int)
    take = (idx >= 100) & (idx < 2900)
    j = idx[take] - 100
    v, w, sky = (1 + shift[take]), weight[take], n[take]
    def by_bin(array):
        return np.bincount(j,weights=array,minlength=2800)[j]
    norm = by_bin(w)
    a = by_bin(w*v)/norm
    b = np.column_stack([by_bin(w*v*t)/norm for t in sky.T])
    q = w*w/by_bin(w*w)
    sym = np.column_stack([b[:,i]*sky[:,h]+(b[:,h]*sky[:,i] if h!=i else 0)
                           for i,h in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]])
    block = np.column_stack((v-a,a,b-a[:,None]*sky,sym))
    m = block.T @ (q[:,None]*block)
    vals = ' '.join(format(t,'.15g') for t in m[np.triu_indices(11)])
    return f'{label} {len(j)} {len(np.unique(j))} {vals}'

lines = [moment_row('BASE',z,z)]
for sign,tag in [(1,'P'),(-1,'M')]:
    shifted = (1+z)*(1-sign*(369.82/299792.458)*(n@axis))-1
    lines.append(moment_row(tag+'OBS',shifted,shifted))
    lines.append(moment_row(tag+'FIX',shifted,z))
Path('DZ01.txt').write_text('\n'.join(lines)+'\n')
