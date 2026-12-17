"""Построение fields.npz по исходным полям на сетке 800×1200.
python3 prepare_fields.py /путь/к/LARIONOV_614_VAR20
"""
from pathlib import Path
import sys
import numpy as np

M,N = 800,1200
X = (22*np.arange(M+1, dtype=np.int64)-11*M)[None,:]
Y = (13*np.arange(N+1, dtype=np.int64)-N)[:,None]
mask = ((Y>0) & (Y*M < 20*N*M-2*abs(X)*N) &
        ((X*N)**2+((Y-20*N)*M)**2 > (10*M*N)**2))
assert mask.sum()==515541 and not mask[1050,225]
fields = {}
for d in ('seq','openmp','mpi','hybrid'):
    path, = (Path(sys.argv[1])/d).rglob('*800x1200*.csv')
    a = np.loadtxt(path, delimiter=',', skiprows=1)
    assert np.all(a[:,1]*(M+1)+a[:,0]==np.arange((N+1)*(M+1)))
    fields[d] = a[:,4].reshape(N+1,M+1)
    if d=='seq':
        x,y = a[:M+1,2],a[::M+1,3]
    assert np.array_equal(a[:,2].reshape(N+1,M+1),np.broadcast_to(x,mask.shape))
    assert np.array_equal(a[:,3].reshape(N+1,M+1),np.broadcast_to(y[:,None],mask.shape))
    assert list(np.flatnonzero(a[:,5]!=mask.ravel()))==[1050*(M+1)+225]
for v,w in [('openmp','seq'),('mpi','seq'),('hybrid','seq'),('hybrid','mpi')]:
    e = fields[v]-fields[w]
    print(v,w,abs(e).max(),np.sqrt(np.mean(e**2)),np.sqrt(np.mean(e[mask]**2)))
np.savez_compressed(Path(__file__).parent/'data/fields.npz', x=x, y=y, mask=mask,
                    seq=fields['seq'], mpi_error=fields['mpi']-fields['seq'],
                    hybrid=fields['hybrid'][::4,::2])
