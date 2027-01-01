"""usage: compare_df.py ($DATA: both chains, same_input)   Lattice self-energy and spin susceptibility: old and new OpenDF, on their own and on the same data."""
import os, h5py, numpy as np
B=os.environ['DATA']+'/'
def rd(p,n):
    with h5py.File(B+p+'/output.h5') as f: x=f['df/'+n+'/data'][()]
    return x[...,0]+1j*x[...,1]
for nb in (1,4):
    R={'old data, old OpenDF':f'old_code/5_opendf/nb{nb}_bubble0','old input, new OpenDF':f'same_input/nb{nb}_bubble0','new data, new OpenDF':f'new_code/5_opendf/nb{nb}_bubble0'}
    print('nbosonic',nb); ref=None; prev=None
    for k,p in R.items():
        if not os.path.exists(B+p+'/output.h5'): print('  %-28s (no output)'%k); continue
        s=rd(p,'sigma_lat'); s0=s[len(s)//2]; c=rd(p,'spin_susc_W0.000000_k').real
        loc=s0.imag.mean()
        print('  %-28s Im X %.5f N %.5f G %.5f | Re M %.5f | nonlocal Im X %.5f | chi vertex (pi,pi) %.5f'%(k,s0[16,0].imag,s0[8,8].imag,s0[0,0].imag,s0[16,16].real,s0[16,0].imag-loc,c[16,16]),'' if ref is None else '| max|dS0| to old %.1e, to previous %.1e'%(abs(s0-ref).max(),abs(s0-prev).max()))
        ref=s0 if ref is None else ref; prev=s0
    for c in('old','new'): print('   chi total',c,rd(f'{c}_code/5_opendf/nb{nb}_bubble1','spin_susc_W0.000000_k').real[16,16])
