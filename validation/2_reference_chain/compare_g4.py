"""usage: compare_g4.py ($DATA: both chains)   Compare G4 and F of the old and new CT-AUX runs, and rebuild F independently from each sim.h5."""
import os, numpy as np, h5py
B=os.environ['DATA']+'/'; b=3.; M,N=3,64
def load(c):
    r=h5py.File(f'{B}{c}/2_fourpoint/sim.h5')['simulation/results']; s=r['Sign/mean/value'][()]
    v=lambda k,w='value': r[k+'/mean/'+w][()]/s
    g=lambda ch: (v(f'G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_re_0_0_0_times_sign')+1j*v(f'G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_im_0_0_0_times_sign')).reshape(7,128,128)
    e=lambda ch: v(f'G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_re_0_0_0_times_sign','error').reshape(7,128,128)
    two=lambda sp: np.diag((v(f'G_omega_omega_{sp}_re0_0_times_sign')+1j*v(f'G_omega_omega_{sp}_im0_0_times_sign')).reshape(134,134))
    return dict(uu=g('uu'),ud=g('ud'),euu=e('uu'),eud=e('ud'),g=(two('up')+two('down'))/2/b,n=r['Sign/count'][()])
def F(d,ch):
    n=np.arange(-N,N); out=np.empty((7,128,128),complex); g=lambda i: d['g'][i+N+M]
    for W in range(-M,M+1):
        a=g(n)*g(n+W); x=d[ch][W+M]-(b*np.outer(g(n),g(n)) if W==0 else 0)
        if ch=='uu': x=x+np.diag(b*a)
        out[W+M]=x/np.outer(a,a)
    return out
if __name__=='__main__':
    o,n=load('old_code'),load('new_code'); print('samples old/new',o['n'],n['n'],' sum rule g(w0)',o['g'][67],n['g'][67])
    inv=np.loadtxt(B+'old_code/3_vertex/vert_F_phpp').reshape(7,128,128,7); c=slice(54,74)
    for ch,k in(('ud',5),('uu',3)):
        z=(o[ch]-n[ch]).real/np.hypot(o['e'+ch],n['e'+ch]); ok=np.isfinite(z)
        print(ch,'G4: rms pull all %.2f, |n|<10 %.2f, max |pull| %.1f'%(np.sqrt((z[ok]**2).mean()),np.sqrt((z[:,c,c][ok[:,c,c]]**2).mean()),abs(z[ok]).max()))
        fo,fn=F(o,ch),F(n,ch); I=inv[...,k]+1j*inv[...,k+1]
        for name,s in(('+',1),('-',-1)): print('   old inverter vs rebuilt F (sign %s): max diff %.2e'%(name,abs(I-s*fo).max()))
        for W in(0,1,3): print('   Om',W,'F old/new (0,0) %.3f %.3f  (0,-1) %.3f %.3f  (5,20) %.3f %.3f | rms diff %.3f, |n|<10 %.3f, rms F %.3f'%(fo[W+3,64,64].real,fn[W+3,64,64].real,fo[W+3,64,63].real,fn[W+3,64,63].real,fo[W+3,69,84].real,fn[W+3,69,84].real,np.sqrt((abs(fo-fn)[W+3]**2).mean()),np.sqrt((abs(fo-fn)[W+3,c,c]**2).mean()),np.sqrt((abs(fo)[W+3]**2).mean())))
