"""usage: plot_pr_cut.py OUTDIR   High-symmetry cut: DF with Omega_-3..3 from both codes, DCA 50A plateaus, and the N -> infinity estimate at (pi,pi)."""
import sys, csv, h5py, numpy as np, matplotlib.pyplot as plt
from plot_cut import B, dca, nearest, INK
from extrapolate import INF
def D(c):
    with h5py.File(f"{B}{c}_code/5_opendf/nb4_bubble0/output.h5") as f: x=f["df/sigma_lat/data"][()]
    return (x[...,0]+1j*x[...,1])[len(x)//2]
out=sys.argv[1]; pi=np.pi; C=np.array([[0,0],[pi,0],[pi,pi],[0,0]]); L=np.r_[0,np.cumsum(np.hypot(*np.diff(C,axis=0).T))]
t=np.linspace(0,L[-1],3001); kf=np.c_[np.interp(t,L,C[:,0]),np.interp(t,L,C[:,1])]
h=16; p=[(i,0) for i in range(h)]+[(h,i) for i in range(h)]+[(i,i) for i in range(h,-1,-1)]; ix,iy=np.array(p).T; x=np.r_[0,np.cumsum(np.hypot(np.diff(ix),np.diff(iy)))]*pi/h
o,n=D("old")[ix,iy],D("new")[ix,iy]; s,e,K,_=dca("50A"); near=nearest(kf,K); W=near/near.sum(1,keepdims=True)
fig,ax=plt.subplots(2,1,figsize=(8.4,7.6),sharex=True,constrained_layout=True)
for a,(name,part) in zip(ax,(("Re",np.real),("Im",np.imag))):
    y,er=W@part(s),W@part(e); a.fill_between(t,y-er,y+er,color=INK,alpha=.18,lw=0); a.plot(t,y,color=INK,lw=2,label="DCA, 50 sites")
    a.plot(x,part(o),color="#257de0",lw=2,marker="o",ms=4,label="DF, Ω₋₃ to Ω₃, old code"); a.plot(x,part(n),color="#f47230",lw=1.4,ls="--",marker="s",ms=6,mfc="none",label="DF, Ω₋₃ to Ω₃, ALPS version")
    m,r=INF[name]; a.errorbar(L[2],m,r,color="#c2417c",marker="D",ms=8,capsize=5,lw=2,ls="none",zorder=6,label="DCA, N → ∞ at (π, π)")
    a.set_ylabel(f"{name} Σ(k, iω₀) / t"); a.set_xlim(0,L[-1]); a.grid(color="#ececec",lw=.8); a.set_axisbelow(True); a.spines[["top","right"]].set_visible(False)
ax[0].legend(frameon=False,fontsize=9,loc="upper left"); ax[1].set_xticks([L[0],L[1],L[2],(L[2]+L[3])/2,L[3]],["Γ","(π, 0)","(π, π)","(π/2, π/2)","Γ"])
fig.suptitle("Dual-fermion self-energy along the high-symmetry cut\nU/t = 2, T/t = 1/3, half filling. DF on 32×32 k-points",fontsize=11)
for q in ("png","pdf"): fig.savefig(f"{out}/3_high_symmetry_cut.{q}",dpi=140)
kd=np.c_[ix,iy]*pi/h; Wd=nearest(kd,K); Wd=Wd/Wd.sum(1,keepdims=True); d=Wd@s
with open(out+"/3_high_symmetry_cut.csv","w") as f:
    w=csv.writer(f); w.writerow("kx_over_pi ky_over_pi df_old_re df_old_im df_alps_re df_alps_im dca50_re dca50_im".split()); [w.writerow([ix[i]/h,iy[i]/h]+["%.6f"%v for z in (o[i],n[i],d[i]) for v in (z.real,z.imag)]) for i in range(len(ix))]
    w.writerow(["# DCA N->infinity at (pi,pi): Re %.5f +- %.5f, Im %.5f +- %.5f (range of two 1/N families)"%(*INF["Re"],*INF["Im"])])
print("max |old-new| on the cut: Re %.5f Im %.5f"%(abs((o-n).real).max(),abs((o-n).imag).max())); i=2*h; print("(pi,pi)",o[i],n[i],INF); print("(pi,0)",o[h],n[h],"dca patches",d[h],"node",o[-1-8],n[-1-8],d[-1-8])
for q,D2 in (("old",D("old")),("ALPS",D("new"))):
    g=np.arange(32)*2*pi/32; k=np.array([(a,b) for a in g for b in g]); w=nearest(k,K).astype(float); w/=w.sum(1,keepdims=True); w/=w.sum(0); z=w.T@D2.ravel()-s; print(q,"rms to 50A, patch averaged: Re %.4f Im %.4f; max Re %.4f Im %.4f"%((z.real**2).mean()**.5,(z.imag**2).mean()**.5,abs(z.real).max(),abs(z.imag).max()))
