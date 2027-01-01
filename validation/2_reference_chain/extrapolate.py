"""usage: extrapolate.py OUTDIR   Sigma(pi,pi; i w0) against iteration (32A) and against 1/N, with the N -> infinity intercept."""
import sys, csv, numpy as np, matplotlib.pyplot as plt
from plot_cut import dca, df, DF, INK, INK2
CL=["4A","8A","16B","18A","20A","26B","32A","50A"]; FIT=["20A","26B","32A","50A"]; ALT=[["20A","26B","32A"],["26B","32A","50A"],["32A","50A"],["18A","20A","26B","32A","50A"],["16B","20A","26B","32A","50A"],["16B","18A","20A","26B","32A","50A"],["18A","50A"],["16B","32A"]]
PARTS=(("Im",np.imag),("Re",np.real)); FC="#c2417c"
def at_m(c):
    K,S=dca(c,0)[2:]; d=K%(2*np.pi)-np.pi; return S[:,(d**2).sum(1).argmin()]
X={c:at_m(c) for c in CL}
def val(c,p): x=p(X[c][2:]); return x.mean(), x.std(ddof=1)/len(x)**.5
def fit(q,p):
    x=np.array([1/int(c[:-1]) for c in q]); y,s=np.array([val(c,p) for c in q]).T; A=np.c_[np.ones_like(x),x]/s[:,None]; C=np.linalg.inv(A.T@A); f=C@A.T@(y/s)
    return f[0],C[0,0]**.5,f[1],(((y-f[0]-f[1]*x)/s)**2).sum(),len(q)-2
FAM={"16B, 32A: include (π, 0) and (π/2, π/2)":(["16B","32A"],"#6a4ce2","o"),"18A, 50A: include neither":(["18A","50A"],"#8a6d00","s")}
def inf(p): v=[fit(q,p)[0] for q,_,_ in FAM.values()]; return (v[0]+v[1])/2,abs(v[0]-v[1])/2
INF={n:inf(p) for n,p in PARTS}   # midpoint and half distance of the two family intercepts
def clean(a): a.grid(color="#ececec",lw=.8); a.set_axisbelow(True); a.spines[["top","right"]].set_visible(False)
if __name__=="__main__":
    out=sys.argv[1]
    fig,ax=plt.subplots(2,1,figsize=(7.6,6.4),sharex=True,constrained_layout=True)
    for a,(n,p) in zip(ax,PARTS):
        y=p(X["32A"]); m,e=val("32A",p); sd=y[2:].std(ddof=1)
        a.axhspan(m-sd,m+sd,xmin=0,color=INK,alpha=.08,lw=0,label="spread of one iteration (1 s.d.)"); a.axhline(m,color=INK2,lw=1,label="mean of iterations 2 to 7")
        a.plot(range(len(y)),y,color=INK,lw=2,marker="o",ms=6); clean(a); a.set_ylabel("Σ(iω₀) / t"); a.set_title(f"{n} Σ at (π, π): {m:.5f} ± {e:.5f}",loc="left",fontsize=10)
    ax[0].legend(frameon=False,fontsize=9,loc="upper right"); ax[1].set_xlabel("DCA iteration (0 starts from the free bath)"); fig.suptitle("Betts2D-32A: self-energy against iteration\nU/t = 2, T/t = 1/3, half filling, old codes",fontsize=11); fig.savefig(out+"/iterations_32A.png",dpi=140)
    fig,ax=plt.subplots(2,1,figsize=(7.6,8.4),sharex=True,constrained_layout=True)
    for a,(n,p) in zip(ax,PARTS):
        for q in [FIT]+ALT: g=fit(q,p); print(n,"one line",q,"intercept %.5f +- %.5f chi2 %.1f/%d"%(g[0],g[1],g[3],g[4]))
        used=[]
        for l,(q,col,mk) in FAM.items():
            f0,e0,b,_,_=fit(q,p); used+=q; print(n,"family",q,"intercept %.5f +- %.5f slope %.4f"%(f0,e0,b)); xx=np.array([0,1/int(q[0][:-1])])
            a.plot(xx,f0+b*xx,color=col,lw=2); a.errorbar([1/int(c[:-1]) for c in q],*np.array([val(c,p) for c in q]).T,color=col,marker=mk,ms=7,ls="none",label=l); a.errorbar(0,f0,e0,color=col,marker="D",ms=6,mfc="white",capsize=3,ls="none")
        for c in ("8A","20A","26B"): a.errorbar(1/int(c[:-1]),*val(c,p),color=INK2,marker="o",ms=6,mfc="white",ls="none",label="not in the fits" if c=="8A" else None)
        for c in CL[1:]: a.annotate(c,(1/int(c[:-1]),val(c,p)[0]),xytext=(6,6),textcoords="offset points",fontsize=9,color=INK2)
        for nb,(col,l) in DF.items(): a.plot(-.003,p(df(nb)[16,16]),color=col,marker="s",ms=7,ls="none",label=l+", at (π, π)")
        m,h=INF[n]; clean(a); a.set_ylabel("Σ(iω₀) / t"); a.set_title(f"{n} Σ at (π, π): N → ∞ between {m-h:.4f} and {m+h:.4f}",loc="left",fontsize=10); print(n,"infinity %.5f +- %.5f (half range)"%(m,h))
    ax[1].set_xlabel("1 / N"); ax[1].set_xlim(-.006,.135); ax[1].legend(frameon=False,fontsize=9,loc="lower left",bbox_to_anchor=(.02,.0)); fig.suptitle("DCA self-energy extrapolated to infinite cluster size\nFully symmetric clusters, in two families. U/t = 2, T/t = 1/3, half filling, old codes",fontsize=11); fig.savefig(out+"/extrapolation.png",dpi=140)
    with open(out+"/sigma_pipi_by_iteration.csv","w") as h:
        w=csv.writer(h); w.writerow(["cluster","iteration","re_sigma","im_sigma"]); [w.writerow([c,i,v.real,v.imag]) for c in CL for i,v in enumerate(X[c])]
    with open(out+"/sigma_pipi_by_size.csv","w") as h:
        w=csv.writer(h); w.writerow(["cluster","N","re","re_err","im","im_err"]); [w.writerow([c,c[:-1],*val(c,np.real),*val(c,np.imag)]) for c in CL]; w.writerow(["infinity (midpoint, half range)","inf",*INF["Re"],*INF["Im"]])
