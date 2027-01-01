"""usage: plot_pr_figure.py OUTDIR   The cluster-size plot with DF from both codes: old OpenDF and the version inside ALPS. DCA is from the old codes."""
import sys, csv, h5py, numpy as np, matplotlib.pyplot as plt
import plot_cut as pc
from plot_cut import dca, nearest, DF, INK
from extrapolate import INF
CL=["4A","8A","16B","18A","20A","26B","32A","50A"]; g=np.arange(32)*2*np.pi/32; k=np.array([(a,b) for a in g for b in g])
def D(c,nb):
    with h5py.File(f"{pc.B}{c}_code/5_opendf/nb{nb}_bubble0/output.h5") as f: x=f["df/sigma_lat/data"][()]
    return (x[...,0]+1j*x[...,1])[len(x)//2].ravel()
KEY=[(c,nb) for nb in DF for c in ("old","new")]; S={q:D(*q) for q in KEY}
def rows(q):
    for c in CL:
        s,e,K,_=dca(c); j=np.flatnonzero((((K-q+np.pi)%(2*np.pi)-np.pi)**2).sum(1)<1e-6)
        if len(j): j=j[0]; w=nearest(k,K).astype(float); w/=w.sum(1,keepdims=True); w=w[:,j]/w[:,j].sum(); yield c,int(c[:-1]),s[j],e[j],{t:(w*S[t]).sum() for t in KEY}
out=sys.argv[1]; T=[["momentum","part","cluster","N","dca","dca_err"]+[f"df_{c}_nb{nb}" for c,nb in KEY]]
fig,ax=plt.subplots(3,1,figsize=(7.6,8.8),constrained_layout=True)
for a,(q,part,n,m) in zip(ax,[((np.pi,np.pi),np.real,"Re","(π, π)"),((np.pi,np.pi),np.imag,"Im","(π, π)"),((np.pi,0),np.imag,"Im","(π, 0)")]):
    R=list(rows(np.array(q))); x=[r[1] for r in R]
    a.errorbar(x,[part(r[2]) for r in R],[part(r[3]) for r in R],color=INK,lw=2,marker="o",ms=6,label="DCA")
    for c,nb in KEY:
        col,l=DF[nb]; a.plot(x,[part(r[4][c,nb]) for r in R],color=col,lw=2 if c=="old" else 1.2,ls="-" if c=="old" else "--",marker="o" if c=="old" else "s",ms=5 if c=="old" else 8,mfc=col if c=="old" else "none",label=l+(", old code" if c=="old" else ", ALPS version"))
    for r in R: T.append([m,n,r[0],r[1],"%.6f"%part(r[2]),"%.6f"%part(r[3])]+["%.6f"%part(r[4][t]) for t in KEY])
    a.set_title(f"{n} Σ at {m}",loc="left",fontsize=10); a.set_xticks(x,[("\n" if r[0]=="18A" else "")+r[0] for r in R]); a.set_xlim(2,56); a.set_ylabel("Σ(k, iω₀) / t"); a.grid(color="#ececec",lw=.8); a.set_axisbelow(True); a.spines[["top","right"]].set_visible(False)
for a,n in zip(ax,("Re","Im")): c,h=INF[n]; a.fill_between([51.5,54],c-h,c+h,color="#c2417c",alpha=.3,lw=0); a.plot([51.5,54],[c,c],color="#c2417c",lw=2); a.annotate("∞",(54.2,c),va="center",color=INK,fontsize=12)
ax[2].legend(frameon=False,fontsize=8.5,loc="lower right"); ax[2].set_xlabel("DCA cluster (sites)")
fig.suptitle("Dual-fermion self-energy against DCA cluster size\nU/t = 2, T/t = 1/3, half filling. DF on 32×32 k-points, averaged over the DCA patch",fontsize=11)
for x in ("png","pdf"): fig.savefig(f"{out}/2_old_and_alps_df_vs_dca_cluster_size.{x}",dpi=140)
csv.writer(open(out+"/2_old_and_alps_df_vs_dca_cluster_size.csv","w")).writerows(T)
