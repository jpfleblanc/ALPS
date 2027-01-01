"""usage: plot_series.py OUT.png   Sigma(k,iw0) against DCA cluster size at (pi,pi) and (pi,0), with DF averaged over the same patch."""
import sys, numpy as np, matplotlib.pyplot as plt
from plot_cut import dca, df, nearest, DF, INK
CL=["4A","8A","16B","18A","20A","26B","32A","50A"]; g=np.arange(32)*2*np.pi/32; k=np.array([(a,b) for a in g for b in g])
D={nb:df(nb).ravel() for nb in DF}
def col(q):
    R=[]
    for c in CL:
        s,e,K,S=dca(c); d=(K-q+np.pi)%(2*np.pi)-np.pi; j=np.flatnonzero((d**2).sum(1)<1e-6)
        if not len(j): continue
        j=j[0]; w=nearest(k,K).astype(float); w/=w.sum(1,keepdims=True); w=w[:,j]/w[:,j].sum()
        R.append((int(c[:-1]),c,s[j],e[j],*[(w*D[n]).sum() for n in DF]))
    return R
if __name__=="__main__":
    fig,ax=plt.subplots(3,1,figsize=(7.6,8.4),constrained_layout=True)
    for a,(q,part,t) in zip(ax,[((np.pi,np.pi),np.real,"Re Σ at (π, π)"),((np.pi,np.pi),np.imag,"Im Σ at (π, π)"),((np.pi,0),np.imag,"Im Σ at (π, 0)")]):
        R=col(np.array(q)); n=[r[0] for r in R]
        a.errorbar(n,[part(r[2]) for r in R],[part(r[3]) for r in R],color=INK,lw=2,marker="o",ms=6,label="DCA")
        for i,(nb,(c,l)) in enumerate(DF.items()): a.plot(n,[part(r[4+i]) for r in R],color=c,lw=2,marker="o",ms=6,label=l+", same patch")
        a.set_title(t,loc="left",fontsize=10); a.set_xticks(n,[("\n" if r[1]=="18A" else "")+r[1] for r in R]); a.set_xlim(2,34); a.grid(color="#ececec",lw=.8); a.set_axisbelow(True); a.spines[["top","right"]].set_visible(False); a.set_ylabel("Σ(k, iω₀) / t")
        for r in R: print(t,r[1],"DCA %.5f(%.5f)"%(part(r[2]),part(r[3])),*["DF nb%d %.5f"%(nb,part(r[4+i])) for i,nb in enumerate(DF)])
    from extrapolate import INF
    for a,n in zip(ax,("Re","Im")): a.fill_between([51.5,54],INF[n][0]-INF[n][1],INF[n][0]+INF[n][1],color="#c2417c",alpha=.3,lw=0); a.plot([51.5,54],[INF[n][0]]*2,color="#c2417c",lw=2); a.annotate("∞",(54.2,INF[n][0]),va="center",color=INK,fontsize=12)
    for a in ax: a.set_xlim(2,56)
    ax[2].legend(frameon=False,fontsize=9,loc="lower right"); ax[2].set_xlabel("Cluster (sites)")
    fig.suptitle("Self-energy against DCA cluster size, old codes, DF on 32×32 k-points\nU/t = 2, T/t = 1/3, half filling. Error bars: standard error over iterations",fontsize=11); fig.savefig(sys.argv[1],dpi=140)
