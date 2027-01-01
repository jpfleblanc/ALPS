"""usage: analyse.py (after series.py, series.py samples, series.py extend)   Tables (results.md, data/*.csv) from runs/. The plotted observable was fixed before the runs: Re G4, particle-hole, opposite spins, Omega = 0, omega = omega' = pi/beta."""
import os; os.chdir(os.environ['DATA']+'/g4_error')
import csv,h5py,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
PRE='simulation/results/G4_Q_K_Kprime_nu_omega_omegaprime_%s_%s_0_0_0_times_sign/'; I=3*128*128+64*128+64
CH=('ph_ud','ph_uu','pp_ud','pp_uu')
out=[]; say=lambda *a:(print(*a),out.append(' '.join(map(str,a))))
def get(d,c,p,q): return h5py.File('runs/%s/sim.h5'%d)[(PRE%(c,p))+q][()]
sign=lambda d:float(h5py.File('runs/%s/sim.h5'%d)['simulation/results/Sign/mean/value'][()])
R=[r for r in csv.DictReader(open('data/series.csv')) if r['used']=='1']
T=[r for r in R if r['kind']=='time']; res={}
for r in T: res[r['version'],int(r['target_s'])]=(int(r['samples']),get(r['dir'],'ph_ud','re','mean/value')[I],get(r['dir'],'ph_ud','re','mean/error')[I],float(r['seconds_max']),float(r['other_during']),sign(r['dir']))
times=sorted({t for _,t in res})
with open('data/table.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow('version target_s seconds samples value error other_load sign'.split())
    for (v,t),x in sorted(res.items(),key=lambda k:(k[0][1],k[0][0])): w.writerow([v,t,x[3],x[0],x[1],x[2],x[4],x[5]])
say('| Wall time (s) |'+''.join(' %s samples | %s G4 |'%(v,v) for v in 'ABC')); say('|---|'+'---|'*6)
for t in times: say('| %d |'%t+''.join(' %d | %.5f ± %.5f |'%res[v,t][:3] if (v,t) in res else ' - | - |' for v in 'ABC'))
for t in times: 
    if all((v,t) in res for v in 'ABC'): say(t,'s: samples B/A %.2f C/A %.2f C/B %.2f'%(res['B',t][0]/res['A',t][0],res['C',t][0]/res['A',t][0],res['C',t][0]/res['B',t][0]),'other load',[res[v,t][4] for v in 'ABC'])
say('signs',{x[5] for x in res.values()})
# binned against simple error
def ratios(d):
    S={}
    for c in CH:
        for p in('re','im'):
            e=get(d,c,p,'error_bins'); m=np.abs(get(d,c,p,'mean/value')); S[c,p]=(e,m)
    return S
n=np.arange(128)-64; low=np.zeros((7,128,128),bool); a=(n>=-8)&(n<=7); low[:]=a[:,None]&a[None,:]; low=low.ravel()
big=max(t for t in times if ('B',t) in res); d='B_time_%d'%big
def stats(d):
    S=ratios(d); L=S['ph_ud','re'][0].shape[0]; e=S['ph_ud','re'][0][:,I]; N=int(get(d,'ph_ud','re','count'))
    say('\n%s, %d samples, bins of up to %d samples'%(d,N,2**(L-1))); say(' plotted observable, binned/simple by bin length:',' '.join('%d:%.3f'%(2**i,x) for i,x in enumerate(e/e[0])))
    for name,chs,mask in(('low ph',CH[:2],low),('all',CH,np.ones_like(low))):
        for lev in sorted({min(4,L-1),min(6,L-1),L-1}):
            r=[]
            for c in chs:
                for p in('re','im'):
                    e,m=S[c,p]; ok=mask&(e[0]>1e-12); r.append((e[lev]/np.where(ok,e[0],1))[ok])
            r=np.concatenate(r); tau=(r*r-1)/2
            say(' %-6s bin length %4d (%d bins), %d elements: ratio median %.3f, 99%% %.3f, worst %.3f; tau median %.3f, 99%% %.3f, worst %.3f; ratio>1.1: %.2f%%'%(name,2**lev,N>>lev,r.size,np.median(r),np.quantile(r,.99),r.max(),np.median(tau),np.quantile(tau,.99),tau.max(),100*np.mean(r>1.1)))
    return e
stats(d)
if any(r['kind']=='samples' for r in R):
    stats('B_samples_2000'); D={v:'%s_samples_2000'%v for v in 'ABC'}
    for q in('mean/value',):
        for x,y in('AB','AC'): say('largest difference of G4 values %s-%s at equal samples: %.1e'%(x,y,max(np.abs(get(D[x],c,p,q)-get(D[y],c,p,q)).max() for c in CH for p in('re','im'))))
    say('largest |G4| %.3g'%max(np.abs(get(D['A'],c,p,'mean/value')).max() for c in CH for p in('re','im')))
    say('largest difference of binned errors A-B: %.1e'%max(np.abs(get(D['A'],c,p,'mean/error')-get(D['B'],c,p,'mean/error')).max() for c in CH for p in('re','im')))
    say('simple error of C against bin length 1 of B: %.1e'%max(np.abs(get(D['C'],c,p,'mean/error')-get(D['B'],c,p,'error_bins')[0]).max() for c in CH for p in('re','im')))
    g=lambda v,q:h5py.File('runs/%s/sim.h5'%D[v])['simulation/results/G_omega_up_re0/'+q][()]; h=lambda v,q:h5py.File('runs/%s/sim.h5'%D[v])['simulation/results/G_omega_up_im0/'+q][()]
    say('G: values, errors A-C: %.1e %.1e'%tuple(max(np.abs(k('A',q)-k('C',q)).max() for k in(g,h)) for q in('mean/value','mean/error')))
    for v in 'ABC': say(v,'%.6f ± %.6f'%(get(D[v],'ph_ud','re','mean/value')[I],get(D[v],'ph_ud','re','mean/error')[I]))
open('results.md','w').write('\n'.join(out)+'\n')
