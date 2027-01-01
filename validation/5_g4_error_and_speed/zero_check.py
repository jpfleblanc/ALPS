"""usage: zero_check.py (after series.py extend)   Im G4 is exactly zero at half filling, so its measured size is the true error of the value. This check was added after the runs."""
import os; os.chdir(os.environ['DATA']+'/g4_error')
os.makedirs('figs',exist_ok=True)
import h5py,numpy as np,csv,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P='simulation/results/G4_Q_K_Kprime_nu_omega_omegaprime_ph_ud_im_0_0_0_times_sign/mean/%s'
n=np.arange(128)-64;a=(n>=-8)&(n<=7);low=np.zeros((7,128,128),bool);low[:]=a[:,None]&a[None,:]
T=(10,20,40,80,160,320,640,1280);R={}
for v in 'ABC':
    for t in T:
        if (v,t)==('B',1280): continue
        f=h5py.File(f'runs/{v}_time_{t}/sim.h5');m,e=(f[P%q][()].reshape(7,128,128)[low] for q in('value','error'))
        ok=e>1e-9;R[v,t]=np.sqrt((m[ok]**2).mean());k=ok.sum()
r=[R['A',t]/R['C',t] for t in T];print(k,low.sum(),'A/C',np.round(r,2),'geo mean %.2f'%np.exp(np.mean(np.log(r))),'B/C %.2f'%np.exp(np.mean([np.log(R['B',t]/R['C',t]) for t in T[:-1]])))
csv.writer(open('data/zero_check.csv','w')).writerows([('time_s','A','B','C')]+[(t,R['A',t],R.get(('B',t),''),R['C',t]) for t in T])
plt.rcParams['font.size']=11
f,x=plt.subplots(figsize=(8,4.6))
for v,c,k_,l in(('A','#f47230','o','ALPS now (binned error for G4)'),('C','#257de0','s','Proposed: simple error for G4')): x.plot(T,[R[v,t]*1e5 for t in T],c=c,marker=k_,ms=8,lw=2,label=l)
x.set_xscale('log');x.set_yscale('log');x.set_xticks(T,T);x.set_yticks([.2,.5,1,2,5],['0.2','0.5','1','2','5']);x.minorticks_off()
x.set_xlabel('sampling time (s), 7 processes');x.set_ylabel('typical size of Im G4 (10⁻⁵)\nexact value: 0')
x.set_title('How far G4 is from its exact value (imaginary part, same seed)',loc='left',fontsize=12.5)
x.legend(frameon=False);x.grid(color='#eee');x.spines[['top','right']].set_visible(False);f.tight_layout()
for s in('png','pdf'):f.savefig('figs/im_g4_against_time.'+s,dpi=140)
