"""usage: figure_samples.py (after analyse.py; figure 5)   One G4 value at equal numbers of samples: binned and simple error. The value and both errors come from the runs of version A (bin length 1 = simple error; checked against version C at 14,000 samples). Time of the simple version: samples times the measured time per sample of version C."""
import os; os.chdir(os.environ['DATA']+'/g4_error')
os.makedirs('figs',exist_ok=True)
import csv,h5py,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P='simulation/results/G4_Q_K_Kprime_nu_omega_omegaprime_ph_ud_re_0_0_0_times_sign/%s';I=3*128*128+64*128+64
R=[r for r in csv.DictReader(open('data/series.csv')) if r['used']=='1' and r['kind']=='time']
c=[r for r in R if r['version']=='C']; ms=np.array([float(r['seconds_mean'])/int(r['samples']) for r in c]); print('C s/sample (7 proc)',ms.round(6))
D=[]
for r in R:
    if r['version']!='A': continue
    f=h5py.File('runs/%s/sim.h5'%r['dir']);
    b=f[P%'error_bins'][()][:,I]; D.append((int(r['samples']),f[P%'mean/value'][()][I],f[P%'mean/error'][()][I],b[0],float(r['target_s']),int(r['samples'])*ms.mean()))
g=h5py.File('runs/C_samples_2000/sim.h5');h=h5py.File('runs/A_samples_2000/sim.h5')
print('check',g[P%'mean/value'][()][I]-h[P%'mean/value'][()][I],g[P%'mean/error'][()][I]-h[P%'error_bins'][()][0,I])
D.sort(); w=csv.writer(open('data/samples_table.csv','w',newline='')); w.writerow('samples value binned_error simple_error time_now_s time_simple_s_from_rate'.split()); w.writerows(D)
for d in D: print('%d %.5f binned %.5f simple %.5f ratio %.3f  %4.0f s vs %.0f s'%(d[:4]+(d[2]/d[3],)+d[4:]))
N,V,B,S,TA,TC=map(np.array,zip(*D)); INK,SEC='#191919','#666666'
plt.rcParams.update({'font.size':10,'axes.edgecolor':'#cccccc','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'xtick.color':SEC,'ytick.color':SEC,'pdf.fonttype':42})
f,ax=plt.subplots(figsize=(8,5.2)); f.subplots_adjust(left=.15,right=.97,top=.88,bottom=.31)
for s,e,col,m,l in((-1,B,'#f47230','o','ALPS now (binned error for G4)'),(1,S,'#257de0','s','Proposed: simple error for G4')): ax.errorbar(N*2**(.09*s),V,e,color=col,marker=m,ms=7,lw=0,elinewidth=2,capsize=4,capthick=1.5,label=l)
ax.set_xscale('log');ax.set_xticks(N,['{:,}'.format(n) for n in N]);ax.minorticks_off();ax.set_xlim(N[0]/1.42,N[-1]*1.42);ax.grid(axis='y',color='#eee');ax.set_axisbelow(True)
ax.set_xlabel('number of samples, 7 processes',color=INK);ax.set_ylabel('Re G4, particle-hole, opposite spins\n'+r'$\Omega=0,\ \omega=\omega^\prime=\pi/\beta$',color=INK);ax.legend(loc='upper right')
f.suptitle('One G4 value at the same number of samples',x=.15,y=.96,ha='left',fontsize=12,color=INK)
for y,l,t in((-.27,'time needed: now',TA),(-.34,'proposed',TC)):
    ax.text(-.01,y,l,transform=ax.transAxes,ha='right',fontsize=8,color=SEC)
    for n,z in zip(N,t): ax.text(n,y,('%.0f s' if z>=10 else '%.1f s')%z,transform=ax.get_xaxis_transform(),ha='center',fontsize=9,color=INK)
for e in('png','pdf'): f.savefig('figs/g4_against_samples.'+e,dpi=150)
