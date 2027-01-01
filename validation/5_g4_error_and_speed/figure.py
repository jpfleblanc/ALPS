"""usage: figure.py [text below the figure] (after analyse.py; figure 4)   One G4 value against wall time, A and C"""
import os; os.chdir(os.environ['DATA']+'/g4_error')
import csv,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK,SEC='#191919','#666666'; os.makedirs('figs',exist_ok=True)
plt.rcParams.update({'font.size':10,'text.color':INK,'axes.labelcolor':INK,'xtick.color':SEC,'ytick.color':SEC,'axes.edgecolor':'#cccccc','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'pdf.fonttype':42})
R=list(csv.DictReader(open('data/table.csv'))); T=sorted({int(r['target_s']) for r in R})
f,ax=plt.subplots(figsize=(8,5.2)); f.subplots_adjust(left=.15,right=.97,top=.86,bottom=.33)
rows=[]
for v,c,m,s,lab in(('A','#f47230','o',-1,'ALPS now (binned error for G4)'),('C','#257de0','s',1,'Proposed: simple error for G4')):
    d={int(r['target_s']):r for r in R if r['version']==v}
    ax.errorbar([t*2**(.09*s) for t in T],[float(d[t]['value']) for t in T],[float(d[t]['error']) for t in T],color=c,marker=m,ms=7,lw=0,elinewidth=2,capsize=4,capthick=1.5,label=lab)
    rows.append(['{:,}'.format(int(d[t]['samples'])) for t in T])
ax.set_xscale('log'); ax.set_xticks(T,[str(t) for t in T]); ax.minorticks_off(); ax.set_xlim(T[0]/1.42,T[-1]*1.42)
ax.grid(axis='y',color='#eeeeee'); ax.set_axisbelow(True)
ax.set_xlabel('sampling time (s), 7 processes'); ax.set_ylabel(r'Re G4, particle-hole, opposite spins'+'\n'+r'$\Omega=0,\ \omega=\omega^\prime=\pi/\beta$')
ax.legend(loc='upper right'); f.suptitle('One G4 value against run time, same seed',x=.15,y=.96,ha='left',fontsize=12)
tr=ax.get_xaxis_transform()
for y,lab,row in((-.27,'samples: now',rows[0]),(-.34,'proposed',rows[1])):
    ax.text(-.01,y,lab,transform=ax.transAxes,ha='right',fontsize=8,color=SEC)
    for t,n in zip(T,row): ax.text(t,y,n,transform=tr,ha='center',fontsize=9)
f.text(.15,.02,sys.argv[1] if len(sys.argv)>1 else '',fontsize=9,color=SEC,ha='left',va='bottom')
for e in('png','pdf'): f.savefig('figs/g4_against_time.'+e,dpi=150)
