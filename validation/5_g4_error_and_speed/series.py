"""usage: series.py [samples|extend|speed|smoke] (after prepare.sh)   Seed 42, versions A, B, C one at a time, same sampling time for each, doubling from 10 to 640 s; then equal samples.
A run waits for a quiet machine and is repeated if other work took more than MAXLOAD cores on average (all attempts are recorded)."""
import csv,os,re,shutil,subprocess,sys,time
G=os.environ['DATA']+'/g4_error/'; NP=int(os.environ.get('NP',7)); os.makedirs(G+'data',exist_ok=True); THERM=10000; MAXLOAD=2.0
def busy():
    v=[int(x) for x in open('/proc/stat').readline().split()[1:9]]; return (sum(v)-v[3]-v[4])/os.sysconf('SC_CLK_TCK')
def other(dt=10):
    b=busy(); time.sleep(dt); return (busy()-b)/dt
new=not os.path.exists(G+'data/series.csv'); f=open(G+'data/series.csv','a',newline=''); w=csv.writer(f)
if new: w.writerow('version kind target_s seconds_mean seconds_max samples samples_per_rank attempt used other_before other_during when dir'.split()); f.flush()
def run(v,kind,target,sweeps=None):
    for attempt in range(4):
        t0=time.time()
        while True:
            before=other()
            if before<1.0 or time.time()-t0>3600: break
        d=G+'runs/%s_%s_%s'%(v,kind,target); shutil.rmtree(d,ignore_errors=True); os.makedirs(d); shutil.copy(G+'input/in.h5gf',d)
        p=open(G+'input/common.param').read()+'ctaux.THERMALIZATION=%d\n'%THERM
        p+='ctaux.FOURPOINT_MEAS_TYPE=MEAS_SPIN_CHANNEL_VERTEX\nctaux.NOMEGA4=64\nctaux.NOMEGA4_BOSE=3\nSEED=42\nctaux.SWEEPS=%d\n'%(sweeps or 10**9)
        if v=='C': p+='ctaux.FOURPOINT_BINNING=false\n'
        open(d+'/p.param','w').write(p)
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',LD_LIBRARY_PATH=G+'bin/'+v)
        env.pop('CTAUX_SAMPLING_SECONDS',None)
        if not sweeps: env['CTAUX_SAMPLING_SECONDS']=str(target)
        b=busy(); t=time.time()
        subprocess.run(['mpirun','-n',str(NP),'--bind-to','core',G+'bin/%s/ctaux'%v,'p.param'],cwd=d,env=env,stdout=open(d+'/log','w'),stderr=subprocess.STDOUT,check=True)
        load=(busy()-b)/(time.time()-t)-NP
        r=re.findall(r'BENCH rank \d+ seconds (\S+) samples (\d+)',open(d+'/log').read()); assert len(r)==NP,d
        s=[float(x[0]) for x in r]; n=[int(x[1]) for x in r]; ok=load<MAXLOAD or attempt==3
        w.writerow([v,kind,target,'%.3f'%(sum(s)/NP),'%.3f'%max(s),sum(n),' '.join(map(str,n)),attempt,int(ok),'%.2f'%before,'%.2f'%load,time.strftime('%F %T'),os.path.basename(d)]); f.flush()
        print(v,kind,target,'s %.2f samples %d %.2f ms/sample other %.1f -> %.1f %s'%(max(s),sum(n),1e3*NP*sum(s)/NP/sum(n),before,load,'' if ok else 'REPEAT'),flush=True)
        if ok: return
if sys.argv[1:]==['samples']: # not a timing: no quiet machine needed
    MAXLOAD=99; other=lambda:0.
    for v in 'ABC': run(v,'samples',2000,2000*50)
elif sys.argv[1:]==['extend']: # one more doubling, for the two plotted versions
    for v in 'AC': run(v,'time',1280)
elif sys.argv[1:]==['speed']: # time per sample before (A) and after the speed-up (B), and with the simple error (C); 500 samples per process
    for i in range(4):
        for v in ('ABC' if i%2==0 else 'CBA'): run(v,'speed%d'%i,500,500*50)
elif sys.argv[1:]==['smoke']: # trial of the programs, no timing
    MAXLOAD=99; other=lambda:0.
    for v in 'ABC': run(v,'smoke',2)
else:
    for i in range(7):
        for v in ('ABC' if i%2==0 else 'CBA'): run(v,'time',10*2**i)
    for v in 'ABC': run(v,'samples',2000,2000*50)
    print('SERIES DONE')
