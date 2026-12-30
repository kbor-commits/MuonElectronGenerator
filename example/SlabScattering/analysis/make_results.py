"""Regenerates every number, table and figure input of the revised paper from the raw runs.
usage: make_results.py RUNS_V1 V2 OUT   (RUNS_V1: runs/ of run_all.sh, V2: folder with gen/ and runs/{grid,time})"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
R1, V2, OUT = sys.argv[1:4]; rng = np.random.default_rng(20261228)
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)
NAME = {"G4_WATER":"Water","G4_BONE_CORTICAL_ICRP":"Cortical bone","G4_Al":"Al","G4_Fe":"Fe","G4_Pb":"Pb","G4_U":"U"}

# ---------- 1. generator, corrected code
g = np.genfromtxt(f"{V2}/gen/muons_Reyna_nt_generated.csv", delimiter=",", comments="#")
pl = np.genfromtxt(f"{V2}/gen/muons_Reyna_nt_plane.csv", delimiter=",", comments="#")
pg, th, N = g[:,1], g[:,3], len(g); np.savez(f"{OUT}/gen.npz", pg=pg, th=th, pp=pl[:,1], tp=pl[:,3])
print("GEN N", N, "plane", len(pl), "finite", np.isfinite(pg).all(), "max th", th.max(), "max p", pg.max(), "mean/median p", pg.mean().round(3), np.median(pg).round(3))
print("mean theta", th.mean().round(4), "+-", (th.std()/N**.5).round(4), "expected 33.75")
iv=[(0,30),(30,60),(60,75),(75,90)]
for a,b in iv:
    f=np.mean((th>=a)&(th<b)); print(f"  {a}-{b}: {100*f:.3f} +- {100*np.sqrt(f*(1-f)/N):.3f}  expected {100*(np.cos(np.radians(a))**4-np.cos(np.radians(b))**4):.3f}")
def chi2(h,e,m=10): k=e>m; return ((h-e)[k]**2/e[k]).sum(), k.sum()
tb=np.linspace(0,90,46); print("theta chi2", chi2(np.histogram(th,tb)[0], N*np.diff(1-np.cos(np.radians(tb))**4)))
a,b,c=-0.65935117,-0.61161437,-2.59020072
q=np.geomspace(1e-3,2200,200001); dens=10**(a*np.log10(q)**2+b*np.log10(q)+c); F=np.r_[0,np.cumsum(.5*(dens[1:]+dens[:-1])*np.diff(q))]; F/=F[-1]
cc=(np.arange(4000)+.5)/4000
def cdf(p): return np.array([np.mean(4*cc**3*np.interp(P*cc,q,F)) for P in np.atleast_1d(p)])
eb=np.logspace(-2,np.log10(3000),81); h=np.histogram(pg,eb)[0]; e=N*np.diff(cdf(eb)); print("p chi2 all angles", chi2(h,e)); k=(eb[:-1]>=.1)&(eb[1:]<=200); print("  0.1-200 GeV", chi2(h[k],e[k]))
np.savez(f"{OUT}/gen_expected.npz", eb=eb, e=e)
dv=load(f"{R1}/main/G4_Al.bin")["pin"]; h=np.histogram(dv,eb)[0]; e=len(dv)*np.diff(np.interp(eb,q,F)); print("p chi2 vertical", chi2(h,e))
i=np.searchsorted  # paired change of angle in 1 m of air
if len(pl)<N:
    pass
# ---------- 2. main runs: fit systematics
print("\nFIT SYSTEMATICS (1-30 GeV/c, angles normalised muon by muon)")
rows=[]
for m in ["G4_Al","G4_Fe","G4_Pb"]:
    t=tracks(load(f"{R1}/main/{m}.bin"),1.); k=(t["p"]>1)&(t["p"]<30); A=np.r_[t["a1"][k],t["a2"][k]]; P=t["p"][k]; H=np.tile(highland(P,m,1.),2)
    r={}
    for FF in (.95,.98,.99):
        L=np.tile(lynch_dahl(P,m,1.,FF),2)
        for nb in (20,40,80): r[FF,nb]=core_width(A/L,FF,nb)
    HL=[core_width(A/H,.98,nb) for nb in (20,40,80)]
    v=np.array(list(r.values())); rows.append(dict(m=m,LD=r[.98,40],LD_lo=v.min(),LD_hi=v.max(),HL=HL[1],HL_lo=min(HL),HL_hi=max(HL)))
print(pd.DataFrame(rows).round(4).to_string(index=False))
# ---------- 3. extended grid
print("\nGRID recommended settings, 1-30 GeV/c")
rows=[]
for m in NAME:
    for x,an in [("0.3",0),("1",0),("10",0),("1",30),("1",60)]:
        d=load(f"{V2}/runs/grid/{m}_{x}_{an}_rec.bin"); X=float(x); t=tracks(d,X,an); L=X/np.cos(np.radians(an)); n=len(t["p"])
        ld=lynch_dahl(t["p"],m,L); hl=highland(t["p"],m,L); ye=10*y0_expected(t["p"],m,L)
        f=lambda i: core_width(np.r_[t["a1"][i]/ld[i],t["a2"][i]/ld[i]]); fy=lambda i: core_width(np.r_[t["y1"][i]/ye[i],t["y2"][i]/ye[i]])
        al=np.arange(n); w=f(al)
        rows.append(dict(material=NAME[m],x_cm=X,angle=an,x_over_X0=L/MAT[m][0],n=n,G4_LD=w,err=boot(f,n,60,rng),G4_HL=core_width(np.r_[t["a1"]/hl,t["a2"]/hl]),LD_HL=np.mean(ld/hl),
            y0_exp=fy(al)/w,y0_err=boot(fy,n,40,rng),poca=np.median(poca_depth(t)),dp=1-np.mean(t["pout"]/t["p"]),tail3=np.mean(np.abs(np.r_[t["a1"]/ld,t["a2"]/ld])>3*w)))
G=pd.DataFrame(rows); G.to_csv(f"{OUT}/extended_benchmark.csv",index=False); print(G.round(4).to_string(index=False))
print("\nGRID default stepping: PoCA depth")
for m in NAME:
    for x in ("1","10"):
        t=tracks(load(f"{V2}/runs/grid/{m}_{x}_0_def.bin"),float(x)); print(NAME[m],x,"median depth %.3f steps %.2f"%(np.median(poca_depth(t)),t["nsteps"].mean()))
# ---------- 4. step scan
T=pd.read_csv(f"{V2}/runs/time/timing.csv",names="r m x cfg step us".split()); T["x"]=T.x.astype(str)
tm=T.groupby(["m","x","cfg"]).us.agg(["median","min","max"])
rows=[]
for m in ["G4_Fe","G4_Pb"]:
    for x in ["0.3","1","10"]:
        for cfg in "default latdisp dtb dtblat x3 x10 x10lat x30 x100 x300 x1000".split():
            t=tracks(load(f"{R1}/scan/{m}_{x}cm_{cfg}.bin"),float(x)); n=len(t["p"]); X=float(x)
            ld=lynch_dahl(t["p"],m,X); ye=10*y0_expected(t["p"],m,X); dep=poca_depth(t); al=np.arange(n)
            y68=lambda i: 1e3*np.percentile(np.abs(np.r_[t["y1"][i],t["y2"][i]]),68.27); md=lambda i: np.median(dep[i%len(dep)])
            w=core_width(np.r_[t["a1"]/ld,t["a2"]/ld]); u=tm.loc[(m,x,cfg)] if (m,x,cfg) in tm.index else tm.loc[(m,str(float(x)),cfg)]; ref=tm.loc[(m,x if (m,x,"default") in tm.index else str(float(x)),"default")]
            rows.append(dict(material=NAME[m],x_cm=X,config=cfg,steps=t["nsteps"].mean(),zero=np.mean(np.r_[t["y1"],t["y2"]]==0),y68_um=y68(al),y68_err=boot(y68,n,40,rng),poca=np.median(dep),poca_err=boot(md,n,40,rng),p16=np.percentile(dep,16),p84=np.percentile(dep,84),
                 theta_LD=w,y0_exp=core_width(np.r_[t["y1"]/ye,t["y2"]/ye])/w if cfg not in("default","latdisp") or X>5 else np.nan,us=u["median"],us_min=u["min"],us_max=u["max"],rel=u["median"]/ref["median"]))
S=pd.DataFrame(rows); S.to_csv(f"{OUT}/step_scan_v2.csv",index=False); print("\nSCAN"); print(S.round(4).to_string(index=False))
print("timing spread (max-min)/median: median %.3f max %.3f"%(((S.us_max-S.us_min)/S.us).median(),((S.us_max-S.us_min)/S.us).max()))
