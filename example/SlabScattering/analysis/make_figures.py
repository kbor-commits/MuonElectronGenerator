"""Figures 2, 3 and 5 of the revised paper. usage: make_figures.py RUNS_V1 OUT  (after make_results.py)"""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
R1, OUT = sys.argv[1:3]; g=np.load(f"{OUT}/gen.npz"); ex=np.load(f"{OUT}/gen_expected.npz"); N=len(g["pg"])
C=["#2a78d6","#eb6834","#1baf7a","#eda100"]; G2="#52514e"
base={"font.size":10,"axes.titlesize":10.5,"legend.frameon":False,"axes.spines.top":False,"axes.spines.right":False,"savefig.dpi":300}
plt.rcParams.update(base)
grid=lambda a: (a.grid(True,color="#e4e3df",lw=.6), a.set_axisbelow(True))
# ---- Fig 3
B=ex["eb"]; w=np.diff(B); cen=np.sqrt(B[1:]*B[:-1])
def sp(p,n): h=np.histogram(p,B)[0]; k=h>0; return cen[k],(h/w/n)[k],(np.sqrt(h)/w/n)[k]
fig,ax=plt.subplots(1,2,figsize=(11,4.3)); a=ax[0]; grid(a)
x,y,e=sp(g["pg"],N); a.errorbar(x,y,yerr=[np.minimum(e,.9*y),e],fmt="o",ms=3,color=C[0],label="Generated",zorder=3)
x,y,e=sp(g["pp"],N); a.step(x,y,where="mid",color=C[1],lw=1.3,label="At scoring plane (after transport)")
a.plot(cen,ex["e"]/w/N,"--",color=G2,lw=1.2,label="Expected from the input spectrum",zorder=4)
a.set(xscale="log",yscale="log",ylim=(1.5e-9,1),xlabel="Muon momentum p [GeV/c]",ylabel="dN/dp  [1/(GeV/c), per muon]",title="All zenith angles"); a.legend(loc="lower left",fontsize=9)
a=ax[1]; grid(a)
for i,(lo,hi) in enumerate([(0,30),(30,60),(60,75),(75,90)]):
    s=(g["th"]>=lo)&(g["th"]<hi); x,y,e=sp(g["pg"][s],s.sum())
    a.errorbar(x,y*x**2.7,yerr=[np.minimum(e,.9*y)*x**2.7,e*x**2.7],color=C[i],lw=1.4,elinewidth=.8,label=f"{lo}°-{hi}°  ({100*s.mean():.2f}% of muons)")
a.set(xscale="log",yscale="log",ylim=(1e-8,2e3),xlabel="Muon momentum p [GeV/c]",ylabel="p$^{2.7}$ · dN/dp  (normalised per interval)",title="By zenith angle"); a.legend(fontsize=9,loc="lower center")
fig.tight_layout(); fig.savefig("fig_reyna_momentum.png"); plt.close(fig)
# ---- Fig 2
tb=np.linspace(0,90,46); tc=.5*(tb[1:]+tb[:-1]); dt=np.radians(2); h=np.histogram(g["th"],tb)[0]; hp=np.histogram(g["tp"],tb)[0]; t=np.radians(np.linspace(0,90,400))
fig,ax=plt.subplots(1,2,figsize=(11,4.3)); a=ax[0]; grid(a)
a.errorbar(tc,h/dt/N,yerr=np.sqrt(h)/dt/N,fmt="o",ms=3.5,color=C[0],label="Generated"); a.step(tc,hp/dt/N,where="mid",color=C[1],lw=1.3,label="At scoring plane (after transport)")
a.plot(np.degrees(t),4*np.cos(t)**3*np.sin(t),"--",color=G2,lw=1.2,label=r"$4\cos^3\theta\,\sin\theta$ (expected)"); a.set(xlim=(0,90),xlabel="Zenith angle θ [deg]",ylabel="dN/dθ  [1/rad, per muon]",title="Per unit angle"); a.legend(fontsize=9)
a=ax[1]; grid(a); dO=2*np.pi*(np.cos(np.radians(tb[:-1]))-np.cos(np.radians(tb[1:]))); nrm=N*2/np.pi
a.errorbar(tc,h/dO/nrm,yerr=np.sqrt(h)/dO/nrm,fmt="o",ms=3.5,color=C[0],label="Generated")
a.plot(np.degrees(t),np.cos(t)**3,"--",color=G2,lw=1.2,label=r"$\cos^3\theta$ (rate in a horizontal detector)"); a.plot(np.degrees(t),np.cos(t)**2,":",color=C[2],lw=1.5,label=r"$\cos^2\theta$ (intensity)")
a.set(xlim=(0,90),xlabel="Zenith angle θ [deg]",ylabel="dN/dΩ  (relative to vertical)",title="Per unit solid angle"); a.legend(fontsize=9); print("first solid-angle bin",h[0]/dO[0]/nrm,np.sqrt(h[0])/dO[0]/nrm)
fig.tight_layout(); fig.savefig("fig_reyna_angle.png"); plt.close(fig)
# ---- Fig 5
S=pd.read_csv(f"{OUT}/step_scan_v2.csv"); fig,ax=plt.subplots(1,3,figsize=(11,3.9))
a=ax[0]; b=np.linspace(-.5,1.5,81)
for cfg,c,l,lw in [("default",C[1],"default settings",1.8),("x10lat",C[0],"step x/10, displacement on",1.8),("x1000",G2,"step x/1000",1.1)]:
    a.hist(poca_depth(tracks(load(f"{R1}/scan/G4_Pb_10cm_{cfg}.bin"),10.)),b,density=True,histtype="step",color=c,lw=lw,ls="--" if cfg=="x1000" else "-",label=l)
a.axvspan(0,1,color="#f1f0ec",zorder=0); a.text(.5,.05,"slab",ha="center",color=G2,fontsize=9); a.set(xlabel="Reconstructed depth / slab thickness",ylabel="Probability density",title="(a) 10 cm of lead",xlim=(-.5,1.5),ylim=(0,3.1)); a.legend(fontsize=8.5,loc="upper left")
ser=["x3","x10","x30","x100","x300","x1000"]; mk={.3:"v",1.:"o",10.:"s"}
for (m,x),d in S.groupby(["material","x_cm"]):
    d=d.set_index("config"); c={"Fe":C[2],"Pb":C[1]}[m]; ls="-" if m=="Pb" else ":"
    for k,(a,q) in enumerate([(ax[1],"poca"),(ax[2],"rel")]):
        a.plot(d.loc[ser].steps,d.loc[ser,q],color=c,ls=ls,marker=mk[x],ms=4.5,lw=1.1,label=f"{m}, {x:g} cm" if k else None)
        a.plot(d.loc["default"].steps,d.loc["default",q],marker="X",color=c,ms=8,ls=""); a.plot(d.loc["x10lat"].steps,d.loc["x10lat",q],marker="*",color=c,mfc="white",ms=11,ls="")
a=ax[1]; a.axhline(.5,color=G2,lw=.8); a.set(xscale="log",xlabel="Mean number of steps in the slab",ylabel="Median reconstructed depth / thickness",title="(b) Depth",ylim=(.45,1.04)); grid(a)
from matplotlib.lines import Line2D as LL
a.legend(handles=[LL([],[],marker="X",ls="",color="0.3",ms=8,label="default settings"),LL([],[],marker="*",ls="",color="0.3",mfc="white",ms=11,label="step x/10, displacement on"),LL([],[],color="0.3",lw=1.1,label="step x/3 to x/1000, off")],fontsize=8.5,loc="upper right")
a=ax[2]; a.set(xscale="log",yscale="log",xlabel="Mean number of steps in the slab",ylabel="CPU time / default",title="(c) CPU time"); a.legend(fontsize=8.5,loc="upper left"); grid(a)
fig.tight_layout(); fig.savefig("fig_slab_step.png"); plt.close(fig)
