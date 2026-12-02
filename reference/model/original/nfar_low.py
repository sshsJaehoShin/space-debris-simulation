import numpy as np, pandas as pd
from fracsim.mesh import build_specimen
from fracsim.shockfield import run_shockfield
from fracsim.fragments import compute_metrics
from fracsim.seeding import stable_seed
from fracsim import material as mat
AL=mat.AL6061; S=25.0; PANEL=2000.0
P5={"control":("control",{}),"single_line":("single_line",{}),"square_grid":("square_grid",{"spacing_mm":300.0}),
    "dartboard":("dartboard",{"n_spokes":8,"n_rings":3}),"half_grid":("half_grid",{"spacing_mm":150.0,"dense_side":"right"})}
a=0.035; KE=0.5*2700*4/3*np.pi*a**3*1e8; contact=mat.shock_impact(1e4,a,AL,mat.AL6061_SOUND_SPEED); PM=4*0.003*2700
rows=[]
for pn,(pat,kw) in P5.items():
    specs=[]
    for rep in range(10):
        rng=np.random.default_rng(stable_seed("spec",pn,repr(sorted(kw.items())),rep,PANEL,20.0))
        specs.append(build_specimen(pat,size_mm=PANEL,thickness_mm=3.0,mesh_spacing_mm=20.0,notch_tol_mm=3.0,boundary_margin_mm=100.0,
            impact_offset_mm=tuple(rng.normal(0,37.5,2)),rng=rng,pattern_kwargs=kw,notch_mode="cross"))
    for n in [0.5,0.75,1.0,2.5]:
        nc,fr=[],[]
        for rep,sp in enumerate(specs):
            res=run_shockfield(sp,contact=contact,E_avail_J=0.05*KE,sigma_bulk=AL.sigma_f,Gc_bulk=AL.G_IC,Kt=6.0,n_atten=2.5,n_far=n,weibull_shape=20.0,rng=np.random.default_rng(stable_seed("nl",pn,n,rep)))
            m=compute_metrics(res,size_threshold_mm=75.0); L=m.fragment_char_lengths_mm; L=L[L>=75.0]
            nc.append(len(L)); fr.append((L**2).sum()*1e-6*0.003*2700/PM*100)
        rows.append((pn,n,np.mean(nc),np.mean(fr)))
df=pd.DataFrame(rows,columns=["pattern","n_far","n_ctrl","freed_pct"])
print(df.pivot(index="pattern",columns="n_far",values="n_ctrl").round(1)); print(df.pivot(index="pattern",columns="n_far",values="freed_pct").round(0))
print("Kt_eff = t/(t-d), t=3mm:"); 
for d in [1.0,1.5,2.0,2.4,2.5,2.7]: print(f"  깊이 {d} mm ({d/3*100:.0f}%) -> 잔여 {3-d:.1f} mm -> Kt_eff {3/(3-d):.1f}")
