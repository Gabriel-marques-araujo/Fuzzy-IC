"""Controladores fuzzy Mamdani e Sugeno para a avaliação de Sistemas Fuzzy.

Execução: uv run --locked python fuzzy_control.py
Gera CSVs de resultados e PNGs em artifacts/ usando os dez casos da Tabela 1.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "artifacts"
OUT.mkdir(exist_ok=True)
T_RANGE=(800.0,1200.0); P_RANGE=(4.0,12.0); V_RANGE=(0.0,3.0)
T_NAMES=("Baixa","Média","Alta"); P_NAMES=("Baixa","Média","Alta")
V_NAMES=("Baixa","Média Baixa","Média","Média Alta","Alta")
V_CENTERS=np.array([0.4,0.9,1.5,2.2,2.8])
RULES=np.array([[0,1,2],[1,2,3],[2,3,4]]) # linha T baixa/média/alta; coluna P

def trimf(x,a,b,c):
    x=np.asarray(x,float)
    if b==a: left=np.where(x>=b,1.0,0.0)
    else: left=np.clip((x-a)/(b-a),0,1)
    if c==b: right=np.where(x<=b,1.0,0.0)
    else: right=np.clip((c-x)/(c-b),0,1)
    return np.minimum(left,right)

def trapmf(x,a,b,c,d):
    x=np.asarray(x,float); y=np.ones_like(x)
    if b>a: y=np.minimum(y,np.maximum(0,(x-a)/(b-a)))
    if d>c: y=np.minimum(y,np.maximum(0,(d-x)/(d-c)))
    y=np.where((x<a)|(x>d),0,y); return np.clip(y,0,1)

def gaussmf(x,c,sigma): return np.exp(-0.5*((np.asarray(x,float)-c)/sigma)**2)

def memberships(t,p):
    tm=np.array([trapmf(t,800,800,850,900),trimf(t,850,950,1050),trapmf(t,1000,1050,1200,1200)])
    pm=np.array([gaussmf(p,4,1),gaussmf(p,8,1.5),gaussmf(p,12,1)])
    return tm,pm

def consequent_sets(v):
    return np.array([trapmf(v,0,0,0.5,0.8),trimf(v,0.5,0.9,1.3),
                     trimf(v,1.0,1.5,2.0),trimf(v,1.7,2.2,2.6),
                     trapmf(v,2.3,2.6,3,3)])

def mamdani(t,p,operator="min",defuzz="centroid"):
    tm,pm=memberships(t,p); outs=[]; strengths=[]
    for i in range(3):
        for j in range(3):
            a,b=tm[i],pm[j]
            s=a*b if operator=="product" else max(0,a+b-1) if operator=="lukasiewicz" else min(a,b)
            strengths.append(s); outs.append(int(RULES[i,j]))
    x=np.linspace(0,3,1201); sets=consequent_sets(x); agg=np.zeros_like(x)
    for s,k in zip(strengths,outs):
        clipped=sets[k]*s if operator=="product" else np.minimum(sets[k],s)
        agg=np.maximum(agg,clipped)
    dx=x[1]-x[0]
    area=np.trapezoid(agg,x)
    if area<1e-14: return float("nan")
    if defuzz=="mom":
        m=agg.max(); return float(x[np.isclose(agg,m,rtol=1e-8,atol=1e-10)].mean())
    if defuzz=="som": return float(x[np.flatnonzero(np.isclose(agg,agg.max(),rtol=1e-8,atol=1e-10))[0]])
    if defuzz=="lom": return float(x[np.flatnonzero(np.isclose(agg,agg.max(),rtol=1e-8,atol=1e-10))[-1]])
    return float(np.trapezoid(x*agg,x)/area)

def sugeno(t,p,operator="min"):
    tm,pm=memberships(t,p); num=den=0.0
    for i in range(3):
        for j in range(3):
            a,b=tm[i],pm[j]
            w=a*b if operator=="product" else max(0,a+b-1) if operator=="lukasiewicz" else min(a,b)
            num+=w*V_CENTERS[RULES[i,j]]; den+=w
    return float(num/den) if den>1e-14 else float("nan")

def write_csv(name,header,rows):
    with (OUT/name).open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)

def font(size,bold=False):
    candidates=[r"C:\Windows\Fonts\arialbd.ttf" if bold else r"C:\Windows\Fonts\arial.ttf",r"C:\Windows\Fonts\segoeui.ttf"]
    for p in candidates:
        try:return ImageFont.truetype(p,size)
        except: pass
    return ImageFont.load_default()

def draw_surface(path, grid, title, cmap=True):
    """Save a 3D surface and labeled contour map for one controller."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    temperatures = np.linspace(*T_RANGE, grid.shape[0])
    pressures = np.linspace(*P_RANGE, grid.shape[1])
    pressure_grid, temperature_grid = np.meshgrid(pressures, temperatures)

    fig = plt.figure(figsize=(12, 5.4), constrained_layout=True)
    fig.suptitle(title, fontsize=15, fontweight="bold")

    ax3d = fig.add_subplot(1, 2, 1, projection="3d")
    surface = ax3d.plot_surface(
        pressure_grid, temperature_grid, grid,
        cmap="viridis", edgecolor="#52677a", linewidth=0.25, antialiased=True,
    )
    ax3d.set_title("Superfície 3D")
    ax3d.set_xlabel("Pressão (atm)", labelpad=7)
    ax3d.set_ylabel("Temperatura (°C)", labelpad=7)
    ax3d.set_zlabel("Vazão (m³/s)", labelpad=7)
    ax3d.view_init(elev=27, azim=-135)
    fig.colorbar(surface, ax=ax3d, shrink=0.65, pad=0.1, label="Vazão (m³/s)")

    ax2d = fig.add_subplot(1, 2, 2)
    levels = np.linspace(0, 3, 13)
    filled = ax2d.contourf(pressure_grid, temperature_grid, grid, levels=levels, cmap="viridis")
    lines = ax2d.contour(pressure_grid, temperature_grid, grid, levels=levels, colors="white", linewidths=0.7)
    ax2d.clabel(lines, inline=True, fontsize=8, fmt="%.1f")
    ax2d.set_title("Curvas de nível")
    ax2d.set_xlabel("Pressão (atm)")
    ax2d.set_ylabel("Temperatura (°C)")
    fig.colorbar(filled, ax=ax2d, label="Vazão (m³/s)")

    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)

def draw_surface_3d(path, grid, title):
    """Save a readable standalone 3D surface plot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    temperatures = np.linspace(*T_RANGE, grid.shape[0])
    pressures = np.linspace(*P_RANGE, grid.shape[1])
    pressure_grid, temperature_grid = np.meshgrid(pressures, temperatures)
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_surface(
        pressure_grid, temperature_grid, grid,
        cmap="viridis", edgecolor="#52677a", linewidth=0.35, antialiased=True,
    )
    ax.set_title(title, fontsize=15, fontweight="bold", pad=16)
    ax.set_xlabel("Pressão (atm)", labelpad=9)
    ax.set_ylabel("Temperatura (°C)", labelpad=9)
    ax.set_zlabel("Vazão (m³/s)", labelpad=9)
    ax.view_init(elev=27, azim=-135)
    fig.colorbar(surface, ax=ax, shrink=0.68, pad=0.12, label="Vazão (m³/s)")
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)

def draw_contour(path, grid, title):
    """Save a standalone filled contour plot with labeled level lines."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    temperatures = np.linspace(*T_RANGE, grid.shape[0])
    pressures = np.linspace(*P_RANGE, grid.shape[1])
    pressure_grid, temperature_grid = np.meshgrid(pressures, temperatures)
    fig, ax = plt.subplots(figsize=(8, 6))
    levels = np.linspace(0, 3, 13)
    filled = ax.contourf(pressure_grid, temperature_grid, grid, levels=levels, cmap="viridis")
    lines = ax.contour(pressure_grid, temperature_grid, grid, levels=levels, colors="white", linewidths=0.8)
    ax.clabel(lines, inline=True, fontsize=9, fmt="%.1f")
    ax.set_title(title, fontsize=15, fontweight="bold")
    ax.set_xlabel("Pressão (atm)")
    ax.set_ylabel("Temperatura (°C)")
    fig.colorbar(filled, ax=ax, label="Vazão (m³/s)")
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)

def draw_lines(path, series, title, xlabel, ylabel, labels):
    W,H=1050,620; im=Image.new("RGB",(W,H),"white"); d=ImageDraw.Draw(im)
    x0,y0,x1,y1=105,80,950,500; d.text((60,22),title,font=font(25,True),fill="#102a43")
    vals=np.concatenate([np.asarray(s[1]) for s in series]); ymin=float(np.nanmin(vals)); ymax=float(np.nanmax(vals));
    if ymax==ymin:ymax=ymin+1
    def xy(x,y): return x0+(x-labels[0])/(labels[1]-labels[0])*(x1-x0), y1-(y-ymin)/(ymax-ymin)*(y1-y0)
    for i in range(6):
        yy=y0+i*(y1-y0)/5; d.line((x0,yy,x1,yy),fill="#d9e2ec"); d.text((48,yy-10),f"{ymax-i*(ymax-ymin)/5:.2f}",font=font(15),fill="#486581")
    for i in range(6):
        xx=x0+i*(x1-x0)/5; d.line((xx,y0,xx,y1),fill="#edf2f7"); d.text((xx-20,y1+10),f"{labels[0]+i*(labels[1]-labels[0])/5:.0f}",font=font(15),fill="#486581")
    colors=["#087e8b","#d1495b","#6a4c93"]
    for k,(xs,ys,name) in enumerate(series):
        pts=[xy(float(x),float(y)) for x,y in zip(xs,ys)]; d.line(pts,fill=colors[k%3],width=4)
        d.text((x0+20+k*230, y0-38),name,font=font(17,True),fill=colors[k%3])
    d.text((400,560),xlabel,font=font(19,True),fill="#102a43"); d.text((18,52),ylabel,font=font(18,True),fill="#102a43"); im.save(path)

def run():
    # Casos de teste e valores esperados transcritos da Tabela 1 do enunciado.
    tests=[(850,8,1.01),(900,4.5,0.42),(1000,9,1.63),(1100,6,1.70),
           (1150,10,2.43),(880,11,1.47),(950,7,1.01),(1049,5,1.26),
           (1089,7,1.74),(1170,9,2.15)]
    rows=[]
    for t,p,target in tests:
        a=mamdani(t,p); b=sugeno(t,p)
        rows.append([t,p,a,b,target,abs(a-target)/max(abs(target),1e-9)*100,abs(b-target)/max(abs(target),1e-9)*100])
    write_csv("base_tests.csv",["T_C","P_atm","Mamdani_centroid_m3s","Sugeno_WA_m3s","Expected_flow_m3s","Mamdani_relative_error_pct","Sugeno_relative_error_pct"],rows)
    errA=np.mean([r[-2] for r in rows]); errB=np.mean([r[-1] for r in rows])
    # 10 x 10 seguindo o esquema da avaliação: linhas T e colunas P.
    ts=np.linspace(*T_RANGE,10); ps=np.linspace(*P_RANGE,10)
    gridA=np.array([[mamdani(t,p) for p in ps] for t in ts]); gridB=np.array([[sugeno(t,p) for p in ps] for t in ts])
    for name,g in [("matrix_mamdani.csv",gridA),("matrix_sugeno.csv",gridB)]:
        write_csv(name,[f"P={p:.3f}atm" for p in ps],[[f"T={t:.2f}C",*map(lambda x:f"{x:.6f}",row)] for t,row in zip(ts,g)])
    draw_surface(OUT/"surface_mamdani.png",gridA,"Mamdani: superfície de vazão (m³/s)")
    draw_surface(OUT/"surface_sugeno.png",gridB,"Sugeno: superfície de vazão (m³/s)")
    draw_surface_3d(OUT/"surface3d_mamdani.png",gridA,"Mamdani: superfície 3D de vazão")
    draw_surface_3d(OUT/"surface3d_sugeno.png",gridB,"Sugeno: superfície 3D de vazão")
    draw_contour(OUT/"contour_mamdani.png",gridA,"Mamdani: curvas de nível da vazão")
    draw_contour(OUT/"contour_sugeno.png",gridB,"Sugeno: curvas de nível da vazão")
    # Five nearby cases; bilinear interpolation on nearest grid cells.
    nearby=[(855,8.2),(905,4.6),(995,9.2),(1095,6.2),(1155,10.2)]
    def bilinear(g,t,p):
        ti=np.searchsorted(ts,t); pi=np.searchsorted(ps,p); i0=max(0,min(8,ti-1)); j0=max(0,min(8,pi-1))
        tx=(t-ts[i0])/(ts[i0+1]-ts[i0]); py=(p-ps[j0])/(ps[j0+1]-ps[j0])
        return (1-py)*((1-tx)*g[i0,j0]+tx*g[i0+1,j0])+py*((1-tx)*g[i0,j0+1]+tx*g[i0+1,j0+1])
    nearrows=[]
    for t,p in nearby:
        nearrows.append([t,p,mamdani(t,p),bilinear(gridA,t,p),sugeno(t,p),bilinear(gridB,t,p)])
    write_csv("nearby_interpolation.csv",["T_C","P_atm","Mamdani_direct","Mamdani_bilinear","Sugeno_direct","Sugeno_bilinear"],nearrows)
    # Operator and defuzzification sensitivity at representative points.
    sens=[]; points=[(t,p) for t,p,_ in tests[::2]]
    for t,p in points:
        base=mamdani(t,p)
        sens.append([t,p,base,mamdani(t,p,"product"),mamdani(t,p,"lukasiewicz"),mamdani(t,p,defuzz="mom"),mamdani(t,p,defuzz="som"),mamdani(t,p,defuzz="lom")])
    write_csv("sensitivity.csv",["T_C","P_atm","min_centroid","product_centroid","lukasiewicz_centroid","min_MOM","min_SOM","min_LOM"],sens)
    # Monotonicity: finite differences along each fixed axis.
    monot=[]
    denseT=np.linspace(800,1200,41); denseP=np.linspace(4,12,41)
    for model,fn in [("Mamdani",mamdani),("Sugeno",sugeno)]:
        for p in denseP:
            vals=np.array([fn(t,p) for t in denseT]); dif=np.diff(vals)
            for k,dv in enumerate(dif):
                if dv < -1e-7: monot.append([model,"T",denseT[k],p,dv])
        for t in denseT:
            vals=np.array([fn(t,p) for p in denseP]); dif=np.diff(vals)
            for k,dv in enumerate(dif):
                if dv < -1e-7: monot.append([model,"P",t,denseP[k],dv])
    write_csv("nonmonotonic_regions.csv",["model","axis","fixed_or_start_T_C","fixed_or_start_P_atm","delta_V_per_step"],monot)
    # Stability +/- 1% relative to each base coordinate.
    stab=[]
    for model,fn in [("Mamdani",mamdani),("Sugeno",sugeno)]:
        for t,p in points:
            base=fn(t,p); perturb=[]
            for dt,dp in [(-.01,0),(.01,0),(0,-.01),(0,.01)]: perturb.append(fn(t*(1+dt),p*(1+dp)))
            stab.append([model,t,p,base,min(perturb),max(perturb),max(abs(x-base) for x in perturb)])
    write_csv("stability.csv",["model","T_C","P_atm","base","min_1pct","max_1pct","max_abs_change"],stab)
    # Extrapolation: clamp inputs for robust policy; raw fuzzy out-of-range memberships can become unsupported.
    extra=[]
    for t,p in [(780,8),(1220,8),(950,3),(950,13),(780,3),(1220,13)]:
        extra.append([t,p,mamdani(t,p),sugeno(t,p),mamdani(np.clip(t,*T_RANGE),np.clip(p,*P_RANGE)),sugeno(np.clip(t,*T_RANGE),np.clip(p,*P_RANGE))])
    write_csv("extrapolation.csv",["T_C","P_atm","Mamdani_raw","Sugeno_raw","Mamdani_clipped","Sugeno_clipped"],extra)
    summary={"MRE_Mamdani_pct":errA,"MRE_Sugeno_pct":errB,"nonmonotonic_step_count":len(monot),"monotonicity_note":"Negative finite differences occur along temperature transitions from 900 to 1000 C for both models; none were found along pressure in the evaluated grid.","base_tests":len(rows),"grid_shape":[10,10],"matrix_rows":"temperature","matrix_columns":"pressure","rule_consequent_constants_m3s":V_CENTERS.tolist()}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding="utf-8")
    print(json.dumps(summary,indent=2,ensure_ascii=False))

if __name__=="__main__": run()
