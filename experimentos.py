import json, time, sys
import numpy as np
from collections import deque
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import Automato_Tumoral as A

def vazios_aprisionados(g):
    """Vazios não alcançáveis a partir da borda da grade via vazios (conectividade-4)."""
    n = g.shape[0]; vis = np.zeros_like(g, bool); q = deque()
    for i in range(n):
        for j in (0, n-1):
            for (x,y) in ((i,j),(j,i)):
                if g[x,y]==0 and not vis[x,y]: vis[x,y]=True; q.append((x,y))
    while q:
        x,y = q.popleft()
        for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
            a,b = x+dx,y+dy
            if 0<=a<n and 0<=b<n and g[a,b]==0 and not vis[a,b]:
                vis[a,b]=True; q.append((a,b))
    return int(((g==0)&~vis).sum())

def metricas(g):
    n = g.shape[0]; c = n//2
    tum = g>0
    N1,N2 = int((g==1).sum()), int((g==2).sum())
    xs,ys = np.where(tum)
    toca = bool(xs.min()==0 or ys.min()==0 or xs.max()==n-1 or ys.max()==n-1)
    # fronteira: tumor com >=1 vizinho vazio (Moore)
    pad = np.pad(g, 1)
    viz_vazio = np.zeros_like(g)
    for dx in (-1,0,1):
        for dy in (-1,0,1):
            if dx==0 and dy==0: continue
            viz_vazio += (pad[1+dx:1+dx+n, 1+dy:1+dy+n]==0)
    fr = tum & (viz_vazio>0)
    fx,fy = np.where(fr)
    d = np.hypot(fx-c, fy-c)
    cheb = np.maximum(abs(xs-c),abs(ys-c)).max()
    return dict(N0=n*n-N1-N2, N1=N1, N2=N2, Ntum=N1+N2,
                frac_necrose=N2/(N1+N2), toca_borda=toca,
                aprisionados=vazios_aprisionados(g),
                n_fronteira=int(fr.sum()), r_medio_front=float(d.mean()), W=float(d.std()),
                r_max_euclid=float(np.hypot(xs-c,ys-c).max()), r_cheb=int(cheb),
                larg_anel_prolif=float(np.hypot(*(np.array(np.where(g==1))-c)).mean()) )

def rodar(seed, p=0.6, lim=7, passos=50, n=100, snaps=()):
    np.random.seed(seed)
    s = A.SimuladorCA(n, A.RegraCrescimentoTumoral(p, lim))
    s.inicializar_centro(A.EstadoTumor.PROLIFERATIVA)
    serie=[]; snap={}
    for t in range(1,passos+1):
        s.tick()
        serie.append((int((s.grade==1).sum()), int((s.grade==2).sum())))
        if t in snaps: snap[t]=s.grade.copy()
    return s.grade, serie, snap

if __name__=="__main__":
    import os; os.makedirs("fig", exist_ok=True)
    cmap = ListedColormap(['black','red','gray'])
    # ---- Execução principal (seed 42) ----
    t0=time.time()
    g, serie, snap = rodar(42, snaps=(10,20,30,40,50))
    print("principal", time.time()-t0)
    m = metricas(g); print(m)
    plt.figure(figsize=(5.2,5.2)); plt.imshow(g,cmap=cmap,vmin=0,vmax=2); plt.title("Passo 50 (semente 42)")
    plt.xlabel("coluna"); plt.ylabel("linha"); plt.savefig("fig/passo50.png",dpi=170,bbox_inches="tight"); plt.close()
    fig,ax = plt.subplots(1,5,figsize=(14,3.2))
    for a,t in zip(ax,(10,20,30,40,50)):
        a.imshow(snap[t],cmap=cmap,vmin=0,vmax=2); a.set_title(f"Passo {t}"); a.set_xticks([]); a.set_yticks([])
    plt.tight_layout(); plt.savefig("fig/evolucao.png",dpi=170,bbox_inches="tight"); plt.close()
    ts = np.arange(1,51); p1 = np.array([s[0] for s in serie]); p2=np.array([s[1] for s in serie])
    plt.figure(figsize=(6.2,3.8))
    plt.plot(ts,p1,color="red",label="Proliferativas"); plt.plot(ts,p2,color="gray",label="Necróticas"); plt.plot(ts,p1+p2,color="black",ls="--",label="Total tumoral")
    plt.xlabel("Passo de tempo"); plt.ylabel("Nº de células"); plt.legend(); plt.grid(alpha=.3)
    plt.savefig("fig/curvas.png",dpi=170,bbox_inches="tight"); plt.close()
    json.dump(dict(principal=m, serie=serie), open("out_principal.json","w"))

    # ---- 20 sementes ----
    lista=[]
    t0=time.time()
    for sd in range(100,120):
        gg,_,_ = rodar(sd); lista.append(metricas(gg))
    print("20 sementes", time.time()-t0)
    json.dump(lista, open("out_sementes.json","w"))
    for k in ("Ntum","N1","N2","frac_necrose","aprisionados","W","r_max_euclid","r_cheb"):
        v=np.array([x[k] for x in lista],float); print(k, v.mean().round(3), v.std(ddof=1).round(3), v.min(), v.max())
    print("toca borda:", sum(x["toca_borda"] for x in lista),"/20")
