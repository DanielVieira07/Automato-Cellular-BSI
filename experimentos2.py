import json, time
import numpy as np
from experimentos import rodar, metricas, vazios_aprisionados
import Automato_Tumoral as A
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from collections import deque

# 1) Natureza dos vazios aprisionados na execução principal
g,_,_ = rodar(42)
n=g.shape[0]
# marcar aprisionados
vis=np.zeros_like(g,bool); q=deque()
for i in range(n):
    for (x,y) in ((i,0),(i,n-1),(0,i),(n-1,i)):
        if g[x,y]==0 and not vis[x,y]: vis[x,y]=True;q.append((x,y))
while q:
    x,y=q.popleft()
    for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
        a,b=x+dx,y+dy
        if 0<=a<n and 0<=b<n and g[a,b]==0 and not vis[a,b]: vis[a,b]=True;q.append((a,b))
apr = (g==0)&~vis
pad=np.pad(g,1)
info=[]
for x,y in zip(*np.where(apr)):
    viz=pad[x:x+3,y:y+3].flatten(); viz=np.delete(viz,4)
    info.append((int((viz==1).sum()),int((viz==2).sum()),int((viz==0).sum())))
info=np.array(info)
iso = int(((info[:,2]==0)).sum())
print("aprisionados",len(info),"com 0 prolif viz:",int((info[:,0]==0).sum()),"isolados (0 vazios viz):",iso,"necroticos viz medio",info[:,1].mean())

# 2) Efeito de tamanho finito: grade 160
t0=time.time(); g2,_,_ = rodar(42,n=160); m2=metricas(g2); print("n160",time.time()-t0,m2)
cmap=ListedColormap(['black','red','gray'])
plt.figure(figsize=(5.2,5.2)); plt.imshow(g2,cmap=cmap,vmin=0,vmax=2); plt.title("Passo 50, grade 160×160 (semente 42)")
plt.savefig("fig/passo50_160.png",dpi=170,bbox_inches="tight"); plt.close()
json.dump(dict(n160=m2, apr_info=info.tolist()), open("out_extra.json","w"))

# 3) Sensibilidade (40 passos, grade 100: sem contato com a borda)
res=[]
t0=time.time()
for p in (0.3,0.6,0.9):
    for lim in (5,6,7,8):
        ms=[metricas(rodar(s,p=p,lim=lim,passos=40)[0]) for s in (1,2,3)]
        row=dict(p=p,lim=lim)
        for k in ("Ntum","frac_necrose","aprisionados","W","r_cheb"):
            v=np.array([m[k] for m in ms],float); row[k]=(v.mean(),v.std(ddof=1))
        row["toca"]=sum(m["toca_borda"] for m in ms)
        res.append(row); print(row, flush=True)
# determinístico p=1
ms=metricas(rodar(1,p=1.0,lim=7,passos=40)[0]); print("p=1", ms)
res.append(dict(p=1.0,lim=7,det=ms))
print("tempo sens", time.time()-t0)
json.dump(res, open("out_sens.json","w"))
