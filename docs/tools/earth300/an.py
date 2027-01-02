import sys,os,math,glob,numpy as np
from PIL import Image
from scipy import ndimage as nd
from concurrent.futures import ProcessPoolExecutor as P
S,E=sys.argv[1],sys.argv[2]
sys.argv=['x']; src=open(f'{E}/get.py').read().split('old=')[0]; exec(src)
N,C=1024,300000/1024
def tile(x,y):
    for d in (f'{E}/tiles',f'{S}/spec-peaks-glacial/dem'):
        f=f'{d}/10-{x}-{y}.png'
        if os.path.exists(f):
            a=np.asarray(Image.open(f).convert('RGB')).astype(float); return a[...,0]*256+a[...,1]+a[...,2]/256-32768
    return np.full((256,256),np.nan)
def earth(k):
    la0,lo0=map(math.radians,R[k]); s=(np.arange(2*N)-N+.5)*C/2/6371000
    X,Y=np.meshgrid(s,-s); r=np.hypot(X,Y);c=np.arctan(r)
    la=np.arcsin(np.cos(c)*math.sin(la0)+Y*np.sin(c)*math.cos(la0)/r)
    lo=lo0+np.arctan2(X*np.sin(c),r*math.cos(la0)*np.cos(c)-Y*math.sin(la0)*np.sin(c))
    px=(lo+math.pi)/(2*math.pi)*1024*256-.5; py=(1-np.arcsinh(np.tan(la))/math.pi)/2*1024*256-.5
    x0,x1=int(px.min())//256,int(px.max()+1)//256;y0,y1=int(py.min())//256,int(py.max()+1)//256
    m=np.block([[tile(x,y) for x in range(x0,x1+1)] for y in range(y0,y1+1)])
    h=nd.map_coordinates(m,[py-y0*256,px-x0*256],order=1,mode='nearest')
    return h.reshape(N,2,N,2).mean((1,3))
def ours(f):
    h=np.fromfile(f,np.float32).astype(float); n=int(h.size**.5); return h.reshape(n,n)
B=[(0,50),(50,200),(200,600),(600,1200),(1200,9e9)]
def stats(h,cell):
    # squares of 10 km, away from the edge band
    n=h.shape[0]; w=int(round(10000/cell)); gy,gx=np.gradient(h,cell); sl=np.degrees(np.arctan(np.hypot(gx,gy)))
    out=[]; e=int(35000/cell)
    good=np.isfinite(h)&(h>0); hf=np.where(good,h,0)
    g=[hf]+[nd.gaussian_filter(hf,s/cell/2.35) for s in (1000,2000,4000,8000)]
    bands=[(a-b)**2 for a,b in zip(g,g[1:])]
    J=[nd.gaussian_filter(np.nan_to_num(q),1) for q in (gx*gx,gy*gy,gx*gy)]
    for i in range(e,n-e-w,w):
        for j in range(e,n-e-w,w):
            q=np.s_[i:i+w,j:j+w]
            if not good[i-3:i+w+3,j-3:j+w+3].all(): continue
            a=h[q]; rel=a.max()-a.min()
            if rel<=1: continue
            jx,jy,jz=[k[q].mean() for k in J]
            coh=math.hypot(jx-jy,2*jz)/(jx+jy+1e-12)
            s=sl[q]
            out.append([rel,np.median(s),np.percentile(s,95),(a.mean()-a.min())/rel,coh]+[math.sqrt(b[q].mean())/rel*100 for b in bands]+[(s<1).mean()*100])
    return np.array(out).reshape(-1,10)
def job(t):
    if t in R: return t,stats(earth(t),C)
    h=ours(t); f=os.path.basename(t); return f,stats(h,CELL[f[:-4]]*1.0)
CELL={l.split()[0]:float(l.split()[4]) for l in open(f'{E}/ours/cells.txt')}
if __name__=='__main__':
    with P(3) as p: r=dict(p.map(job,list(R)+sorted(glob.glob(f'{E}/ours/*.f32'))))
    for k,v in r.items(): print(k.ljust(13),len(v),'relief p10/50/90',*(np.percentile(v[:,0],[10,50,90]).astype(int) if len(v) else []))
    names='relief slope50 slope95 hypso oneway <1km 1-2km 2-4km 4-8km flat%'.split()
    print('\nby relief in 10 km squares; medians'.ljust(20)); print(' '*20,'  n  ',*[x.rjust(7) for x in names])
    eq=[v for k,v in r.items() if k in R]; oq=[v for k,v in r.items() if k not in R and 250<CELL[k[:-4]]<350]
    for lo,hi in B:
        for nm,q in(('Earth',eq),('ours',oq)):
            q=np.vstack(q) if q else np.zeros((0,10)); q=q[(q[:,0]>=lo)&(q[:,0]<hi)]
            if len(q)>5: print(f'{lo}-{min(hi,9999)}'.ljust(11),nm.ljust(8),str(len(q)).rjust(4),*[f'{x:7.2f}' for x in np.median(q,0)])
