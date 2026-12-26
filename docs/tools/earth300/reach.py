# how relief grows with distance from trunk to crest: local relief (3 km window) near divides vs far, and slope by upstream area
import sys; a=sys.argv[1:]; sys.argv=['x']
exec(open('/tmp/claude-0/s/054784669855/scratchpad/earth300/sh2.py').read().split("if __name__=='__main__'")[0].replace('a=sys.argv[1:]',''))
import heapq
def f(k):
    h,c=(earth(k),C) if k in R else load(E+'/new/'+k)
    h=np.where(h>0,h,0).copy(); n=h.shape[0]; H=h.ravel(); done=np.zeros(n*n,bool); rec=np.arange(n*n); q=[]
    for i in range(n):
        for j in (i,(n-1)*n+i,i*n,i*n+n-1):
            if not done[j]: done[j]=True; heapq.heappush(q,(H[j],j))
    order=[]; F=H.copy(); nb=[(-1,1.),(1,1.),(-n,1.),(n,1.),(-n-1,1.414),(-n+1,1.414),(n-1,1.414),(n+1,1.414)]
    while q:
        z,i=heapq.heappop(q); order.append(i); x=i%n
        for d,l in nb:
            j=i+d
            if j<0 or j>=n*n or abs(j%n-x)>1 or done[j]: continue
            done[j]=True; F[j]=max(F[j],z); rec[j]=i; heapq.heappush(q,(F[j],j))
    A=np.ones(n*n)*(c/1000)**2
    # steepest descent where possible
    G=F.reshape(n,n); best=np.zeros((n,n)); r2=rec.reshape(n,n).copy(); idx=np.arange(n*n).reshape(n,n)
    for dy in(-1,0,1):
        for dx in(-1,0,1):
            if dy or dx:
                s=(G-np.roll(G,(-dy,-dx),(0,1)))/math.hypot(dy,dx); m=s>best; m[0]=m[-1]=False; m[:,0]=m[:,-1]=False
                best=np.where(m,s,best); r2=np.where(m,np.roll(idx,(-dy,-dx),(0,1)),r2)
    rec=r2.ravel(); 
    for i in sorted(order,key=lambda i:-F[i]):
        if rec[i]!=i and F[rec[i]]<=F[i]: A[rec[i]]+=A[i]
    drop=(H-H[rec])/c; e=120; mask=np.zeros((n,n),bool); mask[e:-e,e:-e]=True; mask=mask.ravel()
    out=[]
    for lo,hi in ((.05,.2),(.2,.5),(.5,1),(1,3),(3,10),(10,30),(30,100),(100,300),(300,1000),(1000,5000)):
        m=mask&(A>=lo)&(A<hi); out.append(np.degrees(np.arctan(np.mean(drop[m]))) if m.sum()>20 else np.nan)
    # height above the nearest channel of 3 km2 as share
    up=np.zeros(n*n)
    for i in order:
        if A[i]<3 and rec[i]!=i: up[i]=up[rec[i]]+max(H[i]-H[rec[i]],0)
    m=mask&(A<.1); return out,np.percentile(up[m],[50,90])
if __name__=='__main__':
  from concurrent.futures import ProcessPoolExecutor
  print('mean slope of the flow, degrees, by upstream area km2: .09-.2 .2-.5 .5-1 1-3 3-10 10-30 30-100 100-300 300-1000 1000+; crest above the 3 km2 stream p50/p90')
  with ProcessPoolExecutor(3) as p:
    for k,(o,u) in zip(a,p.map(f,a)): print(k.ljust(12),*['%5.1f'%x for x in o],'|',u.round())
