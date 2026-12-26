import sys; a=sys.argv[1:]; sys.argv=['x']
exec(open('/tmp/claude-0/s/054784669855/scratchpad/earth300/sh2.py').read().split("if __name__=='__main__'")[0].replace('a=sys.argv[1:]',''))
def fr(k):
    h,c=(earth(k),C) if k in R else load(E+'/new/'+k)
    h=np.where(h>0,h,0)[120:-120,120:-120]
    gy,gx=np.gradient(h,c); s=np.hypot(gx,gy); w=s>np.tan(np.radians(5))
    ux,uy=gx/(s+1e-9),gy/(s+1e-9)
    def ac(l):
        r=[]
        for A,B in ((np.s_[:,l:],np.s_[:,:-l]),(np.s_[l:,:],np.s_[:-l,:])):
            m=w[A]&w[B]; r.append(((ux[A]*ux[B]+uy[A]*uy[B])[m]).mean())
        return np.mean(r)
    # valleys: cells below the mean of a ring by scale, and how many separate ones on a line
    out=[ac(l) for l in (2,4,8,16)]
    sp=[]
    for sc in (2,4,8,16):
        d=h-nd.gaussian_filter(h,sc); d=nd.gaussian_filter(d,sc/3); 
        loc=(d==nd.maximum_filter(d,3)); sp.append(np.std(d)/ (np.std(h-nd.gaussian_filter(h,32))+1e-9))
    lap=nd.gaussian_laplace(h,1)/c; kur=[((x-x.mean())**4).mean()/x.var()**2 for x in (lap[w],)]
    pr=[]
    for ax in (0,1):
        z=nd.gaussian_filter(h,.7); g=np.diff(z,axis=ax); sg=np.sign(g); f=(np.diff(sg,axis=ax)!=0); pr.append(f.mean())
    return out,sp,kur[0],1/np.mean(pr)*c/1000*2, np.degrees(np.arctan(np.percentile(s[w],[50,90,99])))
if __name__=='__main__':
  from concurrent.futures import ProcessPoolExecutor
  with ProcessPoolExecutor(4) as p:
    for k,(o,sp,ku,wl,sl) in zip(a,p.map(fr,a)): print(k.ljust(13),'same facing at .6/1.2/2.3/4.7km',*['%.2f'%x for x in o],'| share of relief <',*['%.2f'%x for x in sp],'| kurt %.1f | valley spacing %.2f km'%(ku,wl),'| slope',sl.round())
