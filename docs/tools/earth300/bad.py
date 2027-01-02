# cells that stand on a wall: more than 40 m above neighbours on two opposite sides while level along the third
import sys,json,numpy as np
from PIL import Image
for k in sys.argv[1:]:
    p='/tmp/claude-0/s/054784669855/scratchpad/earth300/new/'+k; j=json.load(open(p+'.json'));h=np.asarray(Image.open(p+'_height.png')).astype(float)*j['height']['step_m']+j['height']['offset_m']
    h=h[120:-120,120:-120]; c=h[1:-1,1:-1]; n=[h[1+dy:h.shape[0]-1+dy,1+dx:h.shape[1]-1+dx] for dy in(-1,0,1) for dx in(-1,0,1) if dy or dx]
    n=np.stack(n); lower=(n<c-35).sum(0); level=(abs(n-c)<4).sum(0); flat=sum((abs(n[a]-n[b])<.5).astype(int) for a in range(8) for b in range(a))
    print(k,'walls',((lower>=4)&(level>=2)).sum(),'slots',(((n>c+35).sum(0)>=5)&(level>=2)).sum(),'terraces',((abs(n-c)<1).sum(0)>=3).mean().round(4))
