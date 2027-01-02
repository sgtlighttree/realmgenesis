import sys; a=sys.argv[1:]
E='/tmp/claude-0/s/054784669855/scratchpad/earth300'
src=open(E+'/pic.py').read().split('its=[')[0]; exec(src)
import json
Image.MAX_IMAGE_PIXELS=None
def load(p):
    j=json.load(open(p+'.json')); g=np.asarray(Image.open(p+'_height.png')).astype(float)
    return g*j['height']['step_m']+j['height']['offset_m'],j['cell_m']
if __name__=='__main__':
    out,names=a[0],a[1:]
    sheet=Image.new('L',(770*len(names),760),255)
    for i,k in enumerate(names):
        h,c=(earth(k),C) if k in R else load(E+'/new/'+k)
        sheet.paste(lab(shade(np.where(h>0,h,0),c),k),(i*770,0))
        v=stats(np.where(h>0,h,np.nan),c); print(k,'relief',np.percentile(v[:,0],[10,50,90]).astype(int),'slope50/95 %.1f %.1f hypso %.2f oneway %.2f flat %.0f%%'%(*np.median(v[:,1:5],0),v[:,-1].mean()))
    sheet.save(out)
