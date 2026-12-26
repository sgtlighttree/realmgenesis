import sys; a=sys.argv[1:]; sys.argv=['x']
exec(open('/tmp/claude-0/s/054784669855/scratchpad/earth300/sh2.py').read().split("if __name__=='__main__'")[0].replace('a=sys.argv[1:]',''))
def crop(k,cy,cx,w=200):
    h,c=(earth(k),C) if k in R else load(E+'/new/'+k)
    return lab(shade(np.where(h>0,h,0),c,w,(cy,cx)),f'{k} {w*c/1000:.0f} km')
its=[crop(k.split(',')[0],*map(int,k.split(",")[1:])) for k in a[1:]]
sheet=Image.new('L',(770*len(its),760),255)
for i,im in enumerate(its): sheet.paste(im,(i*770,0))
sheet.save(a[0])
