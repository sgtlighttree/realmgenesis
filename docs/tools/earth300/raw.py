import sys; a=sys.argv[1:]; sys.argv=['x']
exec(open('/tmp/claude-0/s/054784669855/scratchpad/earth300/sh2.py').read().split("if __name__=='__main__'")[0].replace('a=sys.argv[1:]',''))
for k in a:
    h=earth(k) if k in R else load(E+'/new/'+k)[0]
    np.where(np.isfinite(h)&(h>0),h,1).astype('<f4').tofile(f'{E}/{k}.raw')
