import math,os,sys,concurrent.futures as cf,urllib.request
R={'Alps':(46.5,9.5),'Himalaya':(28.3,85),'Rockies':(39.2,-106.5),'Appalachians':(38,-80.5),'Norway':(61.3,7.8),'NewZealand':(-44,170),'Luzon':(17,121),'Finland':(64,28),'Kansas':(38.5,-98.5),'Zagros':(32,50.5),'Highveld':(-29,28.5),'Paris':(48.5,2.5),'Andes':(-10,-76),'Mindanao':(7.8,125)}
old=sys.argv[1]; out=sys.argv[2]; T=set()
for la,lo in R.values():
    d=155/111.2; e=d/math.cos(math.radians(abs(la)+d))
    f=lambda a,o:((o+180)/360*1024,(1-math.asinh(math.tan(math.radians(a)))/math.pi)/2*1024)
    x0,y0=f(la+d,lo-e);x1,y1=f(la-d,lo+e)
    T|={(x,y) for x in range(int(x0),int(x1)+1) for y in range(int(y0),int(y1)+1)}
def g(t):
    n=f'10-{t[0]}-{t[1]}.png'
    if os.path.exists(f'{old}/{n}') or os.path.exists(f'{out}/{n}'): return 1
    try:
        b=urllib.request.urlopen(f'https://s3.amazonaws.com/elevation-tiles-prod/terrarium/10/{t[0]}/{t[1]}.png',timeout=15).read(); open(f'{out}/{n}','wb').write(b); return 1
    except Exception as e: return 0
with cf.ThreadPoolExecutor(24) as p: r=list(p.map(g,T))
print(len(T),sum(r))
