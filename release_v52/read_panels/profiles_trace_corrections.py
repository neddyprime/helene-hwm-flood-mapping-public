# hand hints: correct a stretch of a traced line along rough points read by eye (heavy squares from the left and top edge of the panel)
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import json,os,sys,numpy as np
from PIL import Image,ImageDraw
sys.argv=['x','x']+sys.argv[1:]; sys.path.insert(0,os.path.dirname(__file__))
import traceall as T
P=T.P; HF=os.path.join(os.path.dirname(__file__),'hints.json')
def parse():
    D={}
    for l in open(HF.replace('.json','.txt'),encoding='utf-8'):
        a=[v.strip() for v in l.strip().split(';')]
        if len(a)<2: continue
        H=D.setdefault(a[0],{'fix':[],'gap':[]})
        for v in a[1:]:
            w=v.split()
            if w[0]=='lim': H['lim']=[None if t=='.' else float(t) for t in w[1:]]
            elif w[0]=='drop': H['drop']=w[1].split(',')
            elif w[0]=='gap': H['gap']+=[(k,float(w[2]),float(w[3])) for k in w[1].split(',')]
            else: k=w[0].rstrip(':'); H['fix'].append([k.lstrip('='),[[float(t) for t in u.split(',')] for u in w[1:]],0 if k[0]=='=' else .045])
    return D
def apply(r):
    n=r['name']; H=parse().get(n)
    if not H: return r
    base=n.rstrip('ab'); I=1-np.asarray(Image.open(P+rf'\r2\{base}.png').convert('L'),'f4')/255; inch=300.; off=0
    if base in T.SPLIT:
        e,s,k,d=T.SPLIT[base]; I=I[:,:int(e*inch)] if n[-1]=='a' else I[:,int(s*inch):]
    h,w=I.shape; O,blk,U,LN=T.degrid(I); nd=T.nd; g=lambda Z,s,q:np.minimum(nd.gaussian_filter(Z,s)/q,1)
    S=np.maximum(g(O,1.2,.55),.3*g(U,1.2,.55)); So=np.maximum(g(O*np.clip((LN-60)/190,.12,1).astype('f4'),1.2,.55),.3*g(U,1.2,.55))
    x0,x1,yt=r['x0'],r['x1'],r['ytop']; X=lambda s:(np.asarray(s,float)-x0)/(x1-x0)*(w-1); ft=(h-1)/(9*r['ystep']); Yp=lambda e:(yt-np.asarray(e,float))*ft
    if 'lim' in H: r['rng']=[x0+v*300/(w-1)*(x1-x0) if v is not None else r['rng'][i] for i,v in enumerate(H['lim'])]
    r['drop']=H.get('drop',[]); r['gap']={}; [r['gap'].setdefault(k,[]).append([x0+a*300/(w-1)*(x1-x0),min(x1,x0+b*300/(w-1)*(x1-x0))]) for k,a,b in H['gap']]
    for ln,pts,wd in H.get('fix',[]):
        L=r['lines'][ln]; px,py=X(L['st']),Yp(L['el']); q=np.array(pts,float)*300; a,b=q[0,0],q[-1,0]
        if wd==0: nx,ny=q[:,0],q[:,1]
        else:
            xs=np.unique(np.r_[q[:,0],[v for v in px if a<v<b and abs(q[:,0]-v).min()>12]]); c=np.interp(xs,q[:,0],q[:,1]); W=wd*300; tol=1e9 if ln=='bed' else max(.15*ft,2.5); Z=So if ln in ('0.2','bed') else S
            p=T.chain(Z,xs,np.maximum(0,c-W),np.minimum(h-1,c+W),1.,tol+2*W*0); nx,ny=T.refine(Z,xs,p,tol)
        m=(px<a-3)|(px>b+3); X2=np.r_[px[m],nx]; Y2=np.r_[py[m],ny]; o=np.argsort(X2,kind='stable'); L['st']=[round(float(x0+v/(w-1)*(x1-x0)),1) for v in X2[o]]; L['el']=[round(float(yt-v/ft),2) for v in Y2[o]]
    draw(r,I); return r
def draw(r,I=None):
    n=r['name']
    if I is None:
        base=n.rstrip('ab'); I=1-np.asarray(Image.open(P+rf'\r2\{base}.png').convert('L'),'f4')/255
        if base in T.SPLIT: e,s,k,d=T.SPLIT[base]; I=I[:,:int(e*300)] if n[-1]=='a' else I[:,int(s*300):]
    h,w=I.shape; im=Image.fromarray((255*(1-.75*I.clip(0,1))).astype('uint8')).convert('RGB'); d=ImageDraw.Draw(im); X=lambda s:(s-r['x0'])/(r['x1']-r['x0'])*(w-1); ft=(h-1)/(9*r['ystep'])
    for k,cl in (('bed',(150,90,0)),('10',(200,0,200)),('2',(0,150,0)),('0.2',(255,0,0)),('1',(0,170,255))):
        if k in r.get('drop',[]): continue
        L=r['lines'][k]; q=[(X(s),(r['ytop']-e)*ft) for s,e in zip(L['st'],L['el'])]; d.line(q,fill=cl,width=5); [d.ellipse((a-7,b-7,a+7,b+7),outline=cl,width=2) for a,b in q]
    for v in r['rng']: d.line((X(v),0,X(v),h),fill=(255,140,0),width=3)
    im.save(P+rf'\ov\{n}.png')
if __name__=='__main__':
    import glob
    D={}
    for f in glob.glob(P+r'\tr_[0-9]*.json'):
        for r in json.load(open(f)): D[r['name']]=r
    F=P+r'\fixed.json'; G=json.load(open(F)) if os.path.exists(F) else {}
    PART=sys.argv[2] if len(sys.argv)>2 and '/' in sys.argv[2] else None
    names=list(parse())[int(PART.split('/')[0])::int(PART.split('/')[1])] if PART else (sys.argv[2:] or list(parse()))
    for n in names:
        try: G[n]=apply(D[n]); print('ok',n,flush=True)
        except Exception as e: print('FAIL',n,repr(e),flush=True)
    if PART: json.dump({n:G[n] for n in names if n in G},open(P+rf'\fixp_{PART.split(chr(47))[0]}.json','w'))
    else: G={k:v for k,v in G.items() if k in parse()}; json.dump(G,open(F,'w'))