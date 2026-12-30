import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys,csv
sys.path.insert(0,C51.CODE)
from profiles_trace_base import *
from profiles_trace_tools import erase,share
C['16P']=((C51.SRC + r'\flood_profiles\37115CV000A.pdf'),174,130,[(205,122),(1886,115),(205,1297),(1896,1288)],123.8,126.4,MI,1690,1600,.02,1,'Madison','French Broad River')
BED={'22P':[(142.0,1911.1),(142.107,1912.5),(142.115,1926.3),(142.454,1922.2),(143.06,1926.7),(143.456,1927.8),(143.605,1933.7),(144.06,1934.5),(144.726,1941.2),(145.157,1943.1),(145.39,1946.4),(145.755,1948.7),(146.03,1946.5),(146.77,1955.6),(147.02,1956.1),(147.41,1956.9),(147.77,1959.9),(148.23,1961.5),(148.5,1961.8)],
     '16P':[(123.80,1609.1),(123.99,1613.7),(124.44,1611.3),(124.505,1615.1),(124.60,1615.7),(124.74,1616.3),(124.92,1618.7),(125.02,1620.8),(125.10,1623.3),(125.195,1621.4),(125.215,1622.9),(125.32,1638.0),(125.41,1638.0),(125.435,1629.9),(125.60,1633.5),(125.79,1634.5),(125.965,1632.0),(126.40,1642.5)]}
def dp(S,xs,lo,hi,tol,prior=None,lam=0):
    H,W=S.shape; cand=[np.arange(l,max(h,l)+.1,1.0) for l,h in zip(lo,hi)]; cost=[np.zeros(len(cand[0]))]; back=[]
    for i in range(1,len(xs)):
        L=xs[i]-xs[i-1]; n=int(np.clip(L/3,5,110)); t=(np.arange(n)+.5)/n; X=np.clip(np.round(xs[i-1]+L*t).astype(int),0,W-1); A,B=cand[i-1],cand[i]; g=np.zeros((len(A),len(B)),'f4')
        for tt,xx in zip(t,X): g+=S[np.clip(np.round(A[:,None]*(1-tt)+B[None,:]*tt).astype(int),0,H-1),xx]
        g*=L/n; g[(B[None,:]-A[:,None])>tol]=-1e6
        if lam: g-=lam*L*abs(B-prior[i])[None,:]
        tot=cost[-1][:,None]+g; j=tot.argmax(0); back.append(j); cost.append(tot.max(0))
    j=int(cost[-1].argmax()); out=[cand[-1][j]]
    for i in range(len(xs)-2,-1,-1): j=int(back[i][j]); out.append(cand[i][j])
    return np.array(out[::-1])
def ink(S,x0,y0,x1,y1): n=max(3,int((x1-x0)/1.5)); t=(np.arange(n)+.5)/n; return S[np.clip(np.round(y0+(y1-y0)*t).astype(int),0,S.shape[0]-1),np.clip(np.round(x0+(x1-x0)*t).astype(int),0,S.shape[1]-1)].mean()*(x1-x0)
def refine(S,xs,p,tol,gain=11):                            # adds a break only where the printed line clearly has one
    xs,p=list(xs),list(p); i=0; guard=0
    while i<len(xs)-1 and guard<400:
        guard+=1; a,b,ya,yb=xs[i],xs[i+1],p[i],p[i+1]
        if b-a<8: i+=1; continue
        base=ink(S,a,ya,b,yb); best=(gain,None); lo,hi=min(ya,yb)-max(tol,8),max(ya,yb)+max(tol,8)
        for X in np.arange(a+3,b-2.9,max(3,(b-a)/40)):
            for Y in np.arange(lo,hi+.1,max(1,(hi-lo)/60)):
                if Y-ya>tol or yb-Y>tol: continue
                g=ink(S,a,ya,X,Y)+ink(S,X,Y,b,yb)-base
                if g>best[0]: best=(g,(X,Y))
        if best[1]: xs.insert(i+1,best[1][0]); p.insert(i+1,best[1][1])
        else: i+=1
    return np.array(xs),np.array(p)
k=sys.argv[1]
if k=='16P': I=rect(k); O=degrid(I,k).astype(float)
else: Z=np.load(SP+rf'\rect_{k}.npz'); I,O=Z['I'],Z['O'].astype(float)
H,W=O.shape; f,pg,d0,c,x0,x1,U,yt,yb,gx,gy,co,st=C[k]; r=next(q for q in R if (q['county'],q['name'])==(co,st)); m=(r['fst']>=x0*U)&(r['fst']<=x1*U)&np.isfinite(r['fw'])
xa,ya=r['fst']/U,r['fw']; o=np.argsort(xa); sx=np.unique(np.round(np.r_[x0,xa[m],x1],4)); fw=np.interp(sx,xa[o],ya[o]); px=(sx-x0)/(x1-x0)*(W-1); ft=(H-1)/(yt-yb); ry=lambda e:(yt-np.asarray(e))*ft; inv=lambda p:yt-np.asarray(p)/ft
if k in BED: b=np.array(BED[k]); bed=np.interp(sx,b[:,0],b[:,1])
else: g=np.isfinite(r['bed']); oo=np.argsort(r['bst'][g]); bed=np.interp(sx,(r['bst'][g]/U)[oo],r['bed'][g][oo])
S=nd.gaussian_filter(O,1.2); S/=S.max(); tol=.15*ft
one=dp(S,px,ry(fw)-.8*ft,ry(fw)+.8*ft,1e9,ry(fw),.12/ft); e=inv(one)-fw; print(k,'1%% check: median %.2f rmse %.2f max %.2f'%(np.median(e),(e**2).mean()**.5,abs(e).max()))
ox,op=refine(S,px,one,1e9); S1=erase(S,ox,op,max(5,int(round(.3*ft)))); top=np.interp(px,ox,op)
up=dp(S1,px,ry(fw+26),np.minimum(ry(fw+.25),top-.3*ft),tol); lo=np.maximum(ry(fw-.25),top+.25*ft); hi=ry(np.maximum(bed+1.5,fw-26)); a=dp(S1,px,lo,hi,tol); S2=erase(S1,px,a,int(round(.25*ft))); b=dp(S2,px,lo,hi,tol)
res={}; rows=[]
for n,p,SS in (('0.2',up,S1),('2',np.minimum(a,b),S1),('10',np.maximum(a,b),S1)):
    X,Y=refine(SS,px,p,tol); q=share(O,X,Y); L=np.diff(X); res[n]=(X,Y); sh=np.average(q,weights=L); weak=[(round(x0+X[i]/(W-1)*(x1-x0),2),q[i]) for i in range(len(q)) if q[i]<.5 and L[i]>25]; print(n,'points',len(X),'ink %.2f'%sh,'weak',weak); rows+=[(co,st,k,n,round((x0+x/(W-1)*(x1-x0))*U,1),round(float(inv(y)),2)) for x,y in zip(X,Y)]
G=np.arange(W); L=[np.interp(G,*res[n]) for n in ('0.2','2','10')]; o1=np.interp(G,px,ry(fw)); Q=[L[0],o1,L[1],L[2]]
for i,n in enumerate(('0.2<1','1<2','2<10')): d=(Q[i+1]-Q[i])/ft; print('   gap',n,'min %.2f ft at %.2f'%(d.min(),x0+d.argmin()/(W-1)*(x1-x0)),'share crossed %.3f'%(d<0).mean())
csv.writer(open(SP+rf'\flood_{k}.csv','w',newline='')).writerows(rows)
from PIL import Image,ImageDraw
im=Image.fromarray((255*(1-I.clip(0,1))).astype('uint8')).convert('RGB'); d=ImageDraw.Draw(im)
for (x,p),cl in ((res['0.2'],'red'),((px,ry(fw)),'blue'),(res['2'],(0,150,0)),(res['10'],(200,0,200))): d.line(list(zip(x,p)),fill=cl,width=3)
t=int(max(0,min(res['0.2'][1])-60)); u=int(min(H,max(res['10'][1])+60)); w=W; h=u-t; i=im.crop((0,t,W,u)); M=Image.new('RGB',(w//2+20,h*2+20),'white'); M.paste(i.crop((0,0,w//2+20,h)),(0,0)); M.paste(i.crop((w//2-20,0,w,h)),(0,h+20)); M.save(SP+rf'\ovs_{k}.png')