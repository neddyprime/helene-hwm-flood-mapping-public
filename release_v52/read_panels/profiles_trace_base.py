# reads the flood lines of a printed FIS panel: rectifies the scan, removes the grid, and fits a chain of straight pieces between the known cross section stations
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys,json,pickle,numpy as np,glob,os
from osgeo import gdal
from scipy import ndimage as nd
gdal.UseExceptions(); gdal.PushErrorHandler('CPLQuietErrorHandler')
SP=C51.PROFILES
D=json.load(open(SP+r'\fis_pages.json')); F=lambda k:next(q for q in D if k in q)
MI=5280.
# panel: file, page, dpi of my corner readings, corners TL TR BL BR, x0,x1 (axis units), unit, ytop, ybot, minor grid step x, y
C={'22P':(F('37021CV002A'),32,130,[(227,136),(1932,125),(227,1317),(1933,1304)],142.0,148.5,MI,2060,1880,.05,2,'Buncombe','French Broad River'),
   '93P':(F('37021CV002A'),103,110,[(197,125),(1641,117),(197,1123),(1641,1115)],104000,117000,1.,2380,2200,100,2,'Buncombe','Swannanoa River'),
   '44P':(F('37087CV000A'),164,130,[(225,101),(1930,109),(211,1281),(1925,1288)],197000,210000,1.,2630,2540,100,1,'Haywood','Pigeon River')}
R=pickle.load(open((C51.PROFILES + r'\reaches.pkl'),'rb'))
DPI=300
def rect(k):
    f,pg,d0,c,x0,x1,U,yt,yb,gx,gy,co,st=C[k]; ds=gdal.OpenEx(f'PDF:{pg}:{f}',open_options=[f'DPI={DPI}']); a=ds.ReadAsArray(); a=(a[:3].mean(0) if a.ndim==3 else a); ink=1-a/255.
    c=np.array(c,float)*DPI/d0; w=int(14*DPI/130)
    def edge(p,q,vert):
        P=[]
        for t in np.linspace(.03,.97,160):
            x,y=p+(q-p)*t; x,y=int(round(x)),int(round(y))
            s=ink[y-3:y+4,x-w:x+w+1].mean(0) if vert else ink[y-w:y+w+1,x-3:x+4].mean(1)
            s=nd.uniform_filter1d(s,5); j=int(s.argmax())-w
            P.append((y,x+j) if vert else (x,y+j))
        P=np.array(P,float); g=np.ones(len(P),bool)
        for _ in range(8): b=np.polyfit(P[g,0],P[g,1],1); e=P[:,1]-np.polyval(b,P[:,0]); g=abs(e)<max(2.0,1.5*np.median(abs(e[g])))
        return b,g.mean()
    TL,TR,BL,BR=c; t,g1=edge(TL,TR,0); b,g2=edge(BL,BR,0); l,g3=edge(TL,BL,1); r,g4=edge(TR,BR,1)
    def X(h,v): x=(v[0]*h[1]+v[1])/(1-v[0]*h[0]); return np.array([x,h[0]*x+h[1]])
    q=[X(t,l),X(t,r),X(b,l),X(b,r)]; print(k,'edge support',[round(z,2) for z in (g1,g2,g3,g4)],[tuple(np.round(z).astype(int)) for z in q])
    W,H=int(np.hypot(*(q[1]-q[0]))),int(np.hypot(*(q[2]-q[0]))); u,v=np.meshgrid(np.linspace(0,1,W),np.linspace(0,1,H))
    x=(1-v)*((1-u)*q[0][0]+u*q[1][0])+v*((1-u)*q[2][0]+u*q[3][0]); y=(1-v)*((1-u)*q[0][1]+u*q[1][1])+v*((1-u)*q[2][1]+u*q[3][1])
    return nd.map_coordinates(ink,[y,x],order=1)
def degrid(I,k):
    x0,x1,yt,yb,gx,gy=C[k][4],C[k][5],C[k][7],C[k][8],C[k][9],C[k][10]; H,W=I.shape; J=(I>.45).astype(float); O=J.copy()
    # long straight horizontal and vertical runs are the grid; keep ink there only where a line crosses (ink on both sides nearby)
    n=round((yt-yb)/gy); m=round((x1-x0)/gx); half=5
    for i in range(n+1):
        y=i*(H-1)/n
        for seg in range(0,W,60):                                           # the grid line can wander by a few pixels: find it piece by piece
            lo,hi=max(0,int(y)-7),min(H,int(y)+8); s=J[lo:hi,max(0,seg-60):seg+120].mean(1)
            if s.max()<.75: continue
            rows=np.where(s>.55)[0]+lo; a,b=rows.min(),rows.max(); up=J[max(0,a-3):a,seg:seg+60].sum(0)>=2; dn=J[b+1:b+4,seg:seg+60].sum(0)>=2
            O[a:b+1,seg:seg+60]*=(up|dn)
    for i in range(m+1):
        x=i*(W-1)/m
        for seg in range(0,H,60):
            lo,hi=max(0,int(x)-7),min(W,int(x)+8); s=J[max(0,seg-60):seg+120,lo:hi].mean(0)
            if s.max()<.75: continue
            cs=np.where(s>.55)[0]+lo; a,b=cs.min(),cs.max(); L=J[seg:seg+60,max(0,a-3):a].sum(1)>=2; Q=J[seg:seg+60,b+1:b+4].sum(1)>=2
            O[seg:seg+60,a:b+1]*=(L|Q)[:,None]
    return O
def fit(S,xs,lo,hi,step=.1,slope=None):
    """best chain through stations xs (pixels) with elevations (pixels, rows) between lo and hi at each station"""
    H,W=S.shape; cand=[np.arange(l,h+.1,1.0) for l,h in zip(lo,hi)]; cost=[np.zeros(len(cand[0]))]; back=[]
    for i in range(1,len(xs)):
        n=max(4,int(xs[i]-xs[i-1])); n=min(n,400); t=np.linspace(0,1,n); X=np.clip(np.round(xs[i-1]+(xs[i]-xs[i-1])*t).astype(int),0,W-1); A,B=cand[i-1],cand[i]
        g=np.zeros((len(A),len(B)))
        for tt,xx in zip(t,X): Y=A[:,None]*(1-tt)+B[None,:]*tt; g+=S[np.clip(np.round(Y).astype(int),0,H-1),xx]
        g*=(xs[i]-xs[i-1])/n; tot=cost[-1][:,None]+g; j=tot.argmax(0); back.append(j); cost.append(tot.max(0))
    j=int(cost[-1].argmax()); out=[cand[-1][j]]
    for i in range(len(xs)-2,-1,-1): j=int(back[i][j]); out.append(cand[i][j])
    return np.array(out[::-1]),cost[-1].max()/(xs[-1]-xs[0])
if __name__=='__main__':
    for k in sys.argv[1:]:
        I=rect(k); O=degrid(I,k); H,W=I.shape; np.savez_compressed(SP+rf'\rect_{k}.npz',I=I.astype('f4'),O=O.astype('u1'))
        from PIL import Image; Image.fromarray((255*(1-O)).astype('uint8')).save(SP+rf'\deg_{k}.png')
        f,pg,d0,c,x0,x1,U,yt,yb,gx,gy,co,st=C[k]; r=next(q for q in R if (q['county'],q['name'])==(co,st)); m=(r['fst']>=x0*U)&(r['fst']<=x1*U)&np.isfinite(r['fw'])
        xa,ya=r['fst']/U,r['fw']; o=np.argsort(xa); sx=np.unique(np.round(np.r_[x0,xa[m],x1],4)); fw=np.interp(sx,xa[o],ya[o]); px=(sx-x0)/(x1-x0)*(W-1); ry=lambda e:(yt-e)/(yt-yb)*(H-1); inv=lambda p:yt-p/(H-1)*(yt-yb)
        S=nd.gaussian_filter(O.astype(float),1.2); ft=(H-1)/(yt-yb); print(k,'size',W,H,'px per ft',round(ft,1),'stations',len(sx))
        p,q=fit(S,px,ry(fw)-2.*ft,ry(fw)+2.*ft); e=inv(p)-fw; print('  1% test: ink share',round(q,2),'median',np.round(np.median(e),2),'max abs',np.round(abs(e).max(),2),'rmse',round(float(np.sqrt((e**2).mean())),2)); print('  ',list(zip(sx.round(2),e.round(2)))[:60])