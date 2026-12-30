import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys,pickle,numpy as np
sys.path.insert(0,C51.CODE)
from profiles_trace_base import *
import re
def fitm(S,xs,lo,hi,tol):                                   # as fit, but water never drops upstream by more than tol pixels
    H,W=S.shape; cand=[np.arange(l,max(h,l)+.1,1.0) for l,h in zip(lo,hi)]; cost=[np.zeros(len(cand[0]))]; back=[]
    for i in range(1,len(xs)):
        L=xs[i]-xs[i-1]; n=int(np.clip(L/2,5,250)); t=np.linspace(0,1,n); X=np.clip(np.round(xs[i-1]+L*t).astype(int),0,W-1); A,B=cand[i-1],cand[i]; g=np.zeros((len(A),len(B)),'f4')
        for tt,xx in zip(t,X): Y=A[:,None]*(1-tt)+B[None,:]*tt; g+=S[np.clip(np.round(Y).astype(int),0,H-1),xx]
        g*=L/n; g[(B[None,:]-A[:,None])>tol]=-1e6; tot=cost[-1][:,None]+g; j=tot.argmax(0); back.append(j); cost.append(tot.max(0))
    j=int(cost[-1].argmax()); out=[cand[-1][j]]
    for i in range(len(xs)-2,-1,-1): j=int(back[i][j]); out.append(cand[i][j])
    return np.array(out[::-1])
def erase(S,px,p,w):
    S=S.copy(); W=S.shape[1]; y=np.interp(np.arange(W),px,p)
    for d in np.arange(-w,w+1): S[np.clip(np.round(y+d).astype(int),0,S.shape[0]-1),np.arange(W)]=0
    return S
def share(O,px,p):
    W=O.shape[1]; y=np.interp(np.arange(W),px,p); z=np.max([O[np.clip(np.round(y+d).astype(int),0,O.shape[0]-1),np.arange(W)] for d in (-2,-1,0,1,2)],0); return [round(float(z[int(a):max(int(b),int(a)+1)].mean()),2) for a,b in zip(px[:-1],px[1:])]
if __name__=='__main__':
    from PIL import Image,ImageDraw
    BED={'22P':[(142.0,1911.1),(142.107,1912.5),(142.115,1926.3),(142.454,1922.2),(143.06,1926.7),(143.456,1927.8),(143.605,1933.7),(144.06,1934.5),(144.726,1941.2),(145.157,1943.1),(145.39,1946.4),(145.755,1948.7),(146.03,1946.5),(146.77,1955.6),(147.02,1956.1),(147.41,1956.9),(147.77,1959.9),(148.23,1961.5),(148.5,1961.8)]}
    for k in sys.argv[1:]:
        Z=np.load(SP+rf'\rect_{k}.npz'); I,O=Z['I'],Z['O'].astype(float); H,W=O.shape; f,pg,d0,c,x0,x1,U,yt,yb,gx,gy,co,st=C[k]; r=next(q for q in R if (q['county'],q['name'])==(co,st)); m=(r['fst']>=x0*U)&(r['fst']<=x1*U)&np.isfinite(r['fw'])
        xa,ya=r['fst']/U,r['fw']; o=np.argsort(xa); sx=np.unique(np.round(np.r_[x0,xa[m],x1],4)); fw=np.interp(sx,xa[o],ya[o]); px=(sx-x0)/(x1-x0)*(W-1); ft=(H-1)/(yt-yb); ry=lambda e:(yt-np.asarray(e))*ft; inv=lambda p:yt-np.asarray(p)/ft
        if k in BED: b=np.array(BED[k]); bed=np.interp(sx,b[:,0],b[:,1])
        else: g=np.isfinite(r['bed']); oo=np.argsort(r['bst'][g]); bed=np.interp(sx,(r['bst'][g]/U)[oo],r['bed'][g][oo])
        S=nd.gaussian_filter(O,1.2); S/=S.max(); tol=.15*ft
        one=fitm(S,px,ry(fw)-.45*ft,ry(fw)+.45*ft,1e9); print(k,'1% residual near zero: median',round(float(np.median(inv(one)-fw)),2),'rmse',round(float(np.sqrt(((inv(one)-fw)**2).mean())),2))
        S1=erase(S,px,ry(fw),int(round(.22*ft)))
        up=fitm(S1,px,ry(fw+26),ry(fw+.25),tol); lo=ry(fw-.25); hi=ry(np.maximum(bed+1.5,fw-26)); a=fitm(S1,px,lo,np.maximum(hi,lo+2),tol); S2=erase(S1,px,a,int(round(.25*ft))); b=fitm(S2,px,lo,np.maximum(hi,lo+2),tol)
        two,ten=np.minimum(a,b),np.maximum(a,b)
        for n,p in (('0.2%',up),('2%',two),('10%',ten)): print(n,list(zip(sx.round(2).tolist(),(inv(p)-fw).round(1).tolist()))); print('   ink',share(O,px,p))
        im=Image.fromarray((255*(1-I.clip(0,1))).astype('uint8')).convert('RGB'); d=ImageDraw.Draw(im)
        for p,cl in ((up,'red'),(ry(fw),'blue'),(two,(0,150,0)),(ten,(200,0,200))): d.line(list(zip(px,p)),fill=cl,width=3)
        t=int(max(0,min(up)-60)); u=int(min(H,max(ten)+60)); im.crop((0,t,W,u)).save(SP+rf'\ov_{k}.png'); pickle.dump((sx,fw,inv(up),inv(two),inv(ten)),open(SP+rf'\lines_{k}.pkl','wb'))