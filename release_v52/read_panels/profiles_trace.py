# traces the 0.2%, 1%, 2% and 10% lines and the stream bed on every straightened FIS panel, starting from the digital 1% line
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import json,pickle,re,sys,os,time,numpy as np
from PIL import Image,ImageDraw
from scipy import ndimage as nd
P=C51.PANELS; A=json.load(open(P+r'\axis.json')); R=pickle.load(open((C51.PROFILES + r'\reaches.pkl'),'rb'))
nz=lambda s:re.sub(r'[^a-z0-9]','',re.sub(r'\(.*?\)','',s.lower())); par=lambda s:(re.findall(r'\((.*?)\)',s) or [''])[0].lower()
SPLIT={'Buncombe_6':(7,8,1,30),'Buncombe_50':(4,6,2,15),'Buncombe_57':(6,7,1,40),'Buncombe_58':(7,8,1,40),'Buncombe_43':(8,9,1,40),'Haywood_55':(7,8,1,80),'Buncombe_70':(4,5,1,50),'Buncombe_99':(4,5,1,40),'Haywood_15':(7,8,1,50)}   # panels printed with two elevation scales: end of left part, start of right part (inches), inches skipped, feet added
WIDE={'Buncombe_6','Buncombe_9','Buncombe_12','Buncombe_104','Buncombe_57'}
LOW={'Buncombe_14','Buncombe_11','Buncombe_6','Henderson_35','Henderson_36'}
DBG=not sys.argv[1].isdigit()
def rlist(a):
    o=[i for i,r in enumerate(R) if nz(r['name'])==nz(a['stream']) and a['county'] in r['county']+' '+(r['joint'] or '') and not (par(r['name']) and par(a['stream']) and par(r['name'])!=par(a['stream']))]
    k=[a['reach']]; C=lambda i:(lambda g:(R[i]['fst'][g],R[i]['fw'][g]))(np.isfinite(R[i]['fw']))
    for i in o:                                             # a second stretch of the same stream joins only if it continues the first one
        x,y=C(i)
        if i in k or len(x)<2 or x.min()>=a['x1'] or x.max()<=a['x0']: continue
        ok=True
        for j in k:
            u,w=C(j); ov=min(x.max(),u.max())-max(x.min(),u.min())
            if ov>.05*min(np.ptp(x),np.ptp(u)): ok=False; continue
            lo_,hi_=((x,y),(u,w)) if x.max()<=u.max() else ((u,w),(x,y)); d=hi_[1].min()-lo_[1].max(); ok&=-5<d<10+.03*max(-ov,0)
        if ok: k.append(i)
    return k
def degrid(I):                                              # takes out the printed grid but keeps ink where a line crosses it
    J=(I>.45).astype('f4')
    def mask(J,n):                                          # rows of the horizontal grid lines, n small squares; followed piece by piece because scans wander
        H,W=J.shape; K=np.zeros((H,W),bool)
        for i in range(n+1):
            y=i*30; lo,hi=max(0,int(round(y))-8),min(H,int(round(y))+9); M=nd.uniform_filter1d(J[lo:hi],210,axis=1,mode='nearest'); M=M-np.percentile(M,30,axis=0)[None,:]; mxw=5 if i%10==0 else 4
            for g in range(0,W,30):
                s=M[:,min(W-1,g+15)]; pk=s.max()
                if pk<.12: continue
                q=np.where(s>=.65*pk)[0]; k=q[abs(q+lo-y).argmin()]; a=b=k
                while a>0 and s[a-1]>.2*pk and k-a<mxw+2: a-=1
                while b<len(s)-1 and s[b+1]>.2*pk and b-k<mxw+2: b+=1
                K[a+lo:b+lo+1,g:g+30]=True
        return K
    H,W=J.shape; h=mask(J,(H-1)//30); v=mask(J.T,(W-1)//30).T; O=((J>0)&~h&~v); lab,c=nd.label(O,np.ones((3,3))); sz=np.bincount(lab.ravel()); O&=sz[lab]>=12
    O0=O.copy()
    for _ in range(1):                                      # give back crossings: ink on both sides of the removed strip
        for ax,K in ((0,h),(1,v)):
            o_=nd.maximum_filter1d(O0.astype('u1'),13,axis=1-ax); up=nd.maximum_filter1d(o_,9,axis=ax,origin=4)>0; dn=nd.maximum_filter1d(o_,9,axis=ax,origin=-4)>0; O|=(J>0)&K&up&dn
    O=O.astype('f4'); Z=J[int(.55*H):,int(.76*W):]; rr=np.where(nd.uniform_filter1d(Z,int(.2*W),axis=1).max(1)>.97)[0]; dbl=[r for r in rr if (int(.55*H)+r)%30 not in (28,29,0,1,2)]; O[int(.55*H)+(min(dbl) if len(dbl) else 10**6)-12:,int(.76*W):]=0
    blk=nd.binary_opening(nd.binary_erosion(J>0,iterations=11)); 
    if blk.any(): O[nd.binary_dilation(blk,iterations=16)]=0
    U=((J>0)&(h|v)&(O==0)).astype('f4')                     # ink taken out with the grid: a line may run along it, so it counts as unknown, not as empty
    U[v]*=.4; U[int(.55*H)+(min(dbl) if len(dbl) else 10**6)-12:,int(.76*W):]=0
    if blk.any(): U[nd.binary_dilation(blk,iterations=16)]=0
    lab,c=nd.label(nd.binary_closing(np.pad(O>0,8),np.ones((3,9)))[8:-8,8:-8],np.ones((3,3))); ex=np.array([0]+[s[1].stop-s[1].start for s in nd.find_objects(lab)]); L=ex[lab]*(O>0)     # length of the connected piece each ink point belongs to
    return O,blk,U,L
def chain(S,xs,lo,hi,step,tol,prior=None,lam=0,rho=0):
    H,W=S.shape; cand=[np.arange(l,max(h,l)+.1,step) for l,h in zip(lo,hi)]; cost=[np.zeros(len(cand[0]),'f4')]; back=[]
    if lam: cost[0]=cost[0]-lam*20*abs(cand[0]-prior[0])
    for i in range(1,len(xs)):
        L=xs[i]-xs[i-1]; n=int(np.clip(L/4,5,90)); t=(np.arange(n)+.5)/n; X=np.clip(np.round(xs[i-1]+L*t).astype(int),0,W-1); a,b=cand[i-1],cand[i]; g=np.zeros((len(a),len(b)),'f4')
        for tt,xx in zip(t,X): g+=S[np.clip(np.round(a[:,None]*(1-tt)+b[None,:]*tt).astype(np.int32),0,H-1),xx]
        g*=L/n; g[(b[None,:]-a[:,None])>tol]=-1e6
        if lam: g-=lam*L*abs(b-prior[i])[None,:]
        if rho: g-=np.minimum(rho*abs((b-prior[i])[None,:]-(a-prior[i-1])[:,None]),60)
        c=cost[-1][:,None]+g; j=c.argmax(0); back.append(j); cost.append(c.max(0))
    j=int(cost[-1].argmax()); out=[cand[-1][j]]
    for i in range(len(xs)-2,-1,-1): j=int(back[i][j]); out.append(cand[i][j])
    return np.array(out[::-1])
def trace(S,Sc,xs,lo,hi,tol,prior=None,lam=0,rho=0):              # coarse search on a blurred picture, then fine search around it
    lo=np.asarray(lo,float); hi=np.maximum(np.asarray(hi,float),lo); st=max(1.,float((hi-lo).max())/260); 
    c=chain(Sc if st>1.5 else S,xs,lo,hi,st,tol+st,prior,lam,rho); w=max(6,2.5*st); return chain(S,xs,np.maximum(lo,c-w),np.minimum(hi,c+w).clip(np.maximum(lo,c-w)),1.,tol,prior,lam,rho)
def ink(S,x0,y0,x1,y1): n=max(3,int((x1-x0)/2)); t=(np.arange(n)+.5)/n; return S[np.clip(np.round(y0+(y1-y0)*t).astype(int),0,S.shape[0]-1),np.clip(np.round(x0+(x1-x0)*t).astype(int),0,S.shape[1]-1)].mean()*(x1-x0)
def inkv(S,x0,y0,x1,y1):                                    # many end points at once
    n=max(3,int((np.max(x1)-np.min(x0))/3)); n=min(n,150); t=((np.arange(n)+.5)/n)[:,None]; y=y0+(y1-y0)*t; x=x0+(x1-x0)*t; return S[np.clip(np.round(y).astype(int),0,S.shape[0]-1),np.clip(np.round(x).astype(int),0,S.shape[1]-1)].mean(0)*(x1-x0)
def refine(S,xs,p,tol,gain=11):
    xs,p=list(xs),list(p); i=0; k=0
    while i<len(xs)-1 and k<250:
        k+=1; a,b,ya,yb=xs[i],xs[i+1],p[i],p[i+1]
        if b-a<8: i+=1; continue
        base=ink(S,a,ya,b,yb); m=8 if tol>1e6 else max(tol,8); lo,hi=min(ya,yb)-m,max(ya,yb)+m; X,Y=np.meshgrid(np.arange(a+3,b-2.9,max(3,(b-a)/40)),np.arange(lo,hi+.1,max(1,(hi-lo)/60))); X,Y=X.ravel(),Y.ravel(); g=(Y-ya<=tol)&(yb-Y<=tol)
        if not g.any(): i+=1; continue
        X,Y=X[g],Y[g]; z=inkv(S,a,ya,X,Y)+inkv(S,X,Y,b,yb)-base; j=int(z.argmax())
        if z[j]>gain and ink(S,a,ya,X[j],Y[j])+ink(S,X[j],Y[j],b,yb)-base>gain: xs.insert(i+1,float(X[j])); p.insert(i+1,float(Y[j]))
        else: i+=1
    return np.array(xs),np.array(p)
def damp(S,x,y,w,v=.3):
    S=S.copy(); G=np.arange(max(0,int(x[0])),min(S.shape[1],int(x[-1])+1)); yy=np.interp(G,x,y)
    for d in np.arange(-w,w+1): q=np.clip(np.round(yy+d).astype(int),0,S.shape[0]-1); S[q,G]*=v
    for i in range(1,len(x)):                               # steep steps at bridges and dams
        if abs(y[i]-y[i-1])>w and x[i]-x[i-1]<40: a,b=sorted((y[i-1],y[i])); S[int(max(0,a-2)):int(b+3),int(max(0,x[i-1]-3)):int(x[i]+4)]*=v
    return S
def cover(O,x,y):                                           # share of ink along a line, column by column
    G=np.arange(int(np.ceil(x[0])),int(x[-1])+1).clip(0,O.shape[1]-1); yy=np.interp(G,x,y); return G,np.max([O[np.clip(np.round(yy+d).astype(int),0,O.shape[0]-1),G] for d in (-3,-2,-1,0,1,2,3)],0)
def run(n,part=None,lim=None,ref=None):
    a=A[n]; I=1-np.asarray(Image.open(P+rf'\r2\{n}.png').convert('L'),'f4')/255; H,W=I.shape; inch=W/13; x0,x1,yt=a['x0'],a['x1'],a['ytop']; x0,x1=(x0-10,x1-10) if n=='Avery_42' else (x0,x1); per=(x1-x0)/13
    if n in SPLIT:
        e,s,k,d=SPLIT[n]
        if part=='a': I=I[:,:int(e*inch)]; x1=x0+e*per
        else: I=I[:,int(s*inch):]; x0,x1,yt=x0+(s-k)*per,x1-k*per,yt+d
        H,W=I.shape
    O,blk,U,LN=degrid(I); Image.fromarray((255*(1-O)).astype('uint8')).save(P+rf'\ov\{n}{part or ""}_d.png') if DBG else None
    def smooth(Z,u): 
        a_=np.minimum(nd.gaussian_filter(Z,1.2)/.55,1); b_=np.minimum(nd.gaussian_filter(Z,2.8)/.35,1); return np.maximum(a_,u*np.minimum(nd.gaussian_filter(U,1.2)/.55,1)),np.maximum(b_,u*np.minimum(nd.gaussian_filter(U,2.8)/.35,1))
    S,Sc=smooth(O,.36); T,Tc=smooth(O*np.clip((LN-60)/190,.12,1).astype('f4'),.33)          # S: any line; T: solid lines only
    ft=(H-1)/(9*a['ystep']); rs=rlist(a); Q=[]; B=[]
    for i in rs: r=R[i]; g=np.isfinite(r['fw']); Q+=list(zip(r['fst'][g],r['fw'][g])); g=np.isfinite(r['bed']); B+=list(zip(r['bst'][g],r['bed'][g]))
    Q=np.array(sorted(Q)); s0,s1=max(x0,Q[0,0]),min(x1,Q[-1,0]); s0,s1=(max(s0,lim[0]),min(s1,lim[1])) if lim else (s0,s1); m=(Q[:,0]>s0)&(Q[:,0]<s1); sx=np.r_[s0,Q[m,0],s1]; sx=sx[np.r_[True,np.diff(sx)>(x1-x0)/W*3]]; px=(sx-x0)/(x1-x0)*(W-1)
    g=np.arange(px[0],px[-1],220); px=np.unique(np.r_[px,[v for v in g if abs(px-v).min()>90]]); sx=x0+px/(W-1)*(x1-x0); fw=np.interp(sx,Q[:,0],Q[:,1]); ry=lambda e:(yt-np.asarray(e,float))*ft; inv=lambda p:yt-np.asarray(p)/ft; dg_=fw.copy(); fw=np.interp(sx,*ref) if ref else fw; P2=ref is not None
    tol=max(.15*ft,2.5); y1=ry(fw); o={}; big=1e9
    lw=max(4,int(round(.12*ft))); mx=26 if n.startswith('Macon') else min(26,3.2*a['ystep']); dig=None
    up=trace(T,Tc,px,np.maximum(3,ry(fw+mx)),np.maximum(4,y1+(max(1.2*ft,10) if n in LOW else -max(.12*ft,2))),tol,y1,.0012 if P2 else .0004,.6 if P2 else .35); ux,uy=refine(T,px,up,tol); o['0.2']=(ux,uy); T2=damp(T,ux,uy,lw,0); T2c=damp(Tc,ux,uy,lw+1,0); uu=np.interp(px,ux,uy)
    if len(B)>1:
        B=np.array(sorted(B)); inb=(sx>=B[0,0]-1)&(sx<=B[-1,0]+1)
        if inb.mean()>.95: dig=np.interp(sx,B[:,0],B[:,1])
    yb=ry(dig) if dig is not None else None; bd=trace(T2,T2c,px,np.minimum(H-2,np.maximum(uu,y1)+max(.8*ft,8)),np.minimum(H-1.,ry(fw-45)),big,yb,.09/ft if dig is not None else 0)
    bx,by=refine(T2,px,bd,big); o['bed']=(bx,by); bb=np.interp(px,bx,by); S3=damp(damp(S,ux,uy,lw,.0),bx,by,lw,.0); S3c=damp(damp(Sc,ux,uy,lw+1,.0),bx,by,lw+1,.0)
    lo=np.maximum(uu+2,ry(fw+5)); hi=np.maximum(np.minimum(bb-max(.4*ft,5),ry(fw-mx)),lo+1); ch=[]; Z,Zc=S3,S3c
    for _ in range(3):
        c_=trace(Z,Zc,px,lo,hi,tol,y1,.0008 if P2 else .0004,.6 if P2 else .35); ch.append(c_); Z=damp(Z,px,c_,lw,.12); Zc=damp(Zc,px,c_,lw+1,.12)
    ch=np.sort(np.array(ch),0); one=ch[0]
    for k_,c_ in zip(('1','2','10'),ch): o[k_]=refine(S3,px,c_,tol)
    C1=np.maximum(O,(U>.9)*.6); G=np.arange(int(np.ceil(px[0])),int(px[-1])+1); cc=[]                # range of the printed data: at least two of the lines must show ink that is not grid
    for k_ in ('0.2','bed','1','2','10'): g_,c=cover(O*(LN>150) if k_ in ('0.2','bed') else O,*o[k_]); cc.append(np.interp(G,g_,nd.uniform_filter1d(c.astype('f4'),101,mode='constant'))>(.42 if k_ in ('0.2','bed') else .36))
    ok=nd.binary_closing(np.pad(((np.array(cc).sum(0)>=2)&(cc[0]|cc[1])) if lim is None else np.ones(len(G),bool),400),np.ones(500))[400:-400]; lb,nn=nd.label(ok); rng=(0,0)
    if nn: k_=np.bincount(lb[lb>0]).argmax(); w=np.where(lb==k_)[0] if not blk.any() else np.where(lb>0)[0]; rng=(int(G[w[0]])+(0 if w[0]==0 else 0),int(G[w[-1]]))
    # exact ends: last column where any solid line has ink
    if nn and lim is None:
        g_,c=cover(O,*o['0.2']); g2,c2=cover(O,*o['bed']); c=np.interp(G,g_,c)+np.interp(G,g2,c2); z=np.where((c>0)&(G>=rng[0]-12)&(G<=rng[1]+12))[0]
        if len(z): rng=(int(G[z[0]]),int(G[z[-1]]))
        ls=(x0+rng[0]/(W-1)*(x1-x0),x0+rng[1]/(W-1)*(x1-x0))
        if (rng[0]-px[0]>25 or px[-1]-rng[1]>25) and rng[1]-rng[0]>60: return run(n,part,ls)
    if not P2: return run(n,part,lim or (x0+px[0]/(W-1)*(x1-x0),x0+px[-1]/(W-1)*(x1-x0)),(x0+o['1'][0]/(W-1)*(x1-x0),inv(o['1'][1])))
    bv=nd.binary_dilation(blk,iterations=16) if blk.any() else None; res={'name':n+(part or ''),'x0':x0,'x1':x1,'ytop':yt,'ystep':a['ystep'],'rng':[x0+v/(W-1)*(x1-x0) for v in rng],'reaches':rs,'lines':{}}
    e=inv(one)-dg_; y1=ry(dg_); M=(px>=rng[0])&(px<=rng[1]); res['d1']=[round(float(np.median(e[M])),2),round(float(abs(e[M]).max()),2)] if M.any() else None
    if dig is not None and M.any(): kk=B[(B[:,0]>=res['rng'][0])&(B[:,0]<=res['rng'][1])]; d=inv(np.interp((kk[:,0]-x0)/(x1-x0)*(W-1),bx,by))-kk[:,1] if len(kk) else np.zeros(1); res['dbed']=[round(float(np.median(d)),2),round(float(abs(d).max()),2)]
    for k,(x,y) in o.items():
        G,c=cover(C1,x,y); u=(G>=rng[0])&(G<=rng[1]); cs=nd.uniform_filter1d(c.astype('f4'),181,mode='nearest'); weak=float((cs[u]<.42).mean()) if u.any() else 1.; hid=None
        if bv is not None: q=bv[np.clip(np.round(np.interp(G,x,y)).astype(int),0,H-1),G]; hid=[(x0+G[s.start]/(W-1)*(x1-x0),x0+G[s.stop-1]/(W-1)*(x1-x0)) for s, in nd.find_objects(nd.label(q)[0])]
        res['lines'][k]=dict(st=[round(float(x0+v/(W-1)*(x1-x0)),1) for v in x],el=[round(float(v),2) for v in inv(y)],ink=round(float(c[u].mean()),2) if u.any() else 0,weak=round(weak,2),hid=hid)
    im=Image.fromarray((255*(1-.75*I.clip(0,1))).astype('uint8')).convert('RGB'); d=ImageDraw.Draw(im)
    for k,cl in (('bed',(150,90,0)),('10',(200,0,200)),('2',(0,150,0)),('0.2',(255,0,0)),('1',(0,170,255))):
        x,y=o[k]; q=[(X,Y) for X,Y in zip(x,y)]; d.line(q,fill=cl,width=5 if k!='1' else 4); [d.ellipse((X-7,Y-7,X+7,Y+7),outline=cl,width=2) for X,Y in q]
    d.line(list(zip(px,y1)),fill=(0,0,200),width=1); [d.line((v,0,v,H),fill=(255,140,0),width=3) for v in rng]; im.save(P+rf'\ov\{n}{part or ""}.png'); return res
if __name__=='__main__':
    os.makedirs(P+r'\ov',exist_ok=True); 
    if sys.argv[1].isdigit(): i,m=int(sys.argv[1]),int(sys.argv[2]); L=sorted(A)[i::m]
    else: i,L='x',sys.argv[1:]
    out=[]
    for n in L:
        for part in (('a','b') if n in SPLIT else (None,)):
            t=time.time()
            try: r=run(n,part); out.append(r); print(r['name'],'%.0fs'%(time.time()-t),'1%',r['d1'],'bed',r.get('dbed'),{k:(v['ink'],v['weak']) for k,v in r['lines'].items()},flush=True)
            except Exception as e: import traceback; print('FAIL',n,part,repr(e),traceback.format_exc()[-300:],flush=True)
    json.dump(out,open(P+rf'\tr_{i}.json' if i!='x' or len(L)>1 else P+rf'\trx_{L[0]}.json','w'))