# Station numbering by county, using only the published cross-sections (types 1000 and 1010; 1020 are extra mapping lines).
import release_config as C51
import pickle,collections,glob,numpy as np
from osgeo import ogr,gdal
gdal.PushErrorHandler('CPLQuietErrorHandler')
T={}
for p in glob.glob((C51.RAW + r'\FIS_FIRM\*\*.gdb')):
    d=ogr.Open(p); L=d.GetLayerByName('V_E_HYDRACROSSSECTION') or d.GetLayerByName('V_P_HYDRACROSSSECTION')
    for f in L: T[f.GetField('XSECTID')]=(f.GetField('XS_LN_TYP'),f.GetField('XSNAME'),f.GetField('PROF_XS_TEXT'))
S=C51.PROFILES; N={'021':'Buncombe','089':'Henderson','175':'Transylvania','115':'Madison','099':'Jackson','113':'Macon',None:'Haywood'}
pickle.dump(T,open(S+r'\xs_types.pkl','wb')); C=collections.Counter(); kinds=collections.Counter(); bad=[]; cross=[]
for b in 'FrenchBroad Nolichucky Pigeon TuckasegeeOconaluftee WataugaElk LittleTennessee'.split():
    for P in pickle.load(open(S+f'\\{b}.pkl','rb')):
        if P['mapped'] is None or not np.any(P['mapped']): continue
        X=[]
        for x in P['xs']:
            t=T.get(x['xsid'],(x['typ'],x['xsname'],''))[0]; kinds[b,t]+=1
            if x['stn'] is None or float(x['stn'])<-1000 or t=='1020': continue
            X.append((x['s'],float(x['stn']),N.get(x['county'],x['county']),x['wtr']))
        X.sort(); C['mapped streams']+=1
        if len(X)<2: C['fewer than 2 published']+=1; bad.append((b,P['id'],len(P['xs']),len(X))); continue
        seg=[[X[0]]]
        for a,c in zip(X,X[1:]):
            if abs((c[1]-a[1])-(c[0]-a[0]))>500+0.15*(c[0]-a[0]): seg.append([])
            seg[-1].append(c)
        K=len({x[2] for x in X}); C['one county' if K==1 else 'several counties']+=1; C['one numbering' if len(seg)==1 else 'numbering breaks']+=1; C['several counties, one numbering']+=(K>1 and len(seg)==1)
        if K>1 or len(seg)>1: cross.append((b,P['id'],K,[(sorted({z[2] for z in q}),sorted({str(z[3]) for z in q}),len(q),round(q[0][0]),round(q[-1][0]),round(q[0][1]),round(q[-1][1])) for q in seg]))
print(dict(C)); print(kinds); print('few',bad)
for x in cross: print(*x[:3],len(x[3]),'numbering pieces'); [print('    ',q) for q in x[3][:9]]