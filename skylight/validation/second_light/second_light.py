#!/usr/bin/env python3
"""How much of the study box (52-55N 25-31E) was seen under a second, different light, and which further images
would add it. Needs numpy, pandas, ephem.  second_light.py <release data folder> <out.csv>
Different light = sun azimuth differs by 30 deg or more, or incidence by 8 deg or more. Footprints are taken as
north-south rectangles from image centre, lines, samples and resolution, so the shares are rough: by the
tiles that were really made, the share after the run is 81 to 91 percent (check_validation.py), not 90.
Images are added one by one, each time the one that adds most ground (a little preference for incidence < 62)."""
import os,sys,math,numpy as np,pandas as pd
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','injection'))
from inject import sun
D=sys.argv[1]+'/'
q=pd.read_csv(D+'images_qualifying_489.csv');im=pd.read_csv(D+'images.csv');t=pd.read_csv(D+'tiles_scanned.csv')
ln=[c for c in q if 'line' in c and 'sample' not in c][0];sm=[c for c in q if 'sample' in c][0];la0=[c for c in q if 'lat' in c][0];lo0=[c for c in q if 'lon' in c][0]
LA=np.arange(52.0125,55,.025);LO=np.arange(25.02,31,.04);gla,glo=np.meshgrid(LA,LO,indexing='ij');w=np.cos(np.radians(gla))
R=1737.4*math.pi/180
def cover(r,head=0.):
    y=(gla-r[la0])*R;x=(glo-r[lo0])*R*np.cos(np.radians(gla));h=math.radians(head)
    u=x*math.cos(h)-y*math.sin(h);v=x*math.sin(h)+y*math.cos(h)
    return (abs(u)<r[sm]*r.resolution_m/2000)&(abs(v)<r[ln]*r.resolution_m/2000)
box=set(im[im.run=='east'].edr_product_id)
# tile-based coverage per east image, fit heading
def tc(i):
    m=np.zeros(gla.shape,bool)
    for r in t[(t.image_id==i)&(t.valid_frac>=.5)].itertuples(): m|=(gla>=r.lat_min)&(gla<=r.lat_max)&(glo>=r.lon_min)&(glo<=r.lon_max)
    return m
key='edr_product_id' if 'edr_product_id' in q else q.columns[0]
qq=q.set_index(key);have=[i for i in box if i in qq.index];print(len(have))
best=[]
for h in np.arange(-10,11,2): 
    s=[(lambda a,b:(a&b).sum()/max((a|b).sum(),1))(cover(qq.loc[i],h),tc(i)) for i in have[:20]];best.append((np.mean(s),h))
print(max(best)); H=max(best)[1]
az={};inc={};C={}
for i,r in qq.iterrows(): inc[i],az[i]=sun(str(r.start_time),r[la0],r[lo0]) if 'start_time' in q else (r.incidence_deg,None);C[i]=cover(r,H)
W=w.sum();base={i:C[i] for i in have};n=sum(base.values());print('box: views 1,2,3+',[round((w*((n==k) if k<3 else n>=3)).sum()/W,3) for k in(0,1,2,3)])
def diff(i,j): return abs((az[i]-az[j]+180)%360-180)>=30 or abs(inc[i]-inc[j])>=8
def lit2(sel):
    m=np.zeros(gla.shape,bool);L=list(sel)
    for a in range(len(L)):
        for b in range(a): 
            if diff(L[a],L[b]): m|=C[L[a]]&C[L[b]]
    return m
cur=lit2(have);allm=lit2(list(qq.index)) ;print('different light now',round((w*cur).sum()/W,3),'possible with all 489',round((w*allm).sum()/W,3),'any second image possible',round((w*(sum(C.values())>=2)).sum()/W,3))
share=[];sel=list(have);rest=[i for i in qq.index if i not in box];k=0
gain_m={i:np.logical_or.reduce([C[i]&C[j] for j in sel if diff(i,j)] or [np.zeros(gla.shape,bool)]) for i in rest}
for step in range(80):
    g={i:(w*(gain_m[i]&~cur)).sum()/W for i in rest};b=max(g,key=lambda i:g[i]*(1 if inc[i]<62 else .8))
    if g[b]<.002: break
    cur|=gain_m[b];share.append(round((w*cur).sum()/W,3));rest.remove(b);sel.append(b);k+=1
    for i in rest:
        if diff(i,b): gain_m[i]|=C[i]&C[b]
    if k%5==0: print(k,round((w*cur).sum()/W,3),end=' | ')
print('\nend',k,round((w*cur).sum()/W,3),'mean inc of new',np.mean([inc[i] for i in sel[len(have):]]))

new=sel[len(have):];o=qq.loc[new].reset_index();o['box_share_with_two_lights']=share;o['est_bytes']=(o.est_edr_mb*1e6).astype(int)
rate=lambda i:.16 if i<59 else .49 if i<62 else .69 if i<66 else 1.35   # false skylight-class detections per 1000 km2 of image, by incidence, counted in the 253 survey images (above 66 deg without the pair M1159983712LE/RE)
o['expected_detections']=[round(rate(r.incidence_deg)*r.footprint_km2/1000,3) for r in o.itertuples()]
o=o[['edr_product_id','edr_url','est_bytes','resolution_m','incidence_deg','emission_deg','start_time','footprint_km2','box_share_with_two_lights','expected_detections']];o.to_csv(sys.argv[2],index=False)
for n in (10,20,35,50): print(n,'images: share',share[n-1],'expected new skylight-class detections',round(o.expected_detections[:n].sum(),1),'GB',round(o.est_bytes[:n].sum()/1e9,1))
