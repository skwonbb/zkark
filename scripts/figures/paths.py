import json,sys,numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
from shapely.geometry import LineString, Polygon, box, Point
from shapely.ops import nearest_points, unary_union, polylabel
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle
F = figstyle.apply(0.9 * figstyle.TXT / 13.2)
fl=["fw_63min_52bdbc","fw_20min_a2a9d9","p_f4b8f781","mc_4min_e021c8","mc_3min_abf090","f_49c36b77"]
nm=["FW1","FW2","FW3","MC1","MC2","MC3"]
ZF,ZE='#f6d4d1','#b2382f'
PC='#1f5fa8'
def patch(geom,**kw):
    verts,codes=[],[]
    for g in getattr(geom,'geoms',[geom]):
        if g.is_empty or g.geom_type!='Polygon': continue
        for ring in [g.exterior,*g.interiors]:
            c=np.array(ring.coords); verts+=list(c); codes+=[MPath.MOVETO]+[MPath.LINETO]*(len(c)-2)+[MPath.CLOSEPOLY]
    return PathPatch(MPath(verts,codes),**kw) if verts else None
PL=[]
fig,ax=plt.subplots(2,3,figsize=(13,6.4))
fig.subplots_adjust(left=.05,right=.995,bottom=.10,top=.99,wspace=.24,hspace=.5)
for i,f in enumerate(fl):
    a=ax.flat[i]
    d=json.load(open(f"data/sessions/{f}_k8.json")); s=max(d["sessions"],key=lambda s:len(s["rest"]))
    P=np.array([[s["s0"][1],s["s0"][2]]]+[[r[1],r[2]] for r in s["rest"]])/65536
    X,Y=P[:,1]-P[0,1],P[:,0]-P[0,0]; path=LineString(np.c_[X,Y])
    k=d['k']; q0=np.array(s['s0'][1:3],float); R_=np.array(s['rest'],float); arcs=[]
    for j,(th,ph,Lj,sig) in enumerate(s['arcs']):
        th/=65536; ph/=65536; sg=np.linspace(0,Lj,40); x=ph*sg/Lj if Lj else 0*sg
        A=np.where(abs(x)<1e-12,1.0,np.sin(x)/np.where(x==0,1,x)); B=np.where(abs(x)<1e-12,x/2,(1-np.cos(x))/np.where(x==0,1,x))
        Q=q0+np.c_[sg*(np.cos(th)*A-np.sin(th)*B), sg*(np.sin(th)*A+np.cos(th)*B)]
        Q=Q/65536; arcs.append(LineString(np.c_[Q[:,1]-P[0,1],Q[:,0]-P[0,0]]))
        q0=R_[min((j+1)*k,len(R_))-1,1:3]

    g=json.load(open(f"data/policies/{f}_pol.json"))
    polys=[]
    for z in g["zones"]:
        V=np.array(z["verts"])/65536; V=np.c_[V[:,1]-P[0,1],V[:,0]-P[0,0]]; polys.append(Polygon(V))
    def draw(ax_,lw,zlw):
        for G in polys:
            W=np.array(G.exterior.coords); ax_.fill(W[:,0],W[:,1],facecolor=ZF,edgecolor=ZE,lw=zlw)
        ax_.plot(X,Y,'-',color=PC,lw=lw)
    draw(a,.6,.9)
    a.set_aspect('equal',adjustable='datalim'); PL.append((a, f"({'abcdef'[i]}) {nm[i]}"))
    a.set_xlabel("East (m)")
    if i % 3 == 0: a.set_ylabel("North (m)")
    ext=max(np.ptp(X),np.ptp(Y)); keep=[path.envelope]
    for G in polys:
        q,_=nearest_points(G,path); keep.append(G.intersection(q.buffer(max(0.2*ext,60))))
    x0,y0,x1,y1=unary_union(keep).bounds; pad=0.04*max(x1-x0,y1-y0)
    a.set_xlim(x0-pad,x1+pad); a.set_ylim(y0-pad,y1+pad); a.apply_aspect()
    xl,yl=a.get_xlim(),a.get_ylim(); W_,H_=xl[1]-xl[0],yl[1]-yl[0]
    vw=box(*xl[:1],*yl[:1],*xl[1:],*yl[1:]) if False else box(xl[0],yl[0],xl[1],yl[1])
    pz,pp=nearest_points(polys[0],path)
    sw,sh=0.26,0.40
    sh=sw*W_/H_;
    grid=[(x,y) for x in np.linspace(0.01,0.99-sw,9) for y in np.linspace(0.01,0.99-sh,7)]
    def rect(c): return box(xl[0]+c[0]*W_,yl[0]+c[1]*H_,xl[0]+(c[0]+sw)*W_,yl[0]+(c[1]+sh)*H_)
    def cost(c):
        r=rect(c).buffer(0.02*W_)
        return 30*path.intersection(r).length/path.length + 100*r.contains(pp) + 0.2*np.hypot(r.centroid.x-pp.x,r.centroid.y-pp.y)/W_
    c=min(grid,key=cost); R=rect(c)
    ins=a.inset_axes([c[0],c[1],sw,sh]); rr=9
    win=box(pp.x-2*rr,pp.y-2*rr,pp.x+2*rr,pp.y+2*rr)
    near=[A_ for A_ in arcs if A_.intersects(win)]
    pt=patch(unary_union([A_.buffer(1.0) for A_ in near]).intersection(win),facecolor=PC,alpha=.22,lw=0)
    if pt: ins.add_patch(pt)
    for G in polys:
        W=np.array(G.exterior.coords); ins.fill(W[:,0],W[:,1],facecolor=ZF,edgecolor=ZE,lw=1.1)
    for A_ in near:
        c_=np.array(A_.coords); ins.plot(c_[:,0],c_[:,1],'-',color=PC,lw=1.0)
    m_=(abs(X-pp.x)<2*rr)&(abs(Y-pp.y)<2*rr); ins.plot(X[m_],Y[m_],'o',ms=1.6,mfc='0.1',mec='none',alpha=.8)
    ins.plot([pz.x,pp.x],[pz.y,pp.y],'k--',lw=.8)
    ins.set_xlim(pp.x-rr,pp.x+rr); ins.set_ylim(pp.y-rr,pp.y+rr); ins.set_aspect('equal'); ins.set_xticks([]); ins.set_yticks([])
    a.indicate_inset_zoom(ins,edgecolor='0.3',lw=.7)
    lw_,lh_=0.20*W_,0.19*H_
    view_in=box(xl[0]+0.01*W_,yl[0]+0.01*H_,xl[1]-0.01*W_,yl[1]-0.01*H_)
    conn=unary_union([LineString([(x_,y_),(pp.x,pp.y)]) for x_,y_ in list(R.exterior.coords)[:4]]).buffer(0.008*W_)
    placed=[]
    for z,G in zip(g["zones"],polys):
        Av=G.intersection(vw); best=None
        x0_,y0_,x1_,y1_=Av.bounds
        for cx in np.linspace(x0_,x1_,45):
            for cy in np.linspace(y0_,y1_,45):
                r=box(cx-lw_/2,cy-lh_/2,cx+lw_/2,cy+lh_/2)
                sc=10*r.intersection(Av).area/r.area
                sc-=60*path.intersection(r).length/W_
                sc-=200*r.intersection(R.buffer(0.01*W_)).area/r.area
                sc-=30*r.intersection(conn).area/r.area
                sc-=100*(1-r.intersection(view_in).area/r.area)
                sc-=100*sum(r.intersection(q).area for q in placed)/r.area
                if best is None or sc>best[0]: best=(sc,cx,cy,r)
        placed.append(best[3]); L=Point(best[1],best[2])
        a.text(L.x,L.y,f"{z['kind']}\n$C$ = {z['C_target_m']:.0f} m",ha='center',va='center',fontsize=F['note'] * 0.82,
               color='#6e1c16',linespacing=1.15,
               bbox=dict(boxstyle='round,pad=0.2',fc='white',ec='none',alpha=0.6),clip_on=True)
for a_, t_ in PL: figstyle.panel_label(a_, t_, F['panel'], gap=3)
out=sys.argv[1]; plt.savefig(out,dpi=100,bbox_inches='tight'); print(out)
