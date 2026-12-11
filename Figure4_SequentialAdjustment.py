import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"]="Arial"
R=json.load(open("allres.json"))
def fp(p): return "<0.001" if p<0.001 else f"{p:.3f}"
b1=R["T3|1"]["b"]
rows=[("Model 1","Demographic","Age, sex, study center, cohort start year","1"),
      ("Model 2","+ Socioeconomic, behavioral","Education, income, smoking, alcohol","2"),
      ("Model 3","+ Weight loss, nutrition","CHS weight loss, BMI, MNA-SF","3"),
      ("Model 4","+ Cognition","MMSE-KC score","4"),
      ("Model 5","+ Systemic disease burden","Diagnosed disease count","5"),
      ("Model 6A","+ Frailty and reserve","Frailty count and 4-marker reserve count","6A"),
      ("Model 6B","Frailty only","Frailty count, reserve omitted","6B"),
      ("Model 6C","Laboratory reserve only","Reserve count, frailty omitted","6C")]
BL="#1F5FBF"
from matplotlib.patches import FancyBboxPatch, Circle, RegularPolygon
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patheffects as pe
SIG=("#C8102E","#C8102E","#C8102E")   # dark, mid, light (significant)
GR=("#14874D","#14874D","#14874D")    # green (branch models)
def bar3d(ax,xl,xr,y,cols,h=1.6):
    c=cols[0]
    ax.plot([xl,xr],[y,y],color=c,lw=3.6,solid_capstyle="butt",zorder=3)
    for e in (xl,xr): ax.plot([e,e],[y-h/2,y+h/2],color=c,lw=3.0,zorder=3)
def point3d(ax,x,y,cols,square=False):
    dark,mid,light=cols
    if square:
        ax.plot(x,y,"s",ms=12,mfc="white",mec=dark,mew=3.0,zorder=7)
    else:
        ax.plot(x,y,"o",ms=13,mfc="white",mec=dark,mew=3.0,zorder=7)
fig=plt.figure(figsize=(15.5,7.0)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
x0,x1=45.5,66.5; lo,hi=np.log(1.0),np.log(1.9)
X=lambda h: x0+(np.log(h)-lo)/(hi-lo)*(x1-x0)
top=90.5; step=8.6
ax.text(1,top+2.2,"Adjustment model and domain added",fontsize=13,fontweight="bold",va="center")
for xx,t in [(74.5,"HR (95% CI)"),(84.5,"P value"),(92.5,"β attenuation")]: ax.text(xx,top+2.2,t,fontsize=13,fontweight="bold",ha="center",va="center")
ax.plot([0.5,99.5],[top,top],color="black",lw=1.2)
ys=[]; seq=[]
for i,(m,dom,sub,k) in enumerate(rows):
    y=top-5.2-i*step; ys.append(y); r=R[f"T3|{k}"]
    ax.text(1,y,m,fontsize=12.5,fontweight="bold",va="center")
    ax.text(16,y+1.4,dom,fontsize=12.5,va="center"); ax.text(16,y-1.6,sub,fontsize=10.2,style="italic",color="black",va="center")
    cols=GR if k in ("6B","6C") else SIG
    bar3d(ax,X(r["lo"]),X(r["hi"]),y,cols)
    point3d(ax,X(r["hr"]),y,cols,square=k in ("6B","6C"))
    if k not in ("6B","6C"): seq.append((X(r["hr"]),y))
    ax.text(74.5,y,f"{r['hr']:.2f} ({r['lo']:.2f}–{r['hi']:.2f})",fontsize=12.5,ha="center",va="center",color="black")
    ax.text(84.5,y,fp(r["p"]),fontsize=12.5,ha="center",va="center")
    att="Reference" if k=="1" else f"{(b1-r['b'])/b1*100:.1f}%"
    ax.text(92.5,y,att,fontsize=12.5,ha="center",va="center")
ysep=(ys[5]+ys[6])/2; ax.plot([0.5,99.5],[ysep,ysep],color="#BBBBBB",lw=0.8)
ybot=ys[-1]-4.6; ax.plot([0.5,99.5],[ybot,ybot],color="black",lw=1.2)
ax.plot([X(1.0)]*2,[ybot,top-1],color="#555555",lw=0.9,ls=(0,(3,3)))
ax.plot([X(1.0),X(1.9)],[ybot-0.1]*2,color="black",lw=0.8)
for t in [1.0,1.2,1.4,1.6,1.8]:
    ax.plot([X(t)]*2,[ybot-0.1,ybot-1.0],color="black",lw=0.8); ax.text(X(t),ybot-3.0,f"{t:.1f}",fontsize=12,ha="center",va="center")
ax.text((x0+x1)/2,ybot-7.0,"Hazard ratio (95% CI), log scale",fontsize=13,ha="center",va="center")
ly=ybot-12.5
bar3d(ax,30,36,ly,SIG); point3d(ax,33,ly,SIG); ax.text(37.2,ly,"Sequential model (Models 1–6A)",fontsize=12,va="center")
bar3d(ax,58,64,ly,GR); point3d(ax,61,ly,GR,square=True); ax.text(65.2,ly,"Branch model fitted on Model 5 (6B, 6C)",fontsize=12,va="center")
fig.savefig("Figure4_sequential_adjustment.png",dpi=300,facecolor="white"); fig.savefig("Figure4_sequential_adjustment.tiff",dpi=900,facecolor="white",pil_kwargs={"compression":"tiff_lzw"})
