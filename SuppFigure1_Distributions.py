import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"]="Arial"
mi=pd.read_pickle("mi_long_v2.pkl"); d=mi[mi._imputation_id==1]
nt=d.natural_teeth.round().astype(int); im=d.dental_implant_count.round().astype(int); fd=d.functional_dentition.round().astype(int)
fig,ax=plt.subplots(1,3,figsize=(15.8,6.3))
for a,x,c,t,mx,ticks in [(ax[0],nt,"#3465A4","Natural teeth",32,[0,5,10,15,20,25,30,32]),(ax[1],im,"#4E9A06","Implant-supported restorations",27,[0,5,10,15,20,25]),(ax[2],fd,"#CC0000","Functional dentition",32,[0,5,10,15,20,25,30,32])]:
    a.bar(np.arange(mx+1),np.bincount(x,minlength=mx+1)[:mx+1],width=1.0,color=c,edgecolor="white",linewidth=0.6)
    a.set_title(t,fontsize=17,pad=12); a.set_xlabel("Count",fontsize=15); a.set_xticks(ticks); a.tick_params(labelsize=13)
    a.spines[["top","right"]].set_visible(False); a.set_xlim(-1.5,mx+1.5)
ax[0].set_ylabel("Participants",fontsize=15)
fig.suptitle(f"Distribution of Baseline Dentition Measures (N = {len(d):,})",fontsize=19,y=0.99)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig("SuppFigure1_distributions.png",dpi=300,facecolor="white"); fig.savefig("SuppFigure1_distributions.tiff",dpi=600,facecolor="white",pil_kwargs={"compression":"tiff_lzw"})
print(nt.describe(), im.max(), fd.max())
