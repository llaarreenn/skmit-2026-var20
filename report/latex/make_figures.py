#!/usr/bin/env python3
"""Графики по сохранённым полям и временам solve() на IBM Polus."""
from pathlib import Path
from statistics import median
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.colors import Normalize
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

root = Path(__file__).resolve().parent
fig = root/'figures'
times = json.loads((root/'data/times.json').read_text())
fields = np.load(root/'data/fields.npz')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
                     'legend.fontsize':9,'pdf.fonttype':42,'savefig.bbox':'tight',
                     'grid.alpha':.24,'grid.linewidth':.6,'axes.axisbelow':True})
blue, orange, green, gray = '#23647b', '#bc6826', '#39775d', '#808080'
def fmt(v, digits=2):
    return f'{v:.{digits}f}'.replace('.',',')
def ticks(v, pos):
    return f'{v:g}'.replace('.',',').replace('-','−')
def save(f,name,dpi=240):
    f.savefig(fig/(name+'.pdf'),dpi=dpi,pad_inches=.045)
    plt.close(f)
def time(key):
    return median(times[key])
def base(m):
    return time(f'seq_{m}_1')

# Обе оси построены по медианам. Усы показывают границы трёх измерений времени.
for mode in ('omp','mpi','hyb'):
    f,(ax,at)=plt.subplots(1,2,figsize=(8.4,3.33),layout='constrained')
    for m,n,P,col,mk in [(400,600,2,blue,'o'),(800,1200,4,orange,'s')]:
        ks=np.array([1,2,4,8]) if mode=='hyb' else P*np.array([1,2,4,8])
        if mode=='mpi' and m==800: ks=ks[:-1]
        keys=[f'hyb_{m}_{P}_{k}' if mode=='hyb' else f'{mode}_{m}_{k}' for k in ks]
        t=np.array([time(key) for key in keys])
        bounds=np.array([[min(times[k]) for k in keys],[max(times[k]) for k in keys]])
        label=f'{m}×{n}'+(f', P = {P}' if mode=='hyb' else '')
        ax.plot(ks,base(m)/t,mk+'-',lw=1.65,color=col,label=label,ms=5)
        at.errorbar(ks,t,yerr=np.abs(bounds-t),fmt=mk+'-',lw=1.65,ms=5,color=col,capsize=3)
    if mode=='mpi':
        for k,mk,c,desc in [('mpi_800_32','D',orange,'C2+C3'),('mpi_800_32_smt','^',green,'C2, SMT')]:
            t=time(k)
            ax.plot(32,base(800)/t,mk,color=c,label='32, '+desc,ms=6)
            at.errorbar(32,t,yerr=[[t-min(times[k])],[max(times[k])-t]],fmt=mk,color=c,capsize=3,ms=6)
    if mode!='hyb':
        ax.plot([0,32],[0,32],'--',color=gray,lw=1)
    ticks_x=[1,2,4,8] if mode=='hyb' else [2,4,8,16,32]
    label_x={'mpi':'Число процессов $P$','omp':'Число нитей $t$','hyb':'Нитей на процесс $t$'}[mode]
    for axis,lab in [(ax,'Ускорение относительно Seq'),(at,'Время решения, с')]:
        axis.set(xlabel=label_x,ylabel=lab,xticks=ticks_x,xlim=(0,ticks_x[-1]*1.07))
        axis.set_ylim(bottom=0);axis.grid(True)
        axis.yaxis.set_major_formatter(FuncFormatter(ticks))
    if mode=='mpi':
        at.set_xlim(0,35)
        at.annotate('C2',xy=(32,time('mpi_800_32_smt')),xytext=(25,11),
                    color=green,fontsize=9,arrowprops=dict(arrowstyle='-',color=green))
        at.annotate('C2+C3',xy=(32,time('mpi_800_32')),xytext=(19,1.4),
                    color=orange,fontsize=9,arrowprops=dict(arrowstyle='-',color=orange))
    ax.legend(loc='upper left',frameon=False,fontsize=8.5)
    save(f,mode+'_scaling')

# Максимальное число нитей или процессов основной серии на каждой сетке.
f,axes=plt.subplots(1,2,figsize=(8.6,3.2),layout='constrained')
for ax,m,n,p in zip(axes,[400,800],[600,1200],[2,4]):
    k=8*p
    names=['Seq',f'OpenMP, {k}',f'MPI, {k}',f'MPI+OpenMP, {p}×8']
    keys=[f'seq_{m}_1',f'omp_{m}_{k}',f'mpi_{m}_{k}',f'hyb_{m}_{p}_8']
    vals=[base(m)/time(key) for key in keys]
    ax.barh([3,2,1,0],vals,height=.52,color=[gray,blue,orange,green])
    for y,v in zip([3,2,1,0],vals):
        ax.text(v+.45,y,fmt(v),va='center',fontsize=9.5)
    ax.set(title=f'{m}×{n}',yticks=[3,2,1,0],yticklabels=names,xlim=(0,35),
           xlabel='Ускорение относительно Seq',xticks=[0,10,20,30])
    ax.tick_params(axis='y',length=0,labelsize=9)
    ax.grid(axis='x');ax.spines[['right','top']].set_visible(False)
save(f,'comparison')

# Маска строго внутренних узлов исходной области.
x=np.linspace(-1,1,1501)
y=np.where(abs(x)<1/np.sqrt(5),2-np.sqrt(np.maximum(0,1-x*x)),2-2*abs(x))
mask=fields['mask']
lo,hi=fields['seq'][mask].min(),fields['seq'][mask].max()
for key,cmap,zlabel in [('seq','viridis','$u_h$'),('mpi_error','magma',r'$|w_{\mathrm{MPI}}-w_{\mathrm{Seq}}|\cdot 10^{12}$')]:
    v=fields[key] if key=='seq' else abs(fields[key])*1e12
    f,ax=plt.subplots(figsize=(7.1,3.7),layout='constrained')
    im=ax.pcolormesh(fields['x'],fields['y'],np.ma.array(v,mask=~mask),shading='nearest',cmap=cmap,rasterized=True)
    ax.plot(x,y,color='#444444',lw=.65);ax.plot([-1,1],[0,0],color='#444444',lw=.65)
    ax.set(xlabel='$x$',ylabel='$y$',xlim=(-1.02,1.02),ylim=(-.02,1.15),aspect='equal',
           xticks=np.linspace(-1,1,9),yticks=np.linspace(0,1,6))
    ax.xaxis.set_major_formatter(FuncFormatter(ticks));ax.yaxis.set_major_formatter(FuncFormatter(ticks))
    f.colorbar(im,ax=ax,pad=.022,shrink=.96,label=zlabel,format=FuncFormatter(ticks))
    save(f,key)

# Поле первого запуска 4×8. Шаг прореживания при сохранении рисунка — 2 по i и 4 по j.
X,Y=np.meshgrid(fields['x'][::2],fields['y'][::4])
Z=np.where(mask[::4,::2],fields['hybrid'],np.nan)
xyz=np.stack([X,Y,Z],axis=-1)
quad=np.stack([xyz[:-1,:-1],xyz[:-1,1:],xyz[1:,1:],xyz[1:,:-1]],axis=2).reshape(-1,4,3)
quad=quad[np.isfinite(quad).all(axis=(1,2))]
f=plt.figure(figsize=(7.2,4.35))
ax=f.add_axes([.01,.07,.8,.93],projection='3d',computed_zorder=False)
norm=Normalize(vmin=lo,vmax=hi)
cmap=plt.get_cmap('viridis')
surf=Poly3DCollection(quad,facecolors=cmap(norm(quad[:,:,2].mean(axis=1))),
                      edgecolors='none',antialiased=False,linewidths=0,rasterized=True,zorder=4)
ax.add_collection3d(surf)
z0=float(lo)-.14
ax.plot(x,y,np.full_like(x,z0),color='#555555',lw=1,zorder=2)
ax.plot([-1,1],[0,0],[z0,z0],color='#555555',lw=1,zorder=2)
ax.set(xlabel='$x$',ylabel='$y$',zlabel='$u_h$',xlim=(-1.05,1.05),ylim=(-.03,1.15),
       zlim=(z0,1.05),xticks=[-1,-.5,0,.5,1],yticks=[0,.5,1],zticks=[-.5,0,.5,1])
for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
    axis.set_major_formatter(FuncFormatter(ticks))
ax.set_box_aspect((2.08,1.18,1.35),zoom=1.03)
ax.view_init(elev=38,azim=-128)
cax=f.add_axes([.79,.23,.024,.59])
f.colorbar(matplotlib.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,format=FuncFormatter(ticks),label='$u_h(x,y)$')
save(f,'hybrid_surface',300)
