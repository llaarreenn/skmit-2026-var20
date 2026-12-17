#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
fig=Path(__file__).resolve().parent/'figures'
fig.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'legend.fontsize':9,'pdf.fonttype':42,'savefig.bbox':'tight','axes.grid':False})
blue='#23647b'; orange='#c77b39'; gray='#777777'
x=np.linspace(-1,1,1801); xstar=1/np.sqrt(5)
y=np.where(abs(x)<xstar,2-np.sqrt(np.maximum(0,1-x*x)),2-2*abs(x))
def domain(ax,px,py,split=False):
    for a in range(px):
        for b in range(py):
            rank=a*py+b; x0=-1.1+2.2*a/px; y0=-.1+1.3*b/py
            c=orange if split and rank>=16 else blue
            ax.add_patch(Rectangle((x0,y0),2.2/px,1.3/py,facecolor=c,edgecolor='none',alpha=.085,zorder=0))
    ax.fill_between(x,0,y,color=blue,alpha=.13,zorder=1)
    for i in range(px+1):ax.plot([-1.1+2.2*i/px]*2,[-.1,1.2],c=gray,lw=.75,zorder=2)
    for j in range(py+1):ax.plot([-1.1,1.1],[-.1+1.3*j/py]*2,c=gray,lw=.75,zorder=2)
    ax.plot(x,y,c=blue,lw=1.6,zorder=3);ax.plot([-1,1],[0,0],c=blue,lw=1.6,zorder=3)
    for a in range(px):
        for b in range(py):
            r=a*py+b
            ax.text(-1.1+2.2*(a+.5)/px,-.1+1.3*(b+.5)/py,str(r),ha='center',va='center',fontsize=9 if split else 11,color='#24313a',bbox=dict(facecolor='white',edgecolor='none',alpha=.88,pad=.8),zorder=5)
    if split:ax.plot([0,0],[-.1,1.2],ls='--',c=orange,lw=2,zorder=4)
    ax.set(xlim=(-1.13,1.13),ylim=(-.13,1.23),xlabel='$x$',ylabel='$y$',xticks=[-1.1,0,1.1],yticks=[-.1,.55,1.2],aspect='equal')
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'.replace('.',',')))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'.replace('.',',')))
# Геометрические домены и диапазоны собственных узлов.
f,axs=plt.subplots(1,2,figsize=(9.6,3.2),layout='constrained')
for ax,px,py,t in [(axs[0],1,2,'2 процесса, 1×2'),(axs[1],2,2,'4 процесса, 2×2')]:
    domain(ax,px,py);ax.set_title(t)
    for artist in list(ax.texts):artist.remove()
    for a in range(px):
        for b in range(py):
            rank=a*py+b; i0=80*a//px; i1=min(80*(a+1)//px,79); j0=80*b//py; j1=min(80*(b+1)//py,79)
            label=f'Ранг {rank}  ({a}, {b})\n{i1-i0}×{j1-j0}\n$i={i0+1}..{i1}$, $j={j0+1}..{j1}$'
            ax.text(-1.1+2.2*(a+.5)/px,-.1+1.3*(b+.5)/py,label,ha='center',va='center',fontsize=9.0,linespacing=1.2,color='#24313a',bbox=dict(facecolor='white',edgecolor='none',alpha=.88,pad=1.5),zorder=5)
f.savefig(fig/'mpi_control_geometry.pdf');plt.close(f)
# Main geometry: rank layout with actual inter-node boundary, uniform physical axes.
f,ax=plt.subplots(figsize=(7.9,3.25),layout='constrained');domain(ax,4,8,True)
ax.set_xticks([-1.1,-.55,0,.55,1.1]);ax.set_title('800×1200, $P_x=4$, $P_y=8$')
ax.legend(handles=[Rectangle((0,0),1,1,fc=blue,alpha=.22,label='C2: ранги 0–15'),Rectangle((0,0),1,1,fc=orange,alpha=.22,label='C3: ранги 16–31'),Line2D([0],[0],color=orange,ls='--',lw=1.8,label='Межузловая граница')],loc='center left',bbox_to_anchor=(1.02,.5),framealpha=.95,fontsize=8.5)
f.savefig(fig/'mpi_rank_geometry.pdf');plt.close(f)
# Shared line and copies on the adjacent blocks, in global j coordinates.
f,ax=plt.subplots(figsize=(8.2,2.6),layout='constrained');ax.set_xlim(-.9,10.5);ax.set_ylim(-.5,4.7);ax.axis('off')
# Same global vertical coordinates in both local arrays. The dotted strips are ghosts.
for left,owner in [(1.0,0),(6.15,1)]:
    jrows=[38,39,40,41] if owner==0 else [40,41,42,43]
    # global j is shown with a common scale
    for j in jrows:
        yy=.35+(j-38)*.61;ghost=(j==41 if owner==0 else j==40)
        c=blue if j<=40 else orange
        ax.add_patch(Rectangle((left-.30,yy-.25),2.95,.50,fc=c,ec=c,alpha=.09 if ghost else .15,linestyle='--' if ghost else '-',lw=1.0))
        for i in range(4):ax.plot(left+.68*i,yy,'o',color=c,ms=5.6,mfc='white' if ghost else c,mew=1.2)
        ax.text(left+2.80,yy,f'$j={j}$',va='center',fontsize=8.5)
    ax.text(left+1.05,4.25,'Ранг '+str(owner)+(' (нижний)' if owner==0 else ' (верхний)'),ha='center',color=blue if owner==0 else orange,fontsize=10)
    ax.text(left+1.05,-.22,'Собственные: $1\\leq j\\leq40$' if owner==0 else 'Собственные: $41\\leq j\\leq79$',ha='center',fontsize=9)
# Строка j=40 передаётся от ранга 0 к рангу 1, строка j=41 — обратно.
y40=.35+2*.61;y41=.35+3*.61
ax.annotate('',xy=(5.85,y40),xytext=(4.3,y40),arrowprops=dict(arrowstyle='->',color=blue,lw=1.5))
ax.annotate('',xy=(4.3,y41),xytext=(5.85,y41),arrowprops=dict(arrowstyle='->',color=orange,lw=1.5))
ax.plot(.8,3.88,'o',color=gray,ms=5);ax.text(1.05,3.88,'собственный узел',va='center',fontsize=8.5)
ax.plot(6.0,3.88,'o',color=gray,mfc='white',ms=5);ax.text(6.25,3.88,'теневая копия',va='center',fontsize=8.5)
f.savefig(fig/'mpi_ownership.pdf');plt.close(f)

# Одна попытка PCG с обменами и проверкой шага.
f,ax=plt.subplots(figsize=(8.8,3.5),layout='constrained');ax.set_xlim(0,12);ax.set_ylim(0,6.25);ax.axis('off')
from matplotlib.patches import FancyBboxPatch
boxes=[(1.7,5.55,r'$z=\mathcal{D}^{-1}r$, $\rho=(r,z)_h$','Allreduce · 1 число'),(5.95,5.55,r'Обновить $p$ и найти $Ap$','Обмен рамки $p$'),(10.25,5.55,r'$(Ap,p)_h$, $\alpha$','Allreduce · 1 число'),(10.25,3.45,r'Пробные $\widetilde w$, $r$, шаг $s$',r'Обмен рамки $\widetilde w$'),(5.95,3.45,r'$\|s\|_E$, $\Delta J$','Allreduce · 2 числа'),(1.7,3.45,r'$\Delta J>0$?','Контроль шага'),(1.7,1.1,r'Принять $\widetilde w$',r'$0<\|s\|_E<\delta$ — стоп'),(5.95,1.1,r'Пересчитать $r=B-Aw$','Сброс направления'),(10.25,1.1,'Следующая попытка','PCG')]
for i,(xx,yy,title,sub) in enumerate(boxes):
    c=orange if i in [5,7] else blue
    ax.add_patch(FancyBboxPatch((xx-1.55,yy-.53),3.1,1.06,boxstyle='round,pad=.05,rounding_size=.09',fc=c,alpha=.10,ec='none'))
    ax.add_patch(FancyBboxPatch((xx-1.55,yy-.53),3.1,1.06,boxstyle='round,pad=.05,rounding_size=.09',fc='none',ec=c,lw=.95))
    ax.text(xx,yy+.14,title,ha='center',va='center',fontsize=9);ax.text(xx,yy-.20,sub,ha='center',va='center',fontsize=8,color=c)
def arrow(xy0,xy1):ax.annotate('',xy1,xy0,arrowprops=dict(arrowstyle='->',color='#555555',lw=1.1,shrinkA=1,shrinkB=1))
arrow((3.28,5.55),(4.37,5.55));arrow((7.53,5.55),(8.67,5.55));arrow((10.25,5.00),(10.25,4.00));arrow((8.67,3.45),(7.53,3.45));arrow((4.37,3.45),(3.28,3.45));arrow((1.7,2.9),(1.7,1.67));ax.text(1.92,2.25,'нет',fontsize=8,va='center');arrow((3.28,3.18),(4.7,1.67));ax.text(3.4,2.25,'да',fontsize=8,va='center')
arrow((7.53,1.1),(8.67,1.1));ax.plot([1.7,1.7,10.25],[.53,.15,.15],color='#555555',lw=1);arrow((10.25,.15),(10.25,.53));ax.text(5.9,.19,r'$\|s\|_E\geq\delta$',ha='center',va='bottom',fontsize=8,bbox=dict(fc='white',ec='none',pad=.5));
f.savefig(fig/'mpi_pcg_flow.pdf');plt.close(f)

# Область и пример полосы, пересечённой хордой.
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Polygon
fmt=FuncFormatter(lambda v,_:f'{v:g}'.replace('.',',').replace('-','−'))
f,ax=plt.subplots(figsize=(7.1,3.55),layout='constrained')
ax.add_patch(Rectangle((-1.1,-.1),2.2,1.3,fc='none',ec=gray,ls='--',lw=1.2,label=r'Прямоугольник $\Pi$'))
ax.plot([-1,0,1,-1],[0,2,0,0],color=orange,lw=1.5,label='Треугольник $ABC$')
ax.fill_between(x,0,y,fc=blue,alpha=.16)
ax.plot(x,y,color=blue,lw=2,label='Граница $D$')
ax.plot([-1,1],[0,0],color=blue,lw=2)
ax.text(0,.44,'$D$',ha='center',color=blue,fontsize=15)
for sx in [-xstar,xstar]:
    ax.plot([sx,sx],[0,2-2*xstar],ls=':',color=gray,lw=1)
    ax.plot(sx,2-2*xstar,'o',color=blue,ms=4)
    ax.text(sx*1.05,1.33,('$-1/\\sqrt{5}$' if sx<0 else '$1/\\sqrt{5}$'),ha='right' if sx<0 else 'left')
ax.text(-1.07,.11,'$A$');ax.text(.97,.11,'$B$');ax.text(.07,1.98,'$C$')
ax.set(aspect='equal',xlim=(-1.19,1.19),ylim=(-.2,2.14),xlabel='$x$',ylabel='$y$',xticks=np.arange(-1,1.1,.5),yticks=np.arange(0,2.1,.5))
ax.xaxis.set_major_formatter(fmt);ax.yaxis.set_major_formatter(fmt)
ax.legend(loc='center left',bbox_to_anchor=(1.03,.5),frameon=False)
f.savefig(fig/'domain.pdf');plt.close(f)

f,ax=plt.subplots(figsize=(6.3,2.5),layout='constrained')
ax.set_xlim(-.72,5.67);ax.set_ylim(-.5,2.49);ax.axis('off')
ax.add_patch(Rectangle((0,0),5,1.6,fc='none',ec='#404040',lw=1.1,zorder=3))
ax.add_patch(Polygon([(0,0),(0,.55),(3.5,1.6),(3.5,0)],fc=blue,alpha=.19))
ax.add_patch(Rectangle((3.5,0),1.5,1.6,fc=orange,alpha=.27))
ax.plot([0,5],[.55,2.05],color=blue,lw=1.6)
ax.plot([3.5,3.5],[0,1.6],'--',color=gray,lw=1)
ax.plot([0,3.5,5],[.55,1.6,2.05],'o',ms=4,color=blue)
ax.text(1.95,.45,'$S_1$',ha='center');ax.text(4.25,.78,'$S_2$',ha='center',va='center')
ax.text(1.65,1.18,'Хорда',ha='center',rotation=14,color=blue,fontsize=9)
for pos,s in [(0,'$0$'),(3.5,'$t_1$'),(5,'$\\ell$')]:ax.text(pos,-.13,s,ha='center',va='top')
for pos,s in [(.55,'$y_-$'),(1.6,'$y_{\\mathrm{top}}$'),(0,'$y_{\\mathrm{cut}}$')]:ax.text(-.1,pos,s,va='center',ha='right')
ax.text(5.1,2.05,'$y_+$',va='center')
f.savefig(fig/'cell_clip.pdf');plt.close(f)
# Local storage diagram: highlight a stencil centered at the rightmost own node.
f,ax=plt.subplots(figsize=(8.5,3.0),layout='constrained');ax.set_aspect('equal');ax.set_axis_off();ax.set_xlim(-1.7,10.6);ax.set_ylim(-.95,5.9)
nx,ny=5,4
ax.add_patch(Rectangle((-.35,-.35),nx+1.7,ny+1.7,fc=orange,ec=gray,alpha=.12));ax.add_patch(Rectangle((.5,.5),nx,ny,fc='#e1eef1',ec=blue,lw=1.3))
for j in range(ny+2):
    for i in range(nx+2):
        edge=i in (0,nx+1) or j in (0,ny+1);corner=i in (0,nx+1) and j in (0,ny+1)
        ax.plot(i,j,'o',ms=5.5,mec=gray if corner else orange if edge else blue,mfc='white' if corner else orange if edge else blue,mew=1,zorder=3)
ax.plot([4,6],[2,2],color='#444444',lw=1.3,zorder=2);ax.plot([5,5],[1,3],color='#444444',lw=1.3,zorder=2);ax.plot(5,2,'o',ms=8,mfc=blue,mec='#202020',mew=1.2,zorder=4)
for xy,xytext in [((0,2),(-1.25,2)),((6,2),(7.1,2)),((3,5),(3,5.65)),((3,0),(3,-.72))]:ax.annotate('',xy,xytext,arrowprops=dict(arrowstyle='->',color=orange,lw=1.4))
ax.text(-1.25,2.35,'слева',ha='center',fontsize=8);ax.text(7.15,2.35,'справа',ha='center',fontsize=8)
ax.text(3,5.7,'сверху',ha='center',fontsize=8);ax.text(3,-.87,'снизу',ha='center',fontsize=8)
ax.text(1,.18,'$l=1$',fontsize=8,ha='center');ax.text(5,.18,'$l=n_x$',fontsize=8,ha='center')
ax.text(-.35,1,'$m=1$',fontsize=8,ha='right',va='center');ax.text(-.35,4,'$m=n_y$',fontsize=8,ha='right',va='center')
for yy,c,txt in [(4.7,blue,'Собственные узлы'),(3.95,orange,'Теневая рамка')]:ax.plot(7.65,yy,'o',color=c,ms=5);ax.text(7.9,yy,txt,va='center',fontsize=9)
ax.plot(7.65,3.2,'o',mec=gray,mfc='white',ms=5);ax.text(7.9,3.2,'Неиспользуемые углы',va='center',fontsize=9)
ax.annotate('Пятиточечный\nшаблон',xy=(5,2),xytext=(7.7,.8),arrowprops=dict(arrowstyle='->',color='#555555'),va='center',fontsize=9)
f.savefig(fig/'mpi_halo.pdf');plt.close(f)
