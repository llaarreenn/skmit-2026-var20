"""Таблицы и рисунки по данным измерений. Запускать из каталога latex."""
from pathlib import Path
import json,re
from statistics import median
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FuncFormatter
import numpy as np
root=Path(__file__).resolve().parent
(root/'tables').mkdir(exist_ok=True)
(root/'figures').mkdir(exist_ok=True)
data=json.loads((root/'data/measurements.json').read_text())
early=json.loads((root/'data/times.json').read_text())
modes='ABCD'
labels=['400×600','800×1200','14 шагов','20 шагов']
names=['Seq','O20','O160','M','H','G1','G2']
def decode(s):
    mode='A' if '400x' in s else 'B' if '800x' in s else 'C' if 'k14' in s else 'D'
    v='f' if 'fast' in s else 'b'
    if 'cuda' in s or 'g1' in s or 'g2' in s: alg='G2' if '_p2_' in s else 'G1'
    elif 'mpi_' in s: alg='M'
    elif 'hybrid_' in s: alg='H'
    elif 'omp_' in s: alg='O160' if '_t160_' in s else 'O20'
    else: alg='Seq'
    return mode,alg,v
runs={}
other={}
for label,d in data['runs'].items():
    job=label.split()[0] if ' ' in label else ('1665954' if 'cuda' in label else '1665955')
    m,a,v=decode(label)
    assert all(len(x)==3 for x in d.values())
    if a in names[:3] or ' ' not in label:
        assert (m,a,v) not in runs
        runs[m,a,v]=d
    else: other[job,m,a,v]=d
assert len(runs)==44 and len(other)==28
def med(m,a,key='solve',v=None):
    if v is None:v='b' if a in names[:3] else 'f'
    return median(runs[m,a,v][key+'_seconds'])
def speed(m,a,key):
    return med(m,'Seq',key)/med(m,a,key)
def f(x,n=4):
    return ('%.*f'%(n,x)).replace('.',',')
def row(cols):
    return ' & '.join(map(str,cols))+r' \\'
def table(key,head,lines,align=None):
    align=align or ('l'+'r'*(len(head)-1))
    body=[r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+align+r'@{}}',r'\toprule',row(head),r'\midrule']
    for entry in lines:
        if entry is None:body.append(r'\midrule')
        else:
            assert len(entry)==len(head)
            body.append(row(entry))
    body.extend([r'\bottomrule',r'\end{tabular*}'])
    (root/'tables'/(key+'.tex')).write_text('\n'.join(body)+'\n')
def cut(lines):
    if lines:lines.append(None)
def ticks(x,pos):
    return ('%g'%x).replace('.',',').replace('-','−')
# Контрольные расчёты не входят в серии измерения ускорения.
control=json.loads((root/'data/controls.json').read_text())
def scientific(x, digits):
    if not x:return '$0$'
    number,exponent=(('%.*e'%(digits,x))).split('e')
    return '$'+number.replace('.','{,}')+r'\cdot10^{'+str(int(exponent))+'}$'
def grid(x,y):
    return r'$%d\times%d$'%(x,y)
lines=[]
for label,d in control['1666368'].items():
    size,g=label.split('_p')
    lines.append([grid(*map(int,size.split('x'))),g,d['steps'],scientific(d['seq'],4),
                  scientific(d['mpi'],4),scientific(d['residual'],6)])
table('gpu-diff',['Сетка','GPU','Шаги',r'$e_{\max}$ с Seq',r'$e_{\max}$ с MPI',r'$\norm{B-Aw}$'],lines)
lines=[]
head=[r'$T_1$',r'$T_2$',r'$T_3$','Медиана']
for job,m,cpu in [('1666367',400,0),('1666367',800,0),('1666894',800,8),
                  ('1666895',400,8),('1667144',400,8),('1667144',400,0)]:
    prefix=str(m)+'_' if job=='1666367' else f'{m}_{cpu}_'
    for v,title in [('seq','Нет'),('cpu_conv','Да')]:
        if v=='seq' and job in ('1666894','1666895'):
            continue
        x=control[job][prefix+v]
        times=[f(t,3) for t in x]
        if len(x)==3:
            times.append(f(median(x),3))
        else:
            assert len(x)==1
            times.extend(['---']*3)
        lines.append([job,grid(m,m*3//2),cpu,title]+times)
table('timers',['Задание','Сетка','CPU','Таймеры циклов']+head,lines,'llrcrrrr')
lines=[]
for cpu in ['free','0','8','80']:
    for v,month in [('nov','Ноябрь'),('dec','Декабрь')]:
        x=control['1666674'][cpu+'_'+v]
        lines.append(['Без привязки' if cpu=='free' else 'CPU '+cpu,month]+[f(t,3) for t in x+[median(x)]])
table('affinity',['Размещение','Сборка']+head,lines,'llrrrr')
# Для T и W перебираем серии CPU независимо. Повторы разных серий не объединяем.
lines=[]
for m in modes:
    cpu=[(a,v,d) for (mode,a,v),d in runs.items() if mode==m and a in names[:5]]
    cpu.extend((a,v,d) for (job,mode,a,v),d in other.items() if mode==m and a in names[:5])
    line=[m]
    for key in ('solve_seconds','total_seconds'):
        best,a,v=min((median(d[key]),a,v) for a,v,d in cpu)
        line.extend([a+(' '+v if a in ('H','M') else ''),f(best,3)])
    g1,g2=med(m,'G1','total'),med(m,'G2','total')
    lines.append(line+[f(g1,3),f(g2,3)])
table('bestcpu',['Режим',r'CPU для $T$',r'$T_{\min}$',r'CPU для $W$',r'$W_{\min}$',r'$W_{\rm G1}$',r'$W_{\rm G2}$'],lines,'llrlrrr')

# Первые три этапа. Число шагов и ошибки контрольных полей хранятся отдельно от времён.
steps=control['iterations']
def series(key):
    x=early[key]
    return median(x),f(min(x),3)+'–'+f(max(x),3)
def first_table(key,align,header,rows):
    body=[r'\begin{tabular}{'+align+'}',r'\toprule',header+r' \\',r'\midrule']
    body.extend(row(x) if x else r'\midrule' for x in rows)
    body.extend([r'\bottomrule',r'\end{tabular}'])
    (root/'tables'/(key+'.tex')).write_text('\n'.join(body)+'\n')
small=[]
for key in ('seq_20_1','seq_40_1','seq_80_1','omp_80_1','omp_80_4','omp_80_16'):
    a,m,t=key.split('_')
    small.append([grid(int(m),int(m)),'Seq' if a=='seq' else 'OpenMP',t,steps[m],f(median(early[key]),6)])
first_table('small','lrrrr',r'Сетка & Программа & Нити $t$ & Итерации & Время, с',small)
lines=[]
for p,d in control['1631818'].items():
    lines.append([p,steps['80'],f(early['mpi_80_'+p][0],6),scientific(d['max'],4),scientific(d['rms'],4)])
first_table('mpi_control','rrrrr',r'Процессы $P$ & Итерации & Время, с & $\max|w_{\rm MPI}-w_{\rm Seq}|$ & $e_{\mathrm{rms}}$',lines)
domains=[]
big=[]
mpi=[]
compare=[]
hybrid=[]
for m,n,counts in [(80,80,[1,2,4]),(400,600,[2,4,8,16]),(800,1200,[4,8,16,32])]:
    cut(domains)
    size=grid(m,n)
    for p in counts:
        # В этих опытах стороны сетки делятся нацело на число доменов.
        for px in range(1,p+1):
            if p%px:continue
            py=p//px
            dx,dy=m//px+1,n//py+1
            if max(dx,dy)<=2*min(dx,dy):break
        assert m%px==n%py==0
        domains.append([size if p==counts[0] else '',p,grid(px,py),grid(dx,dy)])
    if m==80:continue
    for lines in (big,mpi,compare,hybrid):cut(lines)
    k=steps[str(m)]
    seq=median(early['seq_%d_1'%m])
    def metrics(t,q):
        return [k,f(t,6),f(seq/t,2),f(100*seq/t/q,1)]
    for p in counts:
        t=median(early['omp_%d_%d'%(m,p)])
        big.append([size,p]+metrics(t,p))
        for suffix,host in ([('','C2+C3'),('_smt','C2, SMT')] if p==32 else [('','C2')]):
            u,span=series('mpi_%d_%d'%(m,p)+suffix)
            mpi.append([size,p,host]+metrics(u,p)+[span])
            compare.append([size,p,host,f(t,6),f(u,6),f(t/u,3)])
    p=counts[0]
    for threads in (1,2,4,8):
        t,span=series('hyb_%d_%d_%d'%(m,p,threads))
        hybrid.append([p,threads,size]+metrics(t,p*threads)+[span])
first_table('mpi_domains','lrrl',r'Сетка & $P$ & $P_x\times P_y$ & $d_x\times d_y$',domains)
first_table('big','lrrrrr',r'Сетка & Нити $t$ & Итерации & Время, с & $S_t$ & $E_t$, \%',big)
first_table('mpi_main','lrlrrrrr',r'Сетка & $P$ & Размещение & Итерации & Время, с & $S_P$ & $E_P$, \% & Мин.–макс., с',mpi)
first_table('mpi_compare','lrlrrr',r'Сетка & $t=P$ & Узлы MPI & OpenMP, с & MPI, с & $T_{\mathrm{OpenMP}}/T_{\mathrm{MPI}}$',compare)
first_table('hybrid_main','rrlrrrrr',r'$P$ & $t$ & Сетка & Итерации & Время, с & $S_{P,t}$ & $E_{P,t}$, \% & Мин.–макс., с',hybrid)

# Времена этапов. Отдельный таймер построения есть только в программах с MPI.
for part in ('AB','CD'):
    lines=[]
    for m in part:
        cut(lines)
        for a in names:
            for v in ('b' if a in names[:3] else 'bf'):
                d=runs[m,a,v]
                line=[m,a, '—' if a in names[:3] else v]
                for t in ['init','build','solve','finish','total']:
                    line.append(f(med(m,a,t,v),5) if t+'_seconds' in d else '—')
                lines.append(line)
    table('stages'+part,['Режим','Код','Вар.','Начало','Система','Решение','Конец','Полное'],lines,'lllrrrrr')
# Все исходные повторы и медианы.
head=['Опыт',r'$T_1$',r'$T_2$',r'$T_3$',r'$T$',r'$W_1$',r'$W_2$',r'$W_3$',r'$W$']
def repeats(label,d):
    vals=[label]
    for k in ('solve_seconds','total_seconds'):
        a=d[k]
        vals.extend(f(x,4) for x in a+[median(a)])
    return vals
for part in ('AB','CD'):
    lines=[]
    for m in part:
        cut(lines)
        for a in names:
            for v in ('b' if a in names[:3] else 'bf'):
                lines.append(repeats(m+' '+a+(' '+v if a in names[3:] else ''),runs[m,a,v]))
    table('reps'+part,head,lines)
lines=[]
last=''
for j,m,a,v in sorted(other,key=lambda z:(z[0],z[1],names.index(z[2]),z[3])):
    if last!=j:cut(lines)
    last=j
    node='C4' if a in ('G1','G2') else 'C2'
    lines.append(repeats(node+' '+j[3:]+' '+m+' '+a+' '+v,other[j,m,a,v]))
table('additional',head,lines)
# Ранние этапы. Для основных измерений известен только интервал solve.
lines=[]
for k,xx in early.items():
    if len(xx)!=3:continue
    if k in ['seq_400_1','seq_800_1','mpi_400_2','mpi_800_4','hyb_400_2_1','hyb_800_4_1','c4_h']:cut(lines)
    if k in ('c4_h','c2_h','c2_m'):
        tag={'c4_h':'C4, SMT2','c2_h':'C2, SMT8','c2_m':'C2, SMT8'}[k]
        name='MPI 32' if k=='c2_m' else 'MPI+OMP 4×8'
    else:
        p=k.split('_')
        tag={'20':'20×20','40':'40×40','80':'80×80','400':'400×600','800':'800×1200'}[p[1]]
        name={'seq':'Seq','omp':'OMP '+p[2],'mpi':'MPI '+p[2]+(' SMT' if k.endswith('smt') else ''),'hyb':'MPI+OMP '+'×'.join(p[2:])}[p[0]]
    lines.append([tag,name]+[f(x,6) for x in xx+[median(xx)]])
table('first',['Сетка / узел','Реализация',r'$T_1$',r'$T_2$',r'$T_3$',r'$T$'],lines,'llrrrr')
lines=[]
for m in modes:
    cut(lines)
    for a,q in zip(names[1:],[20,160,20,160,1,2]):
        s,w=speed(m,a,'solve'),speed(m,a,'total')
        lines.append([m,a,f(med(m,a),5),f(med(m,a,'total'),5),f(s,2),f(w,2),f(s/q,3),f(w/q,3)])
table('speed',['Режим','Код',r'$T$, с',r'$W$, с',r'$S_T$',r'$S_W$',r'$S_T/q$',r'$S_W/q$'],lines,'llrrrrrr')
lines=[]
for m in modes:
    q=[med(m,'G1',k)/med(m,'G2',k) for k in ['solve','total']]
    lines.append([m,f(q[0],3),f(q[0]*50,1),f(q[1],3),f(q[1]*50,1)])
table('ratio',['Режим',r'$R_T$',r'$E_{12,T}$, \%',r'$R_W$',r'$E_{12,W}$, \%'],lines)
lines=[]
for m in 'AB':
    cut(lines)
    for month,x in [('Ноябрь',median(early['seq_'+('400' if m=='A' else '800')+'_1'])),('Декабрь',med(m,'Seq'))]:
        lines.append([m,month,f(x,5)]+[f(x/med(m,a),2) for a in names[1:]])
table('reference',['Режим','База',r'$\ts$, с']+names[1:],lines,'llrrrrrrr')
lines=[]
for m in modes:
    cut(lines)
    for a in names[3:]:
        lines.append([m,a]+[f(med(m,a,k,v),5) for k in ('build','solve','total') for v in 'bf']+
                     [f(med(m,a,'total','b')/med(m,a,'total','f'),3)])
table('gain',['Режим','Код',r'$T_{\text{сист},b}$',r'$T_{\text{сист},f}$',r'$T_b$',r'$T_f$',r'$W_b$',r'$W_f$',r'$W_b/W_f$'],lines,'llrrrrrrr')
# Медианы времён циклов и вызовов MPI.
def detail(key,algs,head,fields,scale=1,n=5):
    lines=[]
    for m in modes:
        cut(lines)
        for a in algs:
            for v in ('b' if a in names[:3] else 'bf'):
                label=m+' '+a+(' '+v if a in names[3:] else '')
                lines.append([label]+[f(med(m,a,k,v)*scale,n) for k in fields.split()])
    table(key,['Опыт']+head,lines)
detail('loops1',names[:3],['Якоби',r'$\rho$',r'$p$',r'$Ap$',r'$(Ap,p)_h$',r'$w,r,s$',r'$\Delta J$'],
       'precondition rz direction apply pap update energy')
detail('loops2',names[3:5],[r'$z,\rho$',r'$p$',r'$Ap,\sigma$',r'$w,r$',r'$s$',r'$\Delta J$',r'Контроль'],
       'precondition_rz direction apply_pap update step energy final_local')
detail('loops3',names[:3],[r'$Aw$',r'Суммы'], 'final_apply final_dots',1000,4)
detail('comms',names[3:],['Грани','Суммы','PCG','Вне PCG','Все MPI','Барьер'],
       'mpi_halo mpi_allreduce mpi_pcg mpi_outside_pcg mpi_all_calls mpi_barrier',1,6)
detail('mpi_maincalls',names[3:],['Старт','Мир','Сетка','Соседи','Итог','Макс.','Освоб.','Выход'],
       'mpi_init mpi_world_query mpi_cart_create mpi_cart_query mpi_final_allreduce mpi_reduce mpi_comm_free mpi_finalize',1000,3)
detail('mpilocal',names[5:],['Группа','Ранг','Адреса','Освоб.','Проверка'],
       'mpi_split mpi_local_query mpi_allgather mpi_local_free final_local',1000,4)
# Профили отдельно по устройствам. Все времена CUPTI переведены в мс.
kernels='precondition update_direction apply_A update_solution compute_step sum_products sum_partials energy_terms'.split()
kp=[];cp=[]
def profile(label,rows):
    for d in rows:assert abs(sum(d[k] for k in kernels)-d.get('kernels',d.get('kernel')))<1.e-6
    kp.append([label]+[f(median(b[k] for b in rows),2) for k in kernels])
    vals=[f(median(b.get(k,b.get('kernel')) for b in rows),3) for k in ('kernels','H2D','D2H','D2D','memset')]
    cp.append([label]+vals+[max(b['peak'] for b in rows) if 'peak' in rows[0] else '—'])
for v in ('base','fast'):
    for p in (1,2):
        for i in range(p):
            rows=[dev[str(i)] for k,dev in data['profiles'].items() if v in k and f'_p{p}_' in k]
            assert len(rows)==3
            profile('C3 C '+v[0]+f' {p}/{i}',rows)
for j in ('1665026','1665748','1665877'):
    cut(kp);cut(cp)
    for k,dev in sorted(data['other'].items(),key=lambda z:(decode(z[0])[0],z[0])):
        if not k.startswith(j):continue
        m,a,v=decode(k)
        for i,b in sorted(dev.items()):
            profile('C4 '+m+' '+v+f' {len(dev)}/{i}',[b])
table('kernels',['Профиль',r'$z$',r'$p$',r'$Ap$',r'$w,r$',r'$s$','Произв.','Суммы',r'$\Delta J$'],kp)
table('copies',['Профиль','Ядра','H2D','D2H','D2D','Обнуление','МиБ'],cp)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
                     'legend.fontsize':9,'pdf.fonttype':42,'savefig.bbox':'tight',
                     'grid.alpha':.24,'grid.linewidth':.6,'axes.axisbelow':True})
blue,orange,green,slate='#23647b','#bc6826','#39775d','#665883'
def save(fig,key):
    fig.savefig(root/'figures'/(key+'.pdf'),pad_inches=.05)
    plt.close(fig)
for gpu in (False,True):
    group=names[5:] if gpu else names[1:5]
    resources=[1,2] if gpu else [20,160,20,160]
    fig,aa=plt.subplots(2,2,figsize=(8.4,5.25))
    fig.subplots_adjust(left=.091,right=.985,top=.84,bottom=.065,wspace=.34,hspace=.27)
    for col,timer in enumerate(('solve','total')):
        for line in (0,1):
            ax=aa[line,col]
            if not line:ax.set_title(['Время решателя T','Полное время W'][col],fontsize=12)
            for i,a in enumerate(group):
                vals=np.array([speed(m,a,timer) for m in modes])
                if line:vals*= (1 if gpu else 100)/resources[i]
                w=.78/len(group)
                ax.bar(np.arange(4)+(i-(len(group)-1)/2)*w,vals,width=.9*w,label=a,
                       color=[blue,orange,green,slate][i])
            ax.set_xticks(range(4),list(modes))
            ax.grid(axis='y');ax.spines[['top','right']].set_visible(False)
            ax.set_ylabel(('Ускорение на карту, S/g' if gpu else 'Эффективность, %') if line else 'Ускорение, S', fontsize=10)
            ax.set_ylim(0,([200,400][1-line] if gpu else [24,100][line]))
            if gpu and col==1:ax.set_ylim(0,[150,140][line])
            ax.yaxis.set_major_formatter(FuncFormatter(ticks))
    fig.legend(*aa[0,0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=len(group))
    save(fig,'gpu_speed' if gpu else 'cpu_speed')
# Графики с исходной последовательной базой. Ускорители и CPU на разных осях.
fig,aa=plt.subplots(2,2,figsize=(8.5,4.35))
fig.subplots_adjust(left=.065,right=.985,bottom=.08,top=.83,wspace=.19,hspace=.54)
for j,ax in enumerate(aa.flat):
    vals=names[1:5] if j<2 else names[5:]
    for i,m in enumerate('AB'):
        z=[median(early['seq_'+('400' if m=='A' else '800')+'_1'])/med(m,a) for a in vals]
        if j==1:z=np.array(z)*100/np.array([20,160,20,160])
        if j==3:z=np.array(z)/np.array([1,2])
        ax.bar(np.arange(len(vals))+(i-.5)*.37,z,.34,label=labels[i],color=[blue,orange][i])
    ax.set_xticks(range(len(vals)),vals,fontsize=10.5)
    ax.set_title(['CPU · Ускорение','CPU · Эффективность, %','GPU · Ускорение','GPU · Ускорение на карту, S/g'][j],fontsize=11)
    ax.grid(axis='y');ax.spines[['top','right']].set_visible(False)
    top=[16,80,100,100][j]
    ax.set_ylim(0,top)
    ax.set_yticks(np.linspace(0,top,5))
    ax.yaxis.set_major_formatter(FuncFormatter(ticks))
fig.legend(*aa[0,0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=2,fontsize=10.5)
save(fig,'november')
def canvas(h):
    fig,ax=plt.subplots(figsize=(8.5,h))
    fig.subplots_adjust(0,0,1,1)
    ax.set(xlim=(0,850),ylim=(0,h*100))
    ax.axis('off')
    return fig,ax
def frame(ax,x,y,w,h,txt,col=blue,size=10,bg='#f0f6f7'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=4',
                 ec=col,fc=bg,lw=1.05))
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=size,color='#142e37')
def arrow(ax,x,z,y,col,word=''):
    ax.annotate('',xy=(z,y),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',lw=1.5,color=col,shrinkA=1,shrinkB=1))
    if word:ax.text((x+z)/2,y+7,word,color=col,ha='center',va='bottom',fontsize=9)
fig,ax=canvas(2.84)
for x,text in [(93,'GPU 0 · низ'),(290,'CPU · ранг 0'),(560,'CPU · ранг 1'),(757,'GPU 1 · верх')]:
    ax.text(x,264,text,ha='center',fontsize=11,fontweight='medium')
for y,sgn,c,lab,idx in [(181,-1,blue,'1. Передача вниз',r'$j=N/2+1$'),(51,1,orange,'2. Передача вверх',r'$j=N/2$')]:
    ax.text(424,y+44,lab,ha='center',va='bottom',color=c,fontsize=10.4)
    for x,side in [(93,1),(757,-1)]:
        send=sgn==side
        frame(ax,x-89,y-32,178,64,('Своя строка' if send else 'Теневая строка')+'\n'+idx,c,10,'#f1f6f7' if send else 'white')
    for x,side in [(290,1),(560,-1)]:
        frame(ax,x-46,y-24,92,48,'send' if sgn==side else 'recv',c,10,'white')
    for l,r,k in [(182,244,1),(336,514,0),(606,668,-1)]:
        arrow(ax,l if sgn==1 else r,r if sgn==1 else l,y,c,('D2H' if k==sgn else 'H2D') if k else 'MPI_Sendrecv')
save(fig,'gpu_exchange')
fig,ax=canvas(2.06)
for x,label in [(111,'Входные слагаемые'),(425,'Суммы варпов'),(739,'Результат')]:
    ax.text(x,188,label,ha='center',fontsize=10.7)
for i,s in enumerate(['1–32','33–64','65–70 и 26 нулей']):
    y=152-55*i
    frame(ax,6,y-19,210,38,s)
    arrow(ax,216,361,y,blue,'32 нити')
    frame(ax,361,y-19,128,38,r'$s_'+str(i)+'$')
    ax.plot([489,520,520],[y,y,97],color=blue,lw=1)
arrow(ax,520,635,97,blue,'32 нити')
frame(ax,635,73,207,48,r'$s_0+s_1+s_2$',orange,11,'#fcf6ef')
ax.text(654,36,'3 суммы и 29 нулей',ha='center',fontsize=10,color=orange)
save(fig,'gpu_reduction')
