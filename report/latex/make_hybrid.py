#!/usr/bin/env python3
"""Размещение из задания 1659068. Метки нитей не задают разбиение массива."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'pdf.fonttype': 42})
blue, orange, dark = '#23647b', '#c77b39', '#253943'
f, ax = plt.subplots(figsize=(8.0, 5.15))
ax.set_aspect('equal')
ax.set_xlim(-1.16, 1.16)
ax.set_ylim(-.35, 1.35)
ax.axis('off')

# Границы блоков проходят через i = 400 и j = 600.
for left, host, col in [(-1.1, 'C3', blue), (0, 'C2', orange)]:
    ax.add_patch(Rectangle((left, -.1), 1.1, 1.3, fc=col, alpha=.075, ec='none'))
    ax.text(left+.55, 1.265, 'Узел '+host, ha='center', va='center',
            fontsize=12, weight='bold', color=dark)
ax.add_patch(Rectangle((-1.1, -.1), 2.2, 1.3, fill=False, ec=dark, lw=1.05))
ax.plot([-1.1, 1.1], [.55, .55], color='#77858b', lw=.95)
ax.plot([0, 0], [-.1, 1.2], '--', color=orange, lw=1.45)
x = np.linspace(-1, 1, 2001)
y = np.minimum(2-2*np.abs(x), 2-np.sqrt(1-x*x))
ax.plot(x, y, color=blue, lw=1.75)
ax.plot([-1, 1], [0, 0], color=blue, lw=1.75)
ax.text(-1.055, 1.095, r'$\Pi$', fontsize=12, color=dark, va='center')
ax.text(-.80, .20, r'$D$', fontsize=13, color=blue, ha='center')

# Схема нумерации MPI_Cart_create без перенумерации: rank = 2*a + b.
for a in (0, 1):
    for b in (0, 1):
        rank = 2*a+b
        cx = (2*a-1) * (.325 if b else .415)
        cy = .805 if b else .265
        ax.text(cx, cy+.047, f'Ранг {rank}  ·  сокет {b}', ha='center', va='center',
                fontsize=10.4, color=dark)
        ax.plot(cx + np.linspace(-.20, .20, 8), [cy-.047]*8,
                'o', color=blue, markersize=4.8)

def exchange(a, b, color):
    ax.annotate('', xy=b, xytext=a,
                arrowprops=dict(arrowstyle='<->', color=color, lw=1.8,
                                shrinkA=0, shrinkB=0, mutation_scale=11))

for x0 in (-.43, .43):
    exchange((x0, .45), (x0, .65), dark)
for y0 in (.265, .805):
    exchange((-.102, y0), (.102, y0), orange)

ax.plot(-1.055, -.222, 'o', color=blue, markersize=4.8)
ax.text(-1.005, -.222, 'Нить OpenMP', va='center', fontsize=9.6, color=dark)
exchange((-.48, -.222), (-.34, -.222), dark)
ax.text(-.29, -.222, 'Обмен внутри узла', va='center', fontsize=9.6, color=dark)
exchange((.30, -.222), (.44, -.222), orange)
ax.text(.49, -.222, 'Обмен между узлами', va='center', fontsize=9.6, color=dark)
f.subplots_adjust(0, 0, 1, 1)
f.savefig(Path(__file__).parent/'figures/hybrid_layout.pdf', bbox_inches='tight', pad_inches=.025)
plt.close(f)
