"""Deterministic figures from the exact synthetic trajectories (matplotlib)."""
from pathlib import Path
from itertools import product
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle, Patch
from verify_b05 import path
out=Path(__file__).resolve().parents[1]/'paper'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
bits=list(product((0,1),repeat=4))
fig,axes=plt.subplots(2,1,figsize=(7.5,4.55),sharex=True,gridspec_kw={'hspace':.35})
for parity,ax in enumerate(axes):
    b=[b for b in bits if sum(b)%2==parity]; X=[path(x,28) for x in b]
    ax.imshow(X,aspect='auto',cmap=ListedColormap(['#f2eee4','#216580']),vmin=0,vmax=1,interpolation='nearest',extent=(.5,28.5,8.5,.5))
    for i,x in enumerate(X,1):
        for j in range(23):
            if not any(x[j:j+6]): ax.add_patch(Rectangle((j+.5,i-.49),6,.98,fill=False,edgecolor='#b24d2b',linewidth=1.6))
    ax.set_yticks(range(1,9));ax.set_yticklabels([''.join(map(str,x)) for x in b],fontsize=8)
    ax.set_ylabel('Switches');ax.set_title(('A  |  Even parity: risk 4/8' if parity==0 else 'B  |  Odd parity: risk 8/8'),loc='left',weight='bold',fontsize=11)
    ax.set_xticks([1,4,8,12,16,17,21,25,28]);ax.tick_params(axis='both',length=0)
    for x in [3.5,15.5,16.5]: ax.axvline(x,color='white',linewidth=1.2)
    for sp in ax.spines.values():sp.set_visible(False)
axes[-1].set_xlabel('Forecast day');fig.legend(handles=[Patch(facecolor='#216580',label='Wet (10 mm)'),Patch(facecolor='#f2eee4',label='Dry (0 mm)'),Patch(facecolor='none',edgecolor='#b24d2b',label='Six-day dry run')],loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.025),fontsize=9)
fig.subplots_adjust(left=.13,right=.98,top=.93,bottom=.16);fig.savefig(out/'ensembles.pdf',bbox_inches='tight');plt.close(fig)
t=np.linspace(-1,1,201);fig,ax=plt.subplots(figsize=(6.4,2.75));ax.plot(t,(3-t)/4,color='#216580',linewidth=2.5,label='At least one run');ax.plot(t,(1+t)/4,color='#b24d2b',linewidth=2,linestyle='--',label='Two runs');ax.axhline(.75,color='#777777',linestyle=':',linewidth=1,label='Minimax report');ax.scatter([-1,1],[1,.5],color='#216580',zorder=3);ax.set(xlim=(-1.03,1.03),ylim=(-.025,1.05),xlabel=r'Unidentified fourth-order parameter $\theta$',ylabel='Probability',xticks=[-1,-.5,0,.5,1],yticks=[0,.25,.5,.75,1]);ax.grid(alpha=.17);ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False,fontsize=9);fig.tight_layout();fig.savefig(out/'identification.pdf',bbox_inches='tight');plt.close(fig)
