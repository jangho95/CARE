from pathlib import Path
import argparse, os
os.environ['SOURCE_DATE_EPOCH']='1797206400'
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from summarize import paired,SIZES
from common import A
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8.2,'pdf.fonttype':42,
    'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.7,
    'text.color':'#192734','axes.edgecolor':'#445463','axes.labelcolor':'#192734',
    'xtick.color':'#445463','ytick.color':'#445463','xtick.labelsize':7.6,'ytick.labelsize':7.6})
def draw(path):
    _,pairs=paired()
    fig,axes=plt.subplots(1,2,figsize=(5.48,2.12),sharey=True)
    fig.subplots_adjust(left=.103,right=.972,bottom=.199,top=.781,wspace=.135)
    blue='#0F4D92'; red='#BC4E12'
    budgets=(50,100,250,500,1000)
    for ax,k,title in zip(axes,('h','d'),('(a)  Holdout  (337 windows)','(b)  Hard subset  (172 instances)')):
        ax.set_title(title,fontsize=8.2,weight='bold',pad=4)
        ax.set_xscale('log')
        ax.set_xlim(44,1160);ax.set_ylim(0,107)
        ax.set_xticks(budgets,['50','100','250','500','1,000'])
        ax.set_yticks([0,25,50,75,100])
        ax.minorticks_off();ax.tick_params(length=2.25,pad=2)
        ax.grid(which='major',axis='y',color='#CCD5DA',lw=.5,zorder=0)
        ax.axvspan(847,1160,facecolor='#e6ebf0',lw=0,zorder=-1)
        if k=='d': ax.axvline(250,lw=.8,color='#98AABA',ls=':',zorder=0)
        for name,c,m,ls in [('care',blue,'o','-'),('cp',red,'s',(0,(3,1.7)))]:
            points=[pairs[k,b,name] for b in budgets]
            y=[100*v[1]/SIZES[k] for v in points]
            ax.plot(budgets,y,color=c,lw=1.25,ls=ls,zorder=3)
            ax.plot(budgets[:-1],y[:-1],ls='',color=c,marker=m,ms=4.1,mew=.65,mec='white',zorder=4)
            ax.plot([1000],[y[-1]],ls='',mec=c,marker='_',ms=5.0,mew=1.1,zorder=5)
            if k=='h':
                ax.annotate(f'{points[0][1]}/{SIZES[k]}',(50,y[0]),xytext=(4,-4),
                            textcoords='offset points',ha='left',va='top',
                            color=c,fontsize=7.6,fontweight='bold',bbox=dict(fc='white',ec='none',pad=.25))
            if k=='d':
                ax.annotate(f'{points[2][1]}/{SIZES[k]}',(250,y[2]),xytext=(0,5 if name=='care' else -5),
                            textcoords='offset points',ha='center',va='bottom' if name=='care' else 'top',
                            color=c,fontsize=7.6,fontweight='bold',bbox=dict(fc='white',ec='none',pad=.25))
    axes[0].set_ylabel('Conclusive decisions (%)',fontsize=8,labelpad=4)
    fig.text(.536,.014,'Solver budget (ms, log scale)',ha='center',va='bottom',fontsize=8)
    fig.legend(handles=[Line2D([],[],lw=1.2,color=blue,marker='o',ms=3.9,label='CARE'),
        Line2D([],[],lw=1.2,color=red,marker='s',ms=3.8,ls=(0,(3,1.7)),label='CP-SAT (pruned)'),
        Patch(facecolor='#e6ebf0',ec='#b9c6d0',lw=.6,label='Original 1 s run')],
        loc='upper center',bbox_to_anchor=(.53,1.017),ncol=3,frameon=False,handletextpad=.5,columnspacing=1.8,fontsize=8)
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=300,facecolor='white',metadata={'Title':'Conclusive decisions under measured solver budgets'})
    plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('destination',type=Path)
    draw(p.parse_args().destination)
