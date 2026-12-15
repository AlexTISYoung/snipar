"""Redraw the figures and typeset measured tables from aggregate results only."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

root=Path(__file__).resolve().parents[1]; results=root/'results'
def read(name):
    with (results/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
r={(row['cell'],int(row['adult'])):{k:float(v) for k,v in row.items() if k!='cell'} for row in read('summary.tsv')}
matplotlib.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':8.7,
 'axes.labelsize':8.8,'axes.titlesize':10.1,'axes.titleweight':'bold','xtick.labelsize':8.0,
 'ytick.labelsize':8.0,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.edgecolor':'#C4D1D4','axes.linewidth':.7,'xtick.major.size':2.5,'ytick.major.size':0,
 'text.color':'#172F43','axes.labelcolor':'#314D60','axes.titlecolor':'#162E42',
 'xtick.color':'#435F72','ytick.color':'#435F72','axes.axisbelow':True,'legend.frameon':False,
 'legend.fontsize':8.3})
teal='#006C68';navy='#243F66';red='#B3481F';gray='#678293'
def style(a,title='',ticks=(2,5,10,15,20)):
    a.grid(axis='y',lw=.55,color='#DCE5E8');a.set_xticks(ticks);a.set_xlim(ticks[0],ticks[-1])
    if title:a.set_title(title,loc='left',pad=8)
def line(a,c,key,color,label,shift=1,times=range(1,20),ls='-',ci=True):
    x=np.array(list(times))
    y=np.array([r[c,t][key] for t in x])
    se=np.array([r[c,t][key+'_se'] for t in x])
    a.plot(x+shift,y,color=color,ls=ls,lw=1.8,label=label)
    if ci:a.fill_between(x+shift,y-1.96*se,y+1.96*se,color=color,alpha=.13,linewidth=0)
def save(f,name):
    f.savefig(root/'figures'/(name+'.pdf'),bbox_inches='tight',pad_inches=.025,metadata={'CreationDate':None})
    plt.close(f)
for kind in ['overview','moments']:
    f,axes=plt.subplots(1,2,figsize=(6.4,2.55),sharey=True,gridspec_kw={'wspace':.16})
    for a,c,title in zip(axes,['joint','flow'],['A    Common mating pool','B    Recurrent rare mixing']):
        style(a,title)
        if kind=='overview':
            a.axhline(1,color=gray,linestyle=':',lw=1.2)
            line(a,c,'local',red,'Same-site contrast',ls='--')
            line(a,c,'beta',teal,'Transmission slope')
            a.set_ylim(.56,1.16);a.set_yticks(np.arange(.6,1.11,.1))
        else:
            line(a,c,'C',teal,'Same homolog (C)')
            line(a,c,'T',red,'Opposite homolog (T)',ls='--')
            a.set_ylim(-.002,.038);a.set_yticks([0,.01,.02,.03])
        a.set_xlabel('Offspring generation')
    axes[0].set_ylabel('SD per full replacement' if kind=='overview' else 'Map-weighted moment')
    handles,labels=axes[0].get_legend_handles_labels()
    f.legend(handles,labels,loc='upper center',bbox_to_anchor=(.51,-.068),ncol=2,handlelength=2.8)
    save(f,kind)
f,a=plt.subplots(figsize=(6.55,1.55))
age=[float(z['relative']) for z in read('age.tsv') if z['grid']=='human']
style(a,ticks=(0,1,3,5,10,15,19))
a.plot(range(20),age,lw=1.9,marker='o',markersize=3.4,color=teal,label='Human map')
a.plot(range(20),[1]+[.5]*19,lw=1.5,ls='--',color=red,label='Same-site comparison')
a.set_ylabel('Relative weight');a.set_xlabel('Generations since entry');a.set_ylim(0,1.05)
a.legend(loc='upper right',ncol=2)
save(f,'ages')
f,axes=plt.subplots(1,2,figsize=(6.45,2.22),gridspec_kw={'wspace':.31})
for a,tag in zip(axes,['A    Genetic gaps','B    People remaining in sources']):
    style(a,tag,(0,5,10,15,20));a.set_xlabel('Adult generation')
a,b=axes
line(a,'flow','gapG',teal,'Remaining sources',0,range(21))
line(a,'flow','cross_G',red,'New mixed unions',0,range(20),ls='--')
a.set_ylim(.52,1.29);a.set_yticks([.6,.8,1,1.2]);a.axhline(1,color=gray,lw=1.1,ls=':')
a.set_ylabel('A minus B (SD)')
for c,col,label,ls in [('slower',navy,'Lower contact','-.'),('flow',teal,'Main model','-'),('back',red,'Backcrosses','--')]:
    line(b,c,'source_fraction',col,label,0,range(21),ls=ls)
b.set_ylim(.25,1.03);b.set_yticks([.3,.5,.7,.9,1]);b.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
for a in axes:a.legend(loc='upper left',bbox_to_anchor=(-.02,-.22),handlelength=2.8,ncol=1)
save(f,'sources')
with (results/'numbers.tex').open('w') as f:
    for c in sorted({k[0] for k in r}):
        for key in ['beta','local','wedge','gapG','gapP','source_fraction','paired','newshare']:
            d=r[c,20 if key in ('gapG','gapP','source_fraction') else 19]
            if key not in d or not np.isfinite(d[key]):continue
            for suff,sub in [('',key),('se',key+'_se')]:
                print(r'\expandafter\def\csname val'+c+key+suff+r'\endcsname{'+f'{d[sub]:.3f}'+'}',file=f)
with (results/'source.tex').open('w') as f:
    for t in [0,1,5,10,15,20]:
        z=r['flow',t]
        parts=[str(t),f"{100*z['source_fraction']:.1f}"+r'\%']+['$'+f'{z[k]:.3f}'+'$' for k in ['A_G','B_G','gapG','A_P','B_P','gapP']]
        print(' & '.join(parts)+r' \\',file=f)
with (results/'effects.tex').open('w') as f:
    for label,c in [('Common, four chromosomes','toy'),('Common, 22 autosomes','joint'),('Common, sex-specific','jointsex'),
        ('Random after first round','pulse'),('Same F1, then common','bridge'),
        ('Recurrent, four chromosomes','toyflow'),('Recurrent, 22 autosomes','flow'),('Recurrent, sex-specific','sex'),
        ('Recurrent, 704 markers','coarse'),('Recurrent, 2,816 markers','fine'),('Lower contact','slower'),
        ('Random resident pairing','entry'),('Unselected entry','neutral'),('Allow backcrosses','back')]:
        if (c,19) not in r:continue
        if c in ['toyflow','slower']:print(r'\midrule',file=f)
        z=r[c,19]
        parts=[label,f"{int(z['n']):,}",str(int(z['reps']))]+['$'+f"{z[k]:.3f}"+r'\,('+f"{z[k+'_se']:.3f}"+')$' for k in ['local','beta','wedge']]
        out=' & '.join(parts)
        if c in ('joint','flow'):out=r'\rowcolor{mist}'+out
        print(out+r' \\',file=f)
