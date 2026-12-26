"""Plot the certificates and a finite design."""
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
data=json.loads(Path('designs.json').read_text())
ink='#173552'
teal='#00746a'
clay='#b3471a'
fig=plt.figure(figsize=(11,5.9),facecolor='white')
fig.text(.035,.91,'How much does adding interior rings buy?',size=21,color=ink,weight='bold')
fig.text(.035,.84,'The outer rim alone gives a normalized coefficient of 2. The improvement is scaled by the null order n.',size=12,color=ink)
ax=fig.add_axes([.094,.20,.49,.47])
ax.set_facecolor('#f1f5f9')
for p,col,mark in [(0,teal,'o'),(1,clay,'^')]:
    U=[(r['n'],r['n']*((r['lo']+r['hi'])/2e10-2)) for r in data if r['n']%2==p]
    x,y=np.array(U).T
    ax.scatter(x,y,marker=mark,color=col,label=['Even n','Odd n'][p],s=33)
ax.set_xscale('log')
ax.set_xticks([2,4,8,16,32,64,128,200],labels=[2,4,8,16,32,64,128,200])
ax.set_xlim(1.75,238)
ax.set_ylim(.3,1.5)
ax.set_ylabel('Scaled gain   n (Fₙ − 2)',color=ink)
ax.set_xlabel('Amplitude null order n',color=ink,labelpad=6)
ax.grid(color='white',lw=1.6)
ax.set_axisbelow(True)
ax.legend(loc='lower right',frameon=False)
ax.tick_params(which='both',length=0,pad=4,labelcolor=ink)
for spine in ax.spines.values():spine.set_visible(False)
fig.text(.092,.722,'34 certified orders',size=14,color=ink,weight='bold')
b=fig.add_axes([.65,.16,.305,.54])
r=next(r for r in data if r['n']==8)
for s,w in zip(r['s'],r['w']):
    radius=(s/1e17)**.5
    if radius>0:
        b.add_patch(plt.Circle((0,0),radius,fill=False,color=teal if s<10**17 else ink,lw=19*w/1e17))
    else:b.scatter(0,0,s=17,color=clay)
b.set(xlim=(-1.12,1.12),ylim=(-1.12,1.12),aspect='equal')
b.axis('off')
fig.text(.802,.722,'A design at n = 8',size=14,color=ink,weight='bold',ha='center')
fig.text(.802,.125,'55.27% at the rim, 1.77% at the center',color=ink,ha='center',size=10.5)
fig.text(.035,.037,'Left, interval widths are below the marker size. Right, line width scales with the total weight on each ring.',color=ink,size=10.5)
fig.savefig('gain.png',dpi=185)
