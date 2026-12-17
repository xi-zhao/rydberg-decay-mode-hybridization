"""Publication figures for the finite-size spectral-structure manuscript.

All plotted values are drawn from stored audited numerical outputs. Tables
and source records accompany the manuscript; line style/marker complements
color. The shared palette is checked on the white publication background.
"""
from pathlib import Path
import sys
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mf import roots

# The isolated archive provides a local copy of the repository style.
ROOT = Path(__file__).resolve().parents[1]
tools = ROOT/'tools' if (ROOT/'tools/figure_style.py').is_file() else ROOT.parent.parent/'tools'
sys.path.insert(0, str(tools))
from figure_style import apply_style, save_figure, panel_label, BLUE, ORANGE, INK, MUTED

DATA = ROOT/'data/pra_spectral'
FIG = ROOT/'figs'
blue, orange = BLUE, ORANGE
ink, muted, surface = INK, MUTED, '#ffffff'
apply_style(font_size=8.5)


def load(path):return json.loads((ROOT/path).read_text())


def finish(fig, name):
  save_figure(fig, FIG/f'{name}.pdf')
  plt.close(fig)


def heading(ax, letter, title):
  ax.set_title(title, loc='left')
  panel_label(ax, letter, x=-.20)


def line(ax, x, y, color, label, marker='o', style='-'):
  # Hollow squares leave coincident circular markers visible (balanced gauge).
  square = marker == 's'
  ax.plot(x,y,color=color,label=label,marker=marker,ls=style,
          ms=4.5 if square else 3.5,
          markerfacecolor='none' if square else color,
          markeredgecolor=color if square else surface,
          markeredgewidth=.85 if square else .5)


def spectrum():
  modes=load('data/pra_spectral/modes_N32.json')['records']
  original=load('data/biorthogonal_audit/analysis.json')['records']
  fig,axs=plt.subplots(1,3,figsize=(7.05,2.50),layout='constrained')
  ax=axs[0]
  for d in np.linspace(2.95,4.85,500):
    r=roots(d,2.,10.)
    for i,n in enumerate(r):
      ax.plot(d,n,'.',color=muted if len(r)==3 and i==1 else blue,ms=1.2)
  dstar=np.array([r['detuning'] for r in original])
  ax.plot(dstar,np.full(len(dstar),.025),'|',color=orange,ms=6,label='Crossings')
  ax.axvline(load('data/pra_spectral/meanfield.json')['folds'][0]['detuning'],color=muted,lw=.7,ls=':')
  ax.text(3.67,.13,'Left fold',fontsize=7.5)
  ax.text(4.12,.465,'Stable',fontsize=7.5)
  ax.text(4.07,.25,'Unstable',fontsize=7.5)
  ax.set(xlabel=r'$\Delta/\gamma$',ylabel=r'MF population $n$',ylim=(0,.5))
  heading(ax,'a','Mean-field branches')
  ax.legend(loc='center right',bbox_to_anchor=(1,.40))
  ax=axs[1];x=np.array([r['offset'] for r in modes]);lam=np.array([r['eigenvalues'] for r in modes])
  line(ax,x,lam[:,0],blue,r'$\lambda_-$','o')
  line(ax,x,lam[:,1],orange,r'$\lambda_+$','s','--')
  ax.plot(x,[r['high_meanfield_rate'] for r in modes],':',color=muted,label='High MF')
  ax.set(xlabel=r'$(\Delta-\Delta_*)/\gamma$',ylabel=r'$\lambda/\gamma$',ylim=(-.99,-.56))
  heading(ax,'b',r'Real modes ($N=32$)')
  ax.legend(loc='lower right')
  ax=axs[2]
  N=np.array([r['N'] for r in original]);g=np.array([r['g'] for r in original])
  line(ax,N,g,blue,'Half-gap','o')
  ax.set_yscale('log')
  ax.text(.07,.13,r'$\sigma_{24:56}='+f'{-np.polyfit(N,np.log(g),1)[0]:.5f}$'+'\nFinite-window fit',transform=ax.transAxes,fontsize=7.5)
  ax.set(xlabel='Atom number $N$',ylabel=r'$g_N/\gamma$',xticks=[24,32,40,48,56])
  heading(ax,'c','Finite-size half-gap')
  finish(fig,'pra_spectrum')


def residues():
  source=load('data/pra_spectral/modes_N32.json');rows=source['records']
  fig,axs=plt.subplots(1,3,figsize=(7.05,2.50),layout='constrained')
  x=np.array([r['offset'] for r in rows]);a=np.array([r['residues'] for r in rows])
  for column,ax in enumerate(axs[:2]):
    scale=1e3 if column==0 else 1.
    line(ax,x,scale*a[:,0,column],blue,r'$\lambda_-$','o')
    line(ax,x,scale*a[:,1,column],orange,r'$\lambda_+$','s','--')
    ax.axhline(0,color=muted,lw=.5)
    ax.set_xlabel(r'$(\Delta-\Delta_*)/\gamma$')
    ax.legend(loc='center left' if column==0 else 'lower right')
  heading(axs[0],'a','High-branch perturbation')
  axs[0].set_ylabel(r'Signed density residue ($10^{-3}$)')
  heading(axs[1],'b','Fold-state preparation')
  axs[1].set_ylabel('Signed density residue')
  ax=axs[2]
  profiles=np.abs([r['eigenmode_population_profiles'] for r in rows])
  low=np.arange(profiles.shape[-1])/(profiles.shape[-1]-1) < .22
  p=profiles[:,:,low].sum(axis=2)/profiles.sum(axis=2)
  line(ax,x,p[:,0],blue,r'$\lambda_-$','o')
  line(ax,x,p[:,1],orange,r'$\lambda_+$','s','--')
  ax.set(xlabel=r'$(\Delta-\Delta_*)/\gamma$',ylabel=r'Low-density fraction of $|P_i(k)|$',ylim=(0,.28))
  heading(ax,'c','Low-density weight')
  ax.legend(loc='upper center')
  finish(fig,'pra_residues')


def couplings():
  a=load('data/biorthogonal_audit/analysis.json');r=a['records'];N=np.array([x['N'] for x in r])
  fig,axs=plt.subplots(1,2,figsize=(7.05,2.50),layout='constrained')
  ax=axs[0]
  line(ax,N,[x['Vab'] for x in r],blue,r'$|V_{ab}|$','o')
  line(ax,N,[x['Vba'] for x in r],orange,r'$|V_{ba}|$','s','--')
  line(ax,N,[x['g'] for x in r],muted,r'$g_N$','^',':')
  ax.set_yscale('log');ax.set(xlabel='Atom number $N$',ylabel=r'Rate in units of $\gamma$',xlim=(22,58),xticks=[24,32,40,48,56])
  ax.legend(loc='lower left')
  heading(ax,'a','Population-peak couplings')
  ax=axs[1]
  for key,color,marker,label in [('Vab',blue,'o',r'$\alpha_{ab}$'),('Vba',orange,'s',r'$\alpha_{ba}$')]:
    fit=a['fits']['24-56']; vals=[fit[key]['alpha'],fit['trace_'+key]['alpha'],fit['balanced_'+key]['alpha']]
    line(ax,[0,1,2],vals,color,label,marker,'-' if key=='Vab' else '--')
  ax.axhline(a['fits']['24-56']['g']['alpha'],color=muted,ls=':',lw=1,label=r'$\sigma$')
  ax.set_xticks([0,1,2],['Population peak','Trace norm','Balanced'])
  ax.set(ylabel='Finite-window exponent',ylim=(-.02,.32))
  heading(ax,'b','Normalization-dependent exponents')
  ax.legend(loc='center',bbox_to_anchor=(.26,.70))
  finish(fig,'pra_couplings')


def coherence():
  source=load('data/coherence_mechanism/fraction_N48_q48.json')
  r=[]
  for N in (24,32,40,48):
    d=load(f'data/coherence_mechanism/fraction_derivatives_N{N}.json')
    r.append(dict(N=N,zc=d['z'],quadratic_g=d['quadratic_g'],epsilon=-d['f'],
                  quadratic_relative_error=d['relative_prediction_error']))
  last=r[-1]
  fig,axs=plt.subplots(1,3,figsize=(7.05,2.50),layout='constrained')
  ax=axs[0];x=np.linspace(-1.16,1.16,250)
  ax.plot(x,x*x-1,'--',color=orange,label='Quadratic')
  points={}
  for z,f in source['samples']:
    xx=(z-last['zc'])/last['quadratic_g']
    if abs(xx)<=1.16:points.setdefault(round(xx,4),(xx,f/last['epsilon']))
  # Keep every selected sample; small open marks resolve the dense minimum.
  p=np.array(sorted(points.values()));ax.scatter(p[:,0],p[:,1],s=9,facecolors='none',edgecolors=blue,linewidths=.65,label='Exact')
  ax.axhline(0,color=muted,lw=.6)
  ax.set(xlabel=r'$(z-z_c)/g_{\rm quad}$',ylabel=r'$f_N(z)/\epsilon_N$',ylim=(-1.1,.5))
  heading(ax,'a',r'Two roots ($N=48$)')
  ax.legend(loc='upper center')
  N=np.array([v['N'] for v in r]);ax=axs[1]
  line(ax,N,[v['epsilon'] for v in r],blue,'Depth','o');ax.set_yscale('log')
  ax.set(xlabel='Atom number $N$',ylabel=r'$\epsilon_N/\gamma$',xticks=N)
  heading(ax,'b','Minimum depth')
  ax.text(.08,.12,r'$\alpha_\epsilon='+f"{-np.polyfit(N,np.log([v['epsilon'] for v in r]),1)[0]:.5f}$",transform=ax.transAxes,fontsize=7.5)
  ax=axs[2];error=100*abs(np.array([v['quadratic_relative_error'] for v in r]))
  line(ax,N,error,orange,'Error','s');ax.set_yscale('log')
  ax.set(xlabel='Atom number $N$',ylabel='Absolute relative\nhalf-gap error (%)',xticks=N)
  heading(ax,'c','Quadratic approximation')
  ax.text(.06,.14,r'$g_{\rm quad}=\sqrt{2\epsilon_N/c_N}$',transform=ax.transAxes,fontsize=7.5)
  finish(fig,'pra_coherence')


def dynamics():
  a=load('data/pra_spectral/modes_N32.json');r=next(r for r in a['records'] if abs(r['offset'])<1e-10)
  d=r['dynamics'];t=np.array(d['times']);start=np.array(r['initial_signal']);factor=np.exp(-np.mean(r['eigenvalues'])*t)
  fig,axs=plt.subplots(1,2,figsize=(7.05,2.65),layout='constrained')
  for i,ax in enumerate(axs):
    for key,label,color,ls in [('exact','Full evolution',ink,'-'),('two_modes','Two real modes',orange,'--'),('four_modes','Four modes',blue,':')]:
      y=np.array(d[key])[:,i]/start[i]*factor
      ax.plot(t,y,color=color,ls=ls,label=label)
    ax.set(xlabel=r'$t\gamma$',ylabel=r'$e^{-\bar\lambda t}\delta n(t)/\delta n(0)$',xlim=(0,12))
    heading(ax,'ab'[i],'High-branch perturbation' if i==0 else 'Fold-state preparation')
    ax.text(.04,.93,'Envelope removed',transform=ax.transAxes,fontsize=7.5)
    low,high=ax.get_ylim();ax.set_ylim(low,high+.16*(high-low))
  fig.legend(*axs[0].get_legend_handles_labels(),loc='outside upper center',ncol=3)
  finish(fig,'pra_dynamics')


def ep_loop():
  source=load('data/pra_spectral/ep_N32_loop_s17_steps24.json')
  theta=np.array([p['theta'] for p in source['points']])/(2*np.pi)
  values=np.array([p['full_operator_branches'] for p in source['points']])
  fig,axs=plt.subplots(1,2,figsize=(7.05,2.65),layout='constrained')
  for i,ax in enumerate(axs):
    for j,color,style in [(0,blue,'-'),(1,orange,'--')]:
      ax.plot(theta,values[:,j,i],color=color,ls=style,label=f'Branch {j+1}')
    ax.axvline(1,color=muted,lw=.6,ls=':')
    ax.set_xlabel(r'Loop turns $\theta/(2\pi)$')
    ax.set_ylabel(r'$\mathrm{Re}\,\lambda/\gamma$' if i==0 else r'$\mathrm{Im}\,\lambda/\gamma$')
    heading(ax,'ab'[i],'One-circuit exchange' if i==0 else 'Two-circuit return')
  fig.legend(*axs[0].get_legend_handles_labels(),loc='outside upper center',ncol=2)
  finish(fig,'pra_ep_loop')


if __name__=='__main__':
  FIG.mkdir(exist_ok=True)
  spectrum();residues();couplings();coherence();dynamics();ep_loop()
