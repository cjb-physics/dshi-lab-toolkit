"""Plot synthetic validation summary: python examples/plot_validation.py OUTPUT_DIR."""
import argparse
import json
from pathlib import Path
import matplotlib.pyplot as plt


def plot(folder):
    folder=Path(folder)
    rows=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
    groups={ (r['case'],r['estimator']):r for r in rows }
    for label, names, x, xlabel, log in [
        ('linewidth',['width_10','width_25','width_50','width_100','baseline','width_250','width_500','width_1000'],[10,25,50,100,176,250,500,1000],'True RF FWHM (kHz)',True),
        ('duration',['duration_0.5','duration_1','duration_2','baseline','duration_10'],[.5,1,2,5,10],'Record duration (ms)',True),
        ('noise',['snr_-10','snr_0','snr_10','baseline','snr_30'],[-10,0,10,20,30],'Nominal time-domain SNR (dB)',False)]:
        fig,ax=plt.subplots(figsize=(7.4,4.4),layout='constrained')
        for est in ('gamma','least_squares'):
            pairs=[(z,groups[n,est]) for n,z in zip(names,x) if (n,est) in groups]
            # Omit RMSE for cases with fewer than 90% successful fits.
            xx=[z for z,r in pairs if r['nrmse'] is not None and r['success']/r['n']>=.9]
            yy=[100*r['nrmse'] for z,r in pairs if r['nrmse'] is not None and r['success']/r['n']>=.9]
            ax.plot(xx,yy,marker='o',label=est.replace('_',' '))
        if log: ax.set_xscale('log')
        ax.set(xlabel=xlabel,ylabel='Relative RMSE (%)',title='Synthetic linewidth recovery')
        ax.grid(alpha=.25); ax.legend(); fig.savefig(folder/f'validation_{label}.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,8),layout='constrained')
    names=sorted({r['case'] for r in rows})
    for i,est in enumerate(('gamma','least_squares')):
        positions=[j+(.18 if i else -.18) for j,n in enumerate(names) if (n,est) in groups]
        values=[100*groups[n,est]['success']/groups[n,est]['n'] for n in names if (n,est) in groups]
        ax.barh(positions,values,height=.32,label=est.replace('_',' '))
    ax.set(yticks=range(len(names)),yticklabels=names,xlabel='Successful fits (%)',xlim=(0,105),title='Synthetic fit success by configuration')
    ax.legend(); ax.grid(axis='x',alpha=.25); fig.savefig(folder/'validation_success.png',dpi=180); plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('folder'); plot(p.parse_args().folder)
