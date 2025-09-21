import numpy as np
#import sys
import h5py
#import shared_data
import pandas as pd
#from matplotlib import rc
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.stats import pearsonr
#from scipy.stats import norm, gaussian_kde
import os
import sys
import plot_splashback

def main():
    ## plot parameters 
    plt.rc('font',**{'family':'STIXGeneral'})
    plt.rc('text', usetex=True)
    plt.rc('font', size=12)
    plt.rc('axes', titlesize=16)
    plt.rc('axes', labelsize=32)
    plt.rc('xtick', labelsize=24)
    plt.rc('ytick', labelsize=24)
    plt.rc('legend', fontsize=16)
    plt.rc('lines', linewidth=4)
    nbins=10
    idx = set(range(1024))
    err_list = set([138, 474, 493, 638, 654, 676, 735])
    idx_sub = idx.difference(err_list)
    idx_sub = np.array(list(idx_sub))
    print(len(idx_sub))
    allpath = f'./catalogs/sog4_23to29_medians.hdf5'
    with h5py.File(allpath, 'r') as f:
        Rsp_all = np.array(f['medians_new'])
        Rsp_all = Rsp_all[idx_sub]
    subpath = f'./catalogs/sub_size5.0k_sog4_23to29_medians.hdf5'
    with h5py.File(subpath, 'r') as f:
        Rsp_sub = np.array(f['medians'])
        Rsp_sub = Rsp_sub[idx_sub]
    #eventually should exclude boxes w/ missing values
    gs = gridspec.GridSpec(ncols = 2, nrows = 2, width_ratios = [6,1], height_ratios = [1,6], wspace=0.00, hspace=0.00,left=0.05, right=0.95, bottom=0.05, top=0.95)
    fig = plt.figure(figsize=(10,10))
    ax       = fig.add_subplot(gs[1,0])
    ax_histx = fig.add_subplot(gs[0,0],sharex=ax)
    ax_histy = fig.add_subplot(gs[1,1],sharey=ax)
    ax_histx.hist(Rsp_all, bins=nbins, color='red', alpha=0.7, zorder=1)
    ax_histy.hist(Rsp_sub, bins=nbins, orientation='horizontal', color='dodgerblue', alpha=0.7)
    ax_histx.axis('off')
    ax_histy.axis('off')
    ax.tick_params('both', which='both', length=8, direction='in', bottom=True, top=True, left=True, right=True)
    for axis in ['top','bottom','left','right']:
            ax.spines[axis].set_linewidth(2)
    ax.scatter(Rsp_all, Rsp_sub, color='black', s=200, zorder=5, alpha=0.5)
    corr = pearsonr(Rsp_all, Rsp_sub)[0]
    Rlabel = ax.annotate(f'R={np.round(corr, 2)}', (0.115, 0.8), xycoords='figure fraction', fontsize=32)
    Rlabel.set_zorder(10)
    x = np.linspace(0.25,3.0)
    ax.plot(x,x,ls='--', color='lightgrey')
    ax.set_ylabel(f'5k Subsample')
    ax.set_xlabel(f'All')
    ax.set_xlim(0.25,3.0)
    ax.set_ylim(0.25,3.0)
    ax.set_xticks(ticks=np.arange(.5,3.,0.5))
    ax.set_yticks(ticks=np.arange(.5,3.,0.5))
    fig.savefig(f'./plots/subscatter.pdf', bbox_inches='tight')
    return 

if __name__ == "__main__":
    main()


