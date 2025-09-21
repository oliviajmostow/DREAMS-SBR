import numpy as np
#import sys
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

    variant = 'hsml'
    kernel1=-1.0
    kernel2=-1.0
    pad = 0.1
    nbins=25
    nboxes=1024

    #read in varied nsamples data
    file_list = os.listdir('./Rsp_estimates/nradial_allboxes')
    file_list = np.sort(np.array(file_list))
    print(file_list)
    Rsp_n = np.zeros([len(file_list), nboxes])
    corr_list = np.zeros(len(file_list)-1)
    boxes = np.arange(0,nboxes)
    n = np.array([75,223, 371, 519])
    for i in range(len(file_list)):
        Rsp_n[i,:] = pd.read_csv(('./Rsp_estimates/nradial_allboxes/' + file_list[i]))['Rsp']
        if (i != 0):
            gs = gridspec.GridSpec(ncols = 2, nrows = 2, width_ratios = [6,1], height_ratios = [1,6], wspace=0.00, hspace=0.00,left=0.05, right=0.95, bottom=0.05, top=0.95)
            fig = plt.figure(figsize=(10,10))
            ax       = fig.add_subplot(gs[1,0])
            ax_histx = fig.add_subplot(gs[0,0],sharex=ax)
            ax_histy = fig.add_subplot(gs[1,1],sharey=ax)
            ax_histx.hist(Rsp_n[i-1,:], bins=nbins, color='red', alpha=0.7, zorder=1)
            ax_histy.hist(Rsp_n[i,:], bins=nbins, orientation='horizontal', color='dodgerblue', alpha=0.7)
            ax_histx.axis('off')
            ax_histy.axis('off')
            ax.tick_params('both', which='both', length=8, direction='in', bottom=True, top=True, left=True, right=True)
            for axis in ['top','bottom','left','right']:
                ax.spines[axis].set_linewidth(2)
            #filtering for outliers to label
            delta_Rsp = Rsp_n[i-1,:] - Rsp_n[i,:]
            mu = np.mean(delta_Rsp)
            sigma = np.std(delta_Rsp)
            gtr2sigma_delta = (delta_Rsp>(2*sigma + mu))|(delta_Rsp<(mu - 2*sigma))
            outliers_x = Rsp_n[i-1,:][gtr2sigma_delta]
            outliers_y = Rsp_n[i,:][gtr2sigma_delta]
            non_outliers_x = Rsp_n[i-1,:][gtr2sigma_delta==False]
            non_outliers_y = Rsp_n[i,:][gtr2sigma_delta==False]
            text = boxes[gtr2sigma_delta]
            print(text)
            print(f'Number of outliers = {len(text)}')
            ax.scatter(outliers_x, outliers_y, color='black', marker='^', s=200, zorder=6)
            for j, txt in enumerate(text):
                ax.annotate(txt, (outliers_x[j], outliers_y[j]), fontsize=24)
            ax.scatter(non_outliers_x, non_outliers_y, color='grey', s=200, zorder=5, alpha=0.8)
            corr_list[i-1] = pearsonr(Rsp_n[i-1,:], Rsp_n[i,:])[0]
            Rlabel = ax.annotate(f'R={np.round(corr_list[i-1], 2)}', (0.115, 0.8), xycoords='figure fraction', fontsize=32)
            Rlabel.set_zorder(10)
            ax.set_ylabel(f'N={n[i]}')
            ax.set_xlabel(f'N={n[i-1]}')
            ax.set_xlim(0.25,3.0)
            ax.set_ylim(0.25,3.0)
            ax.set_xticks(ticks=np.arange(.5,3.,0.5))
            ax.set_yticks(ticks=np.arange(.5,3.,0.5))
            fig.savefig(f'./plots/nradial_allboxes/x{n[i-1]}_y{n[i]}.pdf', bbox_inches='tight')
            for box in text:
                #print(Rsp_n[i,box])
                n_radial_bins1=n[i-1]
                n_radial_bins2=n[i]
                print(box)
                print(f'n_x = {n_radial_bins1}')
                plot_splashback.plot_splashback(box, n_radial_bins1, n_radial_bins2, f'./plots/nradial_allboxes/box{box}_x{n_radial_bins1}_y{n_radial_bins2}_densityslope.pdf')
    print(corr_list)
    return

if __name__ == "__main__":
    main()


