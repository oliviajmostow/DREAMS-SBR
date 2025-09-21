import numpy as np
import h5py
from scipy.stats import pearsonr
import sys
import shared_data
import matplotlib.pyplot as plt
#read in data from one box
#convert Rs to z-scores
#save standardized smoothings

nboxes = 1024
boxes = range(nboxes)
sog_array = range(1,5)
fig, ax = shared_data.set_plot_params(nrows=2, sharey='all', ncols=2)
ax1 = ax[0,0]
ax3 = ax[1,0]
ax2 = ax[0,1]
ax4 = ax[1,1]
ax_list = [ax1, ax2, ax3, ax4]
text_list = ['first order', 'second order', 'third order', 'fourth order']
n_list = [10640, 10080, 10080, 10080]
#remove the 7 boxes with null values
nulls = [135, 474, 493, 638, 654, 676, 735]
box_cut = [x for x in range(nboxes) if x not in nulls]
print(len(box_cut))
#boxes = [x for x in range(nboxes) if x!=3]
for i, sog in enumerate(sog_array):
    print(f'Calculating means for smoothing order = {sog}...')
    Rsp = np.zeros((nboxes, n_list[i]))
    grad_smooth = np.zeros((nboxes, n_list[i]))
    z = np.zeros((nboxes, n_list[i]))
    nrb = np.zeros((nboxes, n_list[i]))
    for box in boxes:
        if (i==0):
            path = f'./catalogs/box{box}.hdf5'
            swg_array = np.arange(3,41,2)
        elif (i==1):
            path = f'./catalogs/sog{sog}_box{box}.hdf5'
            swg_array = np.arange(5,41,2)
        else:
            path = f'./catalogs/sog{sog}_box{box}.hdf5'
            swg_array = np.arange(5,41,2)
        with h5py.File(path, 'r') as f:
            Rsp[box,:] = f['Rsp']
            grad_smooth[box,:] = f['smooth_window_gradient']
            grad_smooth[box,:] = grad_smooth[box,:]
            nrb[box,:] = f['n_radial_bins']
    swg = grad_smooth.flatten()
    nrb = nrb.flatten()
    R_flat = Rsp.flatten()
    spacing = np.zeros(len(nrb))
    scale = np.zeros(len(nrb))
    for j in range(len(nrb)):
        spacing = np.logspace(.1,4,int(nrb[j]))
        diff = np.log10(spacing[1:]/spacing[:-1])[0]
        scale[j] = swg[j]*diff
    for j in range(len(swg)):
        if nrb[j] == 223:
            swg[j] = swg[j]/3
        elif nrb[j] == 371:
            swg[j] = swg[j]/5
            #swd[i] = swd[i]/5
        elif nrb[j] ==519:
            swg[j] = swg[j]/7
            #swd[i] = swd[i]/7
        elif nrb[j] == 667:
            swg[j] = swg[j]/9
    means = np.zeros(len(swg_array))
    medians = np.zeros(len(swg_array))
    for k,window in enumerate(swg_array):
        Rsp_sub = R_flat[swg==window]
        #this cut is wrong, should just be by null values
        means[k] = np.mean(Rsp_sub[~np.isnan(Rsp_sub)])
        medians[k] = np.median(Rsp_sub[~np.isnan(Rsp_sub)])
    ax_list[i].scatter(swg_array*diff, means, color='black', label='mean', s=80)
    ax_list[i].scatter(swg_array*diff, medians, color='black', label='median', s=80, alpha=0.3)
    ax_list[i].legend(frameon="False")
    ax_list[i].set_xlabel(r'$\Delta \rm {log(r)}_{\rm grad}$')
    ax_list[i].set_ylabel(r'$R_{\rm sp}/R_{200 \rm m}$')
    ax_list[i].annotate(text_list[i], (0.12,0.12), fontsize=32, color='black', xycoords='axes fraction')
fig.savefig('./plots/allorders.pdf')
