import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import numpy as np
import time as time
from plot_params import set_plot_params
#import torreylabtools.simread
import simread
from torreylabtools.proj_analysis_tools import splashback
import h5py
import time
import sys
from copy import deepcopy

start_time = time.time()
smoothing_multiple_factors = np.arange(1,13,2)
nrb_list = np.array([75,223,371,519,667])
swd_list = np.array([1,3,5,7])
nsps_list = np.array([150,175,200,225,250,275,300])
kernel_list = np.array([-1.,1.])
hsml_list = np.array([False, True])
plot_Rsp = False #plot only failure cases

def main(box, sog, subsample, sub_size):
    sog = int(sog)
    sub_size = int(sub_size)
    subsample = bool(int(subsample))
    onebox(box, sog, subsample, sub_size)
    return

def est_Rsp(box, sog, swg_list, swd_list=swd_list, nrb_list=nrb_list, nsps_list=nsps_list, subsample=False, sub_size=10000, kernel_list=kernel_list, hsml_list=hsml_list, plot_Rsp=plot_Rsp, filepath='./plots/',min_radius=.1, max_radius=4., snapnr=90, target_ngb=32):
   
    #create empty arrays to store parameter values
    total_length = len(swg_list)*len(swd_list)*len(nrb_list)*len(nsps_list)*len(kernel_list)*len(hsml_list)
    nrb = np.zeros(total_length)
    swgs = np.zeros(total_length)
    swds = np.zeros(total_length)

    nsps = np.zeros(total_length)
    kernels = np.zeros(total_length)
    hsml = np.zeros(total_length)
    Rsp = np.zeros(total_length)
    minslopes = np.zeros(total_length)
    index = 0
    print(total_length)
    print(f'Calculating Rsp for box {box}')
    for i, n_radial_bins in enumerate(nrb_list):
        smf = smoothing_multiple_factors[i]
        for n_samples_per_shell in nsps_list:
            for kernel in kernel_list:
                for fixedhsml in hsml_list:
                    splashback_0 = splashback.splashback_analysis(snapnr, box, min_radius = min_radius, max_radius = max_radius, n_radial_bins = n_radial_bins, n_samples_per_shell = n_samples_per_shell)
                    splashback_0.load_MW_data(subsample=subsample, sub_size=sub_size)
                    splashback_0.set_density_array3d(kernel=kernel,target_ngb=target_ngb, fixedhsml = fixedhsml)
                    for swd in swd_list*smf:
                        for swg in swg_list*smf:
                            splashback_i = deepcopy(splashback_0)
                            splashback_i.set_gradient_array3d(smooth_order_grad=sog, smooth_window_density=swd, smooth_window_grad=swg)
                            radius = splashback_i.return_radius()
                            density = splashback_i.return_density('DM', mode='3D')
                            gradient = splashback_i.return_gradient('DM', mode='3D')
                            try:
                                Rsp_est, minslope = splashback_i.find_sbr('DM', mode='3D')
                            except:
                                Rsp_est = np.nan
                                minslope = np.nan
                                print('Did not find minimum')
                            print(f'Rsp = {Rsp_est}')
                            print(f'Min = {minslope}')
                            Rsp[index] = Rsp_est
                            nrb[index] = n_radial_bins
                            swgs[index] = swg
                            swds[index] = swd
                            nsps[index] = n_samples_per_shell
                            kernels[index] = kernel
                            hsml[index] = fixedhsml
                            minslopes[index] = minslope
                            index +=1
                            sys.exit()

                            if plot_Rsp or np.isnan(Rsp_est):
                                fig, ax = set_plot_params(nrows=1, ncols=2, sharey='none')
                                dens_ax = ax[0]
                                slope_ax = ax[1]
                                dens_ax.plot(radius, density, color='black', alpha=0.7)
                                slope_ax.plot(radius, gradient, color='black', alpha=0.7)
                                dens_ax.set_yscale('log')
                                dens_ax.set_xscale('log')
                                slope_ax.set_xscale('log')
                                dens_ax.set_xlabel(r'$\rm R/\rm {R_{200}}$')
                                slope_ax.set_xlabel(r'$\rm R/\rm {R_{200}}$')
                                dens_ax.set_ylabel(r'Density ($M_{\odot}$/$\rm{kpc}^{3}$)')
                                if not np.isnan(Rsp_est):
                                    slope_ax.axvline(x=Rsp_est, linestyle='--', color='black', label=r'$\rm {R_{sp}}$', alpha=0.5)
                                    dens_ax.axvline(x=Rsp_est, linestyle='--', color='black', label=r'$\rm {R_{sp}}$', alpha=0.5)
                                    filepath_new = filepath
                                else:
                                    filepath_new = f'{filepath}failed_ests/'
                                slope_ax.legend()
                                dens_ax.legend()
                                fig.savefig(f'{filepath_new}box{box}_{swd}swd_{swg}swg_{sog}sog_{n_radial_bins}nrb_{n_samples_per_shell}sps_{kernel}kernel_{fixedhsml}fixedhsml.pdf', bbox_inches='tight')
                                plt.close('all')
    return Rsp, nrb, swds, swgs, nsps, kernels, hsml, minslopes

def onebox(box, sog, subsample, sub_size):
    #range of gradient smoothing window depends on order
    if sog == 1:
        swg_list = np.arange(5,9,2)
    if sog == 2:
        swg_list = np.arange(11,21,2)
    if sog == 3:
        swg_list = np.arange(15,23,2)
    if sog == 4:
        swg_list = np.arange(23,31,2)
    
    out_file_name = f'./catalogs/test_sog{sog}_box{box}_min.hdf5'
    
    with h5py.File(out_file_name, 'w') as f:
        Rsp, nrb, swds, swgs, nsps, kernels, hsml, minslopes = est_Rsp(box, sog, swg_list, filepath=f'./plots/', subsample=subsample, sub_size=sub_size)
        f.create_dataset('Rsp', data=Rsp)
        f.create_dataset('n_radial_bins', data=nrb)
        f.create_dataset('smooth_window_density', data=swds)
        f.create_dataset('smooth_window_gradient', data=swgs)
        f.create_dataset('n_samples_per_shell', data=nsps)
        f.create_dataset('kernel', data=kernels)
        f.create_dataset('hsml', data=hsml)
        f.create_dataset('minslope', data=minslopes)
    return

if __name__ == "__main__":
    main(sys.argv[1:][0], sys.argv[1:][1], sys.argv[1:][2], sys.argv[1:][3])
    print("--- %s seconds ---" % (time.time() - start_time))
