import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import numpy as np
import time as time
import shared_data
import torreylabtools.simread
from torreylabtools.proj_analysis_tools import splashback
import h5py
import sys

Nref=75
smooth_window_density=3
smooth_window_grad=19
fixedhsml=False
if fixedhsml:
        hsml = 'fixed'
else:
        hsml = 'adaptive'

def plot_splashback(box, n_radial_bins1, n_radial_bins2, filepath):
    snapnr = 90
    kernel1 = -1.0
    kernel2 = -1.0
    h = 0.6909
    min_radius = 0.1
    max_radius = 4.0
    n_samples_per_shell = 300
    print(f'Calculating Rsp for box {box}')
    fig, ax = shared_data.set_plot_params(nrows=1, ncols=2)
    dens_ax = ax[0]
    slope_ax = ax[1]
    targets = [32]
    particletypes = ['DM'] 
        
    #lower number of bins (Rsp1)
    splashback_1 = splashback.splashback_analysis(snapnr, box, min_radius = min_radius, max_radius = max_radius, n_radial_bins = n_radial_bins1, n_samples_per_shell = n_samples_per_shell)
    print('Loading data...')
    splashback_1.load_cutout_data()
    print('Calculating density arrays and Rsp (1)...')
    splashback_1.set_density_array('DM', kernel=kernel1,target_ngb=targets[0], fixedhsml=fixedhsml)
    splashback_1.set_gradient_array('DM', Nref=Nref, set_smoothings=True, smooth_window_density=smooth_window_density, smooth_window_grad=smooth_window_grad)
    radius1 = splashback_1.return_radius()
    density1 = splashback_1.return_density('DM', mode='3D')
    gradient1 = splashback_1.return_gradient('DM', mode='3D')
    Rsp1 = splashback_1.find_sbr('DM', mode='3D')


    #higher number of bins (Rsp2)
    splashback_2 = splashback.splashback_analysis(snapnr, box, min_radius = min_radius, max_radius = max_radius, n_radial_bins = n_radial_bins2, n_samples_per_shell = n_samples_per_shell)
    print('Loading data...')
    splashback_2.load_cutout_data()
    print('Calculating density arrays and Rsp (2)...')
    splashback_2.set_density_array('DM', kernel=kernel2,target_ngb=targets[0], fixedhsml=fixedhsml)
    splashback_2.set_gradient_array('DM', smooth_window_density=smooth_window_density, smooth_window_grad=smooth_window_grad,Nref=Nref, set_smoothings=True)
    radius2 = splashback_2.return_radius()
    density2 = splashback_2.return_density('DM', mode='3D')
    gradient2 = splashback_2.return_gradient('DM', mode='3D')
    Rsp2 = splashback_2.find_sbr('DM', mode='3D')

    print('Plotting density and Rsp...')
    dens_ax.plot(radius2, density2, color='dodgerblue', label=f'N={n_radial_bins2}', alpha=0.7)
    slope_ax.plot(radius2, gradient2, color='dodgerblue', label=f'N={n_radial_bins2}', alpha=0.7)
    dens_ax.plot(radius1, density1, color='red', label=f'N={n_radial_bins1}', alpha=0.7)
    slope_ax.plot(radius1, gradient1, color='red', label=f'N={n_radial_bins1}', alpha=0.7)

    dens_ax.set_yscale('log')
    dens_ax.set_xscale('log')
    slope_ax.set_xscale('log')
    dens_ax.set_xlabel(r'$\rm R/\rm {R_{200}}$')
    slope_ax.set_xlabel(r'$\rm R/\rm {R_{200}}$')
    dens_ax.set_ylabel(r'Density ($M_{\odot}$/$\rm{kpc}^{3}$)')
    slope_ax.axvline(x=Rsp2, linestyle='--', color='dodgerblue', label=r'$\rm {R_{sp}}$', alpha=0.5)
    dens_ax.axvline(x=Rsp2, linestyle='--', color='dodgerblue', label=r'$\rm {R_{sp}}$', alpha=0.5)
    slope_ax.axvline(x=Rsp1, linestyle='--', color='red', alpha=0.5)
    dens_ax.axvline(x=Rsp1, linestyle='--', color='red', alpha=0.5)
    slope_ax.legend()
    dens_ax.legend()

    fig.savefig(filepath, bbox_inches='tight')
