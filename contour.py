import numpy as np
from shared_data import set_plot_params
from colossus.halo import splashback
import h5py
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from colossus.cosmology import cosmology
from colossus.lss import peaks
import scipy.stats as stats
from mpl_toolkits.axes_grid1.axes_divider import make_axes_locatable
elw = 2.5 #errorbar size
cosmology.setCosmology('planck18')
snaps = np.array([71, 73, 75]) #earlier snapshots used to calculate gamma
snaps = np.tile(snaps, 3)
p = 87 #percentile to compare to
fs = 32 #font size
gamma = np.zeros((len(snaps), 1024))
for i, snap in enumerate(snaps):
    with h5py.File(f'./catalogs/gamma_endsnap{snap}.hdf5', 'r') as f:
        gamma[i,:] = np.array(f['gamma'])
distpath = './catalogs/order4_summary_swg23to29.hdf5'
with h5py.File(distpath, 'r') as f:
    mean = np.array(f['mu'])
    box = np.array(f['box'])
    flag4 = np.array(f['gmm_flag4'])
    flag3 = np.array(f['gmm_flag3'])
    sigma = np.array(f['sigma'])
    b = np.array(f['b'])
    med_min = np.array(f['medmin'])
    mean_min = np.array(f['meanmin'])
vmin = np.min(med_min)
vmax = np.max(med_min)
with h5py.File('./catalogs/sog4_23to29_medians.hdf5', 'r') as f:
    #meds = np.array(f['median'])
    meds = np.array(f['medians_new'])
    q1 = np.array(f['q1'])
    q3 = np.array(f['q3'])
    q025 = np.array(f['q025'])
    q975 = np.array(f['q975'])
meds = medians_new
x = np.arange(-0.5,4,.1)
#range is 5e11 to 2.5e12 Msun
M = 1.5e12*0.6909 #use mean
nu200 = peaks.peakHeight(M, z=0)
maxnu = peaks.peakHeight(2.5e12*0.6909, z=0)
minnu = peaks.peakHeight(5e11*0.6909, z=0)
diemer_2020 = splashback.splashbackModel('RspR200m', Gamma=x, nu200m=nu200, z=0, model='diemer20', rspdef=f'percentile{p}')[0]
#xlabels = np.array(['$\Gamma$ (5.6 Gyr)', '$\Gamma$ (4.6 Gyr)','$\Gamma$ (5.6 Gyr)','$\Gamma$ (4.6 Gyr)'])
xlab = np.array(['$\Gamma$ (5.6 Gyr)', '$\Gamma$ (5.1 Gyr)', '$\Gamma$ (4.6 Gyr)'])
xlabels = np.tile(xlab, 3)
scatter = splashback.modelDiemer20MspM200mScatter(Gamma=x, nu200m=nu200,z=0, rspdef='percentile75')
fig, ax = set_plot_params(ncols=3, nrows=2, sharey='none')
diemer20_min = splashback.splashbackModel('RspR200m', Gamma=x, nu200m=minnu, z=0, model='diemer20', rspdef=f'percentile{p}')[0]
diemer20_max = splashback.splashbackModel('RspR200m', Gamma=x, nu200m=maxnu, z=0, model='diemer20', rspdef=f'percentile{p}')[0]
norm = matplotlib.colors.Normalize(vmin=vmin, vmax=vmax)
sm = matplotlib.cm.ScalarMappable(norm=norm, cmap='plasma')
cb = fig.colorbar(sm,ax=ax, label='Minimum Slope', orientation='vertical')
cb.ax.tick_params(labelsize=30)
cb.set_label('Minimum Slope', size=48)
cb.outline.set_edgecolor('black')
cb.outline.set_linewidth(3) 
slopethresh = np.array([0, -4., -5.])
slopethresh = np.array([0,-6])
slopethresh = np.repeat(slopethresh, 3)
print(slopethresh)
extent = (-0.5, 4.1, 0.8, 2.4)
levels = 6
s=120
cmap = 'plasma'

for i, axis in enumerate(ax.flatten()):
    cut = (~np.isnan(gamma[i])) & (flag4==0) & (med_min < slopethresh[i])
    X = gamma[i,:][cut]
    #print(X.shape)
    Y = meds[cut]
    #print(Y.shape)
    x0,y0 = np.meshgrid(X,Y)
    grid_coords = np.append(x0.reshape(-1,1),y0.reshape(-1,1),axis=1)
    #Z is the density of points, either from density est or histogram
    #Z, xedges, yedges, image = axis.hist2d(X, Y, cmap=cm.PRGn, bins=10)
    gkde = stats.gaussian_kde(np.array([X,Y]))
    x_arr = np.linspace(min(X), max(X), 400)
    y_arr = np.linspace(min(Y), max(Y), 400)
    pgx, pgy = np.meshgrid(x_arr, y_arr)
    pg_coords = np.append(pgx.reshape(-1,1),pgy.reshape(-1,1),axis=1)
    Z = gkde(pg_coords.T)
    #print(Z.shape)
    Z = Z.reshape(int(np.sqrt(len(Z))), int(np.sqrt(len(Z))))
    #axis.imshow(Z, extent=extent, cmap=cmap, norm=norm)
    value = np.median(med_min[cut])
    print(value)
    rgba_color = np.array(sm.to_rgba(value))
   # print(rgba_color.shape)
    #axis.contour(Z, levels=levels, colors=rgba_color.reshape(-1,4), origin='lower', extent=extent)
    axis.scatter(gamma[i,:][cut], meds[cut], alpha=0.75, s=s, c=med_min[cut], norm=norm, cmap=cmap) 
    axis.plot(x, diemer_2020, color='k', label=f'Diemer 2020, {p}th percentile')
    #axis.set_xlabel(xlabels[i])
    axis.plot(x, diemer20_min*(10**(-2*scatter)), color='lightgrey', label = r'$2\sigma$ scatter', ls='--')
    axis.plot(x, diemer20_max*(10**(2*scatter)), color='lightgrey', ls='--')
    axis.annotate(r'$\rm {dlog}\rho/\rm{dlog}r < $' + f'{slopethresh[i]}', (.45,.08),
            color=rgba_color.reshape(-1,4), xycoords='axes fraction', fontsize=20)
    y1 = diemer20_max*(10**(2*scatter))
    y2 = diemer20_min*(10**(-2*scatter))
    axis.fill_between(x, y1, y2, color='lightgrey', alpha=0.3)
    axis.set_xlim(0,4.)
    yerr_cut = np.zeros([2,len(meds[cut])])
    for k in range(2):
        yerr_cut[k,:] = yerr[k,:][cut]
    axis.errorbar(gamma[i,:][cut], meds[cut], capsize=6, yerr=yerr_cut, ls='none',c='k', label='IQR',alpha=0.4, elinewidth=elw) #c=med_min[cut], norm=norm, cmap=cmap)
    axis.legend(frameon=False, loc='upper right')
ax[0,0].set_ylabel('Median Rsp/R200', fontsize=fs)
ax[1,0].set_ylabel('Median Rsp/R200', fontsize=fs)
#ax[2,0].set_ylabel('Median Rsp/R200', fontsize=fs)
for i in range(3):
    ax[1,i].set_xlabel(xlabels[i], fontsize=fs)
#plt.subplots_adjust(hspace=0.1, wspace=0.1)
fig.savefig('./plots/gamma.pdf', bbox_inches='tight')
