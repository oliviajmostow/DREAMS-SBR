import numpy as np
import sys
import h5py
from eda2 import cut_data
import time 


start_time = time.time()
#commented lines are for bootstrapping
def med(box, path, sog, swg_min, swg_max):
    with h5py.File(path,'r') as f:
        data = f['Rsp']
        swg_range = [swg_min, swg_max]
        cut_all, minbin, maxbin = cut_data(box, sog, swg_range)
        data = data[cut_all]
        data = data[~np.isnan(data)]
        #boot_medians = np.zeros(boot_samples)
        init_median = np.median(data)
        #for i in range(boot_samples):
         #   rand = np.random.default_rng()
          #  sample = rand.choice(data, size=len(data))
           # boot_medians[i] = np.median(sample)
    return init_median
    #return init_median, np.median(boot_medians), np.std(boot_medians)

def main(sog, swg_min, swg_max, nboxes=1024):
    boxes = range(nboxes)
    sog = int(sog)
    swg_min = int(swg_min)
    swg_max = int(swg_max)
    medians = np.zeros(nboxes)
    errors = np.zeros(nboxes)
    init_medians = np.zeros(nboxes)
    for box in boxes:
        if sog == 1:
            path = f'./catalogs/box{box}.hdf5'
        else:
            path = f'./catalogs/sog{sog}_box{box}.hdf5'
        init_medians[box] = med(box, path, sog, swg_min, swg_max)
        #init_medians[box], medians[box], errors[box] = bootstrap(box, path, swg_max, boot_samples)
    with h5py.File(f'./catalogs/sog{sog}_{swg_min}to{swg_max}_medians.hdf5', 'w') as f:
        f.create_dataset('median', data=init_medians)
        f.create_dataset('box', data=boxes)
        #f.create_dataset('boot_err', data=errors)
    return

if __name__== '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3])
    print("--- %s seconds ---" % (time.time() - start_time))
