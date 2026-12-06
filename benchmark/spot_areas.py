from pathlib import Path
import sys
import h5py
import numpy as np
from scipy import ndimage as ndi
from astropy.stats import sigma_clipped_stats

root = Path(sys.argv[1])
threshold=30
areas=[]
noise=[]
for path in sorted(root.glob("*.h5")):
    with h5py.File(path) as f:
        data=f["raw/data"]
        for row in (len(data)//4, 3*len(data)//4):
            image=data[row].astype(float)
            _,median,_=sigma_clipped_stats(image, sigma=3)
            image-=median
            noise.append(1.4826 * np.median(np.abs(image-np.median(image))))
            labels,count=ndi.label(image>threshold,structure=np.ones((3,3)))
            sizes=np.bincount(labels.ravel(), minlength=count+1)
            smooth=ndi.gaussian_filter(image, 0.9)
            maxima=(smooth==ndi.maximum_filter(smooth,3)) & (smooth>threshold)
            maxima_ids=np.bincount(labels[maxima],minlength=count+1)
            for k,box in enumerate(ndi.find_objects(labels),1):
                if sizes[k]<3 or maxima_ids[k]!=1:
                    continue
                y,x=box
                y0,y1,x0,x1=y.start-4,y.stop+4,x.start-4,x.stop+4
                if y0<0 or x0<0 or y1>image.shape[0] or x1>image.shape[1]:
                    continue
                near=labels[y0:y1,x0:x1]
                if np.any((near!=k)&(near!=0)&(sizes[near]>=3)):
                    continue
                areas.append(sizes[k])
print("44 calibration frames, median noise, sigma", np.median(noise))
print("Isolated single-peak candidates",len(areas))
print("Candidate areas at p50, p90, p95, p99",np.percentile(areas,[50,90,95,99]))
