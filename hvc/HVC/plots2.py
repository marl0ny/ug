# TODO: fit three gaussians for CHVC_G321.0 14.9 109.fits
# One component always seem spherical
# Two components may have a head tail structure
# Note there is a parameter in ROHSA that gives an upper bound on the number of channels?
# For the last plot ended up picking up on some other piece of data

# Present all information on a cloud by cloud basis
# instead of presenting each piece of information on
# all clouds.
# Find the number of cloods that are relatively isolated
# Find the histogram of the cmn fraction.
# Relation between different complexes?
# Take a random sample on non T flag samples, and compare it with those with the T flag.
# Look at the MOSS paper, look at what they thought was interesting
# Also look at the IPASS(?) paer, look at what they thought was interesting.
# What can we do with modern data, and modern analysis?

try:
    import numpy as np
    import pandas as pd
    from astropy.io import fits    
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches
    from hvc_helpers import *
except ImportError:
    pass

import platform
cubes = {}
import glob
import cv2
fits_files = glob.glob("./PROJ_MOSS/*.fits")
k = 0
show_plots = True
for name in fits_files:
    if k < 3:
        if "PROJ_MOSS" in name:
            print(name)
            hdu = fits.open("%s" % name)
            if platform.system() == 'Windows':
                name = name.split("\\")[-1]
            else:
                name = name.split("/")[-1]
        else:
            hdu = fits.open("./PROJ_MOSS/%s" % name)
        name2 = name.replace("-", " ")
        name2 = name2.replace("+", " ")
        strlist = name2.split(" ")
        long, lat, _ = strlist
        long = float(long[6:])
        lat = float(lat)
        cube = hdu[1].data
        square = hdu[2].data
        err_scalar = 0.01
        # TODO
        ierr = err_scalar*np.ones([square.shape[0], square.shape[1]])
        icube = InteractiveCube(cube, hdu[0].header, unc=ierr)
        # print(cube.shape)
        # print(lat)
        # print(long)
        min_lat = lat - 0.55
        max_lat = lat + 0.55
        min_long = long - 0.55
        max_long = long + 0.55
        icube2 = icube.get_slice(np.amin(icube.velocity)*1000.0,
                                np.amax(icube.velocity)*1000.0, 
                                min_lat, max_lat,
                                min_long, max_long)
        try:
            icube2.get_extent()
        except ValueError:
            min_lat = -lat-0.55
            max_lat = -lat+0.55
            icube2 = icube.get_slice(np.amin(icube.velocity)*1000.0,
                                np.amax(icube.velocity)*1000.0, 
                                min_lat, max_lat,
                                min_long, max_long)
        # print(icube2.x, icube2.y)
        # print(icube2.get_extent())
        if show_plots:
            plt.close()
            fig = plt.figure(dpi=120)
            axes = fig.subplots(nrows=1, ncols=2)
            
            # Do some cv2 stuff
            params = cv2.SimpleBlobDetector_Params()
            # Change thresholds
            params.minThreshold = 0
            params.maxThreshold = 400
            params.minArea = 20
            detector = cv2.SimpleBlobDetector_create(params)
            invsq_ui8 = np.array(icube.get_column_density()*255.0/np.amax(
                                 np.copy(icube.get_column_density())), np.uint8)
            invsq_ui8 = cv2.bitwise_not(invsq_ui8)
            kp = detector.detect(invsq_ui8)
            print(kp[0])
            
            
            im0 = axes[0].imshow(icube.get_column_density(), extent=icube.get_extent(), cmap='binary_r')
            im1 = axes[1].imshow(icube2.get_column_density(), extent=icube2.get_extent())
            axes[0].set_title("View of Entire Cube")
            rect = patches.Rectangle((min_long, min_lat), 
                                    1.1, 1.1,linewidth=0.5, 
                                    edgecolor="white" 
                                    ,facecolor='none'
                                    )
            axes[0].add_patch(rect)
            axes[1].set_title("Closer View")
            axes[0].set_xlabel("Galactic Longitude (deg)")
            axes[1].set_xlabel("Galactic Longitude (deg)")
            axes[0].set_ylabel("Galactic Latitude (deg)")
            fig.suptitle("Column Density of %s" % name)
            cb1 = fig.colorbar(im0, ax=axes[0], orientation="horizontal")
            cb2 = fig.colorbar(im1, ax=axes[1], orientation="horizontal")
            plt.show()
        cubes[name] = icube2
        # plt.savefig(name + ".jpg")
        k += 1