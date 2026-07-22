#==============================================================================
#### Read extinction
#### Load the FITS hdulist using astropy.io.fits
import sys
import os, os.path
import numpy as np
import matplotlib.pyplot as plt
import csv
from scipy.stats import kde
import pandas as pd
# from galpy.util import bovy_coords

from astropy import wcs
from astropy.io import fits
from scipy.ndimage import map_coordinates
dustmapfn='extmap_bulge.fits'
hdulist=fits.open(dustmapfn)
mapds=[hdulist[0].data]

# Parse the WCS keywords in the primary HDU
w = wcs.WCS(hdulist[0].header)

dialect=csv.excel
reader= csv.reader(open('l_b.csv', 'r'),delimiter=',',dialect=dialect)
Ejmkvv = []
Ejmk2m = []

for column in reader:
    print(column[0])
    print(column[1])
    vv = str(column[0])
    ll =float(column[0])     #longitude
    bb =float(column[1])     #latitude
    ll1 = np.arctan2(np.sin(ll* np.pi/180.0), np.cos(ll* np.pi/180.0)) * 180.0/np.pi

    l = ll1
    b = bb

    #print(w)
    # Convert the data (l, b) to pixel coordinates. l and b are float arrays
    pixx, pixy = w.wcs_world2pix(l, b, 1)
    
    #Read the extinction value
    for mapd in mapds:
        ext = map_coordinates(mapd, [[pixy],[pixx]], order=0)  

        #transform from VVV to 2MASS (the map is for VVV photometry)
        ext2m = 1/0.925*ext[0] 

        #2MASS to EBV using the equations in Green+ 2018
        ebv2 = ext2m/0.489

        #Green et al. 2018
        Ag = 3.384*ebv2
        Ar = 2.483* ebv2
        Ai =  1.838 * ebv2
        Az =  1.414*ebv2
        Ay = 1.126*ebv2
        Au =  4.239*ebv2 #from Schlafly+ 2011
#=======================================================
#print(ext[0])
        Ejmkvv.append(ext[0])
        Ejmk2m.append(ext2m)

np.savetxt('extinction.dat', np.column_stack([Ejmkvv, Ejmk2m]), fmt = '%3.6f %3.6f')
