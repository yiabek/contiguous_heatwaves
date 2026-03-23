#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun 20 16:21:38 2023

@author: yiannabekris
"""

## Import necessary modules
import numpy as np
import xarray as xr
import cc3d
import sys
from scipy import ndimage
from timeit import default_timer as timer
year_idx = int(sys.argv[2]) # argv[2] because you need the 2nd arg from the job array script

# ======================================================================
# radius of Earth to get areas of each grid cell
def earth_radius(lat):
    '''
    calculate radius of Earth assuming oblate spheroid
    defined by WGS84
    
    Input
    ---------
    lat: vector or latitudes in degrees  
    
    Output
    ----------
    r: vector of radius in meters
    
    Notes
    -----------
    WGS84: https://earth-info.nga.mil/GandG/publications/tr8350.2/tr8350.2-a/Chapter%203.pdf
    
    Credit to Luke Gloege
    '''
    from numpy import deg2rad, sin, cos

    # define oblate spheroid from WGS84
    a = 6378137
    b = 6356752.3142
    e2 = 1 - (b**2/a**2)
    
    # convert from geodecic to geocentric
    # see equation 3-110 in WGS84
    lat = deg2rad(lat)
    lat_gc = np.arctan( (1-e2)*np.tan(lat) )

    # radius equation
    # see equation 3-107 in WGS84
    r = (
        (a * (1 - e2)**0.5) 
         / (1 - (e2 * np.cos(lat_gc)**2))**0.5 
        )

    return r

# Calculates area of each grid cell
def area_grid(lat, lon):
    """
    Calculate the area of each grid cell
    Area is in square meters
    
    Input
    -----------
    lat: vector of latitude in degrees
    lon: vector of longitude in degrees
    
    Output
    -----------
    area: grid-cell area in square-meters with dimensions, [lat,lon]
    
    Notes
    -----------
    Based on the function in
    https://github.com/chadagreene/CDT/blob/master/cdt/cdtarea.m
    
    Credit to Luke Gloege
    """
    from numpy import meshgrid, deg2rad, gradient, cos
    from xarray import DataArray

    xlon, ylat = meshgrid(lon, lat)
    R = earth_radius(ylat)

    dlat = deg2rad(gradient(ylat, axis=0))
    dlon = deg2rad(gradient(xlon, axis=1))

    dy = dlat * R
    dx = dlon * R * cos(deg2rad(ylat))

    area = dy * dx
    
    area = abs(area)

    xda = DataArray(
        area,
        dims=["latitude", "longitude"],
        coords={"latitude": lat, "longitude": lon},
        attrs={
            "long_name": "area_per_pixel",
            "description": "area per pixel",
            "units": "m^2",
        },
    )
    
    
    total_area = xda.sum(['latitude','longitude'])
    
    np_area = xda.to_numpy()

    ## If area is negative, make positive
    np_area[np_area < 0] = np_area[np_area < 0] * -1

    np_area_km = np_area/1000000 # Convert to kilometers 
        
    total_area = np.nansum(np_area)
    
    
    return xda, total_area, np_area_km


""" Label array, wrap labels around longitude,
### find where centroids do not overlap with previous day,
### and then change labels
"""
def wrap_labels_3d(array3d, thresh, area_thresh, connectivity):
    
    ## Binary array to identify where anomalies meet condition
    blobs = array3d >= thresh
    blobs_np = blobs.values
    
    ## Calculate area of each grid cell in sq kilometers 
    xda, total_area, area_grid_km = area_grid(array3d.latitude, array3d.longitude)  
       
    ## Add an axis for broadcasting
    area_grid_km = area_grid_km[np.newaxis,:,:]

    labeled_array = cc3d.connected_components(
    blobs_np, connectivity=connectivity, periodic_boundary=True
    )
    
    ## Intiate empty NumPy array for wrapped labels
    wrapped_labels = np.empty([0, labeled_array.shape[1], labeled_array.shape[2]])
    
    ## Loop through each time_ind to remove blobs that don't reach area threshold
    for time_ind in range(labeled_array.shape[0]):
        
        ## Find the new unique labels        
        new_labs = np.unique(labeled_array[time_ind, :, :])

        ## Calculate the area of each blobs 
        area_blobs = ndimage.sum_labels(area_grid_km, labels=labeled_array[time_ind, :, :],
                                        index=[i for i in new_labs]) 
        
        valid_inds = np.where(area_blobs > area_thresh)[0]
            
        ## Subset labels and area to valid indices
        valid_labs = [new_labs[i] for i in valid_inds]

        ## Find valid labs for that day based on area
        new_wrapped_labs = np.where(np.isin(labeled_array[[time_ind], :, :], valid_labs), 
                                                  labeled_array[[time_ind], :, :], 0)

        ## Concatenate to array of all labels
        wrapped_labels = np.concatenate([wrapped_labels, new_wrapped_labs], axis=0)
        
    return wrapped_labels


## Paths and filenames
directory = "/data/lab/singh/yianna/ERA5temp/"
tmax_fn = "ERA5_Tmax_stdanom15_detrended_1940_2024.nc"
lsm_fn = "/data/lab/singh/data/ERA5/land_sea_mask/land_sea_mask_ERA5.nc"

## Load files
tmax_ds = xr.open_dataset(directory+tmax_fn)
lsm = xr.open_dataset(lsm_fn)

lat = tmax_ds.coords['latitude']
lon = tmax_ds.coords['longitude']

lsm_mask1 = xr.DataArray(lsm.lsm)

# Remove or ignore the time dimension in lsm
lsm_mask = lsm_mask1.squeeze('time', drop=True)

## Set threshold
threshold = 2
area_threshold = 100000 # sq km
connectivity = 6

year_idx = int(sys.argv[2]) # argv[2] because you need the 2nd arg from the job array script

year_list = [*range(1940, 2025)]

year = year_list[year_idx]

start_date = f"{year-1}-12-01"
end_date = f"{year}-11-30"


## Filter- by date
tmax_anoms = tmax_ds.sel(time=slice(start_date, end_date))
tmax_array = xr.DataArray(tmax_anoms.t2m)


labeled_array_new = wrap_labels_3d(tmax_array, thresh=threshold,
                                   area_thresh=area_threshold, connectivity=connectivity)


np.save(f"/data/lab/singh/yianna/nparrays/labs_Tmax_dt_3D_{connectivity}c_ERA5_{start_date}_{end_date}_{threshold}sig_{area_threshold}_corrected.npy", labeled_array_new)

