#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
06/24/2024

@author: yiannabekris
"""

## Import necessary modules
import numpy as np
import pandas as pd
import xarray as xr
import glob
import dask
from dask import delayed, compute
from scipy import ndimage
import time
import os
import sys
year_idx = int(sys.argv[2]) # argv[2] 2nd arg from the job array script


## Function to calculate duration for a single label
def calculate_duration(lab, labeled_array):
    duration = len(np.unique(np.where(labeled_array == lab)[0]))
    return lab, duration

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


## First define years
year_list = [*range(1940, 2025)]
year = int(year_list[year_idx])

## Start and end dates
start_date = f"{year-1}-12-01"
end_date = f"{year}-11-30"

## Set threshold, should be the same as NumPy files
threshold = 2
area_thresh = 100000
var_name = 't2m'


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

## Folder and file paths
folder_path = "/data/lab/singh/yianna/nparrays/"


## Filter- by date
tmax_anoms = tmax_ds.sel(time=slice(start_date, end_date))

tmax_ds.close()

del tmax_ds


std_filt= xr.DataArray(tmax_anoms[var_name])


## Boolean array
blobs_3d = std_filt >= threshold

## Declare write path
csv_file = f'/data/lab/singh/yianna/csv/Tmax_ERA5_dt_anom15_char_2sig_19401201_20241130_cc3d_papercorrection5.csv'

## Land-sea mask
lsm_mask_numpy = lsm.lsm.to_numpy()

labeled_array = np.load(f"/data/lab/singh/yianna/nparrays/labs_Tmax_dt_3D_6c_ERA5_{start_date}_{end_date}_2sig_100000_corrected.npy", allow_pickle=True)

## Find area of each grid cell for later
xda, total_area, area_grid_km = area_grid(lsm_mask.latitude, lsm_mask.longitude) 
    
## Add new axis for broadcasting
area_grid1_masked = area_grid_km[np.newaxis,:,:]

## Mask area grid array with land sea mask to get land grid cells
weighted_land = area_grid1_masked * lsm_mask_numpy

## Find weights
weights = area_grid_km / total_area

## Arrays of latidude and longitude
lat_array = tmax_anoms.latitude.to_numpy()
lon_array = tmax_anoms.longitude.to_numpy()

## Convert longitude from 0 to 360 to -180 to 180
lon_array[lon_array>180]=lon_array[lon_array>180]-360

## Dates for CSV
date_range = xr.cftime_range(start_date, end_date, freq='D', calendar = 'noleap')

## Create lists for pandas dataframe for CSV
ci_list = []
extent_list = []
land_area_list = []
labels = []
land_fraction = []
intensity = []
centroid_lats = []
centroid_lons = []
dates = []
peak_intensity = []
peak_lats = []
peak_lons = []

## Loop through each time and latitude index to find where labels do not overlap
for time_ind in range(labeled_array.shape[0]):

    
    ## Binary mask of threshold
    blobs_2d = blobs_3d[[time_ind],:,:]
    
    ## Find unique labels
    unique_labels_nan = np.unique(labeled_array[[time_ind],:,:])
    unique_labels = [lab for lab in unique_labels_nan if str(lab) != 'nan']
    
    ## Masked anoms for SciPy NDimage functions
    std_anoms_masked = std_filt[[time_ind],:,:]
    
    time_slice = labeled_array[[time_ind],:,:]

    ## Weight anomalies by area
    weighted_anoms = weights * std_anoms_masked
    
    ## Multiply anomalies by area of grid cell for cumulative intensity
    ci_masked = area_grid1_masked * std_anoms_masked
    
    ## Sum of all the anomalies in each connected region
    sum_blobs = ndimage.sum_labels(std_anoms_masked, labels=time_slice,
                                    index=[i for i in unique_labels]) 
    
    ## Cumulative intensity of each connected region
    ci_blobs = ndimage.sum_labels(ci_masked, labels=time_slice,
                                    index=[i for i in unique_labels]) 
    
    ## Total area in kilometers of each connected region
    total_area_blobs = ndimage.sum_labels(area_grid1_masked, labels=time_slice,
                                    index=[i for i in unique_labels]) 

    ## Land area of each connected region
    land_area_blobs = ndimage.sum_labels(weighted_land, labels=time_slice,
                                    index=[i for i in unique_labels])       
    
    ## Weights for calculating the weighted mean of intensity
    weights_image = ndimage.sum_labels(weights, labels=time_slice,
                                      index=[i for i in unique_labels])
    
    ## Sum of the weighted intensity
    sum_weighted_intensity = ndimage.sum_labels(weighted_anoms, labels=time_slice,
                                      index=[i for i in unique_labels])
    
    ## Calculate weighted intensity
    weighted_intensity = sum_weighted_intensity / weights_image
    
    ## Append to arrays and lists to append to CSV later
    intensity.extend(weighted_intensity)
    labels.extend(unique_labels)
    ci_list.extend(ci_blobs)
    extent_list.extend(total_area_blobs)
    land_area_list.extend(land_area_blobs)
    
    ## Convert weighted_anoms Xarray array to NumPy array for ease
    weighted_anoms = weighted_anoms.to_numpy()    
    std_anoms_np = std_anoms_masked.to_numpy()

    ## Loop through each label
    for i, lab in enumerate(unique_labels):
            
        ## Dates of events
        date = date_range[time_ind]

        # Step 1: Create a mask where labeled_array equals the label 'lab' at the given time index
        mask = (labeled_array[[time_ind], :, :] == lab)
            
        # Step 2: Use the mask to extract values from std_anoms_np
        masked_values = std_anoms_np[:, :, :][mask]
            
        # Step 3: Find the peak value within the masked values
        peak = np.nanmax(masked_values)
            
        # Step 4: Find the indices of the peak value within the masked values
        peak_index_within_region = np.nanargmax(masked_values)
            
        # Step 5: Convert the index within the masked values back to the original indices
        # Find the original indices where the mask is True
        masked_indices = np.where(mask)
            
        # Get the 2D index of the peak within the original array
        peak_3d_index = (time_ind, masked_indices[1][peak_index_within_region], masked_indices[2][peak_index_within_region])

            
        # Step 6: Extract latitude and longitude of the peak temperature
        peak_lat = lat_array[peak_3d_index[1]]
        peak_lon = lon_array[peak_3d_index[2]]

        # Append to lists
        peak_intensity.append(peak)
        peak_lats.append(peak_lat)
        peak_lons.append(peak_lon)
        dates.append(date)
            
        ## Calculate centroids
        inds_x, inds_y = np.where(labeled_array[time_ind] == lab)

        # Convert indices to latitudes and longitudes
        lats = lat_array[inds_x]
        lons = lon_array[inds_y]

        # Convert latitudes and longitudes to Cartesian coordinates
        lats_rad = np.deg2rad(lats)
        lons_rad = np.deg2rad(lons)
        x = np.cos(lats_rad) * np.cos(lons_rad)
        y = np.cos(lats_rad) * np.sin(lons_rad)
        z = np.sin(lats_rad)

        # Calculate the average of the Cartesian coordinates
        x_avg = np.mean(x)
        y_avg = np.mean(y)
        z_avg = np.mean(z)

        # Convert the averaged Cartesian coordinates back to latitude and longitude
        lon_avg = np.arctan2(y_avg, x_avg)
        hyp = np.sqrt(x_avg**2 + y_avg**2)
        lat_avg = np.arctan2(z_avg, hyp)
        centroid_lat = np.rad2deg(lat_avg)
        centroid_lon = np.rad2deg(lon_avg)

        # Append centroid latitude and longitude to lists
        centroid_lats.append(float(centroid_lat))
        centroid_lons.append(float(centroid_lon))
            
## Find the fraction of land area of the connected region
event_land_fraction = np.array(land_area_list) / np.array(extent_list)

# Create delayed tasks for each label
tasks = [delayed(calculate_duration)(lab, labeled_array) for lab in np.unique(labeled_array)]
    
# Execute the tasks in parallel
results = compute(*tasks)
    
# Separate the results into two lists
duration_labs, duration_list = zip(*results)
duration_labs = list(duration_labs)
duration_list = list(duration_list)
    
## Create a duration dataframe to merge with the other characteristics   
duration_df = pd.DataFrame({'Label' : duration_labs, 'Duration' : duration_list})

## Find where Duration is less than 3
labels_to_zero = duration_df[duration_df['Duration'] < 3]['Label'].tolist()

# Change labels in the array to 0 where they match the labels_to_zero
for label in labels_to_zero:
    labeled_array[labeled_array == label] = 0

np.save(f'{folder_path}labs_dt_tmax_over2days_{threshold}sig_{start_date}_{end_date}_{area_thresh}_corrections.npy', labeled_array)

## Create a dataframe of all the dates, labels, and characteristics
object_df = pd.DataFrame({'Date' : dates, 'Label' : labels,
                            'Total Extent': extent_list,
                            'Land Extent' : land_area_list,
                            'Event Land Fraction' : event_land_fraction,
                            'Cumulative Intensity': ci_list,
                            'Weighted Mean Intensity': intensity,
                            'Peak Intensity': peak_intensity,
                            'Centroid Latitude' : centroid_lats,
                            'Centroid Longitude' : centroid_lons,
                            'Peak Latitude': peak_lats,
                            'Peak Longitude': peak_lons})

## Merge the duration and characteristics dataframe together
characteristics_df = object_df.merge(duration_df, how='inner', on='Label')

## Append the characteristics dataframe to the existing CSV file
characteristics_df.to_csv(csv_file, mode="a", header=False, index=False)
