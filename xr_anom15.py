#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  5 09:33:14 2025

@author: yiannabekris
"""

### This script calculates standardized anomalies
### and also subtracts the zonal mean
### for geopotential height

## Import packages
import xarray as xr
import numpy as np
import pandas as pd
import glob
import dask

def calc_roll_mean(da, doy, window_size, dim_name):
        width = window_size // 2

        ## Select day of years
        da = da.sel(**{dim_name: (da[dim_name] >= doy - width) & (da[dim_name] <= doy + width)})
               
        return da.mean(dim=dim_name, skipna=True)

def calc_roll_std(da, doy, window_size, dim_name):
        width = window_size // 2

        ## Select day of years
        da = da.sel(**{dim_name: (da[dim_name] >= doy - width) & (da[dim_name] <= doy + width)})
    
        return da.std(dim=dim_name, skipna=True)
    
def calc_stand_anoms(da, clima, stda, doy, dim_name):
    
    ## Select day of years
    da = da.sel(time=da['time'].dt.dayofyear == doy)
    # clima = clima.sel(**{dim_name: (clima[dim_name] == doy)})
    # stda = stda.sel(**{dim_name: (stda[dim_name] == doy)})

    return (da - clima) / stda

## Files and variables
## File path
file_path = "/d7/ybekris/z250_daily_ERA5/"

## Variable name
## For ERA5, the name is just "z"
## For MERRA2, it's H250 for 250 hPa
var = 't2m'

## Read in and sort matching files
infiles = sorted(glob.glob(f"{file_path}*nc"))

## Open
ds = xr.open_mfdataset(infiles, chunks = "auto")

## Prep data
## Define years
beg_year = int(ds['time.year'].min().values)
end_year = int(ds['time.year'].max().values)

## Climatology years
clim_min_year = 1991
clim_max_year = 2020

num_clim_years = clim_max_year - clim_min_year + 1

## Remove leap days
ds_trim = ds.sel(time=~((ds.time.dt.month == 2) & (ds.time.dt.day == 29)))
ds_trim = ds_trim.sel(time=((ds_trim.time.dt.year >= beg_year) & (ds_trim.time.dt.year <= end_year)))
index = xr.cftime_range(f'{beg_year}-01-01', f'{end_year}-12-31', freq='D', calendar = 'standard')
index = index[~((index.month == 2) & (index.day == 29))]
ds_trim['time']=index
new_time = xr.cftime_range(f'{beg_year}-01-01', f'{end_year}-12-31', freq='D', calendar = 'noleap')
ds_trim['time'] = new_time

## Trim to climatological period
ds_4clim = ds_trim.sel(time=((ds_trim.time.dt.year >= clim_min_year) & (ds_trim.time.dt.year <= clim_max_year)))

## Close ds_4clim for memory
ds_4clim.close()

## Group data for climatology
ds_clim_gb = ds_4clim[var].groupby('time.dayofyear')
ds_trim_gb = ds_trim[var].groupby('time.dayofyear')

## https://github.com/pydata/xarray/issues/2007
## take the last and first elements and append/ prepend them
first = xr.concat([ds_clim_gb[g] for g in sorted(ds_clim_gb.groups.keys())[:7]], dim='time')
last = xr.concat([ds_clim_gb[g] for g in sorted(ds_clim_gb.groups.keys())[-7:]], dim='time')
og_ds_clim = xr.concat([ds_clim_gb[g] for g in sorted(ds_clim_gb.groups.keys())], dim='time')
ds_trim_new_gb = xr.concat([ds_trim_gb[g] for g in sorted(ds_trim_gb.groups.keys())], dim='time')
extended = xr.concat([last, og_ds_clim, first], dim='time')

## Assign new index for dayofyear and replace time with it
doy_padded = np.concatenate([
    np.arange(-6, 1),     # Dec 25–31
    np.arange(1, 366),       # Jan 1–Dec 31
    np.arange(366, 373)          # Jan 1–7
])

doy_repeated = np.repeat(doy_padded, num_clim_years)

extended["time"] = ("time", doy_repeated)

## Calculate rolled mean and standard deviation using custom functions
clim_mean_list = []
clim_std_list = []

for doy in np.arange(1, 366):
    doy_mean = calc_roll_mean(extended, doy, 15, dim_name='time')
    doy_std = calc_roll_std(extended, doy, 15, dim_name='time')
    clim_mean_list.append(doy_mean)
    clim_std_list.append(doy_std)

# Concatenate
clim_mean = xr.concat(clim_mean_list, dim='dayofyear')
clim_std = xr.concat(clim_std_list, dim='dayofyear')

new_doy = np.arange(1, 366)

clim_mean["dayofyear"] = ("dayofyear", new_doy)
clim_std = clim_std.assign_coords(dayofyear=("dayofyear", new_doy))
# extended["dayofyear"] = ("dayofyear", new_doy)


## Convert clim_mean and clim_std to numpy arrays for broadcasting
clim_mean_np = clim_mean.to_numpy()
clim_std_np = clim_std.to_numpy()
var_array = ds_trim[var]

## Calculate standardized anomalies
stand_anom_list = []

for doy in np.arange(1,366):
    stand_anom = calc_stand_anoms(var_array, clim_mean_np[doy-1,:,:], clim_std_np[doy-1,:,:], doy, dim_name='time')
    stand_anom_list.append(stand_anom)

stand_anoms = xr.concat(stand_anom_list, dim='time')