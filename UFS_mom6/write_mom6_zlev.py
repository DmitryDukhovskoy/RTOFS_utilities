"""
Create vertical grid file with zt (mid grid cell depth) 
and zw (interface depths) for the reduced diagnostic Z-grid.
MOM6 remaps 3D fields from the computational grid onto that target grid.
It does not simply subsample cells; it performs conservative vertical remapping.
Without that configuration, MOM6 does not read diag_dz.nc automatically.

In MOM6_input specify:
MOM_input, however the output is still on original 75 levels:
DIAG_COORDS = "z Z ZSTAR"       ! default = "z Z ZSTAR"
                                ! A list of string tuples associating diag_table modules to a coordinate
                                ! definition used for diagnostics. Each string is of the form "MODULE_SUFFIX
                                ! PARAMETER_SUFFIX COORDINATE_NAME".
DIAG_COORD_DEF_Z = "FILE:interpolate_zgrid_32L.nc,interfaces=zw" ! default = "WOA09"

In interfaces=zw mode:

MOM6 reads the 41 values from zw; zt is not used.
It derives 40 layer thicknesses from successive interface differences.
The target grid is adjusted at each column so the bottom interface equals the actual ocean depth.
The deepest layer is expanded (or near-bottom layers are adjusted) to reach the bathymetry.
This adjustment is in coord_zlike.F90: the deepest interface is explicitly set to -depth, after which near-bottom interface positions are adjusted upward if necessary.

"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import xarray as xr
from yaml import safe_load
import argparse

fyaml = "zgrid_midpoint.yaml"

parser = argparse.ArgumentParser()
parser.add_argument("--fyaml", help=f"yaml with z levels, default={fyaml}")
parser.add_argument("--nzlvl", help="number of vertical levels", type=int, required=True)
args = parser.parse_args()

fyaml  = args.fyaml if args.fyaml else fyaml
nzlvl  = args.nzlvl

with open(fyaml) as ff:
  zgrd = safe_load(ff)

grid_name = f"zgrid_{nzlvl}L"
targ_zt = np.asarray(zgrd[grid_name]["zt"])
flout   = zgrd[grid_name]["flout"]
pthout  = zgrd[grid_name]["pthout"]


assert(targ_zt.shape[0]) == nzlvl, f"Mismatch of N of z levels: {targ_zt.shape[0]}, requested={nzlvl}"

# Construct interface depths and check zt:
targ_zw = (targ_zt[:-1] + targ_zt[1:]) / 2
targ_zw = np.insert(0, 0, targ_zw)

targ_zw = np.empty(nzlvl + 1)

targ_zw[0] = 0.0
targ_zw[1:-1] = (targ_zt[:-1] + targ_zt[1:]) / 2
targ_zw[-1] = targ_zt[-1] + (targ_zt[-1] - targ_zw[-2])


# Write netcdf
dflout = os.path.join(pthout, flout) 
print(f"Saving target {nzlvl} zlevels ---> {dflout}")
ztdim = np.arange(len(targ_zt), dtype='int32')
zwdim = np.arange(len(targ_zw), dtype='int32')

darr_zt = xr.DataArray(
    np.asarray(targ_zt, dtype=np.float64),
    dims=("zt",),
    coords={"zt": ztdim}
)

darr_zw = xr.DataArray(
    np.asarray(targ_zw, dtype=np.float64),
    dims=("zw",),
    coords={"zw": zwdim}
)

dset_targz = xr.Dataset({
  "zt": darr_zt,
  "zw": darr_zw,
})

dset_targz["zt"].attrs.update({
  "long_name": "Depth of Layer Center",
  "units": "m",
  "positive": "down",
  "edges": "zw",
})

dset_targz["zw"].attrs.update({
  "long_name": "Depth of edges",
  "units": "m",
  "positive": "down",
})

dset_targz.attrs.update({
    "title": "Target depths of the subset vertical grid for MOM6 3D output fields",
    "source": "write_mom6_zlev.py"
})

print(f'Dumping interpolated snow depth --> {dflout}')
dset_targz.to_netcdf(dflout, format='NETCDF4')



f_check = False
if f_check:
  zw = -targ_zw
  zt = -targ_zt 

  plt.ion()
  fig1 = plt.figure(1,figsize=(9,9))
  plt.clf()

  ax1 = plt.axes([0.12, 0.1, 0.3, 0.8])

  # Single vertical line
  x = np.zeros(len(zt))

  # Layer interfaces
  ax1.plot(
      np.zeros(len(zw)), zw, '_',
      markersize=16,
      markeredgewidth=2,
      color='orange',
      linestyle='None',
      label='Interfaces (zw)'
  )

  # Layer centers
  ax1.plot(
      x, zt, 'o',
      markersize=6,
      markerfacecolor=(0., 0.6, 1.),
      markeredgecolor='k',
      linestyle='None',
      label='Layer centers (zt)'
  )

  ax1.set_xlim(-0.5, 0.5)
  ax1.set_xticks([])

  ax1.set_ylabel('Depth (m)')
  ax1.grid(True, axis='y', linestyle=':', alpha=0.5)
  ax1.legend(
    loc='upper left',
    bbox_to_anchor=(1.02, 1.0),
    borderaxespad=0.
  )

