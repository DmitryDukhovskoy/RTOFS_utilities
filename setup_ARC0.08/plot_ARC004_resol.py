"""
 Plot 0.04 grid resolution using 
  supergrid from global MOM6 0.08
1/12 -degree global 
MOM6 grid and topo
 mom6_vgrid.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/mom6_vgrid.nc
 ocean_hgrid.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/ocean_hgrid.nc
 ocean_mask.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/ocean_mask.nc
 ocean_mosaic.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/ocean_mosaic.nc
 ocean_topog.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/ocean_topog.nc
 runoff.daitren.clim.0.08deg.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/runoff.daitren.clim.0.08deg.nc
 sss_mom6.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/sss_mom6.nc
 tidal_amplitude.nc -> /scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008/tidal_amplitude.nc

"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib
import xarray as xr
import matplotlib.colors as colors
from yaml import safe_load
from mpl_toolkits.basemap import Basemap, cm
import argparse

PPTHN = None
if 'PPTHN' not in locals() or PPTHN is None:
  cwd = os.getcwd()
  parts = cwd.split(os.sep)
  if 'python' in parts:
    idx = parts.index('python')
    PPTHN = os.sep + os.path.join(*parts[:idx + 1])
  else:
    raise RuntimeError("Directory 'python' not found in current working directory path.")

sys.path.extend([
    os.path.join(PPTHN, 'MyPython', 'hycom_utils'),
    os.path.join(PPTHN, 'MyPython', 'draw_map'),
    os.path.join(PPTHN, 'MyPython'),
    os.path.join(PPTHN, 'MyPython', 'mom6_utils')
])
    
from mod_utils_fig import bottom_text
import mod_colormaps as mclrmps
import mod_mom6 as mmom6
import mod_misc1 as mmisc
import mod_read_hycom as mhycom

#pthin  = '/scratch4/NCEPDEV/stmp/Dmitry.Dukhovskoy/MOM6_CICE6_0.08global/fix'
#pthout = '/scratch4/NCEPDEV/stmp/Dmitry.Dukhovskoy/ARC0.08/topo_grid'
pthin = '/scratch3/NCEPDEV/global/role.glopara/fix/mom6/20250128/008'
pthout = '/scratch4/NCEPDEV/marine/Dmitry.Dukhovskoy/ARC0.08/topo_grid'
f_save = False

# Read Global topo:
#fltopo_in = 'depth_GLBb0.08_09m11ob2_mom6.nc'
fltopo_in = 'ocean_topog.nc'
dflin = os.path.join(pthin, fltopo_in)

print(f"Reading MOM6 topo: {dflin}")
with xr.open_dataset(dflin) as ds:
  HH = ds["depth"].data

# h-grid lon/lats:
dfgrid = os.path.join(pthin, 'ocean_hgrid.nc')
LONh, LATh = mmom6.read_mom6grid(dfgrid, grdpnt='hgrid')

# Super-grid:
# Alfa: the counterclockwise angle from TRUE EAST to the model grid +x direction
with xr.open_dataset(dfgrid) as dsgrid:
  LONS = dsgrid["x"].data.squeeze()  # degrees_east
  LATS = dsgrid["y"].data.squeeze()  # degrees north
  alfa = dsgrid["angle_dx"].data.squeeze()  # angle between model X axis and true East
  alfa_units = dsgrid["angle_dx"].attrs["units"] 
  dx   = dsgrid["dx"].data.squeeze()
  dy   = dsgrid["dy"].data.squeeze()
  area = dsgrid["area"].data.squeeze()
  tile = dsgrid["tile"].data 

lstring = 255

# Global dim
jdmG, idmG = HH.shape  
jdmS, idmS = LONS.shape

def subset_arc(HH, jcut, iL1, iL2, iR1, iR2):
  HL = HH[jcut:, iL1:iL2+1]
  HR = HH[jcut:, iR1:iR2+1]
  #print(f"HL shape: {HL.shape}")
  #print(f"HR shape: {HR.shape}")
  # Fold left half:
  HLf = np.flipud(np.fliplr(HL))
  HARC = np.concatenate((HR, HLf), axis=0)

  return HARC

def subset_arc_supergrid(HH, jcut, iL1, iL2, iR1, iR2, 
                         alfunits="degrees", angle=False, delete_seam=True):
  """
    Need to remove "seam" row in one of the 
    halves to avoid duplicating
    but only for arrays with values at all points on super grid
    along Y axis (e.g., dy - missing last values near the upper bndry)

    For true-east - North angle: rotate the upper half accordingly
           to match new grid X axis orientation
  """
  HL = HH[jcut:, iL1:iL2+1]
  HR = HH[jcut:, iR1:iR2+1]

  HLf = np.flipud(np.fliplr(HL))
  if angle:
    if alfunits == 'degrees':
      HLf = (HLf + 180.0) % 360.0
    else:
      #HLf = (HLf + np.pi) % (2*np.pi)
      #[-pi, pi]:
      HLf = (HLf + np.pi + np.pi) % (2*np.pi) - np.pi

  # remove duplicated seam row 
  if delete_seam:
    HARC = np.concatenate((HR, HLf[1:, :]), axis=0)
  else:
    HARC = np.concatenate((HR, HLf), axis=0)

  return HARC

# Set of points along the seam line in the right half of the grid:
# Left half flips up-down and goes "on top" of the right half in polar projection
imidR = idmG // 2
imidS = (idmS - 1) // 2


# Select domain:
# Indices in a regular grid h-points:
# ARC domain start at ~37.7N
jcutBr = 2015
icutLr = 233  # cut from the mid-line
icutRr = 450  # cut from the L/R boundaries
iL1r = icutRr
iL2r = imidR - icutLr
iR1r = imidR + icutLr
iR2r = idmG - icutRr

LONh_sub = subset_arc(LONh, jcutBr, iL1r, iL2r, iR1r, iR2r)
LATh_sub = subset_arc(LATh, jcutBr, iL1r, iL2r, iR1r, iR2r)
HARC = subset_arc(HH, jcutBr,iL1r, iL2r, iR1r, iR2r)

# Negate depths:
HARC = np.where(HARC > 1e-18, -HARC, 100)

# Convert to supergrid:
jcutB = jcutBr * 2
jcutU = LONS.shape[0]
iL1   = iL1r *2
iL2   = iL2r *2 + 2
iR1   = iR1r * 2 
iR2   = iR2r * 2 + 2

# Subset supergrid ARC0.04:
hlon = subset_arc_supergrid(LONS, jcutB, iL1, iL2, iR1, iR2)
hlat = subset_arc_supergrid(LATS, jcutB, iL1, iL2, iR1, iR2)

# ARC0.08 h-grid:
hlon_h = hlon[1::2, 1::2]
hlat_h = hlat[1::2, 1::2]

DX, DY = mhycom.dx_dy(hlon_h, hlat_h)

# ARC0.04 ~0.5*DX ARC0.08
DX04 = 0.5*DX*1e-3
DY04 = 0.5*DY*1e-3
#RS = np.sqrt(DX04**2 + DY04**2)# km
RS = DX04

LMsk = HARC >= 0
RS[LMsk] = np.nan 


plt.ion()
clrmp = mclrmps.colormap_haline2()
clrmp = mclrmps.colormap_ice_thkn(keep_clr1=False)
rmin = 1.7
rmax = 3.5
clrmp.set_bad(color=[0.1, 0.1, 0.1])

fig1 = plt.figure(1,figsize=(9,9))
plt.clf()
ax1 = plt.axes([0.1, 0.1, 0.8, 0.8])

ax1.cla()
img = ax1.pcolormesh(RS, cmap=clrmp, vmin=rmin, vmax=rmax, shading='auto')
ax1.axis('scaled')

cntr_clr = [(0.8, 0.8, 0.8)]
cntr_data = [(1, 1, 1)]
ax1.contour(
    hlat_h,
    levels=range(30, 88, 10),
    colors=cntr_clr,
    linewidths=0.5,
    linestyles='solid'
)

cntr = ax1.contour(
    RS,
    levels=[2., 2.5, 3.],
    colors=cntr_data,
    linewidths=1,
    linestyles='solid'
)

ax1.clabel(
    cntr,
    inline=True,
    fontsize=12,
    fmt='%.1f',
    inline_spacing=5
)

# Avoid crowded lines along the 0-360 discont.
hlon1 = (hlon_h + 360) % 360
# Mask the discontinuity region
hlon1 = np.ma.masked_where(
    (hlon1 < 150) | (hlon1 > 300),
    hlon1
)
hlon1 = np.ma.masked_where( hlat_h > 80, hlon1)
ax1.contour(
    hlon1,
    levels=np.arange(0, 361, 30),
    colors=cntr_clr,
    linewidths=0.5,
    linestyles='solid'
)

hlon1 = (hlon_h + 180) % 360 - 180

hlon1 = np.ma.masked_where(
    np.abs(hlon1) > 150,
    hlon1
)
hlon1 = np.ma.masked_where( hlat_h > 80, hlon1)
ax1.contour(
    hlon1,
    levels=np.arange(-150, 151, 30),
    colors=cntr_clr,
    linewidths=0.5,
    linestyles='solid'
)

sttl = "ARC0.04 |DX|min, km"
ax1.set_title(sttl)
ax1.set_xticks([])
ax1.set_yticks([])

ax2 = fig1.add_axes([ax1.get_position().x1+0.025, ax1.get_position().y0,
                   0.02, ax1.get_position().height])
clb = plt.colorbar(img, cax=ax2, orientation='vertical', extend='both')

ax2.yaxis.set_ticks(list(np.linspace(rmin,rmax,11)))
ax2.set_yticklabels(ax2.get_yticks())
ticklabs = clb.ax.get_yticklabels()
#  clb.ax.set_yticklabels(ticklabs,fontsize=10)
clb.ax.set_yticklabels(["{:.2f}".format(i) for i in clb.get_ticks()], fontsize=14)
clb.ax.tick_params(direction='in', length=12)

btx = 'plot_ARC004_resol.py'
bottom_text(btx, pos=[0.15, 0.02])


