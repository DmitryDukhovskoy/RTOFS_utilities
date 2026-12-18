"""
  12 suplots of monthly ice thickness clim in Arctic

  Combined climatologies: 
    AVHRR monthly clim (2016-2025)
    combined CryoSat AWI mnthly clim (2015-2024 Jan-Apr, Oct-Dec) + NSIDC EASE 100 for summer months (May - Sept)
    ICESat-2: laser monthly summer (May-Aug 2019-2020/2021)

   derived:
   derive_mnthclimALL_ithkn_arctic_mesh025.py

"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib  
import xarray
from yaml import safe_load
from mpl_toolkits.basemap import Basemap, cm
import argparse
                   
# Append custom module paths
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
import mod_cice6_utils as mc6util
importlib.reload(mc6util)

regn = 'north'
ncol = 4
nrow = 3
fld_name = 'ithkn'

parser = argparse.ArgumentParser()
parser.add_argument(
  "--mm",
  help="Months to plot: 1, 2, ..., 12. Default = all months",
  nargs="+",
  type=int
)
parser.add_argument("--ncol", help=f"N of columns for subplots, default={ncol}", type=int)
parser.add_argument("--nrow", help=f"N of rows for subplots, default={nrow}", type=int)
args = parser.parse_args()
  
field_name = 'ithkn'
MONTHS = args.mm if args.mm is not None else [x for x in range(1,13)]
ncol = args.ncol if args.ncol else ncol
nrow = args.nrow if args.nrow else nrow

syst_info = os.uname() 
machine = syst_info.nodename
  
if 'dtn' in machine:
  print("Running on DTN node:", machine)
  node_nm = "dtn"
elif 'gaea' in machine:
  print("Running on Gaea compute node:", machine)
  node_nm = "gaea"
elif 'an' in machine:
  print("Running on PPAN node:", machine)
  node_nm = "ppan"
else:
  print("Unknown machine:", machine)
    
fyaml = 'paths_ufs.yaml'
with open(fyaml) as ff:
  pths_ufs = safe_load(ff)

pthdata   = pths_ufs[node_nm]["MOM6"]["pthdata"]
pthice    = os.path.join(pthdata, 'ithkn_clim_combined')
fliceout  = 'ithkn_mnthclim_cryo_avhrr_ices_1440x1080_north.nc'
dfliceout = os.path.join(pthice,fliceout)

with xarray.open_dataset(dfliceout) as dsice:
  hlon = dsice['lon'].data
  hlat = dsice['lat'].data


clrmp = mclrmps.colormap_ice_thkn()
rmin = 0.
rmax = 3.
clrmp.set_bad(color=[0.2, 0.2, 0.2])
clrmp.set_under(color=[1,1,1])

clrmp.set_bad(color=[0.2, 0.2, 0.2])
clrmp.set_under(color=[1,1,1])

m = Basemap(projection='npstere', boundinglat=60, lon_0=-10,resolution='l')
#m = Basemap(projection='npstere', boundinglat=53, lon_0=-10,resolution='l')
xh, yh = m(hlon,hlat) # GFS coords

def plot_field(ax1, fig1, m, xR, yR, A2d, clrmp, rmin, rmax, sttl=[]):
  fig1.sca(ax1)
  m.drawcoastlines()
  parallels = np.arange(40,89,10.)
  meridians = np.arange(-360,359.,45.)

  img = ax1.pcolormesh(xR, yR, A2d, cmap=clrmp, vmin=rmin, vmax=rmax)
  m.drawparallels(parallels,labels=[0,0,0,0])
  m.drawmeridians(meridians,labels=[0,0,0,0])
  ax1.set_title(sttl)

  return img

plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=nrow, ncols=ncol, squeeze=False)

#fig1.subplots_adjust(
#    left=0.05,
#    right=0.85,  # More right-side room
#    top=0.95,
#    bottom=0.1,
#    wspace=0.05,
#    hspace=0.1
#)

fig1.subplots_adjust(
    left=0.02,
    right=0.99,
    top=0.95,
    bottom=0.1,
    wspace=0.05,
    hspace=0.1
)


for iplt, MM in enumerate(MONTHS):
  print(f"Plotting {MM:02d}")

  with xarray.open_dataset(dfliceout) as dsice:
    A2d = dsice['ice_thkn'].isel(time=MM-1).data.squeeze()

  irow = iplt // ncol
  icol = iplt % ncol

  sttl = f'ithkn clim {MM:02d}'
  ax1 = axes[irow, icol]
  img = plot_field(ax1, fig1, m, xh, yh, A2d, clrmp, rmin, rmax, sttl=sttl)

sinfo = 'combined clim (AVHRR+CryoSat AWI + NSIDC EASE100 + ICESat-2)'

#Plot colrbar
# Force Matplotlib to finalize axes positions
fig1.canvas.draw()

# Get FINAL positions of the subplot axes
positions = [
    ax.get_position()
    for ax in axes.flat
    if ax.get_visible()
]

left   = min(p.x0 for p in positions)
right  = max(p.x1 for p in positions)
bottom = min(p.y0 for p in positions)

# Colorbar dimensions
cb_height = 0.016
cb_gap = 0.016

pos_clrb = [
    left,
    bottom - cb_gap - cb_height,
    right - left,
    cb_height
]

# Create colorbar
ax3 = fig1.add_axes(pos_clrb)

clb = fig1.colorbar(
    img,
    cax=ax3,
    orientation='horizontal',
     extend='max'
)

#clb = plt.colorbar(img, cax=ax3, orientation='horizontal', extend='max')
ticks = np.linspace(rmin, rmax, 11)
clb.set_ticks(ticks)
clb.ax.set_xticklabels([f"{t:.2f}" for t in ticks])
clb.ax.tick_params(direction='in', length=12, labelsize=12)

fig1.canvas.draw()

pos_clb = ax3.get_position()
bot_clb = pos_clb.y0
pbtm = bot_clb - 0.07


ax4 = fig1.add_axes([0.02, pbtm, 0.8, 0.06])
ax4.text(0, 0, sinfo, fontsize=8,
         ha='left', va='bottom',
         transform=ax4.transAxes)
ax4.axis('off')

pos_info = ax4.get_position()
bot_info = pos_info.y0
pbtm = bot_info - 0.02

btx = 'plot_ALLclim_ithkn_arctic_Nsbpts.py'
bottom_text(btx, pos=[0.02, pbtm], fsz=8)



