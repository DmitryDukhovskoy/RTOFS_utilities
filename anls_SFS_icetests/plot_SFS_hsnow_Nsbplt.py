"""
  Plot snow depth over ice for Arctic / S. Ocean
  SFS runs
  N subplots to show N daily fields
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib  
import xarray
import matplotlib.colors as colors 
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
import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6

def find_start_end(EXPTS, enmb, ndays):
  run_name = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]

  # Dates:
  # Assumed init hour = 0
  if init_hr > 0:
    raise RuntimeError(f"Assumed init_hr 0, given init_hr={init_hr}, need to change code logic")
  #dnmbS = mtime.rdate2datenum(init_date*100 + init_hr)  # init. day nmb
  dnmbS = int(mtime.rdate2datenum(init_date*100))  # init. day nmb
  YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
  
  dnmbE = dnmbS + ndays
  
  return dnmbS, dnmbE

def plot_field(ax1, m, xh, yh, AP_s, clrmp, rmin, rmax, regn, dnmb, sttl):
  YR, MM, DD = mtime.datevec(dnmb)[:3]
  plt.sca(ax1)
  if regn == 'north':
    m.drawparallels(np.arange(60, 90, 10), labels=[0,0,0,0])
  elif regn == 'south':
    m.drawparallels(np.arange(-80, -50, 10), labels=[0,0,0,0])

  m.drawmeridians(np.arange(-180, 180, 45), labels=[0,0,0,0])
  m.drawcoastlines()

  img = ax1.pcolormesh(xh, yh, AP_s, cmap=clrmp, vmin=rmin, vmax=rmax)
  ax1.set_title(sttl, fontsize=8)

  return img

init_hr = 0    # nominal hr, actual: -6 hrs for IAU, and -3 FHROT (f/cast hr rotation)
expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help=f"region to plot", choices=['north','south'], required=True)
date_group = parser.add_mutually_exclusive_group(required=True)
date_group.add_argument(
    "--fday",
    help="Option 1: Forecast days to plot: 0, 1, 2, ... (0 = initial conditions)",
    nargs="+",
    type=int
)
date_group.add_argument(
    "--rdate",
    help="Option 2: Actual dates to plot in YYYYMMDD format",
    nargs="+",
    type=int
)
parser.add_argument("--enmb", help="experiment number: 0, 1, 2, ...", required=True, type=int)
parser.add_argument("--ncol", help=f"N of columns for subplots, default=N dates", type=int)
parser.add_argument("--nrow", help=f"N of rows for subplots, default=1", type=int)
args = parser.parse_args()

regn   = args.regn if args.regn else regn
FDAYS  = args.fday
RDATES = args.rdate
enmb   = args.enmb

fyaml = 'paths_sfs.yaml'
with open(fyaml) as ff:
  pths_sfs = safe_load(ff)

EXPTS = pths_sfs[expt_name]

dnmbI, _ = find_start_end(EXPTS, enmb, 1)
YRI, MMI, DDI, hrI = mtime.datevec(dnmbI, round_hrs=True)[:4]
init_date = YRI*10000 + MMI*100 + DDI

# Derive f/cast days if not provided:
if FDAYS is None:
  FDAYS = []
  for rdate in RDATES:
    dnmb_fcst = mtime.rdate2datenum(rdate)
    if dnmb_fcst == dnmbI:
      # 1st day use IC if available
      fday = 0
    else:
      fday = dnmb_fcst - dnmbI + 1

    FDAYS.append(fday)

ndates = len(FDAYS)

ncol   = args.ncol if args.ncol is not None else ndates
nrow   = args.nrow if args.nrow is not None else 1

node_nm = "gaea"
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]

dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")
    
hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')

with xarray.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()

if np.nanmin(HH) >= 0.:
  HH = np.where(HH < 1.e-20, 100, -HH)

jdm, idm = HH.shape


plt.ion()


clrmp = mclrmps.colormap_temp()
rmin = 0.
rmax = 0.4
clrmp.set_bad(color=[0.1, 0.1, 0.1])

run_name = EXPTS[f"{enmb:02d}"][0] 
#sttl = f"iconc SFS expt{enmb:02d} ({run_name}) init {init_date}\n lead time={fday:02d}, {YR}/{MM:02d}/{DD:02d}"

if regn == 'south':
  m = Basemap(projection='spstere',boundinglat=-55,lon_0=180,resolution='l')
  parallels = np.arange(-80,-10,10.)
  meridians = np.arange(-360,359.,45.)
elif regn == 'north':
  m = Basemap(projection='npstere',boundinglat=60,lon_0=-10,resolution='l')
  parallels = np.arange(50, 90, 5)
  meridians = np.arange(-360, 359., 45.)

xh, yh = m(hlon,hlat) 

print("Plotting ...")

plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=nrow, ncols=ncol, squeeze=False)

fig1.subplots_adjust(
    left=0.02,
    right=0.99,
    top=0.95,
    bottom=0.1,
    wspace=0.05,
    hspace=0.1
)

for iplt, fday in enumerate(FDAYS):
  # Get date:
  plot_init = fday == 0  # initial conditions

  pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

  if plot_init:
    dnmb0 = dnmbI
  else:
    dnmb0 = dnmbI + fday-1                              # day to plot

  yr0, mm0, dd0, hr0 = mtime.datevec(dnmb0, round_hrs=True)[:4]
  nsec0 = int(hr0 * 3600)
  YR, MM, DD = mtime.datevec(dnmb0)[:3]
  sttl = f"hsnow SFS expt{enmb:02d} FDAY={fday:02d}\n{YR}/{MM:02d}/{DD:02d}"

  irow = iplt // ncol
  icol = iplt % ncol
  ax1 = axes[irow, icol]

  if plot_init:
    flinp = f"iceh_ic.{yr0}-{mm0:02d}-{dd0:02d}-{nsec0:05d}.nc"
  else:
    flinp = f"iceh.{yr0}-{mm0:02d}-{dd0:02d}.nc"

  dflice = os.path.join(pthout_cice, flinp)

  print(f"Processing {YR}/{MM}/{DD} {hr0:02d}:00, SFS init {YRI}/{MMI:02d}/{DDI:02d} {hrI:02d}:00\n{dflice}")
  with xarray.open_dataset(dflice) as dcice:
    for varnm in ['hs_h', 'hs_d']:
      if varnm in dcice:
        A2d = dcice[varnm].data.squeeze()
        break
    else:
      raise KeyError(f"No hs_h or hs_d in {dflcice}")

  A2d = np.where(HH >= 0, np.nan, A2d)
  img = plot_field(ax1, m, xh, yh, A2d, clrmp, rmin, rmax, regn, dnmb0, sttl)


sinfo = f'daily average snow depth over ice from CICE6\n'
sinfo = sinfo + f"SFS expt{enmb:02d}: {run_name},  init {init_date}\n"
sinfo = sinfo + dflice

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

btx = 'plot_SFS_hsnow_Nsbplt.py'
#bottom_text(btx, pos=[0.02,0.02], fsz=8)
bottom_text(btx, pos=[0.02, pbtm], fsz=8)


