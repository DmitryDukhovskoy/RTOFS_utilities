"""
  Plot ithkn distribution by categories 
  volume and area
  form daily fields
  SFS runs
  N subpots showing N days in a columns
  each day has 2 rows: ice vol and ice area by cats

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
import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6
import mod_gfs_cice_anls as mgfscice


def plot_ice_cats(ax1, ax2, hi_mid, IVcat, IVpct, Acat, Apct, sttl1, sttl2):
  ax1.plot(hi_mid, IVcat)
  ax1.plot(hi_mid, IVcat, 'o', markersize=6,
           markerfacecolor=(1., 0.5, 1.), markeredgecolor='none')

  # Add percentages
  for ik in range(ncat):
    ax1.annotate(f'{IVpct[ik]:.1f}%',
                 xy=(hi_mid[ik], IVcat[ik]),
                 xytext=(0, 8),
                 textcoords='offset points',
                 ha='center', va='bottom',
                 fontsize=9)

  ax1.set_xticks(hicat)
  ax1.grid('on')
  ax1.set_xlabel('ice thickn cats')
  ax1.set_ylim(bottom=0)
#  ax1.set_ylabel('IceVolume, km3')

  ax1.set_title(sttl1, fontsize=10)

  # Plot ice area by cats
  ax2.plot(hi_mid, Acat)
  ax2.plot(hi_mid, Acat, 'o', markersize=6,
           markerfacecolor=(1., 0.5, 1.), markeredgecolor='none')

  # Add percentages
  for ik in range(ncat):
    ax2.annotate(f'{Apct[ik]:.1f}%',
                 xy=(hi_mid[ik], Acat[ik]),
                 xytext=(0, 8),
                 textcoords='offset points',
                 ha='center', va='bottom',
                 fontsize=9)

  ax2.set_xticks(hicat)
  ax2.set_ylim(bottom=0)
  ax2.grid('on')
  ax2.set_xlabel('ice thickn cats')
#  ax2.set_ylabel('IceArea, km2')

  ax2.set_title(sttl, fontsize=10)


init_hr = 0
#expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs
expt_name = 'sfs_C192mx025_cice_test'

parser = argparse.ArgumentParser()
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
parser.add_argument("--i", help="I index of test point", required=True, type=int)
parser.add_argument("--j", help="J index of test point", required=True, type=int)
parser.add_argument("--ncol", help=f"N of columns for subplots, default=N dates", type=int)
#parser.add_argument("--nrow", help=f"N of rows for subplots, default=1", type=int)
args = parser.parse_args()

FDAYS     = args.fday
RDATES    = args.rdate
enmb      = args.enmb
itest     = args.i
jtest     = args.j

syst_info = os.uname() 
machine = syst_info.nodename
  
if 'dtn' in machine:
  print("Running on DTN node:", machine)
  node_nm = "dtn"
elif 'gaea' in machine:
  print("Running on Gaea compute node:", machine)
  node_nm = "gaea"
else:
  print("Unknown machine:", machine)

fyaml = 'paths_sfs.yaml'
with open(fyaml) as ff:
  pths_sfs = safe_load(ff)

EXPTS = pths_sfs[expt_name]
run_name  = EXPTS[f"{enmb:02d}"][0]
init_date = EXPTS[f"{enmb:02d}"][1]
ndays     = EXPTS[f"{enmb:02d}"][2]


dnmbI, _ = mgfscice.find_start_end(EXPTS, enmb)
YRI, MMI, DDI, hrI = mtime.datevec(dnmbI, round_hrs=True)[:4]
#init_date = YRI*10000 + MMI*100 + DDI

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

assert max(FDAYS) <= ndays, f"FDAYS exceed f/cast time {ndays}, FDAYS={FDAYS}" 

ncol  = args.ncol if args.ncol is not None else ndates
#nrow   = args.nrow if args.nrow is not None else 1
nrow = 2

pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

# Get MOM6 grid
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")

hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')

with xr.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()

if np.nanmin(HH) >= 0.:
  HH = np.where(HH < 1.e-20, 100, -HH)
jdm, idm = HH.shape

DX, DY = mmom6.dx_dy(hlon, hlat)
Acell  = DX*DY*1.e-6  # km2

pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)


print("Plotting ...")
plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=nrow, ncols=ncol, squeeze=False)

fig1.subplots_adjust(
    left=0.05,
    right=0.98,
    top=0.92,
    bottom=0.2,
    wspace=0.15,
    hspace=0.3
)

# Ice thickness cats for CICE6 in UFS:
hicat = np.array([0., 0.64, 1.39, 2.47, 4.57, 7.])
hi_mid = 0.5 * (hicat[:-1] + hicat[1:])

for iplt, fday in enumerate(FDAYS):
  # Get date:
  plot_init = fday == 0  # initial conditions
  
  dnmbI = mtime.rdate2datenum(init_date*100+init_hr)  # init. day nmb
  YRI, MMI, DDI, hrI = mtime.datevec(dnmbI, round_hrs=True)[:4]

  if plot_init:
    dnmb0 = dnmbI
  else:
    dnmb0 = dnmbI + fday-1                              # day to plot

  yr0, mm0, dd0, hr0 = mtime.datevec(dnmb0, round_hrs=True)[:4]
  nsec0 = int(hr0 * 3600)
  YR, MM, DD = mtime.datevec(dnmb0)[:3]
  sttl = f"ithkn SFS expt{enmb:02d} FDAY={fday:02d}\n{YR}/{MM:02d}/{DD:02d}"

  icol = iplt % ncol
  ax1 = axes[0, icol]
  ax2 = axes[1, icol]

  if plot_init:
    flinp = f"iceh_ic.{yr0}-{mm0:02d}-{dd0:02d}-{nsec0:05d}.nc"
  else:
    flinp = f"iceh.{yr0}-{mm0:02d}-{dd0:02d}.nc"

  dflice = os.path.join(pthout_cice,flinp)
  print(f"Processing {YR}/{MM}/{DD} {hr0:02d}:00, SFS init {YRI}/{MMI:02d}/{DDI:02d} {hrI:02d}:00\n{dflice}")
  with xr.open_dataset(dflice) as dcice:
    aicen = dcice['aicen_d'].data.squeeze()
    vicen = dcice['vicen_d'].data.squeeze()

  ncat = aicen.shape[0]
  Acat = np.zeros(ncat)
  IVcat = np.zeros(ncat)
  HIcat = np.zeros(ncat)
  for ik in range(ncat):
    ai = aicen[ik, jtest, itest]
    vi = vicen[ik, jtest, itest]

    if ai < 1.e-5:
      print(f"aice is too low {ai}, skip")
      continue


    hi = vi / ai
    iarea_cat = Acell[jtest, itest] * ai  
    ivol_cat = vi * Acell[jtest, itest]

    IVcat[ik] = ivol_cat
    Acat[ik] = ai * Acell[jtest, itest]
    HIcat[ik] = vi / ai

  # Percent contributions by category
  sumIV = np.nansum(IVcat)
  sumA = np.nansum(Acat)
  IVpct = 100. * IVcat / sumIV if sumIV > 0 else np.zeros(ncat)
  Apct  = 100. * Acat  / sumA  if sumA > 0 else np.zeros(ncat)


  sttl1 = f"i={itest}, j={jtest}, {run_name}\nvol km3 by cats"
  sttl2 = f"i={itest}, j={jtest}, {run_name}\narea km2 by cats"
  plot_ice_cats(ax1, ax2, hi_mid, IVcat, IVpct, Acat, Apct, sttl1, sttl2)
 

sinfo = f"SFS {expt_name} expt{enmb:02d}: {run_name} init {init_date}\n"
sinfo = sinfo + f"lon={hlon[jtest,itest]:.2f}E, lat={hlat[jtest,itest]}\n"
sinfo = sinfo + pthout_cice

# Get FINAL positions of the subplot axes
fig1.canvas.draw()
positions = [
    ax.get_position()
    for ax in axes.flat
    if ax.get_visible()
]

left   = min(p.x0 for p in positions)
right  = max(p.x1 for p in positions)
bottom = min(p.y0 for p in positions)

pbtm = bottom - 0.1

ax4 = fig1.add_axes([0.02, pbtm, 0.8, 0.06])
ax4.text(0, 0, sinfo, fontsize=8,
         ha='left', va='bottom',
         transform=ax4.transAxes)
ax4.axis('off')

pos_info = ax4.get_position()
bot_info = pos_info.y0
pbtm = bot_info - 0.02

btx = f' @{machine}: plot_SFS_ithkn_ITDcat_Nsbplt.py'
#bottom_text(btx, pos=[0.02,0.02], fsz=8)
bottom_text(btx, pos=[0.02, pbtm], fsz=8)



