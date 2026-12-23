"""
  Plot ithkn by thickness categories
  SFS runs

  need fields saved by cats: aicen, vicen
  note vicen(k) = hicen(k)[m3 /m2_ice] * aicen(k) [m2_ice/m2_cell]  = m3 /m2_cell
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

init_hr = 0
expt_name = 'sfs_C192mx025_cice_test'

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help=f"hemisphere: north or south", required=True)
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

regn      = args.regn
FDAYS     = args.fday
RDATES    = args.rdate
enmb      = args.enmb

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

assert max(FDAYS) <= ndays, f"FDAYS exceed f/cast time {ndays}, FDAYS={FDAYS}" 

ncol   = args.ncol if args.ncol is not None else ndates
nrow   = args.nrow if args.nrow is not None else 1


pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

# Get MOM6 grid
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")

hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')

DX, DY = mmom6.dx_dy(hlon, hlat)
Acell  = DX*DY*1.e-6  # km2

with xr.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()
if np.nanmin(HH) >= 0.:
  HH = np.where(HH < 1.e-20, 100, -HH)
jdm, idm = HH.shape

if regn == 'north':
  RMsk = (HH < 0) & (hlat > 55)
else:
  RMsk = (HH < 0) & (hlat < -55)

pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

print("Plotting ...")
plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=nrow, ncols=ncol, squeeze=False)

fig1.subplots_adjust(
    left=0.05,
    right=0.98,
    top=0.95,
    bottom=0.1,
    wspace=0.05,
    hspace=0.1
)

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

  irow = iplt // ncol
  icol = iplt % ncol
  ax1 = axes[irow, icol]

  if plot_init:
    flinp = f"iceh_ic.{yr0}-{mm0:02d}-{dd0:02d}-{nsec0:05d}.nc"
  else:
    flinp = f"iceh.{yr0}-{mm0:02d}-{dd0:02d}.nc"

  dflice = os.path.join(pthout_cice,flinp)
  print(f"Processing {YR}/{MM}/{DD} {hr0:02d}:00, SFS init {YRI}/{MMI:02d}/{DDI:02d} {hrI:02d}:00\n{dflice}")

  with xr.open_dataset(dflice) as dcice:
    for varnm in ['aicen_h', 'aicen_d']:
      if varnm in dcice:
        AICEN = dcice[varnm].values.squeeze()
        break
    else:
      print(list(dcice.data_vars))
      raise KeyError(f"No aicen_h or aicen_d in {dflice}")

    for varnm in ['vicen_h', 'vicen_d']:
      if varnm in dcice:
        VICEN = dcice[varnm].values.squeeze()
        break
    else:
      print(list(dcice.data_vars))
      raise KeyError(f"No vicen_h or vicen_d in {dflice}")


  ncat = AICEN.shape[0]
  Acat = np.zeros(ncat)
  IVcat = np.zeros(ncat)
  HIcat = np.zeros(ncat)
  for ik in range(ncat):
    ai = AICEN[ik]
    vi = VICEN[ik]
    ai[ai < 1e-5] = np.nan
    ai[~RMsk] = np.nan
    hi = vi / ai
    iarea_cat = Acell * ai  
    ivol_cat = np.nansum(vi * Acell)

    IVcat[ik] = ivol_cat
    Acat[ik] = np.nansum(ai * Acell)
    HIcat[ik] = np.nanmean(hi)


  ax1.plot(IVcat)





