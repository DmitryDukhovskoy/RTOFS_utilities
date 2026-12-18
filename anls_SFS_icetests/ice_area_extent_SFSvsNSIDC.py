"""
Calculate and plot ice extent or ice area
for north/ south polar regions
from GFSv17 vs NSIDC or AMSR2
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import xarray as xr
import datetime
import pandas as pd
from yaml import safe_load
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


from mod_utils_fig import bottom_text, set_month_tick_labels, set_day_tick_labels
import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6

def ice_extent_area(aice, RMsk, Acell, iedge=0.15):
  if aice is None:
    return np.nan, np.nan

  IMsk = (aice > iedge) & RMsk
  IA = np.sum(aice[IMsk] * Acell[IMsk]) #ice area
  IE = np.sum(Acell[IMsk])

  return IA, IE

def read_nsidc(dnmb):
  YR, MM, DD = mtime.datevec(dnmb)[:3]
  # Interpolated NSIDC obs fields:
  pthdata = '/gpfs/f6/sfs-cpu/scratch/Dmitry.Dukhovskoy/data'
  pthnsidc = os.path.join(pthdata,f"NRT_NOAA_NSIDC_seaconc/{YR}")
  fliceout = f'NSIDC_iconc_interp_mesh025_1080x1440_{YR}{MM:02d}_global.nc'
  dfliceout = os.path.join(pthnsidc,fliceout)
  print(f'Loading interpolated ice conc {dfliceout}')
  with xr.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).values.squeeze()

  return AI

def find_start_end(EXPTS, enmb, ndays):
  run_name = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]

  # Dates:
  #dnmbS = mtime.rdate2datenum(init_date*100 + init_hr)  # init. day nmb
  dnmbS = int(mtime.rdate2datenum(init_date*100))  # init. day nmb
  YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
  
  dnmbE = dnmbS + ndays
  
  return dnmbS, dnmbE


expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help="hemisphere: north or south", type=str, required=True)
parser.add_argument("--ndays", help=f"Optional: N days to show from init, default=364", default=364, type=int)
parser.add_argument(
    "--enmb",
    help="List of experiment numbers (e.g., 1 3 9 12)",
    type=int,
    nargs="+",             # <-- allows one or more integers and will generate a list
    required=True
)

args = parser.parse_args()

regn      = args.regn 
ndays    = args.ndays
ENMBS     = args.enmb 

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

# Add obs. data set:
iobs = 99
ENMBS.append(iobs)
EXPTS[f"{iobs:02d}"] = ["NRT NSIDC","XX"]


# Get MOM6 grid
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")
    
hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')
DX, DY = mmom6.dx_dy(hlon, hlat)
Acell  = DX*DY*1.e-6  # km2

with xr.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()

if np.nanmin(HH) >= 0:
  HH = np.where(HH < 1.e-20, 1., -HH)

jdm, idm = HH.shape

# Region mask:
if regn == 'south':
  RMsk = (hlat < -55.) & (HH < 0)
elif regn == 'north':
  RMsk = (hlat > 60.) & (HH < 0)

# Construct time array, assuming all experiments have same initial date:
dnmbS, dnmbE = find_start_end(EXPTS, ENMBS[0], ndays)
RECS = np.array([dnmbS] + [x + 0.5 for x in range(dnmbS, dnmbE + 1)])

IAREA = []
IEXT = []
TM = []
for iens, enmb in enumerate(ENMBS):
  pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

  if enmb != iobs:
    dnmbS, dnmbE = find_start_end(EXPTS, enmb, ndays) 
    assert dnmbS == np.floor(RECS[0]), f"Starting date {dnmbS} for expt{enmb:02d} is different from previous expt"
   
  iarea_series = []
  iext_series  = []
  tm_series    = []

  for nn, dnmb in enumerate(RECS):
    YR, MM, DD, hr = mtime.datevec(dnmb, round_hrs=True)[:4]
    print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")
    if enmb != iobs:
      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflcice = os.path.join(pthout_cice, flcice)
      if not os.path.isfile(dflcice):
        print(f"Missing: {dflcice}")
        AI = None
 
      else:
        with xr.open_dataset(dflcice) as dcice:
          for varnm in ['aice_h', 'aice_d']:
            if varnm in dcice:
              AI = dcice[varnm].data.squeeze()
              break
          else:
            raise KeyError(f"No aice_h or aice_d in {dflcice}")

    else:
      AI = read_nsidc(dnmb)

    if not AI is None:
      AI = np.where(RMsk, AI, np.nan)

    iarea, iext = ice_extent_area(AI, RMsk, Acell)

    iarea_series.append(iarea)
    iext_series.append(iext)
    tm_series.append(mtime.datenum([YR, MM, DD]))

  IAREA.append(np.asarray(iarea_series) * 1e-6)
  IEXT.append(np.asarray(iext_series) * 1e-6)
  TM.append(np.asarray(tm_series))

# Line colors:
import mod_gfs_cice_anls as mgfscice
importlib.reload(mgfscice)
CLRS = mgfscice.sens_tests_colors()

nexpts = len(IAREA)
clr_obs = np.array([0., 0., 0.])
CLRS[nexpts-1,:] = clr_obs


print("Plotting ...")

XT = RECS - np.floor(RECS[0])
YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
YRE, MME, DDE = mtime.datevec(dnmbE)[:3]
sdate = YRS*10000 + MMS*100 + DDS
edate = YRE*10000 + MME*100 + DDE

frmt="%b %-d\n%Y"
# Monthly ticks
xticks, xtick_labels = set_month_tick_labels(sdate, edate, show15=False, frmt=frmt)

yticks = np.arange(0.,1,0.05)
sttl1 = f"Ice Extent, km2 x 1e6 {regn} {sdate}"
sttl2 = f"Ice Area, km2 x 1e6 {regn} {sdate}"


yext_upper = 1.1 * np.nanmax(IEXT)
yarea_upper = 1.1 * np.nanmax(IAREA)

plt.ion()
fig1 = plt.figure(1,figsize=(9,9))
plt.clf()

ax1 = plt.axes([0.12, 0.62, 0.8, 0.35])
LNS = []
for iens, enmb in enumerate(ENMBS):
  Ext = IEXT[iens]
  clr0  = CLRS[iens,:]
  line_lbl = EXPTS[f"{enmb:02d}"][0] 
  ln1, = ax1.plot(XT, Ext, '-', linewidth=2, color=clr0, label=line_lbl)
  LNS.append(ln1)

ax1.set_xlim([0, (dnmbE-dnmbS+1)])
ax1.set_xticks(xticks)
ax1.set_xticklabels(xtick_labels, rotation=0, ha='center')
ax1.grid('on')
ax1.set_ylabel('Ice Extent x 1e6, km2')
ax1.tick_params(axis='x', labelsize=10)
ax1.tick_params(axis='y', labelsize=12)
ax1.set_title(sttl1)

# Ice Area
ax2 = plt.axes([0.12, 0.17, 0.8, 0.35])
for iens, enmb in enumerate(ENMBS):
  Area = IAREA[iens]
  clr0  = CLRS[iens,:]
  ax2.plot(XT, Area, '-', linewidth=2, color=clr0)
  
ax2.set_xlim([0, (dnmbE-dnmbS+1)])
ax2.set_xticks(xticks)
ax2.set_xticklabels(xtick_labels, rotation=0, ha='center')
ax2.grid('on')
ax2.set_ylim(bottom=0, top=yarea_upper)
ax2.set_ylabel('Ice Area x 1e6, km2')
ax2.tick_params(axis='x', labelsize=10)
ax2.tick_params(axis='y', labelsize=12)
ax2.set_title(sttl2)

ax3 = plt.axes([0.6, 0.04, 0.3, 0.2])
lgd = ax3.legend(
    handles=LNS,
    loc='lower left',
    ncol=2,
    frameon=False,
    columnspacing=1.5,
    handletextpad=0.5
)
ax3.axis('off')

btx = 'ice_area_extent_SFSvsNSIDC.py'
bottom_text(btx, pos=[0.02,0.02])




