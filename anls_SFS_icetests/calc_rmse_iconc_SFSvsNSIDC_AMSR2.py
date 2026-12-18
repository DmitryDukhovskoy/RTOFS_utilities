"""
  RMSE of ice conc. btw SFS experiments and NSIDC NRT fields

  NSIDC fields from 
  https://noaadata.apps.nsidc.org/NOAA/G02202_V6/north/daily/2025/

  example:
  plot control run and "global" expt with inserted snow, show Arctic ocean (north)
  show persistence scores for both control and expt 21 initial states:
  run calc_rmse_iconc_NSIDC.py --regn north --enmb 1 21 --prst 1 21
  
  Show stat for twn expts (ai+hs+hsU) with old and new ("global") versions of the
  insertion codes for S. Ocean and control + persistence
  run calc_rmse_iconc_NSIDC.py --regn south --enmb 1 24 11 --prst 1 24    

"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib  
import xarray
import datetime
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

from mod_utils_fig import bottom_text, set_month_tick_labels, set_day_tick_labels
from mod_gfs_cice_anls import rmse2d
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

  dnmbE = dnmbS + ndays - 1

  return dnmbS, dnmbE
   
def read_nsidc(regn, dnmb):
  # Error in NSIDC ice concentration fields:
  if regn == 'north':
    NSIDC_err = mtime.datenum_v2([[2024,7,12],[2025,7,27]], ref_day0=False)
  else:
    NSIDC_err = np.array([])
   
  YR, MM, DD = mtime.datevec(dnmb)[:3]

  # Interpolated NSIDC obs fields:
  pthnsidc = os.path.join(pthdata,f"NRT_NOAA_NSIDC_seaconc/{YR}")
  fliceout = f'NSIDC_iconc_interp_mesh025_1080x1440_{YR}{MM:02d}_{regn}.nc'
  dfliceout = os.path.join(pthnsidc,fliceout)
  if not os.path.isfile(dfliceout):
    fliceout = f'NSIDC_iconc_interp_mesh025_1080x1440_{YR}{MM:02d}_global.nc'
    dfliceout = os.path.join(pthnsidc,fliceout)

  assert os.path.isfile(dfliceout), f"ice conc not found: {dfliceout}"

  print(f'Loading interpolated ice conc {dfliceout}')
  with xarray.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).squeeze()

  if int(dnmb) in NSIDC_err:
    # Error ice conc fields
    AI = AI * np.nan

  return AI

def read_amsr2(regn, dnmb):
  YR, MM, DD = mtime.datevec(dnmb)[:3]
  # AMSR2 ice conc interpolated onto mesh025
  pthamsr = os.path.join(pthdata,f"AMSR2_OSISAF_L4/{regn}/{YR}")
  fliceout = f'AMSR2_iconc_interp_mesh025_1080x1440_{YR}{MM:02d}_{regn}.nc'
  dfliceout = os.path.join(pthamsr,fliceout)
  assert os.path.isfile(dfliceout), f"File not found {dfliceout}"
  print(f'Loading interpolated ice conc {dfliceout}')
  with xarray.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).squeeze()
      
  return AI


init_hr = 0
expt_name = 'sfs_C192mx025_cice_test'
#expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help="hemisphere: north or south", type=str, required=True)
parser.add_argument("--pinit", help="Show initial state if exists: 1=yes (default), 0=no", default=1, type=int)
parser.add_argument("--icref", help="Iconc reference fields, default=nsidc",
                   choices=['nsidc','amsr2'],
                   default='nsidc',
                   type=str)
parser.add_argument(
    "--enmb",
    help="List of experiment numbers (e.g., 1 3 9 12)",
    type=int,
    nargs="+",             # <-- allows one or more integers and will generate a list
    required=True
)
parser.add_argument(
    "--prst", 
    help=f"List of experiments to show persitance, default=none",
    type=int,
    nargs="+"
)

args = parser.parse_args()
regn      = args.regn 
pinit     = args.pinit
ENMBS     = args.enmb 
PRST      = args.prst if args.prst else []
iconc_ref = args.icref
plt_init = pinit == 1  # show RMSE for init state if init. state file exists and saved by CICE6

 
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
ndays     = EXPTS[f"{ENMBS[0]:02d}"][2]

# Get MOM6 grid
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")
    
hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')
DX, DY = mmom6.dx_dy(hlon, hlat)
Acell  = DX*DY*1.e-6  # km2

with xarray.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()

if np.nanmin(HH) >= 0:
  HH = np.where(HH < 1.e-20, 1., -HH)

jdm, idm = HH.shape


pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

RMsk = np.where(HH>=0, 0, 1)
if regn == 'south':
  RMsk = np.where(hlat > -60., 0, RMsk)
elif regn == 'north':
  RMsk = np.where(hlat < 50, 0, RMsk)

nprst  = len(PRST)
nexpts = len(ENMBS)
nrecs  = ndays + 1  # extra day for IC
RMSE = np.zeros((nrecs, nexpts))
if nprst > 0:
  RMSEp = np.zeros((nrecs, nprst))
Aprst = None

dSold, _ = find_start_end(EXPTS, ENMBS[0], ndays)

iens = -1
iprst = -1
for enmb in ENMBS:
  iens += 1
  irec = -1
  pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

  dnmbS, dnmbE = find_start_end(EXPTS, enmb, ndays) 
  assert dnmbS == dSold, f"Starting date {dnmbS} for expt{enmb:02d} is different from previous expt"
 
  # Create an array of day numbers with 0hr = init cond, 12 hr - daily means
  # Assumed: runs start at 0 hr, if not - may need to change the logic 
  # for finding the ic fields 
  RECS = [dnmbS] + [x + 0.5 for x in range(dnmbS, dnmbE + 1)]
  RECS = np.array(RECS)
  assert nrecs == len(RECS), f"RECS length does not match nrecs={nrecs}"

  for nn in range(nrecs):
    dnmb = RECS[nn]
    YR,MM,DD,hr = mtime.datevec(dnmb, round_hrs=True)[:4] 

    track_prst = (nprst > 0) and np.isin(enmb, PRST)
    if hr == 0:
      # Initial state
      nsec0 = 0 
      flcice = f"iceh_ic.{YR}-{MM:02d}-{DD:02d}-{nsec0:05d}.nc"
      dflcice = os.path.join(pthout_cice,flcice)

      if not os.path.isfile(dflcice) or not plt_init:
        print(f"Initial state file is missing or not requested plt_init, proceed without it ...")
        irec += 1
        RMSE[irec, iens] = np.nan
        continue
    else:
      print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")
      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflcice = os.path.join(pthout_cice,flcice)

    print(f"Processing {dflcice}")
    # Different ending is handled _d (daily mean) _h (N-hr means)
    # Depending on specification in ice_in, daily mean may have _d or _h
    if os.path.isfile(dflcice):
      with xarray.open_dataset(dflcice) as dcice:
        for varnm in ['aice_h', 'aice_d']:
          if varnm in dcice:
            AA = dcice[varnm].data.squeeze()
            break
        else:
          raise KeyError(f"No aice_h or aice_d in {dflcice}")

      if iconc_ref == 'nsidc':
        AI = read_nsidc(regn, dnmb)
      elif iconc_ref == 'amsr2':
        AI = read_amsr2(regn, dnmb)
      else:
        raise RuntimeError(f"Unrecognized reference iconc {iconc_ref}")

      AA = np.where(RMsk == 0, np.nan, AA)
      AI = np.where(RMsk == 0, np.nan, AI)
      rmse_mo = rmse2d(AA, AI, Acell=Acell)

      irec += 1
      if track_prst:
        if Aprst is  None:
          Aprst = AA.copy()
          iprst += 1
        rmse_prst = rmse2d(Aprst, AI, Acell=Acell)
        print(f"RMSE={rmse_mo:.3f}  RMSE_prst={rmse_prst:.3f}")
        RMSEp[irec,iprst] = rmse_prst
      else:
        print(f"RMSE={rmse_mo:.3f}")

      RMSE[irec,iens] = rmse_mo
    else:  
      # Missing file or not finished run but not at the beginning
      if irec < 2:
        raise FileNotFoundError(f"Missing file: {dflcice}")
    
      irec += 1
      RMSE[irec, iens] = np.nan
   

  Aprst = None
  

# Line colors:
import mod_gfs_cice_anls as mgfscice
importlib.reload(mgfscice)
CLRS = mgfscice.sens_tests_colors()

print("Plotting ...")

XT = RECS - np.floor(RECS[0])
YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
YRE, MME, DDE = mtime.datevec(dnmbE)[:3]
sdate = YRS*10000 + MMS*100 + DDS
edate = YRE*10000 + MME*100 + DDE

N = 40  # threshold
show15 = False
frmt="%b %-d\n%Y"
if ndays < N:
  # Daily ticks
  frmt="%m/%d/%y"
  xticks, xtick_labels = set_day_tick_labels(sdate, edate, nskip=1, frmt=frmt)
  rot=40
  halgn = 'right'
else:
  # Monthly ticks
  xticks, xtick_labels = set_month_tick_labels(sdate, edate, show15=show15, frmt=frmt)
  rot=0
  halign = 'center'

sttl = f"RMSE btw iconc {iconc_ref} and SFS GFS expts, {regn}\n"
sttl = sttl + f"{YRS}/{MMS:02d}/{DDS:02d}-{YRE}/{MME:02d}/{DDE:02d}"

plt.ion()
fig1 = plt.figure(1,figsize=(9,9))
plt.clf()
ax1 = plt.axes([0.1, 0.4, 0.8, 0.5])

LNS = []
for iens in range(nexpts):
  enmb = ENMBS[iens]
  rmse0 = RMSE[:,iens]
  clr0  = CLRS[iens,:]
  #line_lbl = mgfscice.sfs_tests_info(enmb)
  line_lbl = EXPTS[f"{enmb:02d}"][0] 
  ln1, = ax1.plot(XT,rmse0, '-', linewidth=2, color=clr0, label=line_lbl)
  LNS.append(ln1)

if nprst > 0:
  for iprst in range(nprst):
    enmb = PRST[iprst]
    rmse0 = RMSEp[:,iprst]
    iens = ENMBS.index(enmb)
    assert iens >= 0, f"Failed to find expt nmb for {enmb}"
    clr0  = CLRS[iens,:]
    line_lbl = f"persist expt{enmb:02d}"
    ln1, = ax1.plot(XT, rmse0, '--', linewidth=2, color=clr0, label=line_lbl)
    LNS.append(ln1)
 

yl1 = 0.
yl2 = np.nanmax(RMSE) * 1.1 
#yl2 = 0.5

if nprst > 0:
  ylP = np.nanmax(RMSEp) * 1.05
  yl2 = np.max([yl2, ylP])

yticks = np.arange(0.,1.,0.05)
 
ax1.set_yticks(yticks)
ax1.set_ylim(yl1, yl2)
ax1.set_xlim(XT[0]-0.1, XT[-1] + 0.5)
ax1.set_xticks(xticks)
ax1.set_xticklabels(xtick_labels, rotation=rot, ha=halgn, fontsize=12)
ax1.grid('on')
ax1.tick_params(axis='y', labelsize=12)
#ax1.set_xlabel('Forecast days')
ax1.set_title(sttl)

ax3 = plt.axes([0.08, 0.1, 0.6, 0.2])
lgd = plt.legend(handles=LNS, loc='lower left')
ax3.axis('off')

btx = 'calc_rmse_iconc_SFSvsNSIDC_AMSR2.py'
bottom_text(btx, pos=[0.1,0.05])

