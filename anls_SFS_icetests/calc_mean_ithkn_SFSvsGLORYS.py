"""
  RMSE of ice thkcness btw SFS experiments and GLORYS reanalysis

  GLORYS fields interpoalted onto UFS mesh025
  see PPAN: interp_GLORYSithkn_to_mesh025_month.py
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib  
import xarray as xr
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


from mod_utils_fig import bottom_text
import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6

def rmse2d(AA, AI):
  """
    RMSE of 2d fields
  """
  sqerr = (AA-AI)**2
 # Jice, Iice = np.where(~np.isnan(AA) & ~np.isnan(AI))
  Jice, Iice = np.where(((AA > 1.e-3) | (AI > 1.e-3)) & ~np.isnan(AA) & ~np.isnan(AI))

  Nice = len(Jice)
  assert(Nice>0), f"No ice grid found at {YR}/{MM:02d}/{DD:02d}"
  rmse_mo = np.sqrt(1./float(Nice)*np.sum(sqerr[Jice,Iice]))

  return rmse_mo

def read_glorys_icefld(rdate, dfglr, HH):
  dnmbR = mtime.rdate2datenum(rdate*100)  # restart day nmb
  YR, MM, DD = mtime.datevec(dnmbR, round_hrs=True)[:3]
  with xr.open_dataset(dfglr) as dcice:
    for varnm in ['hi_h', 'hi_d', 'ice_thkn']:
      if varnm in dcice:
        A2d = dcice[varnm].isel(time=DD-1).values.squeeze()
        break
    else:
      print(list(dcice.data_vars))
      raise KeyError(f"No hi_h or hi_d or ice_thkn in {dfglr}")

  A2d[HH >= 0] = np.nan

  return A2d

def derive_ithkn_clim(pthdata, dnmb0, regn):
  """
    Derive daily value from monthly climatology
    Interpolate into day dnmb0
  """
  YR0, MM0, DD0 = mtime.datevec(dnmb0, round_hrs=True)[:3]
  dnmb_mday1 = mtime.datenum([YR0,MM0,1])
  YRp, MMp   = mtime.datevec(dnmb_mday1-15)[:2]  # previous month
  YRn, MMn   = mtime.datevec(dnmb_mday1+32)[:2]  # next month
  dnmbM = mtime.datenum([YR0,MM0,15])
  if dnmb0 <= dnmbM:
    dnmbP = mtime.datenum([YRp,MMp,15])
    dnmbN = dnmbM
  else:
    dnmbP = dnmbM
    dnmbN = mtime.datenum([YRn,MMn,15])

  AP = read_ithkn_climatology(pthdata, dnmbP, regn)
  AN = read_ithkn_climatology(pthdata, dnmbN, regn)

  A2d = AP * (dnmb0 - dnmbN)/(dnmbP - dnmbN)  + AN * (dnmb0 - dnmbP)/(dnmbN - dnmbP)

  return A2d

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


init_hr = 0
#expt_name = 'sfs_C192mx025_cice_test'
expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help="hemisphere: north or south", type=str, required=True)
parser.add_argument("--ndays", help=f"Optional: N days to show from init, will override dend", type=int)
parser.add_argument("--pinit", help="Show initial state if exists: 1=yes (default), 0=no", default=1, type=int)
parser.add_argument(
    "--enmb",
    help="List of experiment numbers (e.g., 1 3 9 12) ",
    type=int,
    nargs="+",             # <-- allows one or more integers and will generate a list
    required=True
)

args = parser.parse_args()
regn      = args.regn 
ndays     = args.ndays 
pinit     = args.pinit
ENMBS     = args.enmb 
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

# Get MOM6 grid
pthgrid = pths_sfs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")
    
hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')

with xr.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()

if np.nanmin(HH) >= 0:
  HH = np.where(HH < 1.e-20, np.nan, -HH)

jdm, idm = HH.shape

pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

RMsk = np.where(HH>=0, 0, 1)
if regn == 'south':
  RMsk = np.where(hlat > -60., 0, RMsk)
elif regn == 'north':
  RMsk = np.where(hlat < 50, 0, RMsk)

nexpts = len(ENMBS)
nrecs  = ndays + 2  # extra day for IC

dSold, _ = find_start_end(EXPTS, ENMBS[0], ndays)

HISTAT = []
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

  hice_stat = np.full((nrecs, 3), np.nan)
  for nn in range(nrecs):
    dnmb = RECS[nn]
    YR,MM,DD,hr = mtime.datevec(dnmb, round_hrs=True)[:4] 
    rdate = YR*10000 + MM*100 + DD

    if int(dnmbS) == int(dnmb) and hr == 0:
      # Initial state
      nsec0 = 0 
      flcice = f"iceh_ic.{YR}-{MM:02d}-{DD:02d}-{nsec0:05d}.nc"
      dflice = os.path.join(pthout_cice,flcice)

      if not os.path.isfile(dflice) or not plt_init:
        print(f"Initial state file is missing or not requested plt_init, proceed without it ...")
        irec += 1
        hice_stat[irec, :] = np.nan
        continue
    else:
      print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")
      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflice = os.path.join(pthout_cice,flcice)

    print(f"Processing {dflice}")
    if os.path.isfile(dflice):
      with xr.open_dataset(dflice) as dcice:
        for varnm in ['hi_h', 'hi_d']:
          if varnm in dcice:
            AA = dcice[varnm].values.squeeze()
            break
        else:
          print(list(dcice.data_vars))
          raise KeyError(f"No hi_h or hi_d in {dflice}")

        for varnm in ['aice_h', 'aice_d']:
          if varnm in dcice:
            aice = dcice[varnm].data.squeeze()
            break
        else:
          raise KeyError(f"No aice_h or aice_d in {dflcice}")


    else:  
      # Missing file or not finished run but not at the beginning
      if irec < 2:
        raise FileNotFoundError(f"Missing file: {dflice}")

      irec += 1
      hice_stat[irec, :] = np.nan
      continue

    # Calculate mean ice thicknes over sea ice
    AA = np.where(RMsk == 0, np.nan, AA)
    aice = np.where(RMsk == 0, np.nan, aice)
    hice_ice = np.divide(
      AA, aice,
      out=np.full_like(AA, np.nan, dtype=float),
      where=(aice > 0.05)
    )
    #hice_ice = AA.copy()

    irec += 1
    hice_stat[irec, 0] = np.nanmedian(hice_ice)
    hice_stat[irec, 1] = np.percentile(hice_ice, 10)
    hice_stat[irec, 2] = np.percentile(hice_ice, 90)

    print("    hice median = {np.nanmedian(hice_ice):.2f}") 
  HISTAT.append(hice_stat) 

hice_stat = np.full((nrecs, 3), np.nan)
for nn in range(nrecs):
  dnmb = RECS[nn]
  YR,MM,DD,hr = mtime.datevec(dnmb, round_hrs=True)[:4] 
  rdate = YR*10000 + MM*100 + DD

  # Interpolated GLORYS ithkn fields:
  pthglr = '/gpfs/f6/sfs-cpu/scratch/Dmitry.Dukhovskoy/data/GLORYS_ithkn_interp_UFSmesh025'
  flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
  dfglr = os.path.join(pthglr, flglr)
  if not os.path.isfile(dfglr):
    raise RuntimeError(f"File not found: {dfglr}")

  AA = read_glorys_icefld(rdate, dfglr, HH)

  hice_ice = np.where(RMsk == 0, np.nan, AA)
  # GLORYS ice conc is not avail, use hice > 0 as a mask
  hice_ice[hice_ice < 1.e-2] = np.nan

  # Calculate ice thickness statistics
  hice_stat[nn, 0] = np.nanmedian(hice_ice)
  hice_stat[nn, 1] = np.nanpercentile(hice_ice, 10)
  hice_stat[nn, 2] = np.nanpercentile(hice_ice, 90)

HIGLR = hice_stat.copy()

  
# Line colors:
import mod_gfs_cice_anls as mgfscice
importlib.reload(mgfscice)
CLRS = mgfscice.sens_tests_colors()

print("Plotting ...")

XT = RECS - np.floor(RECS[0])
DV0 = mtime.datevec(RECS[0])
yr0, mm0, dd0 = DV0[:3]
ndays = np.floor(XT[-1] - XT[0])
start_date = datetime.datetime(yr0, mm0, dd0)  
end_date = start_date + datetime.timedelta(days=XT[-1])
day0 = start_date
xticks = []
xtick_labels = []
N = 40  # threshold

if ndays < N:
  # Daily ticks
  day0 = start_date
  while day0 <= end_date:
    xt = (day0 - start_date).days
    if 0 <= xt <= ndays:
      xticks.append(xt)
      xtick_labels.append(day0.strftime("%m/%d/%y"))
    day0 += datetime.timedelta(days=1)
else:
  # Day 1 and 15 of the month
  while day0 <= end_date:
    # 1st of month
    xt = (day0 - start_date).days
    if 0 <= xt <= XT[-1]:
      xticks.append(xt)
      xtick_labels.append(day0.strftime("%m/%d/%y"))

    # 15th of month
    mid = day0.replace(day=15)
    xt = (mid - start_date).days
    if 0 <= xt <= XT[-1]:
      xticks.append(xt)
      xtick_labels.append(mid.strftime("%m/%d/%y"))

    # next month
    if day0.month == 12:
      day0 = day0.replace(year=day0.year+1, month=1, day=1)
    else:
      day0 = day0.replace(month=day0.month+1, day=1)


YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
YRE, MME, DDE = mtime.datevec(dnmbE)[:3]

yticks = np.arange(0.,2,0.2)

sttl = f"RMSE btw ithkn GLORYS and SFS GFS expts, {regn}\n"
sttl = sttl + f"{YR}/{MMS:02d}/{DDS:02d}-{YR}/{MME:02d}/{DDE:02d}"

plt.ion()
fig1 = plt.figure(1,figsize=(9,9))
plt.clf()
ax1 = plt.axes([0.1, 0.4, 0.8, 0.5])

LNS = []
yl_max = -1e6
for iens in range(nexpts):
  enmb = ENMBS[iens]
  hi_med = HISTAT[iens][:,0]
  hi_low = HISTAT[iens][:,1]
  hi_up = HISTAT[iens][:,1]

  clr0  = CLRS[iens,:]
  line_lbl = EXPTS[f"{enmb:02d}"][0] 
  ln1, = ax1.plot(XT, hi_med, '-', linewidth=2, color=clr0, label=line_lbl)
  LNS.append(ln1)

  yl_max = max([yl_max, np.nanmax(hi_med)])

prc = 0.2
yl1 = 0
yl2 = yl_max * (1+prc)

dxl2 = XT[-1] - XT[-2] 
ax1.set_yticks(yticks)
ax1.set_ylim(yl1, yl2)
ax1.set_xlim(XT[0]-dxl2, XT[-1]+dxl2)
ax1.set_xticks(xticks)
ax1.set_xticklabels(xtick_labels, rotation=60, ha='right')
ax1.grid('on')
#ax1.set_xlabel('Forecast days')
ax1.set_title(sttl)

ax3 = plt.axes([0.08, 0.1, 0.6, 0.2])
lgd = plt.legend(handles=LNS, loc='lower left')
ax3.axis('off')

btx = 'calc_mean_ithkn_SFSvsGLORYS.py'
bottom_text(btx, pos=[0.1,0.05])

