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

def calc_hice_stats(AA):
  """Calculate spatial statistics of an ice-thickness field."""

  vals = AA[np.isfinite(AA)]
  if vals.size == 0:
    return np.full(NSTAT, np.nan)

  return np.array([
      np.percentile(vals, 10),
      np.percentile(vals, 25),
      np.median(vals),
      np.percentile(vals, 75),
      np.percentile(vals, 90),
      np.mean(vals)
  ])

def init_monthly_accum(AA):
  asum = np.zeros_like(AA, dtype=float)
  acnt = np.zeros_like(AA, dtype=int)
  return asum, acnt

def add_monthly_field(asum, acnt, AA):
  valid = np.isfinite(AA)
  asum[valid] += AA[valid]
  acnt[valid] += 1

def calc_monthly_stats(asum, acnt, hice_min):
  """ Monthly-mean field."""
  hice_mnth = np.full(asum.shape, np.nan)
  valid = acnt > 0
  hice_mnth[valid] = asum[valid] / acnt[valid]
  hice_mnth[hice_mnth < hice_min] = np.nan

  return calc_hice_stats(hice_mnth)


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
regn     = args.regn 
ndays    = args.ndays 
pinit    = args.pinit
ENMBS    = args.enmb 
plt_init = pinit == 1  # show RMSE for init state if init. state file exists and saved by CICE6
hice_min = 0.01 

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

# Add GLORYS:
iglr = 99
ENMBS.append(iglr)
EXPTS[f"{iglr:02d}"] = ["GLORYS","XX"]


STAT_NAMES = ['q10', 'q25', 'q50', 'q75', 'q90', 'mean']
NSTAT = len(STAT_NAMES)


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

HISTAT  = []
HIMSTAT = []
for enmb in ENMBS:
  if enmb == iglr:
    continue

  pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

  dnmbS, dnmbE = find_start_end(EXPTS, enmb, ndays)
  assert dnmbS == dSold, f"Starting date {dnmbS} for expt{enmb:02d} is different from previous expt"

  # Create an array of day numbers with 0hr = init cond, 12 hr - daily means
  # Assumed: runs start at 0 hr, if not - may need to change the logic 
  # for finding the ic fields 
  RECS = [dnmbS] + [x + 0.5 for x in range(dnmbS, dnmbE + 1)]
  RECS = np.array(RECS)
  assert nrecs == len(RECS), f"RECS length does not match nrecs={nrecs}"

  # Daily statistics: (nrecs, 6)
  hice_stat = np.full((nrecs, NSTAT), np.nan)

  # Monthly statistics: collected dynamically
  mstat = []
  month_old = None
  asum = None
  acnt = None

  for nn, dnmb in enumerate(RECS):
    YR,MM,DD,hr = mtime.datevec(dnmb, round_hrs=True)[:4] 
    rdate = YR*10000 + MM*100 + DD

    if int(dnmbS) == int(dnmb) and hr == 0:
      if not plt_init:
        print("Skipping initial state ...")
        continue

      # Initial state
      nsec0 = 0 
      flcice = f"iceh_ic.{YR}-{MM:02d}-{DD:02d}-{nsec0:05d}.nc"
    else:
      print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")
      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"

    dflice = os.path.join(pthout_cice,flcice)

    if not os.path.isfile(dflice):
      # Missing initial/daily files
      if nn < 2:
        raise FileNotFoundError(f"Missing file: {dflice}")

      print(f"Missing file: {dflice}")
      continue

    print(f"Reading {dflice}")
    with xr.open_dataset(dflice) as dcice:
      for varnm in ['hi_h', 'hi_d']:
        if varnm in dcice:
          AA = dcice[varnm].values.squeeze()
          break
      else:
        print(list(dcice.data_vars))
        raise KeyError(f"No hi_h or hi_d in {dflice}")

    # Ocean/land mask
    AA = np.where(RMsk == 0, np.nan, AA)

    # Daily stat
    hice_ice = np.where(AA < hice_min, np.nan, AA)
    hice_stat[nn, :] = calc_hice_stats(hice_ice)

    # Monthly accumulation grid-cell mean ithkn
    month = (YR, MM)
    if month != month_old:
      # Finalize previous month
      if month_old is not None:
        mstat.append(calc_monthly_stats(asum, acnt, hice_min))

      asum, acnt = init_monthly_accum(AA)
      month_old = month

    add_monthly_field(asum, acnt, AA)

  # Finalize the last month
  if month_old is not None:
    mstat.append(calc_monthly_stats(asum, acnt, hice_min))

  HISTAT.append(hice_stat)
  HIMSTAT.append(np.asarray(mstat))

print("Reading GLORYS fields ...")

pthglr = '/gpfs/f6/sfs-cpu/scratch/Dmitry.Dukhovskoy/data/GLORYS_ithkn_interp_UFSmesh025'
hice_stat = np.full((nrecs, NSTAT), np.nan)
mstat = []
month_old = None
asum = None
acnt = None

for nn, dnmb in enumerate(RECS):
  YR,MM,DD,hr = mtime.datevec(dnmb, round_hrs=True)[:4] 
  rdate = YR*10000 + MM*100 + DD

  flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
  dfglr = os.path.join(pthglr, flglr)
  if not os.path.isfile(dfglr):
    #raise RuntimeError(f"File not found: {dfglr}")
    print(f"WARNING: File not found: {dfglr}")
    AA = np.full_like(RMsk, np.nan, dtype=float)
    hice_stat[nn, :] = np.nan
  else:
    AA = read_glorys_icefld(rdate, dfglr, HH)
    AA = np.where(RMsk == 0, np.nan, AA)

    # Daily statistics
    hice_ice = np.where(AA < hice_min, np.nan, AA)
    hice_stat[nn, :] = calc_hice_stats(hice_ice)

  # Monthly accumulation
  month = (YR, MM)
  if month != month_old:
    if month_old is not None:
      mstat.append(calc_monthly_stats(asum, acnt, hice_min))

    asum, acnt = init_monthly_accum(AA)
    month_old = month

  add_monthly_field(asum, acnt, AA)

# Finalize last month
if month_old is not None:
  mstat.append(calc_monthly_stats(asum, acnt, hice_min))

HISTAT.append(hice_stat)
HIMSTAT.append(np.asarray(mstat))

  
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
xtick_mo = []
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
      xtick_mo.append(mid.strftime("%y/%m"))

    # next month
    if day0.month == 12:
      day0 = day0.replace(year=day0.year+1, month=1, day=1)
    else:
      day0 = day0.replace(month=day0.month+1, day=1)



YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
YRE, MME, DDE = mtime.datevec(dnmbE)[:3]


sttl = f"Mean ithkn SFS expts, {regn}"
sttl = sttl + f"{YRS}/{MMS:02d}/{DDS:02d}-{YRE}/{MME:02d}/{DDE:02d}"

clr_glr = np.array([0.5, 0.5, 0.5])
CLRS[nexpts-1,:] = clr_glr

plt.ion()
fig1 = plt.figure(1,figsize=(9,9))
plt.clf()
ax1 = plt.axes([0.1, 0.55, 0.8, 0.4])

LNS = []
yl_max = -1e6
for iens in range(nexpts):
  enmb = ENMBS[iens]
  if enmb != iglr:
    hi_mn = HISTAT[iens][:,5]
    clr0  = CLRS[iens,:]
    line_lbl = EXPTS[f"{enmb:02d}"][0] 
    ln1, = ax1.plot(XT, hi_mn, '-', linewidth=2, color=clr0, label=line_lbl)
    LNS.append(ln1)
  else:
    # Show GLORYS:
    hi_mn = HISTAT[iens][:,5]
    line_lbl = "GLORYS"
    ln1, = ax1.plot(XT, hi_mn, '-', linewidth=2, color=clr_glr, label=line_lbl)
    LNS.append(ln1)

  yl_max = max([yl_max, np.nanmax(hi_mn)])

prc = 0.2
yl1 = 0
yl2 = yl_max * (1+prc)
yticks = np.arange(0., yl2, 0.2)

dxl2 = XT[-1] - XT[-2] 
ax1.set_yticks(yticks)
ax1.set_ylim(yl1, yl2)
ax1.set_xlim(XT[0]-dxl2, XT[-1]+dxl2)
ax1.set_xticks(xticks)
ax1.set_xticklabels(xtick_labels, rotation=60, ha='right')
ax1.grid('on')
#ax1.set_xlabel('Forecast days')
ax1.set_title(sttl)

# Plot Boxplots
ax2 = plt.axes([0.1, 0.1, 0.8, 0.35])

nmonths = HIMSTAT[0].shape[0]
width = 0.15
offsets = (np.arange(nexpts) - (nexpts-1)/2) * width

for iexp in range(nexpts):
  hice_month = HIMSTAT[iexp]
  stats = []
  for im in range(nmonths):
    stats.append({
        'whislo': hice_month[im, 0],  # Q10
        'q1':     hice_month[im, 1],  # Q25
        'med':    hice_month[im, 2],  # Q50
        'q3':     hice_month[im, 3],  # Q75
        'whishi': hice_month[im, 4],  # Q90
        'fliers': []
      })

  positions = np.arange(1, nmonths+1) + offsets[iexp]

  ax2.bxp(
      stats,
      positions=positions,
      widths=width*0.8,
      showfliers=False,
      patch_artist=True,
      boxprops=dict(facecolor=CLRS[iexp], alpha=0.8),
      medianprops=dict(color='black', linewidth=1.2),
      whiskerprops=dict(linewidth=1.0),
      capprops=dict(linewidth=1.0)
  )

ax2.set_xticks(np.arange(1, nmonths+1))
ax2.set_xticklabels(xtick_mo)
ax2.set_ylabel('Ice thickness (m)')
ax2.grid(axis='y', alpha=0.3)

ax3 = plt.axes([0.1, 0.01, 0.8, 0.08])
lgd = ax3.legend(
    handles=LNS,
    loc='lower left',
    ncol=3,
    frameon=False,
    columnspacing=1.5,
    handletextpad=0.5
)

ax3.axis('off')

btx = 'calc_stat_ithkn_SFSvsGLORYS.py'
bottom_text(btx, pos=[0.03,0.01])

