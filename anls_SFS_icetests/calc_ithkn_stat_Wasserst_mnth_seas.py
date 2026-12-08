"""
  Calc ice statistics: Wasserstein Distance, bias, RMSE, boxplots vs GLORYS 
  averaged by months or 3-mo seasons
  from SFS runs
      
  Compare 2 distributions using Wasserstein Distance
  - Accounts for the distance between thickness categories.
  - Distinguishes a small shift in thickness from a large redistribution.
  - Sensitive to differences in both the shape and location of the distributions.
  - Has physical units of meters when thickness is measured in meters.

  Ice bias, 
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
from scipy.stats import wasserstein_distance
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

from mod_utils_fig import bottom_text, set_month_tick_labels, set_day_tick_labels
from mod_gfs_cice_anls import rmse2d, bias2d, sens_tests_colors
import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6

def read_glorys_icefld(rdate, dfglr, Mask=None):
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

  if Mask is not None:
    A2d[~Mask] = np.nan

  return A2d

def find_start_end(EXPTS, enmb, ndays):
  run_name = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]

  # Dates:
  dnmbS = int(mtime.rdate2datenum(init_date*100))  # init. day nmb
  YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]

  dnmbE = dnmbS + ndays

  return dnmbS, dnmbE

def read_icethikn(dflice, Mask=None):
  #print(f"Processing {dflice}")
  if os.path.isfile(dflice):
    with xr.open_dataset(dflice) as dcice:
      for varnm in ['hi_h', 'hi_d']:
        if varnm in dcice:
          AA = dcice[varnm].values.squeeze()
          break
      else:
        print(list(dcice.data_vars))
        raise KeyError(f"No hi_h or hi_d in {dflice}")
  
  if Mask is not None:
    AA[~Mask] = np.nan

  return AA

def update_ice(hice, Asum, count_hice, hmax):
  # Truncate upper limit
  hice[hice > hmax] = hmax

  # Discard ice-free and invalid points
  valid = np.isfinite(hice) & (hice >= 1e-3)

  Asum[valid] += hice[valid]
  count_hice[valid] += 1

  return Asum, count_hice

def avrg_hithkn(Asum, count_hice):
  hice_mean = np.divide(
    Asum, 
    count_hice, 
    out=np.full_like(Asum, np.nan, dtype=float), 
    where=count_hice > 0
  )
  print(f"Mean hice={np.nanmean(hice_mean):.1f}m, max count={np.nanmax(count_hice)}")

  hithkn = hice_mean[np.isfinite(hice_mean)]

  return hithkn

def calc_percentiles(AA, QRT=(10, 25, 50, 75, 90), mean=False):
  """
  Calculate spatial statistics of an ice-thickness field.
  Returns percentiles specified by QRT, followed by the mean.
  """

  vals = AA[np.isfinite(AA)]

  if vals.size == 0:
    return np.full(len(QRT) + 1, np.nan)

  stats = np.percentile(vals, QRT)
  if mean:
    return np.append(stats, np.mean(vals))
  else:
    return stats


ndays = 365
expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
parser.add_argument("--regn", help=f"hemisphere: north or south", required=True)
parser.add_argument(
  "--avrg", 
  help="averaging: months or seasons (forecast time)",
  choices=["mnth", "seas"],
  default="seas"
)
parser.add_argument(
  "--tavrg", 
  help="forecast averaging time:  months=1,..., 12 or seasons=1,..., 4; 0= plot all times",
  nargs="+",
  type=int, 
  required=True
)
parser.add_argument(
    "--enmb",
    help="List of experiment numbers (e.g., 1 3 9 12) ",
    type=int, 
    nargs="+",         
    required=True
) 
args = parser.parse_args()

regn      = args.regn
ENMBS     = args.enmb
avrg_seas = (args.avrg == "seas") 
TAVRG     = np.asarray(args.tavrg, dtype=int)

# Quartiles for boxplot
QRT=(10, 25, 50, 75, 90)

# Expand 0 into all available averaging periods
if 0 in TAVRG:
  if len(TAVRG) > 1:
    parser.error("Use 0 alone to plot all averaging periods.")

  TAVRG = np.arange(1, 5 if avrg_seas else 13, dtype=int)

# Validate averaging periods
ntavrg = 4 if avrg_seas else 12
if np.any((TAVRG < 1) | (TAVRG > ntavrg)):
  parser.error(f"--tavrg values must be between 1 and {ntavrg}")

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
  HH = np.where(HH < 1.e-20, np.nan, -HH)

jdm, idm = HH.shape

pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

# Create mask of analyzed region:
Mask = HH < -20.
if regn == 'north':
  lat0 = 70
  Mask &= hlat > lat0
elif regn == 'south':
  lat0 = -60
  Mask &= hlat < lat0
else:
  raise ValueError(f"Unknown region: {regn}")

# Use grid-cell mean h
hmax = 5.
dbin = 0.5
ITbins = np.arange(0, hmax+dbin, dbin)

EXPTS = pths_sfs[expt_name]

pthglr = '/gpfs/f6/sfs-cpu/scratch/Dmitry.Dukhovskoy/data/GLORYS_ithkn_interp_UFSmesh025'

# Check same start date:
dnmb0 = None
for enmb in ENMBS:
  dnmbS, dnmbE = find_start_end(EXPTS, enmb, ndays)
  rdateS = mtime.dnumb2rdate(dnmbS, ihours=False)
  rdateE = mtime.dnumb2rdate(dnmbE, ihours=False)

  if dnmb0 is None:
    dnmb0 = dnmbS
    rdate0 = rdateS
  else:
    assert dnmbS == dnmb0, f"Mismatched init date expt {rdateS} with previous: {rdate0}"

RECS = [dnmbS] + [x + 0.5 for x in range(dnmbS, dnmbE + 1)]
RECS = np.array(RECS)

# Construct groups with calendar months for plotting
YRS, MMS = mtime.datevec(dnmbS)[:2]
DNMB_PLOT = []   # Dates for averaging within 1 time group
MM_PLOT = []
TM_PLOT   = []     # X axis for plotting monthly / seasonal data, dnmb
YRMM_PLOT = []     # YR / MM for tick labels - middle of averaging period
for igrp, tav in enumerate(TAVRG):
  if avrg_seas:
    # Seasonal averages, season = 3 months
    m1 = (tav - 1)*3 + MMS
    m2 = m1 + 2
  else:
    # Monthly means:
    m1 = (tav - 1) + MMS
    m2 = m1

  dnmb_group = [] 
  mm_group = []
  for imm in range(m1, m2+1):
    year_incr = (imm - 1) // 12
    MM = (imm - 1) % 12 + 1
    YR = YRS + year_incr
    dnmb1 = mtime.datenum([YR,MM,1])
    dnmb2 = mtime.datenum([YR,MM,31])
    assert dnmbS <= dnmb1 <= dnmbE, (
      f"dnmb1 {dnmb1} outside the forecast time window {dnmbS}-{dnmbE}"
    )
    assert dnmbS <= dnmb2 <= dnmbE, (
      f"dnmb1 {dnmb2} outside the forecast time window {dnmbS}-{dnmbE}"
    )
    dnmb_group.append(np.arange(dnmb1,dnmb2+1))
    mm_group.append(f"{YR}/{MM:02d}")
    tm_plot = int(0.5 * (dnmb1 + dnmb2))
    yrmm = mtime.datevec(tm_plot)[:2]

  DNMB_PLOT.append(dnmb_group)
  MM_PLOT.append(mm_group)       # Months in the group
  TM_PLOT.append(tm_plot)        # Date num for the middle of the averaged time interval
  YRMM_PLOT.append(f"{yrmm[1]:02d}/{yrmm[0]-2000}")

print("Calculating statistics ...")


# Only where aice > 0 (or hice > 0), i.e. discard ice-free regions

WDIST = []
BIAS  = []
RMSE  = []
PRCNT = []
PRCNTG = []

# Outer loop: time group. 
for igrp, dmm in enumerate(DNMB_PLOT):
  print(f"Processing time group {igrp}")
  DNMBS = np.concatenate(dmm)

  # 1. Accumulate GLORYS once for this time group
  Gsum = np.zeros((jdm, idm), dtype=float)
  count_glr = np.zeros((jdm, idm), dtype=int)

  for dnmb0 in DNMBS:
    YR, MM, DD = mtime.datevec(dnmb0)[:3]
    rdate = int(YR*10000 + MM*100 + DD)

    flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
    dfglr = os.path.join(pthglr, flglr)

    if not os.path.isfile(dfglr):
      print(f"GLORYS is missing: {dfglr}")
      continue

    hice_glr = read_glorys_icefld(rdate, dfglr, Mask=Mask)

    Gsum, count_glr = update_ice(hice_glr, Gsum, count_glr, hmax)

  # GLORYS average field
  hithkn_glorys = avrg_hithkn(Gsum, count_glr)

  HIglr = np.full_like(Acell, np.nan, dtype=float)
  HIglr[count_glr > 0] = hithkn_glorys

  # GLORYS percentiles
  prcnt_glr = calc_percentiles(hithkn_glorys, QRT=QRT)

  # 2. Process individual experiments
  wdist1d = []
  bias1d  = []
  rmse1d  = []
  prcntls1d = []

  for enmb in ENMBS:
    pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(
        expt_name=expt_name, enmb=enmb
    )

    Asum = np.zeros((jdm, idm), dtype=float)
    count_hice = np.zeros((jdm, idm), dtype=int)

    for dnmb0 in DNMBS:
      YR, MM, DD = mtime.datevec(dnmb0)[:3]

      print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")

      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflice = os.path.join(pthout_cice, flcice)

      if not os.path.isfile(dflice):
          print(f"Missing: {dflice}, skipping ...")
          continue

      hice = read_icethikn(dflice, Mask=Mask)

      Asum, count_hice = update_ice(
          hice, Asum, count_hice, hmax
      )

    # Experiment average field
    hithkn_expt = avrg_hithkn(Asum, count_hice)

    HIexpt = np.full_like(Acell, np.nan, dtype=float)
    HIexpt[count_hice > 0] = hithkn_expt

    # 3. Caclulate statistics

    # Use common valid grid points for Wasserstein distance
    valid = np.isfinite(HIexpt) & np.isfinite(HIglr)

    if np.any(valid):
      wd = wasserstein_distance(HIexpt[valid], HIglr[valid])
    else:
      wd = np.nan

    bias = bias2d(HIexpt, HIglr, Acell)
    rmse = rmse2d(HIexpt, HIglr, Acell)

    prcnt = calc_percentiles(hithkn_expt, QRT=QRT)

    wdist1d.append(wd)   # expts, 1 time group
    bias1d.append(bias)
    rmse1d.append(rmse)
    prcntls1d.append(prcnt)

  # 4. Store results for this time group
  WDIST.append(np.asarray(wdist1d))
  BIAS.append(np.asarray(bias1d))
  RMSE.append(np.asarray(rmse1d))
  # Append GLORYS as the last entry (after all experiments)
  prcntls1d.append(prcnt_glr)
  PRCNT.append(np.asarray(prcntls1d))

# Convert to arrays
WDIST = np.asarray(WDIST)
BIAS  = np.asarray(BIAS)
RMSE  = np.asarray(RMSE)
PRCNT = np.asarray(PRCNT)
PRCNT = np.swapaxes(PRCNT, 0, 1)  # arrange: data group, time group, percentiles
assert PRCNT.shape[0] == len(ENMBS)+1, f"Expected 0th dimension = {len(ENMBS)+1}"
assert PRCNT.shape[1] == len(TAVRG), f"Expected 1st dimension = time {len(TAVRG)}"

CLRS = sens_tests_colors()

TM_PLOT = np.asarray(TM_PLOT, dtype=int)
XPLT   = TM_PLOT - dnmbS
xlbl   = YRMM_PLOT
xl1 = 0
xl2 = dnmbE - dnmbS

plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=2, ncols=2, squeeze=False)

fig1.subplots_adjust(
    left=0.05,
    right=0.98,
    top=0.95,
    bottom=0.2,
    wspace=0.15,
    hspace=0.22
)

wplt = 0.4
hplt = 0.3

# Wasserstein Dist
ax1 = axes[0, 0]
LNS = []
for iens, enmb in enumerate(ENMBS):
  wdist = WDIST[:,iens]
  clr0  = CLRS[iens,:]
  line_lbl = EXPTS[f"{enmb:02d}"][0]
  ln1, = ax1.plot(XPLT, wdist, '-', linewidth=2, color=clr0, label=line_lbl)
  LNS.append(ln1)
ax1.set_title(f"Wasserstein Distance, m, vs GLORYS, init{rdateS}")
ax1.set_xlim([xl1, xl2])
ax1.set_xticks(XPLT)
ax1.set_xticklabels(xlbl)
ax1.grid('on')

# Bias
ax1 = axes[1, 0]
for iens, enmb in enumerate(ENMBS):
  bias = BIAS[:,iens]
  clr0  = CLRS[iens,:]
  ax1.plot(XPLT, bias, '-', linewidth=2, color=clr0, label=line_lbl)
ax1.set_title(f"IceThkn Bias vs GLORYS, m, init {rdateS}")
ax1.set_xlim([xl1, xl2])
ax1.set_xticks(XPLT)
ax1.set_xticklabels(xlbl)
ax1.grid('on')

#RMSE
ax1 = axes[1, 1]
for iens, enmb in enumerate(ENMBS):
  rmse = RMSE[:,iens]
  clr0  = CLRS[iens,:]
  ax1.plot(XPLT, rmse, '-', linewidth=2, color=clr0, label=line_lbl)
ax1.set_title(f"IceThkn RMSE vs GLORYS, m, init {rdateS}")
ax1.set_xlim([xl1, xl2])
ax1.set_xticks(XPLT)
ax1.set_xticklabels(xlbl)
ax1.grid('on')

# Boxplots:
ax1 = axes[0, 1]
ntime = PRCNT.shape[1]
nbxs = PRCNT.shape[0]
width = 0.15
offsets = (np.arange(nbxs) - (nbxs-1)/2) * width

clr_glr = [0.6, 0.6, 0.6]
CLRS[nbxs-1,:] = clr_glr
for iexp in range(nbxs):
  hice_month = PRCNT[iexp].squeeze()
  stats = []
  for im in range(ntime):
    stats.append({
        'whislo': hice_month[im, 0],  # Q10
        'q1':     hice_month[im, 1],  # Q25
        'med':    hice_month[im, 2],  # Q50
        'q3':     hice_month[im, 3],  # Q75
        'whishi': hice_month[im, 4],  # Q90
        'fliers': []
      })

  positions = np.arange(1, ntime+1) + offsets[iexp]

  ax1.bxp(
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

ax1.set_xticks(np.arange(1, ntime+1))
ax1.set_xticklabels(xlbl)
ax1.set_ylabel('Ice thickness (m)')
ax1.set_title(f"IceThkn, m, init {rdateS}")
ax1.grid('on', alpha=0.3)

# Add GLORYS to legend
ln1, = ax1.plot([], [], '-', linewidth=2,
  color=CLRS[nbxs, :], label='GLORYS')
LNS.append(ln1)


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

cb_width = 0.25
cb_gap = 0.01
cb_height = 0.18
  
pos_leg = [
  0.8,
  bottom - cb_height,
  cb_width,
  cb_height
]

# Legend
ax3 = plt.axes(pos_leg)
lgd = plt.legend(handles=LNS, loc='lower left', frameon=False)
ax3.axis('off')

pos_info = [left, bottom - 0.08, 0.6, 0.08]
sinfo = f"ithkn stat, SFS GFS expts vs GLORYS, {regn}\n"
sinfo = sinfo + f"{rdateS} - {rdateE}"
ax4 = fig1.add_axes(pos_info)
ax4.text(0, 0, sinfo, fontsize=8,
         ha='left', va='bottom',
         transform=ax4.transAxes)
ax4.axis('off')

btx = 'calc_ithkn_Wasserstein_mnth_seas.py'
bottom_text(btx, pos=[0.05,0.05])



