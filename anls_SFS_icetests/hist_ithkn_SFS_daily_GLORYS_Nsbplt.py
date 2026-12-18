"""
  Plot N histograms of ithkn daily fields 
  from SFS runs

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
  
  if Mask is not None:
    AA[~Mask] = np.nan

  return AA

def derive_hist(hice,  ITbins):
  valid = np.isfinite(hice) & (hice >= 1e-3)
  hithkn = hice[valid]
  hist, edges = np.histogram(hithkn, bins=ITbins) 
  hist_frac = hist / hist.sum() if hist.sum() > 0 else hist

  return hist_frac, edges

def plot_hist(ax1, hist_frac, bin_x0, edges, sttl,
             hist_base=None):
  """
  hist_base - background base distribution for comparison
  """

  plt.sca(ax1)
  widths = 0.98 * np.diff(edges).copy()

  # Make the open-ended last bin visually the same width
  widths[-1] = widths[-2]
  edges[-1] = edges[-2] + 2*(bin_x0[-1] - edges[-2])

  # Background: base distribution
  if hist_base is not None:
    ax1.stairs(
        hist_base,
        edges,
        color=(0.3, 0.3, 0.3),
        linewidth=1.5,
        linestyle='--',
        label='GLORYS',
        zorder=3
    )

  # Foreground: primary distribution
  plt.bar(
      bin_x0, hist_frac,
      width=widths,
      align='center',
      color=(0.3, 0.7, 1),
      alpha=0.6,
      label='Experiment',
      zorder=2
  )

  ax1.set_xticks(edges)
  ax1.set_xlim(-0.01, edges[-1]+0.01)
  ax1.set_ylim(0, 0.8)

  ax1.set_axisbelow(True)
  ax1.grid(
      True,
      linestyle='--',
      linewidth=0.7,
      color='gray',
      alpha=0.4
  )

  ax1.tick_params(axis='both', labelsize=10)
  ax1.set_title(sttl, fontsize=8)

  if hist_base is not None:
      ax1.legend(fontsize=10)

  return



expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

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
parser.add_argument(
  "--enmb",
  help="Experiment numbers to analyze, 0 - GLORYS",
  type=int,
  required=True
)
parser.add_argument(
  "--glorys",
  help="Show GLORYS ithkn distribution in the background",
  choices=[0,1],
  default=0,
  type=int
)
parser.add_argument("--nrow", help=f"N of rows for subplots, default=N avrg groups", type=int)
parser.add_argument(
  "--ncol", 
  help=f"N of columns for subplots to control size, default=N groups / nrow", 
  default=0,
  type=int
)
args = parser.parse_args()

regn   = args.regn if args.regn else regn
FDAYS  = args.fday
RDATES = args.rdate
enmb   = args.enmb
show_glorys = args.glorys == 1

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

nrow = args.nrow if args.nrow is not None else 1
ncol = args.ncol
if ncol == 0:
  if nrow <= 0:
    raise ValueError("nrow must be greater than zero")
  ncol = (ndates + nrow - 1) // nrow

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
if enmb > 0:
  pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)
else:
  pthout_cice = None

pthglr = '/gpfs/f6/sfs-cpu/scratch/Dmitry.Dukhovskoy/data/GLORYS_ithkn_interp_UFSmesh025'

print("Plotting ...")
plt.ion()
fig1 = plt.figure(1,figsize=(14, 9))
fig1.clf()  # Clear the figure
axes = fig1.subplots(nrows=nrow, ncols=ncol, squeeze=False)

fig1.subplots_adjust(
    left=0.06,
    right=0.98,
    top=0.95,
    bottom=0.11,
    wspace=0.22,
    hspace=0.2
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

  rdate = int(YR*10000 + MM*100 + DD)

  # Read daily ice thickness
  print(f"Processing {YR}/{MM}/{DD} expt{enmb:02d}...")

  flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
  dflice = os.path.join(pthout_cice, flcice)
  if os.path.isfile(dflice):
    hice = read_icethikn(dflice, Mask=Mask)
  else:
    print(f"Missing: {dflice}, skipping ...")

  if show_glorys:
    flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
    dfglr = os.path.join(pthglr, flglr)

    if not os.path.isfile(dfglr):
      print(f"GLORYS is missing: {dfglr}")
      continue
      #raise RuntimeError(f"File not found: {dfglr}")

    hice_glr = read_glorys_icefld(rdate, dfglr, Mask=Mask)
    

  # Plot at the end of averaging period:
  irow = iplt // ncol
  icol = iplt % ncol
  ax1 = axes[irow, icol]

  hist_frac, edges = derive_hist(hice, ITbins)

  if show_glorys:
    hist_glr, _ = derive_hist(hice_glr, ITbins)

  bin_centers = 0.5 * (edges[:-1] + edges[1:])

  run_name = EXPTS[f"{enmb:02d}"][0]
  sttl = f"{expt_name} expt{enmb:02d}: {run_name} {YR}/{MM}/{DD} FDAY={fday}"

  if show_glorys:
    plot_hist(ax1, hist_frac, bin_centers, edges, sttl, hist_base=hist_glr)
  else:
    plot_hist(ax1, hist_frac, bin_centers, edges, sttl)

run_name = EXPTS[f"{enmb:02d}"][0]
init_date = EXPTS[f"{enmb:02d}"][1]
sinfo = f"SFS expt{enmb:02d} {run_name}: {expt_name} init {init_date}\n"
sinfo = sinfo + f"{pthout_cice}"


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

pbtm = bottom - 0.09


ax4 = fig1.add_axes([0.02, pbtm, 0.8, 0.06])
ax4.text(0, 0, sinfo, fontsize=9,
         ha='left', va='bottom',
         transform=ax4.transAxes)
ax4.axis('off')

pos_info = ax4.get_position()
bot_info = pos_info.y0
pbtm = bot_info - 0.01

btx = f' @{machine}: hist_ithkn_SFS_daily_GLORYS_Nsbplt.py'
bottom_text(btx, pos=[0.02, pbtm], fsz=8)



