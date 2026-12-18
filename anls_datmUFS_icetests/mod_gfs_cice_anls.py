import os
import numpy as np
import matplotlib.pyplot as plt
import sys
import importlib
import matplotlib
import xarray
from copy import copy
import matplotlib.colors as colors
import mod_time as mtime

def sens_tests_info(enmb):
  """
    Sensitivity experiments with datm UFS 
    ai - ice conc, hi - ice thickn, hs - snow thickn
    qi - ice enthalpy adjusted in 1st layer to match surf T / or snow T 
    thermo - adjusted ice conudct --> bubbly and dSdt_slow_mode S relax in ice
    fbrd - adjust snow-ice freeboard to keep snow-ice intrf >= sea level
    ITDrdg - snow distribution, snow phys on
    smtrphs - snow metamorphysm is on

    experiments 0 - 25 - January 2025, 14-day f/casts initialized from GDAS analysis
                         for GFSv17 f/casts

    experiments < 20 - corrections implemented in the S. Ocean only
    epxeriments >= 20 are with both N. and S. poles corrected fields (regn="global") 
                      Note that similar runs in old experiments may not be identical due 
                      improvements implemented at a later stage, e.g. inserted snow in old case
                      will be different to the new simulation because added freeboard and ice 
                      enthalpy adjustments

  experiments 30-35 - July 4, 2025, 28 days forecasts, use hsU for all hsnow (hs=hsU)

  hsU - designates updated hsnow insertion code (see extp 11: ice freeboard + enthalpy)
  hsU = hs+qi+fbrd  - updated hsnow code
  hs0 - original code without ice enth. and ice freeboard correction
  SNPHYS = thermo+ITDrdg+snphys 

  experiments 40 - 42 - init 2024/07/01 using SFS initial conditions
                        to compare with SFS runs

  epxeriment 45-47 - 2025/07/04 using RTOFS ice / snow IC
                     insert hsnow - use updated code (=hsU)
  """
  EXPTS = {
    "01" : "control",                         # control January 2025  
    "02" : "ai+hi+hs0+qi+fbrd+thermo",
    "03" : "ai+hi+hs0+qi+fbrd+thermo+ITDrdg",
    "04" : "hs0",                             # deleted - use 21
    "05" : "ai+hi+hsU+thermo+ITDrdg+snphys",
    "06" : "EMPTY",
    "07" : "ai",
    "08" : "ai+hs0",
    "09" : "ai+hi",
    "10" : "ai+hi+hs0",
    "11" : "ai+hi+hsU",                  # ai+hs+(hs+qi+fbrd)
    "20" : "ai",                         # global: N. and S. poles
    "21" : "hsU",                        # global
    "22" : "ai+hsU",
    "23" : "ai+hi",
    "24" : "ai+hi+hsU",
    "25" : "ai+hi+hsU+SNPHYS",
    "30" : "control",                    # control July 4 2025
    "31" : "ai",                         # iconc 07/04/2025
    "32" : "ai+hi",
    "33" : "ai+hs",
    "34" : "ai+hi+hs",
    "35" : "ai+hi+hs+SNPHYS",
    "40" : "control",                  # July 1 2024 - similar to SFS runs
    "41" : "ai",                       # similar to SFS ai, 07/01/2024
    "42" : "ai+hi",                    # similar to SFS ai+hi 07/01/2024
    "45" : "RTOFS ai+hi",              # RTOFS IC July 4 2025
    "46" : "RTOFS ai+hi+hs",            # RTOFS IC July 4 2025
    "47" : "RTOFS ai+hi+hs+SNPHYS",
   }

  key = f"{enmb:02d}"    
  if key in EXPTS:
    sinfo = EXPTS.get(key) 
  else:
    raise Exception(f"key is not found for {enmb}, add experiment ...")

  return sinfo

def sfs_tests_info(enmb):
  """
    Sensitivity experiments with SFS configuration 
    ai - ice conc, hi - ice thickn, hs - snow thickn
    qi - ice enthalpy adjusted in 1st layer to match surf T / or snow T 
    thermo - adjusted ice conudct --> bubbly and dSdt_slow_mode S relax in ice
    fbrd - adjust snow-ice freeboard to keep snow-ice intrf >= sea level
    ITDrdg - snow distribution, snow phys on
    smtrphs - snow metamorphysm is on

    Tfrz - updated SST in MOM6 = Tfrz * aice 

    control runs use SFS IC (from CPC: iconc, ithkn, etc.)

    2024/07/01 - for varying time period
    expt01 and expt02

  2025/07/01 - all expts with MOM6 Tfrz (except for control run)
  RTOFS ice thickness inserted, NSIDC ice conc, hsnow - clim
  expt > 02
  all experiments use updates in snow enthalpy and ice/snow interface updated (to keep aboce sea level)

  hsU - designates updated hsnow insertion code (see extp 11 in DATM UFS: ice freeboard + enthalpy)
  hsU = hs+qi+fbrd  - updated hsnow code
  ALL = ai+hi+hsU+ITDrdg+snphys

  in all expts with sn. physics: thermo 
  SNPHYS = thermo+ITDrdg+snphys 
  radpar - changed parameters for dlt Eddington to increase snow albedo during melting
  sealvl - ice melt pond sea level parameterization 

  Switching to experiments with standard setup:
  ai+hi+hsU+ITDrdg+snphys+radpar with MOM6 Tfrz = radpar with tr_pond_lvl parameterization

  SFSb2 - SFS beta2 parameters: pond topo, + ALL initializations
  """
  EXPTS = {
    "00" : "Sat.clim",          # reserved field for satellite-derived climatology (ice thkn or snow)
    "01" : "control GDAS cice_fixed",  # control twin expt04 fixed CICE6 apond
    "02" : "control CPC",  # ice ICs from CPC (SFS runs): GLORe / CORe 
    "03" : "---",         
    "04" : "control GDAS",          # init ice - from GDAS, GFSv17 ICs
    "05" : "---",      # sealvl pond  with tuned pond param: pndaspect=1.2, apnd_sl=0.2
    "06" : "pondlvl fixed CICE6",    # expt07 but pond parameterization topo
    "07" : "pondlvl",     # pond_lvl with all other settings 
    "08" : "ALL+radpar+pondtopo+snclim",     # pond_topo with updated summer snow clim
    "09" : "ALL+radpar+nopond",
    "10" : "ALL+radpar+sealvl+snclim",        # sea level pond parameterization
    "11" : "ALL+radpar+sealvl+drain+snclim",  # sea level pond + change tscale_pnd_drain = 0.5 (default=10)
    "12" : "e11+MLgbr3-nsidc",    # similar to expt11 with ML ithkn (input: iconc NSIDC + GLORYS)
    "13" : "SFSb2+MLgbr3-nsidc",  # SFSbeta2 params + ALL (similar to expt08),  ML ice thickness (iconc NSIDC + GLORYS)
    "14" : "SFSb2+MLgbr21_20250701", # SFSbeta2 params + ALL,  ML ice thickness input: GDAS, lower R_snw (1.8)
    "15" : "SFSb2+MLgbr21_20250701", # SFSbeta2 params + ALL,  ML ice thickness input: GDAS, lower R_snw (1.8)
    "61" : "ai+hi+hsU+ITDrdg+snphys_debug",   # cat. ice output for debugging
    "62" : "ai+hi+hsU+ITDrdg+snphys",            #  same as 61, every step output 1 day run
    "63" : "ai+hi+hsU+ITDrdg+snphys+pondpar",   #  tr_pond_lvl params changed, every step out 
    "64" : "ai+hi+hsU+ITDrdg+snphys+pondpar+radpar",      #  tr_pond_lvl params changed + rad param (expt07), every step out
    "65" : "ai+hi+hsU+ITDrdg+snphys+sealvl+radpar",      #  tr_pond_seallvl + all from expt 64
   }

  key = f"{enmb:02d}"    
  if key in EXPTS:
    sinfo = EXPTS.get(key) 
  else:
    raise Exception(f"key is not found for {enmb}, add experiment ...")

  return sinfo

def find_start_end(EXPTS, enmb):
  run_name  = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]
  ndays     = EXPTS[f"{enmb:02d}"][2]

  # Dates:
  dnmbS = int(mtime.rdate2datenum(init_date*100))  # init. day nmb
  YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]

  dnmbE = dnmbS + ndays
  
  return dnmbS, dnmbE

def month_avrg_dnmb(EXPTS, enmb, MONTHS):
  run_name  = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]
  ndays     = EXPTS[f"{enmb:02d}"][2]
    
  # Dates:
  dnmbS = int(mtime.rdate2datenum(init_date*100))  # init. day nmb
  YRS, MMS, DDS = mtime.datevec(dnmbS)[:3]
    
  dnmbE = dnmbS + ndays
  RECS = np.arange(dnmbS, dnmbE+1)
  DV= mtime.datevec1D(RECS)
  MM = DV[1]
 
  valid = np.isin(MM, MONTHS)

  avrg_dates = RECS[valid] 
 
  return avrg_dates

def rmse2d(AA, AI, Acell=None):
  """
  RMSE of 2D fields with / without grid-cell Area weights

  Input:
  AA, AI : 2D arrays
      Reference and model ice thickness fields.
  Acell : 2D array, optional
      Grid-cell area for area-weighted RMSE.

  Output:
  rmse : RMSE
  """

  # Valid ice grid cells (ice in either field)
  mask = ((AA > 1.e-3) | (AI > 1.e-3)) & \
         np.isfinite(AA) & np.isfinite(AI)

  if Acell is not None:
    mask &= np.isfinite(Acell) & (Acell > 0)

  Nice = np.count_nonzero(mask)

  if Nice == 0:
    return np.nan

  sqerr = (AA[mask] - AI[mask])**2

  if Acell is None:
    rmse_mo = np.sqrt(np.mean(sqerr))
  else:
    weights = Acell[mask]
    rmse_mo = np.sqrt(np.sum(sqerr * weights) / np.sum(weights))

  return rmse_mo

def bias2d(AA, AI, Acell=None):
  """
  Bias of 2D fields with / without grid-cell Area weights

  Input:
  AA, AI(Reference field) : 2D arrays
      Reference and model ice thickness fields.
  Acell : 2D array, optional
      Grid-cell area for area-weighted bias.

  Output:
  bias = E(AA - AI): bias > 0 means AA values are biased positive wrt to AI (reference)
  """

  # Valid ice grid cells (ice in either field)
  mask = ((AA > 1.e-3) | (AI > 1.e-3)) & \
         np.isfinite(AA) & np.isfinite(AI)

  if Acell is not None:
    mask &= np.isfinite(Acell) & (Acell > 0)

  Nice = np.count_nonzero(mask)

  if Nice == 0:
    return np.nan

  err = (AA[mask] - AI[mask])

  if Acell is None:
    bias_mean = np.mean(err)
  else:
    weights = Acell[mask]
    bias_mean = np.sum(err * weights) / np.sum(weights)

  return bias_mean

def weighted_median(data, weights):
  """
  Calculate area-weighted median:
  Find the smallest data value at which the cumulative
  weight reaches or exceeds 50% of the total weight.
  """
  data = np.asarray(data).ravel()
  weights = np.asarray(weights).ravel()

  mask = np.isfinite(data) & np.isfinite(weights) & (weights > 0)

  data = data[mask]
  weights = weights[mask]

  if len(data) == 0:
    return np.nan

  idx = np.argsort(data)

  data = data[idx]
  weights = weights[idx]

  csum = np.cumsum(weights)
  idx_med = np.searchsorted(csum, 0.5 * csum[-1])

  return data[idx_med]

def abs_diff_medmean(AA, AI, metric='median', Acell=None):
  """
  Absolute Difference of 2D ice fields with / without grid-cell Area weights

  metric = median or mean

  Input:
  AA, AI(Reference field) : 2D arrays
      Reference and model ice thickness fields.
  Acell : 2D array, optional
      Grid-cell area for area-weighted bias.

  Output:
  dlt = | stat1 - stat2 |
  """

  # Valid ice grid cells (ice in either field)
  mask = ((AA > 1.e-3) | (AI > 1.e-3)) & \
         np.isfinite(AA) & np.isfinite(AI)

  if Acell is not None:
    mask &= np.isfinite(Acell) & (Acell > 0)

  Nice = np.count_nonzero(mask)

  if Nice == 0:
    return np.nan
    
  weights = Acell[mask] if Acell is not None else None

  if metric == 'median':
    if Acell is None:
      aa_stat = np.median(AA[mask])
      ai_stat = np.median(AI[mask])
    else:
      aa_stat = weighted_median(AA[mask], weights)
      ai_stat = weighted_median(AI[mask], weights)
  elif metric == 'mean':
    if Acell is None:
      aa_stat = np.mean(AA[mask])
      ai_stat = np.mean(AI[mask])
    else:
      aa_stat = np.sum(AA[mask] * weights) / np.sum(weights)
      ai_stat = np.sum(AI[mask] * weights) / np.sum(weights)
  else:
    raise ValueError(
        f"Unknown metric '{metric}'. Use 'median' or 'mean'."
    )
  
  abs_err = np.abs(aa_stat - ai_stat)

  return abs_err

def sens_tests_colors():
  # Line colors:
  CLRS      = np.array([
      [0.00, 0.45, 0.70],  # blue
      [0.90, 0.17, 0.31],  # red
      [0.00, 0.62, 0.38],  # green
      [0.90, 0.60, 0.00],  # orange
      [0.80, 0.47, 0.65],  # pink/violet
      [0.95, 0.90, 0.25],  # yellow
      [0.35, 0.70, 0.90],  # light blue
      [0.50, 0.39, 0.64],  # purple
      [0.55, 0.63, 0.79],  # steel blue
      [0.40, 0.60, 0.00],  # olive green
      [0.70, 0.30, 0.00],  # brown
      [0.70, 0.00, 0.30],  # wine red
      [0.00, 0.55, 0.75],  # teal
      [0.75, 0.75, 0.75],  # light gray
      [0.30, 0.30, 0.30],  # dark gray
      [0.10, 0.80, 0.60],  # aqua green
      [0.55, 0.20, 0.60],  # plum purple
      [0.20, 0.70, 0.30],  # jade green
      [0.80, 0.55, 0.35],  # tan
      [0.25, 0.25, 0.55]   # deep indigo
  ])
  return CLRS

def gfs_retro_runs(run_name, node_nm, model='ice'):
  """
    Return list of available retro runs  
    Saved on current machine
  """
  if model == 'ice':
    if node_nm == 'gaea':
      match run_name:
        case "retrov17_01_stream4":
          RUNS=['2025060406', '2025060412', '2025060418', '2025060500', '2025060506']
        case "retrov17_01_stream1a":
          RUNS=['2022090900']
        case _:
          print(f"unrecognized {run_name}, {node_nm}, or model={model}")
          raise Exception("Check inputs for gfs retro experiments")

  return RUNS


def plot_polar2d(A2d, hlon, hlat, regn='north', fgn=1, clrname='ice_thkn', 
                 rmin=None, rmax=None, sttl='Field A2d',
                 btx="mod_gfs_cice_anls.py"):
  """
    Quick stereorgraphic map of a 2D field (A2d)
    hlon, hlat - geogra coord, model grid

  """
  import mod_colormaps as mclrmps
  from mod_utils_fig import minmax_clrmap, colorbar_horiz, bottom_text
  from mpl_toolkits.basemap import Basemap, cm
  
  if clrname == 'ice_thkn':
    clrmp = mclrmps.colormap_ice_thkn()
  elif clrname == 'ice_conc':
    clrmp = mclrmps.colormap_ice_conc()
    
  if rmin is None or rmax is None:
    rmin, rmax = minmax_clrmap(A2d)

  clrmp.set_bad(color=[0.1, 0.1, 0.1])
  cntr_clr = [0.9,0.,1]
    
  if regn == 'south':
    m = Basemap(projection='spstere',boundinglat=-55,lon_0=180,resolution='l')
    parallels = np.arange(-80,-10,10.)
    meridians = np.arange(-360,359.,45.)
  elif regn == 'north': 
    m = Basemap(projection='npstere',boundinglat=60,lon_0=-10,resolution='l')
    parallels = np.arange(50, 90, 5)
    meridians = np.arange(-360, 359., 45.)

  xh, yh = m(hlon,hlat) # GFS coords

  plt.ion()
  
  fig1 = plt.figure(fgn, figsize=(9,8))
  plt.clf()        
  ax1 = plt.axes([0.1, 0.12, 0.8, 0.8])
                   
  if regn == 'north':
    m.drawparallels(np.arange(60, 90, 10), labels=[0,0,0,0])
  elif regn == 'south':
    m.drawparallels(np.arange(-80, -50, 10), labels=[0,0,0,0])
                    
  m.drawmeridians(np.arange(-180, 180, 45), labels=[0,0,0,0])
  m.drawcoastlines()
  
  img = ax1.pcolormesh(xh, yh, A2d, cmap=clrmp, vmin=rmin, vmax=rmax)
  
  ax1.set_title(sttl, fontsize=12)

  #Plot colrbar
  clb = colorbar_horiz(fig1, ax1, img, rmin=rmin, rmax=rmax, decim=2, extd='max')

  fig1.canvas.draw()

  pos_clb = clb.ax.get_position()
  bot_clb = pos_clb.y0 
  pbtm = bot_clb - 0.05

  bottom_text(btx, pos=[0.02,0.02], fsz=8)

  return fig1, ax1, img, clb


