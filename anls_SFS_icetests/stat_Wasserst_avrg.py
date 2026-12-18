"""
For overall score

Wasserstein Distance
averaged over specified months
vs GLORYS 
  Compare 2 distributions using Wasserstein Distance
  - Accounts for the distance between thickness categories.
  - Distinguishes a small shift in thickness from a large redistribution.
  - Sensitive to differences in both the shape and location of the distributions.
  - Has physical units of meters when thickness is measured in meters.


GLORYS fields interpoalted onto UFS mesh025
see PPAN: interp_GLORYSithkn_to_mesh025_month.py
"""
import os
import numpy as np
import sys
import importlib
import matplotlib  
import xarray as xr
import datetime
from yaml import safe_load
from scipy.stats import wasserstein_distance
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

import mod_time as mtime
import mod_colormaps as mclrmps
import mod_mom6 as mmom6
import mod_gfs_cice_anls as mgfscice

def read_glorys_icefld(rdate, dfglr, Mask=None):
  dnmbR = mtime.rdate2datenum(rdate * 100)
  YR, MM, DD = mtime.datevec(dnmbR, round_hrs=True)[:3]

  with xr.open_dataset(dfglr) as dcice:
    for varnm in ['hi_h', 'hi_d', 'ice_thkn']:
      if varnm in dcice:
        A2d = dcice[varnm].isel(time=DD-1).values.squeeze().copy()
        break
    else:
      raise KeyError(
        f"No hi_h, hi_d or ice_thkn in {dfglr}. "
        f"Available variables: {list(dcice.data_vars)}"
      )

  if Mask is not None:
    if A2d.shape != Mask.shape:
      raise ValueError(
          f"GLORYS field shape {A2d.shape} != Mask shape {Mask.shape}"
      )
    A2d[~Mask] = np.nan

  return A2d


def read_icethikn(dflice, Mask=None):
  #print(f"Processing {dflice}")
  if not os.path.isfile(dflice):
      raise FileNotFoundError(dflice)

  with xr.open_dataset(dflice) as dcice:
    for varnm in ['hi_h', 'hi_d']:
      if varnm in dcice:
        AA = dcice[varnm].values.squeeze()
        break
    else:
      raise KeyError(
        f"No hi_h, hi_d or ice_thkn in {dfglr}. "
        f"Available variables: {list(dcice.data_vars)}"
      )

  if Mask is not None:
    AA[~Mask] = np.nan

  return AA

def main(argv=None):
  parser = argparse.ArgumentParser()
  parser.add_argument("--ename", help="Main name of the experiment runs", required=True)
  parser.add_argument("--regn", help="hemisphere: north or south", type=str, required=True)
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
    "--mm",    
    help="List of months to derive statistics",
    type=int,   
    nargs="+",
    required=True 
  )
        
  args = parser.parse_args(argv)
        
  expt_name = args.ename
  regn      = args.regn
  ENMBS     = args.enmb 
  MONTHS    = args.mm
  iconc_ref = args.icref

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
  pthglr = pths_sfs[node_nm]["DATA"]["pthglr"]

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

  nexpts = len(ENMBS)
  # Construct time array, assuming all experiments have same initial date:
  dnmbS, dnmbE = mgfscice.find_start_end(EXPTS, ENMBS[0])
  RECS = mgfscice.month_avrg_dnmb(EXPTS, ENMBS[0], MONTHS)

  # Store results: (number of dates, number of experiments)
  WDIST = np.full((len(RECS), len(ENMBS)), np.nan)
 
  for ir, dnmb0 in enumerate(RECS):
    YR, MM, DD = mtime.datevec(dnmb0)[:3]
    rdate = int(YR*10000 + MM*100 + DD)
    if DD == 1: 
      print(f"stat_Wasserst_avrg.py: {YR}/{MM} ...")

    flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
    dfglr = os.path.join(pthglr, flglr)

    if not os.path.isfile(dfglr):
      print(f"GLORYS is missing: {dfglr}")
      continue

    HIglr = read_glorys_icefld(rdate, dfglr, Mask=Mask)
    
    # Process individual experiments
    for ie, enmb in enumerate(ENMBS):
      pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(
        expt_name=expt_name,
        enmb=enmb
      )

      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflice = os.path.join(pthout_cice, flcice)

      if not os.path.isfile(dflice):
          print(f"Missing: {dflice}, skipping ...")
          continue

      HIexpt = read_icethikn(dflice, Mask=Mask)

      # Caclulate statistics
      # Use common valid grid points for Wasserstein distance
      valid = np.isfinite(HIexpt) & np.isfinite(HIglr)

      if not np.any(valid):
          continue

      wd = wasserstein_distance(
        HIexpt[valid],
        HIglr[valid],
        u_weights=Acell[valid],
        v_weights=Acell[valid]
      )

      WDIST[ir, ie] = wd

#      print(
#          f"  expt {enmb:02d}: WD = {wd:.3f} m, "
#          f"N pnts = {np.sum(valid)}"
#      )

  # Temporal average for each experiment
  WDIST_mean = np.full(len(ENMBS), np.nan)

  for ie in range(len(ENMBS)):
    valid = np.isfinite(WDIST[:, ie])

    if np.any(valid):
        WDIST_mean[ie] = np.mean(WDIST[valid, ie])

  print("Wass. Dist. mean by experiment:")

  for enmb, wd in zip(ENMBS, WDIST_mean):
    print(f"  expt {enmb:02d}: {wd:.3f} m")

  return WDIST_mean

if __name__ == "__main__":
  main()
    

