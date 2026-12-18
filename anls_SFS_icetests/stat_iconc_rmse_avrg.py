"""
For overal score 
Calculate: 
RMSE of ice conc. btw SFS experiments and NSIDC NRT fields

NSIDC fields from 
https://noaadata.apps.nsidc.org/NOAA/G02202_V6/north/daily/2025/

"""
import os
import sys
import numpy as np
import importlib
import matplotlib  
import xarray as xr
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

import mod_gfs_cice_anls as mgfscice
#from mod_gfs_cice_anls import rmse2d
import mod_time as mtime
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

  dnmbE = dnmbS + ndays

  return dnmbS, dnmbE
   
def read_nsidc(regn, dnmb, pthdata):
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
  with xr.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).squeeze()

  if int(dnmb) in NSIDC_err:
    # Error ice conc fields
    AI = AI * np.nan

  return AI

def read_amsr2(regn, dnmb, pthdata):
  YR, MM, DD = mtime.datevec(dnmb)[:3]
  # AMSR2 ice conc interpolated onto mesh025
  pthamsr = os.path.join(pthdata,f"AMSR2_OSISAF_L4/{regn}/{YR}")
  fliceout = f'AMSR2_iconc_interp_mesh025_1080x1440_{YR}{MM:02d}_{regn}.nc'
  dfliceout = os.path.join(pthamsr,fliceout)
  assert os.path.isfile(dfliceout), f"File not found {dfliceout}"
  print(f'Loading interpolated ice conc {dfliceout}')
  with xr.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).squeeze()
      
  return AI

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
  ndays     = EXPTS[f"{ENMBS[0]:02d}"][2]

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


  pthdata = pths_sfs[node_nm]["MOM6"]["pthdata"]

  RMsk = np.where(HH>=0, 0, 1)
  if regn == 'south':
    RMsk = np.where(hlat > -60., 0, RMsk)
  elif regn == 'north':
    RMsk = np.where(hlat < 50, 0, RMsk)

  nexpts = len(ENMBS)

  # Construct time array, assuming all experiments have same initial date:
  #dnmbS, dnmbE = mgfscice.find_start_end(EXPTS, ENMBS[0])
  RECS = mgfscice.month_avrg_dnmb(EXPTS, ENMBS[0], MONTHS)
  nrecs  = len(RECS)
  ndays_min = 28 * len(MONTHS)
  assert nrecs >= ndays_min, f"Length of requested months = {nrecs}, expected > {ndays_min}"

  RMSE = np.full((nrecs, nexpts), np.nan)

  for iens, enmb in enumerate(ENMBS):
    print(f"stat_iconc_rmse_avrg.py: expt{enmb:02d}...")
    pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

    for nn, dnmb in enumerate(RECS):
      YR, MM, DD, hr = mtime.datevec(dnmb, round_hrs=True)[:4] 

      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflcice = os.path.join(pthout_cice,flcice)
      if not os.path.isfile(dflcice):
        print(f"Missing CICE file: {dflcice}")
        continue

      with xr.open_dataset(dflcice) as dcice:
        for varnm in ['aice_h', 'aice_d']:
          if varnm in dcice:
            AA = dcice[varnm].data.squeeze()
            break
        else:
          raise KeyError(f"No aice_h or aice_d in {dflcice}")

      if iconc_ref == 'nsidc':
        AI = read_nsidc(regn, dnmb, pthdata)
      elif iconc_ref == 'amsr2':
        AI = read_amsr2(regn, dnmb, pthdata)
      else:
        raise RuntimeError(f"Unrecognized reference iconc {iconc_ref}")

      AA = np.where(RMsk == 0, np.nan, AA)
      AI = np.where(RMsk == 0, np.nan, AI)
      rmse_mo = mgfscice.rmse2d(AA, AI, Acell=Acell)

      RMSE[nn, iens] = rmse_mo
     
  # Average over time by experiments:
  RMSE_mean = np.nanmean(RMSE, axis=0)
  assert len(RMSE_mean) == len(ENMBS)

  print(f"Finished, RMSE_mean:  {RMSE_mean}\n")
 
  return RMSE_mean
 
if __name__ == "__main__":
  main()

