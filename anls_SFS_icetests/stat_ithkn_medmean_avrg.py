"""
For overal score 
Calculate: 
abs difference of 
ice thickn median
ice thickn mean

d = | hice(model) - hice(ref) |

btw SFS experiments and GLORYS 

"""
import os
import sys
import numpy as np
import importlib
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
import mod_time as mtime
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

  DLT_MEAN = np.full((nrecs, nexpts), np.nan)
  DLT_MED  = np.full((nrecs, nexpts), np.nan)

  pthglr = pths_sfs[node_nm]["DATA"]["pthglr"]

  for iens, enmb in enumerate(ENMBS):
    print(f"stat_ihkn_bias_avrg.py: expt{enmb:02d}...")
    pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

    for nn, dnmb in enumerate(RECS):
      YR, MM, DD  = mtime.datevec(dnmb)[:3] 
      rdate = YR*10000 + MM*100 + DD

      # Interpolated GLORYS ithkn fields:
      flglr = f"GLORYS_ithkn_interp_mesh025_{YR}{MM:02d}_{regn}.nc"
      dfglr = os.path.join(pthglr, flglr)
      if not os.path.isfile(dfglr):
        print(f"Missing GLORYS file: {dfglr}")
        continue

      AI = read_glorys_icefld(rdate, dfglr, HH)

      flcice = f"iceh.{YR}-{MM:02d}-{DD:02d}.nc"
      dflcice = os.path.join(pthout_cice,flcice)

      if not os.path.isfile(dflcice):
        print(f"Missing CICE file: {dflcice}")
        continue

      with xr.open_dataset(dflcice) as dcice:
        for varnm in ["hi_h", "hi_d"]:
          if varnm in dcice:
            AA = dcice[varnm].data.squeeze()
            break
        else:
            raise KeyError(f"No hi_h or hi_d in {dflcice}")

      AA = np.where(RMsk == 0, np.nan, AA)
      AI = np.where(RMsk == 0, np.nan, AI)
      dlt_median = mgfscice.abs_diff_medmean(AA, AI, metric='median', Acell=Acell)
      dlt_mean = mgfscice.abs_diff_medmean(AA, AI, metric='mean', Acell=Acell)

      DLT_MED[nn, iens] = dlt_median
      DLT_MEAN[nn, iens] = dlt_mean
     
  # Average over time by experiment
  DLT_MED_avrg = np.nanmean(DLT_MED, axis=0)
  assert len(DLT_MED_avrg) == len(ENMBS)
  DLT_MEAN_avrg = np.nanmean(DLT_MEAN, axis=0)
  assert len(DLT_MEAN_avrg) == len(ENMBS)

  print(f"Finished, ithkn abs_diff Median:  {DLT_MED_avrg}")
  print(f"          ithkn abs_diff Mean:    {DLT_MEAN_avrg}\n")
 
  return DLT_MED_avrg, DLT_MEAN_avrg
 
if __name__ == "__main__":
  main()

