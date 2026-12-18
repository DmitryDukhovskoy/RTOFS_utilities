"""
For overal score 
Calculate ice extent or ice area abs. diff
for north/ south polar regions
from GFSv17 vs NSIDC or AMSR2
"""
import os
import numpy as np
import sys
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


import mod_time as mtime
import mod_mom6 as mmom6
import mod_gfs_cice_anls as mgfscice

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
  #print(f'Loading interpolated ice conc {dfliceout}')
  with xr.open_dataset(dfliceout) as dsint:
    AI = dsint['ice_conc'].isel(time=DD-1).values.squeeze()

  return AI

def main(argv=None):
  parser = argparse.ArgumentParser()
  parser.add_argument("--ename", help="Main name of the experiment runs", required=True)
  parser.add_argument("--regn", help="hemisphere: north or south", type=str, required=True)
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
  ndays = EXPTS[f"{ENMBS[0]:02d}"][2]

  # Add obs. data set:
  iobs = 99
  ENMBS.append(iobs)
  EXPTS[f"{iobs:02d}"] = ["NRT NSIDC","XX", ndays]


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
  #dnmbS, dnmbE = mgfscice.find_start_end(EXPTS, ENMBS[0])
  RECS = mgfscice.month_avrg_dnmb(EXPTS, ENMBS[0], MONTHS) 


  IAREA = []
  IEXT = []
  TM = []
  for iens, enmb in enumerate(ENMBS):
    print(f"stat_diff_iarea_iext_avrg.py: expt{enmb:02d}...")
    pthout_cice = pths_sfs[node_nm]["MOM6"]["pthcice"].format(expt_name=expt_name, enmb=enmb)

    iarea_series = []
    iext_series  = []
    tm_series    = []
    for nn, dnmb in enumerate(RECS):
      YR, MM, DD, hr = mtime.datevec(dnmb, round_hrs=True)[:4]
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

  dExt = []
  dArea = []
  for iens, enmb in enumerate(ENMBS):
    Ext = IEXT[iens]
    Ext0 = IEXT[-1]    # Reference data
    dltExt = np.nanmean(abs(Ext - Ext0)) * 1e6  # mln km2 --> km2

    Area = IAREA[iens]
    Area0 = IAREA[-1]    # Reference data
    dltArea = np.nanmean(abs(Area - Area0)) * 1e6

    dExt.append(dltExt)
    dArea.append(dltArea)

  dExt = np.asarray(dExt)
  dArea = np.asarray(dArea)

  return dExt, dArea

if __name__ == "__main__":
  main()



