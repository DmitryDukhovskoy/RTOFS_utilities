"""
  Plot ithkn by thickness categories
  SFS runs

  need fields saved by cats: aicen, vicen
  note vicen(k) = hicen(k)[m3 /m2_ice] * aicen(k) [m2_ice/m2_cell]  = m3 /m2_cell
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

rest_date = 20250101
rest_hr   = 0
regn = 'north' 
#flrst = 'cice_model.res.20250103.00.iconc.snow.nc'
#flrst = 'cice_model.res.20250103.00.iconc.nc'
#flrst = '20250103.030000.cice_model.res.nc'       # original ice restart
#flrst = 'cice_model.res.20250103.00.iconc_thkn.snow.nc'
#flrst = 'cice_restart.20250103.00.iconc_ithkn.hsnow.snphys.nc' 
#flrst = 'cice_restart.20250704.00.iconc_ithkn.nc'
#flrst ='cice_RTOFSres.20250704.00.iconc_ithkn.nc'
#flrst = '20260422.030000.analysis.cice_model.res.nc'  # SOCA file from Anna
#flrst = 'rtofs_glo.20001216_00000.restart_cice.nc'
#flrst = 'cice_restart.20250101.00.ithkn.hsnow.snphys.nc'  # ML ice thickness based on GDAS
#flrst = '20250701.030000.cice_model.res.nc'  # GDAS field
#flrst = '20261015.030000.cice_model.res.nc'
#flrst = 'cice_restart.20261015.00.ithkn.hsnow.snphys.nc'
  
  
# Restart filename conventions
RST_PATTERNS = {
  'ml':     'cice_restart.{date}.{hr:02d}.ithkn.hsnow.snphys.nc',
  'ml_nophys':     'cice_restart.{date}.{hr:02d}.ithkn.hsnow.nc',
  'soca':   '{date}.{hr:02d}0000.analysis.cice_model.res.nc',
  'gdas':   '{date}.{hr:02d}0000.cice_model.res.nc',
  'rtofs':  'rtofs_glo.{date}_{hr:05d}.restart_cice.nc',
}

#pthrest = '/gpfs/f6/sfs-emc/proj-shared/Dmitry.Dukhovskoy/RUNDIRS/restart_sfs_C192mx025/ice/cice6_global_MLithkn_GDAS/'
pthrest = '/gpfs/f6/sfs-emc/proj-shared/Dmitry.Dukhovskoy/RUNDIRS/restart_sfs_C192mx025/ice/ice.20250401'
pthroot = '/gpfs/f6/sfs-emc/proj-shared/Dmitry.Dukhovskoy/RUNDIRS/restart_sfs_C192mx025/ice/'
#pthrest = '/gpfs/f6/sfs-emc/proj-shared/Dmitry.Dukhovskoy/GFSv17/ice.20250701'  # GDAS
# ithkn - mean ice thkn per m2 of grid cell area 
# ithkn_ice - mean ice thkn per m2 of ice area
# hsnow - mean snow depth per grid cell area
# hsnow_ice - mean snow depth per ice area 

parser = argparse.ArgumentParser()
parser.add_argument(
    "--flrst",
    type=str,
    default=None,
    help="Explicit restart filename (overrides automatic filename construction)"
)

parser.add_argument(
    "--rsttype",
    choices=RST_PATTERNS.keys(),
    default='ml',
    help="Restart filename convention (default: ml)"
)
parser.add_argument("--rsthr", help=f"restart hour, used in file name, default=0", default=0, type=int)
parser.add_argument("--rdate", help="restart data, optional, used for dir filename, YYYYMMDD")
parser.add_argument(
    "--path",
    choices=['default', 'root'],
    default='default',
    help="Restart directory: default uses pthrest; root constructs pthroot + ice.rdate"
)
parser.add_argument("--regn", help=f"region to plot, default={regn}", type=str)
args = parser.parse_args()


regn  = args.regn if args.regn else regn
rest_hr = args.rsthr
rdate = args.rdate if args.rdate else None
path_default = args.path == "default"

# Restart date
rdate = args.rdate

# Restart directory
if args.path == 'root':
  if rdate is None:
    raise RuntimeError("--rdate is required when --path root is selected")

  pthrest = os.path.join(pthroot, f"ice.{rdate}")

# Restart filename
if args.flrst is not None:
  flrst = args.flrst
else:
  if rdate is None:
    raise RuntimeError("--rdate is required for automatic restart filename construction")

  flrst = RST_PATTERNS[args.rsttype].format(
    date=rdate,
    hr=args.rsthr
  )

# Full restart pathname + file name
dflrst = os.path.join(pthrest, flrst)

syst_info = os.uname()
machine = syst_info.nodename

if 'dtn' in machine:
  print("Running on DTN node:", machine)
  node_nm = "dtn"
elif 'gaea' in machine:
  print("Running on Gaea compute node:", machine)
  node_nm = "gaea"
elif 'an' in machine:
  print("Running on PPAN node:", machine)
  node_nm = "ppan"
else:
  print("Unknown machine:", machine)

fyaml = 'paths_ufs.yaml'
with open(fyaml) as ff:
  pths_ufs = safe_load(ff)

# Get MOM6 grid
pthgrid = pths_ufs[node_nm]["MOM6"]["pthgrid"]
dfgrid_mom = os.path.join(pthgrid, "ocean_hgrid.1440x1080.nc")
dftopo_mom = os.path.join(pthgrid, "ocean_topog.1440x1080.nc")

hlon, hlat = mmom6.read_mom6grid(dfgrid_mom, grdpnt='hgrid')

DX, DY = mmom6.dx_dy(hlon, hlat)
Acell  = DX*DY*1.e-6  # km2

with xr.open_dataset(dftopo_mom) as dstopo:
  HH = dstopo['depth'].data.squeeze()
if np.nanmin(HH) >= 0.:
  HH = np.where(HH < 1.e-20, 100, -HH)
jdm, idm = HH.shape

LMsk = HH >= 0

if regn == 'north':
  RMsk = (HH < 0) & (hlat > 55)
else:
  RMsk = (HH < 0) & (hlat < -55)

ds_rst = xr.open_dataset(dflrst)
aicen = ds_rst['aicen'].data
vicen = ds_rst['vicen'].data
vsnon = ds_rst['vsnon'].data
ncat = vsnon.shape[0]

# Ice thickness cats for CICE6 in UFS:
hicat = np.array([0., 0.64, 1.39, 2.47, 4.57, 7.])
hi_mid = 0.5 * (hicat[:-1] + hicat[1:])


ncat = aicen.shape[0]
Acat = np.zeros(ncat)
IVcat = np.zeros(ncat)
HIcat = np.zeros(ncat)
for ik in range(ncat):
  ai = aicen[ik]
  vi = vicen[ik]
  mask = (~RMsk) | (~np.isfinite(ai)) | (ai < 1e-5)

  ai[mask] = np.nan
  vi[mask] = np.nan

  hi = vi / ai
  iarea_cat = Acell * ai  
  ivol_cat = np.nansum(vi * Acell)

  IVcat[ik] = ivol_cat
  Acat[ik] = np.nansum(ai * Acell)
  HIcat[ik] = IVcat[ik] / Acat[ik]

# Percent contributions by category
IVpct = 100. * IVcat / np.nansum(IVcat)
Apct  = 100. * Acat  / np.nansum(Acat)

# Plot ice volume by cats
print("Plotting ...")
plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
fig1.clf()  # Clear the figure

ax1 = plt.axes([0.1, 0.62, 0.8, 0.28])

ax1.plot(hi_mid, IVcat)
ax1.plot(hi_mid, IVcat, 'o', markersize=6,
         markerfacecolor=(1., 0.5, 1.), markeredgecolor='none')

# Add percentages
for ik in range(ncat):
  ax1.annotate(f'{IVpct[ik]:.1f}%',
               xy=(hi_mid[ik], IVcat[ik]),
               xytext=(0, 8),
               textcoords='offset points',
               ha='center', va='bottom',
               fontsize=9)

ax1.set_xticks(hicat)
ax1.grid('on')
ax1.set_xlabel('ice thickn cats')
ax1.set_ylim(bottom=0)
ax1.set_ylabel('IceVolume, km3')

sttl = f"CICE6 restart {regn} vol km3 by cats\n{pthrest}\n{flrst}"
ax1.set_title(sttl, fontsize=10)

# Plot ice area by cats
ax2 = plt.axes([0.1, 0.25, 0.8, 0.28])

ax2.plot(hi_mid, Acat)
ax2.plot(hi_mid, Acat, 'o', markersize=6,
         markerfacecolor=(1., 0.5, 1.), markeredgecolor='none')

# Add percentages
for ik in range(ncat):
  ax2.annotate(f'{Apct[ik]:.1f}%',
               xy=(hi_mid[ik], Acat[ik]),
               xytext=(0, 8),
               textcoords='offset points',
               ha='center', va='bottom',
               fontsize=9)

ax2.set_xticks(hicat)
ax2.set_ylim(bottom=0)
ax2.grid('on')
ax2.set_xlabel('ice thickn cats')
ax2.set_ylabel('IceArea, km2')

sttl = f"CICE6 restart {regn} area km2 by cats"
ax2.set_title(sttl, fontsize=10)


txt = 'Category distribution:\n'
txt += (f'{"Cat":>4} {"Hmid":>8} {"Volume":>12} '
        f'{"Vol %":>8} {"Area":>12} {"Area %":>8}\n')

for ik in range(ncat):
  txt += (f'{ik+1:4d} {hi_mid[ik]:8.2f} '
          f'{IVcat[ik]:12.1f} {IVpct[ik]:8.1f} '
          f'{Acat[ik]:12.1f} {Apct[ik]:8.1f}\n')

# Category 5 thickness statistics
hi5 = vicen[4] / np.maximum(aicen[4], 1.e-10)

hi5[~RMsk] = np.nan
hi5[aicen[4] < 1.e-5] = np.nan

txt2 = 'Category 5 thickness statistics:'
txt2 += f'\nMean: {np.nanmean(hi5):.3f}'
txt2 += f'\nMedian: {np.nanmedian(hi5):.3f}'
txt2 += f'\n90th percentile: {np.nanpercentile(hi5, 90):.3f}'
txt2 += f'\nMaximum: {np.nanmax(hi5):.3f}'

# Add text below the lowest panel
fig1.text(0.05, 0.18, txt,
          fontsize=9,
          fontfamily='monospace',
          verticalalignment='top',
          horizontalalignment='left')

fig1.text(0.65, 0.20, txt2,
          fontsize=9,
          fontfamily='monospace',
          verticalalignment='top',
          horizontalalignment='left')

btx = 'check_cice6_restart_ithkn_cats.py'
bottom_text(btx, pos=[0.1, 0.02])

print('\nCategory distribution:')
print(f'{"Cat":>4} {"Hmid":>8} {"Volume":>12} '
      f'{"Vol %":>8} {"Area":>12} {"Area %":>8}')

for ik in range(ncat):
  print(f'{ik+1:4d} {hi_mid[ik]:8.2f} '
        f'{IVcat[ik]:12.1f} {IVpct[ik]:8.1f} '
        f'{Acat[ik]:12.1f} {Apct[ik]:8.1f}')


hi5 = vicen[4] / np.maximum(aicen[4], 1.e-10)

hi5[~RMsk] = np.nan
hi5[aicen[4] < 1.e-5] = np.nan

print('Category 5 thickness statistics:')
print('Mean:', np.nanmean(hi5))
print('Median:', np.nanmedian(hi5))
print('90th percentile:', np.nanpercentile(hi5, 90))
print('Maximum:', np.nanmax(hi5))

