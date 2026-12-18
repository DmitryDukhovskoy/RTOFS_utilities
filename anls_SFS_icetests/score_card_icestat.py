"""
Create overall statistics report (score card)
by seasons / months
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
import matplotlib.patches as mpatches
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
import stat_diff_iarea_iext_avrg
import stat_iconc_rmse_avrg
import stat_Wasserst_avrg
import stat_ithkn_rmse_avrg
import stat_ithkn_bias_avrg
import stat_ithkn_medmean_avrg

init_hr = 0
#expt_name = 'sfs_C192mx025_cice_test'
expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs

parser = argparse.ArgumentParser()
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

args  = parser.parse_args()
regn  = args.regn 
ENMBS = args.enmb 
MONTHS = args.mm

expt_name = 'sfs_C192mx025_pondsML'  # ML, pond parameterization, 1yr runs
STATS = ['iarea','iext','ai_rmse','wass_dist','hi_rmse','hi_bias','hi_dlt_med','hi_dlt_mean']
dExt = None
dArea = None
hi_dlt_med = None

fyaml = 'paths_sfs.yaml'
with open(fyaml) as ff:
  pths_sfs = safe_load(ff)

EXPTS = pths_sfs[expt_name]

for metric in STATS:
  print(f"\n    {metric} ")
  if metric in ("iarea", "iext") and dExt is None: 
    dExt, dArea = stat_diff_iarea_iext_avrg.main([
      "--ename", expt_name,
      "--regn", regn, 
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])

    # Exclude reference statistics and convert km2 --> mln km2:
    dExt = dExt[:-1] * 1e-6
    dArea = dArea[:-1] * 1e-6

    assert len(dExt) == len(dArea) == len(ENMBS), "Inconsistent number of experiments"

  if metric == "ai_rmse":
    aice_rmse = stat_iconc_rmse_avrg.main([
      "--ename", expt_name,
      "--regn", regn,
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])

  if metric == "wass_dist":
    WassDist = stat_Wasserst_avrg.main([
      "--ename", expt_name,
      "--regn", regn,
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])

  if metric == "hi_rmse":
    hice_rmse = stat_ithkn_rmse_avrg.main([
      "--ename", expt_name,
      "--regn", regn,
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])

  if metric == "hi_bias":
    hice_bias = stat_ithkn_bias_avrg.main([
      "--ename", expt_name,
      "--regn", regn,
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])
    
  if metric in ("hi_dlt_med", "hi_dlt_mean") and hi_dlt_med is None:
    hi_dlt_median, hi_dlt_mean = stat_ithkn_medmean_avrg.main([
      "--ename", expt_name,
      "--regn", regn,
      "--enmb", *map(str, ENMBS),
      "--mm", *map(str, MONTHS)
    ])
    

# run names:
RUN_NAMES = []
for enmb in ENMBS:
  run_name = EXPTS[f"{enmb:02d}"][0]
  init_date = EXPTS[f"{enmb:02d}"][1]
  RUN_NAMES.append(f"{run_name}\n{init_date}")

# Plot overall score card (heat-map)
import pandas as pd
import matplotlib.pyplot as plt

# Collect metric scores
scores = {
  "Ice area": dArea,
  "Ice extent": dExt,
  "Ice conc RMSE": aice_rmse,
  "Wasserst Dist": WassDist,
  "Thkn RMSE": hice_rmse,
  "Thkn bias": hice_bias,
  "Thkn dlt med": hi_dlt_median,
  "Thkn dlt mean": hi_dlt_mean,
}

# Rows = experiments, columns = metrics
#df = pd.DataFrame(scores, index=ENMBS)
df = pd.DataFrame(scores, index=RUN_NAMES)

# Calculate ranks
# True: lower score is better
# False: higher score is better
lower_is_better = {
    "Ice area": True,
    "Ice extent": True,
    "Ice conc RMSE": True,
    "Wasserst Dist": True,
    "Thkn RMSE": True,
    "Thkn bias": True,
    "Thkn dlt med": True,
    "Thkn dlt mean": True,
}

# Metrics to rank by absolute value
rank_absolute = {
    "Thkn bias": True,
}

ranks = pd.DataFrame(index=df.index)

for metric in df.columns:
  values = df[metric].abs() if rank_absolute.get(metric, False) \
    else df[metric]

  ranks[metric] = values.rank(
      ascending=lower_is_better[metric],
      method="min"
  )

# Show ranking in colors, discrete:
nexpts = len(ENMBS)
cmap = plt.get_cmap("RdYlGn_r")
rank_colors = {
    rank: cmap((rank - 1) / max(nexpts - 1, 1))[:3]
    for rank in range(1, nexpts + 1)
}

rank_colors_default = (0.5, 0.5, 0.5)

# Construct the color matrix
nexpts, nmetrics = df.shape

CLRS = np.zeros((nexpts, nmetrics, 3))

for i in range(nexpts):
  for j in range(nmetrics):
    rank = ranks.iloc[i, j]
    CLRS[i, j, :] = rank_colors.get(rank, rank_colors_default)

color_df = ranks.map(lambda x: rank_colors.get(x, rank_colors_default))

plt.ion()
fig1 = plt.figure(1,figsize=(12, 9))
plt.clf()
ax1 = plt.axes([0.11, 0.25, 0.8, 0.7])

img = ax1.imshow(CLRS, aspect="auto")

# Cell annotations
for i in range(nexpts):
  for j in range(nmetrics):
    val = df.iloc[i, j]
    txt = f"{val:.2f}" if np.isfinite(val) else "N/A"
    ax1.text(
      j, i, txt,
      ha="center",
      va="center",
      color="black",
      fontsize=14
    )

# Axis labels
ax1.set_xticks(np.arange(nmetrics))
ax1.set_xticklabels(df.columns, rotation=0, ha="center")

ax1.set_yticks(np.arange(nexpts))
ax1.set_yticklabels(df.index)

ax1.set_xlabel("Metrics")
ax1.set_ylabel("Experiment")
ax1.set_title(f"{expt_name}, Ice Skill Scores, Months: {MONTHS[0]} - {MONTHS[-1]}")

# Cell boundaries
ax1.set_xticks(np.arange(-0.5, nmetrics, 1), minor=True)
ax1.set_yticks(np.arange(-0.5, nexpts, 1), minor=True)
ax1.grid(which="minor", color="white", linewidth=2)
ax1.tick_params(which="minor", bottom=False, left=False)

plt.tight_layout()

# Colorbar:
fig1.subplots_adjust(right=0.9)


# Create legend using patches
cax = fig1.add_axes([0.7, 0.02, 0.3, 0.2])
cax.axis('off')

patches = [
  mpatches.Patch(
    facecolor=rank_colors[i],
    edgecolor='black',
    label=f'Rank {i}'
  )
  for i in range(1, nexpts + 1)
]

cax.legend(
  handles=patches,
  title='Ranks (1 = Best)',
  loc='center',
  frameon=False
)

btx = 'score_card_icestat.py'
bottom_text(btx, pos=[0.05,0.05])


