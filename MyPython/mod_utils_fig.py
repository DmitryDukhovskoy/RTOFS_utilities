"""
  Functions for plotting and figure settings
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import datetime

def bottom_text(btx, gtdir='RTOFS_utilities', \
                ipwd=1, pos=[0.05, 0.05], fsz=8, f_short=False):
  # add machine name:
  syst_info = os.uname()
  machine = syst_info.nodename

  #sgit = 'github.com/DmitryDukhovskoy/' + gtdir
  drr = os.getcwd()
  bnm = os.path.basename(drr)
  if f_short:
    btnm = os.path.join(bnm, f"@{machine}: {btx}")
  else:
    btnm = os.path.join(drr, f"@{machine}: {btx}")

  if ipwd==0:
    btnm = (f"@{machine}: {btx}")

  plt.text(pos[0],pos[1],btnm,horizontalalignment='left',
         transform=plt.gcf().transFigure, fontsize=fsz)
  return

def parse_rdate(rdate):
  """
  Derive date fields from rtofs string
  """
  if not isinstance(rdate, str):
    rdate = str(rdate)

  ll = len(rdate)
  yr = int(rdate[0:4])
  mo = int(rdate[4:6])
  md = int(rdate[6:8])
  if ll<10:
    hr = 0
  else:
    hr = int(rdate[8:10])

  return yr, mo, md, hr

def set_month_tick_labels(sdate, edate, show15=False, frmt="%d/%m/%y"):
  """
  Set monthly xticks and labels
  sdate, edate: start/ end dates in format YYYYMMDD

  frmt - format of the labels
         %d/%m/%y = 12/24/26
         %b %-d\n%Y = Jan 7
                      2025
  Output:
    xticks : list
        Tick positions in days relative to sdate.
    xtick_labels : list
        Corresponding tick labels.

  """
  yrS, mmS, ddS, _ = parse_rdate(sdate)
  yrE, mmE, ddE, _ = parse_rdate(edate)
   
  start_date = datetime.datetime(yrS, mmS, ddS)
  end_date = datetime.datetime(yrE, mmE, ddE) 

  if end_date < start_date:
    raise ValueError("edate must be greater than or equal to sdate")

  Ndays = (end_date - start_date).days

  # Start from the first day of the month
  day0 = start_date.replace(day=1)

  xticks = []
  xtick_labels = []

  while day0 <= end_date:
    # 1st of the month
    dates = [day0]

    # 15th of the month
    if show15:
      dates.append(day0.replace(day=15))

    for date in dates:
      xt = (date - start_date).days

      if 0 <= xt <= Ndays:
        xticks.append(xt)
        xtick_labels.append(date.strftime(frmt))

    # Next month
    if day0.month == 12:
      day0 = day0.replace(year=day0.year + 1, month=1)
    else:
      day0 = day0.replace(month=day0.month + 1)

  return xticks, xtick_labels

def set_day_tick_labels(sdate, edate, nskip=1, frmt="%d/%m/%y"):
  """
  Set daily x-tick positions and selectively display labels.

  sdate, edate : str or int
      Start and end dates in YYYYMMDD format.
  nskip : int
      Display a label every nskip days.
      For example, nskip=5 displays labels every 5 days.
  frmt : str
      Date format for tick labels.

  Output:
  xticks : list
      Daily tick positions in days relative to sdate.
  xtick_labels : list
      Corresponding labels (empty for skipped days).
  """
  yrS, mmS, ddS, _ = parse_rdate(sdate)
  yrE, mmE, ddE, _ = parse_rdate(edate)

  start_date = datetime.datetime(yrS, mmS, ddS)
  end_date = datetime.datetime(yrE, mmE, ddE)

  if end_date < start_date:
    raise ValueError("edate must be greater than or equal to sdate")

  if nskip < 1:
    raise ValueError("nskip must be >= 1")

  Ndays = (end_date - start_date).days

  xticks = list(range(Ndays + 1))
  xtick_labels = []

  for i in xticks:
    if i % nskip == 0:
      date = start_date + datetime.timedelta(days=i)
      xtick_labels.append(date.strftime(frmt))
    else:
      xtick_labels.append("")

  return xticks, xtick_labels


def colorbar_horiz(fig1, ax1, img, rmin=None, rmax=None, 
        cb_height=0.016, cb_gap=0.016, nticks=11, fontsz=12, 
        decim=2, extd='both'):
  """
    Plot colorbar under the bottom axis = ax1
    cb_height - cbar height
    cb_gap - gap between cbar and bottom axis
    nticks - number of ticks on cbar
    fontsz - fontsize on cbar
    decim - number of decimals in cbar tick labels: 0, 1, 2, 3, ...
    extd - draw an arrow at the end: min, max, both, neither
  """
  from matplotlib.ticker import StrMethodFormatter

  fig1.canvas.draw()

  pos = ax1.get_position()

  axcb = fig1.add_axes([
    pos.x0,
    pos.y0 - cb_gap - cb_height,
    pos.x1 - pos.x0,
    cb_height
  ])

  clb = fig1.colorbar(
    img,
    cax=axcb,
    extend=extd,
    orientation='horizontal'
  )

  if rmin is None:
    rmin = img.norm.vmin
  if rmax is None:
    rmax = img.norm.vmax

  ticks = np.linspace(rmin, rmax, max(2, nticks))
  clb.set_ticks(ticks)

  clb.ax.tick_params(
    direction='in',
    length=10,
    labelsize=fontsz
  )

  if decim > 0:
    fmt = f'{{x:.{decim}f}}'
  else:
    fmt = f'{{x:.0f}}'

  clb.ax.xaxis.set_major_formatter(StrMethodFormatter(fmt))

  return clb

def correct_evensp_grid(x, y):
  xcrct = x.copy()
  ycrct = y.copy()
  if x.ndim == 1:
    pass
  elif x.ndim == 2:
    x_row = x[0, :]
    if not np.allclose(x_row, x):
      raise ValueError("The rows of 'x' must be equal")
  else:
    raise ValueError("'x' can have at maximum 2 dimensions")
#   
  if y.ndim == 1:
    pass
  elif y.ndim == 2:
    y_col = y[:, 0]
    if not np.allclose(y_col, y.T):
      raise ValueError("The columns of 'y' must be equal")
  else:
    raise ValueError("'y' can have at maximum 2 dimensions")

  nx = len(x_row)
  ny = len(y_col)

  width = x_row[-1] - x_row[0]
  height = y_col[-1] - y_col[0]

  rtol = 1.e-6
  atol = 0.0
  dx = width/(nx-1)
  if not np.allclose(np.diff(x_row), dx, atol, rtol):
    x1r = np.arange(x_row[0],x_row[-1]+0.1*dx,dx)

    for ii in range(ny):
      xcrct[ii] = x1r

# breakpoint() 
  dy = height/(ny-1)
  if not np.allclose(np.diff(y_col), dy, atol, rtol):
    y1r = np.arange(y_col[0],y_col[-1]+0.1*dy,dy)

    for ii in range(nx):
      ycrct[:,ii] = y1r

# breakpoint()
  x_row2 = xcrct[0, :]
  np.allclose(np.diff(x_row2), dx, atol, rtol)

  return xcrct, ycrct

def plot_fld2D(aa,ctitle,cl1,cl2,X=np.array([]),Y=np.array([]),clrmp='turbo',
               btx='mod_utils_fig.py', figout='plot_field.jpg'):
  """
    Create a quick figure of 2D map and 
    put it on web to view via browser
    otherwise python get slow
    open figure in the browser:
        https://www-dev.star1.nesdis.noaa.gov/ncei_wod/pthn_fig.jpg
  """
  plt.ion()
  cmpS = plt.cm.get_cmap(clrmp)
  fig1 = plt.figure(1,figsize=(8,8), constrained_layout=False)
  plt.clf()
  ax1 = plt.axes([0.1, 0.1, 0.8, 0.8])
  jdm=aa.shape[0]
  idm=aa.shape[1]

#  if np.isfinite(X) and np.isfinite(Y):
  if X.size == 0 | Y.size == 0:
    im = ax1.pcolormesh(X,Y,aa,cmap=cmpS,shading='flat')
    ax1.axis('scaled')
    ax1.set(xlim=(np.min(X),np.max(X)),
            ylim=(np.min(Y),np.max(Y)))
  else:
    im = ax1.pcolormesh(aa,cmap=cmpS,shading='flat')
    ax1.axis('scaled')
    ax1.set(xlim=(0,idm),ylim=(0,jdm))

  im.set_clim(cl1,cl2)
  ax1.autoscale(enable=True, axis='both', tight=True)

  ax1.set_title(ctitle)
#
# Colorbar
  divider = make_axes_locatable(ax1)
  cax = divider.append_axes("bottom",size="5%",pad=0.25)
  fig1.colorbar(im,ax=ax1,orientation='horizontal',cax=cax)


  bottom_text(btx)

  plt.show()
  plt.savefig(figout)
  plt.close(fig1)

  wwwpth='/net/www-dev/www/ncei_wod/'
  wwwfig='pthn_fig.jpg'
  cmd = ('mv {0} {1}{2}'.format(figout,wwwpth,wwwfig))
  os.system(cmd)


  return

def minmax_clrmap(dmm, pmin=5, pmax=95,
                  cpnt=0.01, fsym=False):

  a1 = np.nanpercentile(dmm, pmin)
  a2 = np.nanpercentile(dmm, pmax)

  rmin = cpnt * np.floor(a1 / cpnt)
  rmax = cpnt * np.ceil (a2 / cpnt)

  if fsym and (rmin < 0.) and (rmax > 0.):
    mx = max(abs(rmin), abs(rmax))
    rmin = -mx
    rmax =  mx

  return rmin, rmax


