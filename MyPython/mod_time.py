"""
Functions computing calendar days, time conversions 
"""
import datetime
import calendar
import time
import numpy as np

def datenum(ldate0, ldate_ref=None, truncate_lastday=True, verbose=False):
  """
  Compute the date number relative to a reference date.
    ldate0 : list or tuple
        Current date/time as [YR, MM, DD],
        [YR, MM, DD, HR], or [YR, MM, DD, HR, MN].

    ldate_ref : list or tuple, optional
        Reference date/time in the same format.
        Default: [1, 1, 1, 0, 0].

    truncate_lastday : bool
        If DD exceeds the last day of the month,
        truncate to the last day if True; otherwise raise ValueError.

  Output:
        Number of days relative to the reference date,
        with 1.0 assigned to the reference date/time.
  """

  if ldate_ref is None:
    ldate_ref = [1, 1, 1, 0, 0]

  def validate_date(ldate, name):
    if not 3 <= len(ldate) <= 5:
      raise ValueError(
          f"{name} must contain 3 to 5 elements."
      )

    values = [int(x) for x in ldate]
    values += [0] * (5 - len(values))

    YR, MM, DD, HR, MN = values

    if not 1 <= MM <= 12:
      raise ValueError(f"Invalid month={MM} in {name}.")

    if DD < 1:
      raise ValueError(f"Invalid day={DD} in {name}.")

    last_day = calendar.monthrange(YR, MM)[1]

    if DD > last_day:
      if truncate_lastday:
        if verbose:
          print(
            f"WARNING: Invalid day={DD} for "
            f"month={MM}, year={YR}.\n"
            f"         Truncating to "
            f"{last_day}/{MM}/{YR}"
          )
        DD = last_day
      else:
        raise ValueError(
          f"Invalid day={DD} for month={MM}, "
          f"year={YR}. Maximum day is {last_day}."
        )

    return datetime.datetime(YR, MM, DD, HR, MN)

  # Validate dates
  time0 = validate_date(ldate0, "ldate0")
  timeR = validate_date(ldate_ref, "ldate_ref")

  # Elapsed time in days
  elapsed_days = (time0 - timeR).total_seconds() / 86400.0

  # MATLAB-style datenum
  dnmb = elapsed_days + 1.0

  if time0.hour == 0 and time0.minute == 0:
    dnmb = int(dnmb)

  return dnmb

def datenum_v2(ldate0, ldate_ref=[1,1,1,0,0], ref_day0=True): 
  """
    Compute days relative to reference date
    day = ref. day ==> dnmb = 0
    ref_day0 = False: adds + 1 to make it compatible with datenum

    Supports:
    - Single date: [YY,MM,DD,(HR),(MN)]
    - Multiple dates: [[...], [...], ...]

    Returns:
    - float (single input)
    - numpy array (multiple input)
  """

  def compute_one(ld):
    # Pad to length 5
    if len(ld) < 5:
      ld = list(ld) + [0]*(5-len(ld))

    YR, MM, DD, HR, MN = map(int, ld[:5])
    time0 = datetime.datetime(YR, MM, DD, HR, MN)
    return time0

  # Prepare reference time (once)
  if len(ldate_ref) < 5:
    ldate_ref = list(ldate_ref) + [0]*(5-len(ldate_ref))

  YRr, MMr, DDr, HRr, MNr = map(int, ldate_ref[:5])
  timeR = datetime.datetime(YRr, MMr, DDr, HRr, MNr)

  # Detect single vs multiple input
  is_multiple = isinstance(ldate0[0], (list, tuple))

  if is_multiple:
    dnmb = []
    for ld in ldate0:
      time0 = compute_one(ld)
      delta = time0 - timeR
      if ref_day0:
        dnmb.append(delta.total_seconds() / 86400.0)
      else:
        dnmb.append(delta.total_seconds() / 86400.0 + 1)

    return np.array(dnmb)
  else:
    time0 = compute_one(ldate0)
    delta = time0 - timeR
    dnmb = delta.total_seconds() / 86400.0
    if not ref_day0:
      dnmb += 1
    return dnmb


def adddays_date(rdate,ndays):

  """
  Add/subtract n days from rdate
  rdate is in the format YYYYMMDD[HR]
  """

  ll = len(rdate)
  yr = int(rdate[0:4])
  mo = int(rdate[4:6])
  md = int(rdate[6:8])
  if ll<10:
    hr = 0
  else:
    hr = int(rdate[8:10])

  time_anls = datetime.datetime(yr,mo,md,hr,0,0)
  time_bgrd = time_anls + datetime.timedelta(days=ndays)
  rbgrd     = time_bgrd.strftime('%Y%m%d%H')

  return rbgrd

def jday2dnmb(YR, jday, ldate_ref=[1,1,1]):
  """
    Convert Year and year day (jday) to date number dnmb
    wrt to ref. date ldate_ref

    type of YR and jday should be the same (int, list or array)
  """
#  if isinstance(YR, float): YR=int(YR)
#  if isinstance(jday, float): jday=int(jday)
#  print(f'YR={YR} jday={jday}')
#  print(type(YR))
  if isinstance(YR, list): YR = np.array(YR)
  if isinstance(jday, list): jday = np.array(jday)
  if isinstance(YR, np.generic): 
    YR = YR.item()
  if isinstance(jday, np.generic): 
    jday =  jday.item()
#  print(type(YR))

  if isinstance(YR, np.ndarray):
    nyr = len(YR)
    dnmb = np.zeros((nyr))
    for ii in range(nyr):
#      print(f'ii={ii} {YR[ii]} {jday[ii]}')
      dnmb0 = datenum([YR[ii],1,1])
      dnmb[ii]  = dnmb0 + jday[ii]-1
  else:
    dnmb0 = datenum([YR,1,1])
    dnmb  = dnmb0 + jday-1
      
  return dnmb 

def dnmb2jday(dnmb):
  """
    Obtain year day from a date number
  """
  DV = datevec(dnmb)
  YR = DV[0]
  dnmb0 = datenum([YR,1,1])
  jday = dnmb - dnmb0 + 1

  return YR, jday


def rdate2jday(rdate):
  """
  Given string or integer with rdate YYYYMMDD or YYYYMMDDHH derive year day
  """
  rdate = str(rdate)

  yr = int(rdate[0:4])
  mo = int(rdate[4:6])
  md = int(rdate[6:8])

  time_anls = datetime.datetime(yr,mo,md,0,0,0)
  time_jan1 = datetime.datetime(yr,1,1,0,0,0)

  jday = (time_anls-time_jan1).days+1

  return jday

def date2jday(ldate0):
  """
  Given list [YY,MM,DD] or tuples (YY,MM,DD) - current date 
  compute year day
  Hours and Minutes  - optional
  [YY,MM,DD,HR]
  [YY,MM,DD,HR,MN]
  """
  YR     = ldate0[0]
  dnmbJ1 = datenum([YR,1,1]) 
  dnmb0  = datenum(ldate0)
  jday   = dnmb0 - dnmbJ1 + 1.

  return jday
 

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

def rdate2date(rdate):
  """
  Convert rtofs date YYYYMMDD or YYYYMMDDHR to YY, MM, DD, HR
  return list
  """
  if not isinstance(rdate, str):
    rdate = str(rdate)

  YR     = int(rdate[0:4])
  MM     = int(rdate[4:6])
  DD     = int(rdate[6:8])

  if len(rdate) > 8:
    HR = int(rdate[8:10])
  else:
    HR = 0

  Ldate = [YR,MM,DD,HR]
  return Ldate

def rdate2datenum(rdate_inp):
  """
  Convert rtofs date string YYYYMMDD or YYYYMMDDHR to
  matlab-type datenum

  Inputs:
    rdate : str, int, list, or np.ndarray
        A single date or a collection of dates.

  Output: (float or np.ndarray)  MATLAB datenum for a single date, or an array of datenums
        for multiple dates
  """
  def _convert_one(rdate):
    rdate = str(rdate)

    if len(rdate) == 8:
      YR = int(rdate[0:4])
      MM = int(rdate[4:6])
      DD = int(rdate[6:8])
      HR = 0  # default hour
    elif len(rdate) == 10:
      YR = int(rdate[0:4])
      MM = int(rdate[4:6])
      DD = int(rdate[6:8])
      HR = int(rdate[8:10])
    else:
      raise ValueError(f"Unsupported date format: {rdate} "
                        "must be YYYYMMDD or YYYYMMDDhh")

    dnmb = datenum([YR,MM,DD,HR])

    return dnmb

  if isinstance(rdate_inp, (list, tuple, np.ndarray)):
    return np.array([_convert_one(rd) for rd in rdate_inp])

  return _convert_one(rdate_inp)

def dateint2datenum(dateInt):
  """
    Convert integer date YYYYMMDDhh to datenum
  """
  if dateInt > 1e10:
    raise ValueError("Unsupported date format: YYYYMMDD or YYYYMMDDhh")

  if dateInt > 1e8:
    # Hours
    year = dateInt // 1_000_000
    month = (dateInt % 1_000_000) // 10000
    day = dateInt % 10000 // 100
    hr  = dateInt % 100
    dnmb = datenum([year,month,day,hr,0])
  else:
    # No hours:
    year = dateInt // 10000
    month = (dateInt % 10000) // 100
    day = dateInt % 100
    dnmb = int(datenum([year,month,day]))

  return dnmb

def datevec(dnmb, ldate_ref=None, round_hrs=False):
  """
  Convert a date number to a list: [YR, MM, DD, HR, MN].

  The date number is assumed to have been computed relative to
  ldate_ref using datenum function.

  Input:
  dnmb : int or float
      Date number. A date number of 1 corresponds to ldate_ref.
  ldate_ref : list
      Reference date as [YR, MM, DD] or [YR, MM, DD, HR, MN].
  round_hrs : bool, optional
      If True, round minutes to the nearest hour.

  Output:
      Date vector (list)  [YR, MM, DD, HR, MN].
  """
  # If python scalar, convert to Python regular float
  if isinstance(dnmb, np.generic): 
    dnmb = dnmb.item()

  if ldate_ref is None:
    ldate_ref = [1, 1, 1]

  if not (isinstance(dnmb, int) or isinstance(dnmb, float)):
    raise Exception('dnmb should be int or float, for array use datevec2D')

  # Cannot have dnmb=0
  if dnmb <= 0:
    raise ValueError(f"Invalid date number: dnmb={dnmb}")

  YRr, MMr, DDr = ldate_ref[:3]

  if len(ldate_ref) >= 5:
    HRr, MNr = ldate_ref[3:5]
  else:
    HRr, MNr = 0, 0

  timeR = datetime.datetime(YRr, MMr, DDr, HRr, MNr)

  # datenum convention: reference date = 1
  ndays = int(np.floor(dnmb))-1
  dfrct = dnmb-np.floor(dnmb)

  if abs(dfrct) < 1.e-6:
    HR = 0
    MN = 0
  else:
    HR = int(np.floor(dfrct * 24.))
    MN = int(np.floor(dfrct * 1440. - HR * 60.))

  if round_hrs:
    if MN >= 30:
      HR += 1
    elif MN < 30:
      MN = 0

    if HR > 24:
      HR -= 24
      ndays += 1

  time0 = timeR + datetime.timedelta(days=ndays, seconds=(HR * 3600 + MN * 60))

  dvec = [
      time0.year,
      time0.month,
      time0.day,
      time0.hour,
      time0.minute
  ]

  return dvec


def datevec2D(DNMB0,ldate_ref=[1,1,1]):
  """
  For datenum computed wrt to reference date - see datenum
  convert datenum back to [YR,MM,DD,HR,MN]

  dnmb is an array for N dates: [dnmb(1), dnmb(2), ...]

  output: DV - 2D array
  [YR1, MM1, DD1],
  [YR2, MM2, DD2], ...
                                 
  """

  lr = len(ldate_ref)
  YRr = ldate_ref[0]
  MMr = ldate_ref[1]
  DDr = ldate_ref[2]
  if lr > 3:
    HRr = ldate_ref[3]
    MNr = ldate_ref[4]
  else:
    HRr = 0
    MNr = 0

  if isinstance(DNMB0, list):
    DNMB0 = np.array(DNMB0)

  nrec = DNMB0.shape[0]
  DV = np.zeros((nrec,5), dtype=int)
  for irec in range(nrec):
    dnmb  = DNMB0[irec]
    timeR = datetime.datetime(YRr,MMr,DDr,HRr,MNr,0)
    dfrct = dnmb-np.floor(dnmb)

    if abs(dfrct) < 1.e-6:
      HR = 0
      MN = 0
    else:
      HR = int(np.floor(dfrct*24.))
      MN = int(np.floor(dfrct*1440.-HR*60.))

    # Cannot have dnmb=0
    if dnmb <= 0:
      raise ValueError(f"Invalid date number: dnmb={dnmb}")

    ndays = int(np.floor(dnmb))-1
    time0 = timeR+datetime.timedelta(days=ndays, seconds=(HR*3600 + MN*60))
    YR = time0.year
    MM = time0.month
    MD = time0.day
    HR = time0.hour
    MN = time0.minute

    dvec = np.array([YR,MM,MD,HR,MN], dtype=int)
    DV[irec,:] = dvec

  return DV


def datevec1D(dnmb,ldate_ref=[1,1,1], fHR=True, fMN=True):
  """
  For datenum computed wrt to reference date - see datenum
  convert datenum back to [YR,MM,DD,HR,MN]
  Input is 1D numpy array of date numbers (dnmb)

  Return list of [YR,MM,MD,HR,MN]
  specify fHR = False, fMN = False not to have HR, MN
  """

  lr = len(ldate_ref)
  YRr = ldate_ref[0]
  MMr = ldate_ref[1]
  DDr = ldate_ref[2]
  if lr > 3:
    HRr = ldate_ref[3]
    MNr = ldate_ref[4]
  else:
    HRr = 0
    MNr = 0

  timeR = datetime.datetime(YRr,MMr,DDr,HRr,MNr,0)
  dfrct = dnmb-np.floor(dnmb)
  HRi   = np.floor(dfrct*24.).astype(int)
  MNi   = np.floor(dfrct*1440.-HRi*60.).astype(int)

  ndays = (np.floor(dnmb)-1).astype(int)

  YR = []
  MM = []
  MD = []
  HR = []
  MN = []
  for it in range(np.shape(ndays)[0]):
    time0 = timeR+datetime.timedelta(days=ndays.item(it), \
                   seconds=(HRi.item(it)*3600 + MNi.item(it)*60))
    YR.append(time0.year)
    MM.append(time0.month)
    MD.append(time0.day)
    HR.append(time0.hour)
    MN.append(time0.minute)

  YR = np.array(YR)
  MM = np.array(MM)
  MD = np.array(MD)
  HR = np.array(HR)
  MN = np.array(MN)

  if not fHR and fMN:
    fMN = False

  if fHR and fMN:
    dvec = [YR,MM,MD,HR,MN]
  elif fHR and not fMN:
    dvec = [YR,MM,MD,HR]
  elif not fHR and not fMN:
    dvec = [YR,MM,MD]
  
  return dvec

def datestr(dnmb,ldate_ref=[1,1,1], show_hr=True):
  """
  For datenum computed wrt to reference date - see datenum
  convert datenum back to [YR,MM,DD,HR,MN]
  print the date
  """
# Check if this is an array or a scalar:
  if hasattr(dnmb, '__len__'):
    farray = True
  else:
    farray = False

  lr = len(ldate_ref)
  YRr = ldate_ref[0]
  MMr = ldate_ref[1]
  DDr = ldate_ref[2]
  if lr > 3:
    HRr = ldate_ref[3]
    MNr = ldate_ref[4]
  else:
    HRr = 0
    MNr = 0

  timeR = datetime.datetime(YRr,MMr,DDr,HRr,MNr,0)

  def get_dstr(dnmb):
    dfrct = dnmb-np.floor(dnmb)
    if abs(dfrct) < 1.e-6:
      HR = 0
      MN = 0
    else:
      HR = int(np.floor(dfrct*24.))
      MN = int(np.floor(dfrct*1440.-HR*60.))

    ndays = int(np.floor(dnmb))-1
    time0 = timeR+datetime.timedelta(days=ndays, seconds=(HR*3600 + MN*60))

    if show_hr:
      dstr = time0.strftime('%Y/%m/%d %H:%M')
    else:
      dstr = time0.strftime('%Y/%m/%d')
    
    return dstr

  if farray:
    nrec = len(dnmb)
    DSTR = []
    for irec in range(nrec):
      dstr = get_dstr(dnmb[irec])
      DSTR.append(dstr)
  else:
    DSTR = get_dstr(dnmb)

  return DSTR


def dnumb2rdate(dnmb, ihours=False, type_int=True):
  """
  Convert mat-type date number to rtofs date string
  YYYYMMDD or YYYYMMDDHR if ihours
  type_int: returns integer otherwise string
  """

  YR,MM,MD,HR = datevec(dnmb)[:4]
  if ihours:
    rdate_str = '{0:4d}{1:02d}{2:02d}{3:02d}'.format(YR,MM,MD,HR)
    rdate_int = int(YR*1000000 + MM*10000 + MD*100 + HR)
  else:
    rdate_str = '{0:4d}{1:02d}{2:02d}'.format(YR,MM,MD)
    rdate_int = int(YR*10000 + MM*100 + MD)

  if type_int:
    return rdate_int
  else:
    return rdate_str
  
def dnumbTrue(dnmb0,sfx):
  """
    From RTOFS date - forecast date at n00
    determine the actual date/time of the output
    using sfx: n-30, ..., n-24, ..., n00, f01, ....
    n-24 - incrementally updated fields
    n-24 - n00 - "hindcast" RTOFS forced with atm analysis
    n00 - initial fields of the actual forecast
    f?? - forecasts
  """
  if sfx == 'n-24':
    dnmbP = dnmb0-1
  elif sfx[0] == 'f':
    hr = int(sfx[1:])
    dnmbP = dnmb0+float(hr)/24.

  return dnmbP

def month_days(imo, YR):
  """
    Define the number of days in a month
  """
  # Check if imo and YR should be swapped
  # Only for obvious cases
  if 1 <= YR <= 12 and imo > 1000:
    print(f'WARNING: input month={imo} and YR={YR} are swapped')
    dmm = YR
    YR  = imo
    imo = dmm

  assert imo<=12, f'Requested month={imo} is >12'
    
  dnmb1 = datenum([YR,imo,1])
  dv2   = datevec(dnmb1 + 32)
  imoN  = dv2[1]
  YRN   = dv2[0]
  dnmb2 = datenum([YRN, imoN,1])
  ndays = int(dnmb2-dnmb1)

  return ndays

def year_days(YR):
  """
    Find the number of days in a year
  """
  ndays = datenum([YR,12,31]) - datenum([YR,1,1]) + 1
  ndays = int(ndays)

  return ndays

def npdatetime_year(yrS, yrE=0, day_start=1, day_end=366, dlt_day=1, tprecis='D'):
  """
    Create np array of npdatetime for year yr0
    start from specified day, with time stepping dlt_day
  """
  if yrE == 0: yrE=yrS
  if yrS%4 == 0:
    ndays=366
  else:
    ndays=365
  if day_end > ndays: day_end=ndays
#  jdays=[x for x in range(day_start,ndays+1,dlt_day)]

  dnmb_start = jday2dnmb(yrS, day_start)
  dv_start   = datevec(dnmb_start)
  dnmb_end   = jday2dnmb(yrE, day_end) + 1 # to include the last date
  dv_end     = datevec(dnmb_end)
  dstr_start = f"{dv_start[0]}-{dv_start[1]:02d}-{dv_start[2]:02d}"
  dstr_end   = f"{dv_end[0]}-{dv_end[1]:02d}-{dv_end[2]:02d}"
  dlt_sec    = dlt_day*3600*24 

#  print(f"Start: {dstr_start}, end: {dstr_end}") 
  TNP = np.arange(np.datetime64(dstr_start), np.datetime64(dstr_end), np.timedelta64(dlt_day, tprecis))

  return TNP

def extract_yymmdd(date_int):
  """
    Parse integer date saved as YYYYMMDD into YYYY, MM, DD
    Optional, hours can be added at the end: YYYYMMDDHH

  """
  if not isinstance(date_int,int):
    date_int = int(date_int)

  # Determine if hour is included based on length
  if date_int // 10**8 > 1:  # More than 8 digits -> includes hour
    has_hour = True
    hr = date_int % 100
    date_int //= 100
  else:
    has_hour = False
    hr = 0

  day = date_int % 100
  date_int //= 100
  month = date_int % 100
  year = date_int // 100

  # Validity checks
  assert 1 <= month <= 12, f'ERR: extracted month = {month}'
  assert 1 <= day <= 31, f'ERR: extracted day = {day}'
  assert 0 <= hr <= 23, f'ERR: extracted hour = {hr}'

  if has_hour:
      return year, month, day, hr
  else:
      return year, month, day



