
def adjust_thkncats_aice(
  ain_new, vin_new, vtot_target,
  hicat, dhi_min, bnd_min=1.e-8,
  lambda_h=1.0, puny=1.e-12
):
  """
  Redistribute ice concentration and thickness across categories.

  Conserves:
      1. Total ice concentration
      2. Total ice volume per unit grid-cell area

  Objective:
      Minimize normalized changes in ice concentration
      and deviations of ice thickness from category midpoints.

  Parameters
  ----------
  ain_new : array
      Initial ice concentration by category.
  vin_new : array
      Initial ice volume by category (m3/m2_cell).
  vtot_target : float
      Target total ice volume per unit grid-cell area.
  hicat : array
      Category boundaries (ncat+1).
  dhi_min : float
      Minimum thickness separation (currently unused).
  bnd_min : float
      Minimum category ice concentration.
  lambda_h : float
      Weight assigned to thickness midpoint penalty.
  puny : float
      Numerical tolerance.
  """

  import numpy as np
  from scipy.optimize import minimize

  ai0 = np.asarray(ain_new, dtype=float).copy()
  vi0 = np.asarray(vin_new, dtype=float).copy()
  hicat = np.asarray(hicat, dtype=float).copy()

  ai_target = np.sum(ai0)
  ncat = len(ai0)

  if ai_target <= puny:
      return ai0, vi0

  # Category thickness limits
  hmin = hicat[:-1].copy()
  hmax = hicat[1:].copy()

  hmin[0] = max(hmin[0], 1.e-3)

  # Small margin to avoid category boundaries
  eps_h = 1.e-8
  hmin += eps_h
  hmax -= eps_h

  # Category midpoint thicknesses
  hmid = 0.5 * (hmin + hmax)

  # Thickness normalization
  hscale = hmax - hmin

  # Initial guess
  hi0 = hmid.copy()

  # For the concentration variables, start from original values
  X0 = np.concatenate([ai0, hi0])

  # Normalization scales
  ascale = max(ai_target, puny)

  # Objective function
  def objective(X):
    ai = X[:ncat]
    hi = X[ncat:]

    # Normalized concentration deviations
    da = (ai - ai0) / ascale

    # Normalized thickness deviations from category midpoints
    dh = (hi - hmid) / hscale

    # Formulate the objective function for minimization:
    # J = sum(( aice - aice_orig / aice_target)**2 + lambda * ( hice - hice_midpnt / (h_upper - h_lower) )**2 )
    J_a = np.sum(da**2)
    J_h = np.sum(dh**2)

    return J_a + lambda_h * J_h

  # Conservation constraints
  constraints = [
      {
          'type': 'eq',
          'fun': lambda X:
              np.sum(X[:ncat]) - ai_target
      },
      {
          'type': 'eq',
          'fun': lambda X:
              np.sum(X[:ncat] * X[ncat:]) - vtot_target
      }
  ]

  # Bounds
  bounds = ( [(bnd_min, None)] * ncat + list(zip(hmin, hmax)) )

  # Optimization
  res = minimize(
      objective,
      X0,
      method='SLSQP',
      bounds=bounds,
      constraints=constraints,
      options={
          'ftol': 1.e-12,
          'maxiter': 2000,
          'disp': False
      }
  )

  if not res.success:
      print("WARNING: Optimization failed:", res.message)
      raise RuntimeError("Ice redistribution optimization failed")

  # Extract solution
  ain_new = res.x[:ncat].copy()
  hin_new = res.x[ncat:].copy()

  vin_new = ain_new * hin_new

  # Diagnostics
  err_aice = np.sum(ain_new) - ai_target
  err_vice = np.sum(vin_new) - vtot_target

  cat_missed, hcat_new = check_ithkn_cats(
      hicat, hin_new, ain_new
  )

  print(f"Optimization success: {res.success}")
  print(f"Objective function: {res.fun:.6e}")
  print(f"Total ice concentration: {np.sum(ain_new):.12f}")
  print(f"Total ice volume: {np.sum(vin_new):.12f}")
  print(f"Area conservation error: {err_aice:.3e}")
  print(f"Volume conservation error: {err_vice:.3e}")
  print(f"Category mismatch: {cat_missed}")

  return ain_new, vin_new

