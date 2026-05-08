# Stochastic Stability Scanner for Coupled Dynamical Systems

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A general-purpose numerical tool that identifies the **stable region** of a
high-dimensional parameter space by combining:

- Exact one-loop analytical solutions for background driving functions
- A 7-component coupled nonlinear ODE system evolved over many orders of magnitude
- A Monte Carlo parameter scan with physically motivated stability conditions
- Scatter-plot visualisation of the surviving parameter space

Although this code originated from a theoretical physics model, **no background
in physics is needed to read or use it.** The mathematics is entirely that of
coupled ordinary differential equations, numerical integration, and random
sampling. The renaming convention below maps every domain-specific symbol to a
self-describing generic name so that the algorithmic logic is visible on its own.

---

## Table of Contents

1. [What problem does this solve?](#1-what-problem-does-this-solve)
2. [Key concepts in plain language](#2-key-concepts-in-plain-language)
3. [Variable naming convention](#3-variable-naming-convention)
4. [Installation](#4-installation)
5. [Full annotated code](#5-full-annotated-code)
6. [How to run](#6-how-to-run)
7. [Understanding the output](#7-understanding-the-output)
8. [Scaling up](#8-scaling-up)

---

## 1. What problem does this solve?

Imagine a dynamical system described by **seven scalar quantities** — call them
interaction strengths $y_1, y_2, y_3, y_4$ and potential parameters
$\lambda_1, \lambda_2, \lambda_3$ — all of which evolve together as a function
of a continuous **scale parameter** $s$ (think of it like time or energy).

Their evolution is governed by a set of seven coupled nonlinear first-order ODEs
of the form:

$$\frac{dy_i}{d\ln s} = \frac{y_i}{(4\pi)^2} \cdot \beta_{y_i}(y_1, y_2, y_3, y_4, G_1, G_2, G_3)$$

$$\frac{d\lambda_j}{d\ln s} = \frac{2}{(4\pi)^2} \cdot \beta_{\lambda_j}(y_i, \lambda_j, G_1, G_2, G_3)$$

where $G_1(s), G_2(s), G_3(s)$ are **known background functions** computed
analytically (the "external driving" of the system).

The system has **five free parameters** $(M_1, M_2, M_3, \theta_1, \theta_2)$
that entirely determine the initial conditions at the starting scale $s_0$.

**The central question:** for which combinations of these five parameters does
the system remain *stable and bounded* all the way from $s_0$ to a target scale
$s_{\max} = 10^{18} \cdot s_0$? The stability criterion is:

$$\lambda_1(s_{\max}) > 0, \qquad 0 < \lambda_2(s_{\max}) < 4\pi, \qquad |\lambda_3(s_{\max})| < 4\pi$$

Because the parameter space is five-dimensional and the ODE must be solved
numerically for each point, we use **Monte Carlo sampling**: draw random
parameter sets, integrate the ODE, check the conditions, keep the survivors.

---

## 2. Key concepts in plain language

### Coupled ODEs

A single ODE like $dy/dt = f(y)$ describes one quantity changing over time.
Here we have **seven quantities changing simultaneously**, and the rate of change
of each one depends on the current values of *all the others*. This coupling
means you cannot solve them one at a time — they must be integrated together as
a system.

### Why $\ln s$ instead of $s$?

The scale runs from $s_0 \approx 174$ up to $10^{18}$, a factor of roughly
$6 \times 10^{15}$. Working with $\tau = \ln(s)$ compresses this enormous range
into a manageable interval $[\ln 174,\; 18\ln 10] \approx [5.2,\; 41.4]$ and
makes the ODE numerically well-conditioned.

### Background driving functions $G_1, G_2, G_3$

These three functions are known analytically — they follow one-loop running
equations that can be solved in closed form. Rather than re-evaluating the
analytical formula at every ODE step (which would be slow), we precompute them
on a dense grid and fit cubic splines. Each ODE step then just does a fast
spline lookup.

### Monte Carlo sampling

Instead of scanning a regular grid over five parameters (which would require
$n^5$ evaluations — totally impractical for large $n$), we draw $N$ random
points uniformly from the allowed ranges. Each draw is one "experiment": solve
the ODE, check the three stability conditions, record the draw if it passes.
The collection of surviving draws traces out the **stable region** in parameter
space.

### Why three separate scatter plots?

Each accepted point has five coordinates. We project the five-dimensional
accepted set onto three two-dimensional planes:

- $(M_1,\; \theta_1)$ — the first mass scale vs. the first mixing angle
- $(M_2,\; \theta_1)$ — the second mass scale vs. the same mixing angle
- $(M_3,\; \theta_2)$ — the third mass scale vs. the second mixing angle

The shape of each cloud reveals the **constraints** that stability imposes on
those two coordinates when all others are marginalised over.

---

## 3. Variable naming convention

The table below shows the correspondence between the original domain-specific
symbols and the generic names used throughout the code.

| Generic name | Role in the system |
|---|---|
| `s0` | Reference (starting) scale |
| `S_MAX` | Target (final) scale = $10^{18} \cdot s_0$ |
| `tau0`, `tau_max` | Log-scale bounds: $\tau = \ln s$ |
| `M1, M2, M3` | Free mass-scale parameters (sampled by Monte Carlo) |
| `theta1, theta2` | Free mixing-angle parameters (sampled by Monte Carlo) |
| `r1(M1)`, `r2(M2)` | Mass ratios relative to reference scales |
| `cos_phi(theta2)`, `cos_th(theta1)` | Cosines of mixing angles |
| `G1, G2, G3` | Background driving functions (precomputed + splined) |
| `G1_0, G2_0, G3_0` | Boundary values of $G_1, G_2, G_3$ at $s_0$ |
| `b1, b2, b3` | One-loop coefficients of $G_1, G_2, G_3$ |
| `y1, y2, y3, y4` | Interaction-strength state variables |
| `lam1, lam2, lam3` | Potential-parameter state variables |
| `beta_y1 … beta_y4` | RHS beta-functions for $y_i$ |
| `beta_l1 … beta_l3` | RHS beta-functions for $\lambda_j$ |
| `loop_y`, `loop_l` | Loop suppression prefactors $1/(4\pi)^2$ and $2/(4\pi)^2$ |
| `delta_strong`, `delta_em`, `delta_weak` | Additive corrections to $y_1$ IC |
| `delta_total` | Sum of all corrections |
| `correction_func` | Multiplicative correction to $\lambda_1$ IC |
| `y1_ic … y4_ic` | Initial-condition functions for $y_i$ |
| `lam1_ic … lam3_ic` | Initial-condition functions for $\lambda_j$ |
| `ode_rhs` | The full 7-component ODE right-hand side |
| `solve_sample` | Integrates the ODE for one parameter draw |
| `accepted_M1` | List of $(M_1, \theta_1)$ pairs that passed stability |
| `accepted_M2` | List of $(M_2, \theta_1)$ pairs that passed stability |
| `accepted_M3` | List of $(M_3, \theta_2)$ pairs that passed stability |

---

## 4. Installation

```bash
pip install numpy scipy pandas matplotlib
```

No other dependencies are required.

---

## 5. Full annotated code

```python
# =============================================================================
# Stochastic Stability Scanner — Coupled Dynamical System
#
# Structure
# ---------
#   Cell 0 : Imports
#   Cell 1 : System constants (fixed parameters of the model)
#   Cell 2 : Background driving functions G1, G2, G3 + spline interpolants
#   Cell 3 : Radiative correction terms (initial-condition adjustments)
#   Cell 4 : Initial-condition functions — depend on the free parameters
#   Cell 5 : ODE right-hand side — the 7 coupled beta functions
#   Cell 6 : Single-sample solver (wraps scipy.integrate.solve_ivp)
#   Cell 7 : Monte Carlo scan (main loop)
#   Cell 8 : Results table
#   Cell 9 : Scatter plots
# =============================================================================


# ── Cell 0 : Imports ─────────────────────────────────────────────────────────

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp      # adaptive ODE integrator
from scipy.interpolate import interp1d     # cubic spline for G1/G2/G3
import matplotlib.pyplot as plt
import time
import warnings
warnings.filterwarnings('ignore')

print('Libraries loaded.')


# ── Cell 1 : System constants ────────────────────────────────────────────────
#
# These are fixed numerical values that characterise the model.
# They enter the initial conditions and the analytical background functions.
# None of them are varied in the Monte Carlo scan.

# ---- Reference mass scales (set the physical units of the system) -----------
m_ref1 = 174.0     # primary reference mass  [GeV-equivalent units]
m_ref2 = 4.18      # secondary reference mass
m_gauge = 91.188   # characteristic gauge-boson mass
m_scalar = 125.0   # characteristic scalar mass

# ---- Characteristic amplitude scales ----------------------------------------
v1 = 246.22        # first vacuum amplitude
v2 = 2000.0        # second vacuum amplitude (sets the high-scale sector)

# ---- Dimensionless coupling constants at the reference scale ----------------
G_ref  = 0.0000116635   # reference coupling (Fermi constant analogue)
alpha_em = 1.0 / 127.926  # electromagnetic fine-structure constant
alpha_s  = 0.118          # strong coupling constant
sin2w = 0.2312            # electroweak mixing parameter sin²θ_W
cos2w = 1.0 - sin2w       # cos²θ_W  (note: this is 1 - sin²θ_W, not cos θ_W)

# ---- Reference scale (starting point of the evolution) ----------------------
s0 = m_ref1        # evolution starts at s = m_ref1
S_MAX = 1.0e18     # evolution ends   at s = 10^18  (target "GUT-like" scale)

# ---- Log-scale integration bounds  (τ = ln s) --------------------------------
# Working in τ = ln(s) compresses the 10^15 dynamic range into ~36 log-units,
# making the ODE numerically well-behaved.
tau0    = np.log(s0)
tau_max = np.log(S_MAX)

# ---- Combinatoric colour factors (appear in beta-function coefficients) -----
N_color = 3
C_color = (N_color**2 - 1) / (2.0 * N_color)   # = 4/3
Q_charge = 2.0 / 3.0

# ---- Shorthand threshold for the stability condition ------------------------
FOUR_PI = 4.0 * np.pi

# ---- Helper functions: mass ratios and mixing-angle cosines -----------------
def r1(M1):      return m_ref1 / M1          # ratio ξ_T = m_ref1 / M1
def r2(M2):      return m_ref2 / M2          # ratio ξ_B = m_ref2 / M2
def cos_phi(theta2): return np.sqrt(max(1.0 - theta2**2, 0.0))   # cos φ
def cos_th(theta1):  return np.sqrt(max(1.0 - theta1**2, 0.0))   # cos θ

print('Constants set.')


# ── Cell 2 : Background driving functions G1, G2, G3 ─────────────────────────
#
# G1, G2, G3 are three external "driving" functions of the scale s.
# They satisfy analytically solvable one-loop equations:
#
#   d(1/G_i²)/d(ln s²) = -b_i / (4π)²
#
# whose closed-form solution is:
#
#   G_i(s) = [  1/G_i0²  -  b_i/(4π)² · (ln s² - ln s0²)  ]^{-1/2}
#
# Rather than recomputing this formula at every ODE evaluation step (expensive),
# we evaluate it once on a dense τ-grid and store cubic splines.
# Each ODE step then only performs a fast O(log n) spline lookup.

# ---- Boundary values at the reference scale s0 ------------------------------
G1_0 = np.sqrt(4.0 * np.pi * alpha_em)
G2_0 = np.sqrt(G1_0**2 / sin2w - G1_0**2)
G3_0 = np.sqrt(4.0 * np.pi * alpha_s)

print(f'G1_0 = {G1_0:.5f}   G2_0 = {G2_0:.5f}   G3_0 = {G3_0:.5f}')

# ---- Analytical one-loop running functions ----------------------------------
# The one-loop coefficients b_i encode how each background function changes
# with scale.  Positive b_i → G_i grows; negative b_i → G_i shrinks.

def G1(s):
    """U(1) background function — grows with scale (infrared-free)."""
    b1  = 41.0/10.0 + 2.0/15.0          # one-loop coefficient
    arg = (1.0/G1_0**2
           - b1/(4.0*np.pi)**2 * (np.log(s**2) - np.log(s0**2)))
    return arg**(-0.5)

def G2(s):
    """SU(2) background function — slowly decreasing with scale."""
    b2  = -19.0/6.0 + 2.0
    arg = (1.0/G2_0**2
           - b2/(4.0*np.pi)**2 * (np.log(s**2) - np.log(s0**2)))
    return arg**(-0.5)

def G3(s):
    """SU(3) background function — decreasing (asymptotic freedom)."""
    b3  = -7.0 + 4.0/3.0
    arg = (1.0/G3_0**2
           - b3/(4.0*np.pi)**2 * (np.log(s**2) - np.log(s0**2)))
    return arg**(-0.5)

# ---- Precompute spline interpolants -----------------------------------------
# We build the splines once here.  Inside ode_rhs() below we will call
# _G1_sp(tau) etc., which is ~100× faster than calling G1(exp(tau)) repeatedly.

_tau_grid = np.linspace(tau0, tau_max, 4000)
_s_grid   = np.exp(_tau_grid)

_G1_sp = interp1d(_tau_grid, G1(_s_grid), kind='cubic', fill_value='extrapolate')
_G2_sp = interp1d(_tau_grid, G2(_s_grid), kind='cubic', fill_value='extrapolate')
_G3_sp = interp1d(_tau_grid, G3(_s_grid), kind='cubic', fill_value='extrapolate')

print('Background splines ready.')


# ── Cell 3 : Radiative correction terms ──────────────────────────────────────
#
# The initial condition for the first interaction strength y1 receives small
# additive corrections from three distinct physical loop processes.
# Similarly, the initial condition for the first potential parameter λ1 receives
# a multiplicative correction via correction_func().
#
# These are evaluated once at the reference scale s0 and stored as scalars.

def delta_strong(s):
    """Loop correction from the strong interaction channel."""
    return C_color * alpha_s / (4.0*np.pi) * (3.0*np.log(m_ref1**2/s**2) - 4.0)

def delta_em(s):
    """Loop correction from the electromagnetic channel."""
    return Q_charge**2 * alpha_em / (4.0*np.pi) * (3.0*np.log(m_ref1**2/s**2) - 4.0)

def delta_weak(s):
    """Loop correction from the weak interaction channel."""
    return (G_ref * m_ref1**2 / (8.0*np.pi**2 * np.sqrt(2.0))
            * (-(N_color + 1.5)*np.log(m_ref1**2/s**2)
               + N_color/2.0 + 4.0 - 2.0*np.pi*m_scalar/m_ref1))

def delta_total(s):
    """Total additive correction to y1 initial condition."""
    return delta_weak(s) + delta_em(s) + delta_strong(s)

# ---- Correction to λ1 initial condition -------------------------------------
# This uses auxiliary scalar integrals A_aux, Z_aux and form-factors f1/f0/fm1.
# They encode threshold effects at the reference mass scales.

ratio_sq = m_scalar**2 / m_gauge**2    # ξ = (m_scalar/m_gauge)²

def A_aux(z):
    """Kinematic square-root factor."""
    return np.sqrt(abs(1.0 - 4.0*z))

def Z_aux(z):
    """Scalar loop integral: arctan branch for z>1/4, log branch otherwise."""
    Az = A_aux(z)
    return (2.0*Az*np.arctan(1.0/Az) if z > 0.25
            else Az*np.log((1.0+Az)/(1.0-Az)))

def form_factor_1(M):
    """Leading logarithmic form factor."""
    return (6.0*np.log(M**2/m_scalar**2) + 1.5*np.log(ratio_sq)
            - 0.5*Z_aux(1.0/ratio_sq) - Z_aux(cos2w/ratio_sq)
            - np.log(cos2w)
            + 4.5*(25.0/9.0 - np.sqrt(1.0/3.0)*np.pi))

def form_factor_0(M):
    """Sub-leading form factor."""
    return (-6.0*np.log(M**2/m_gauge**2)*(1.0 + 2.0*cos2w - 2.0*m_ref1**2/m_gauge**2)
            + 3.0*cos2w*ratio_sq/(ratio_sq - cos2w)*np.log(ratio_sq/cos2w)
            + 2.0*Z_aux(1.0/ratio_sq) + 4.0*cos2w*Z_aux(cos2w/ratio_sq)
            + 3.0*cos2w*np.log(cos2w)/sin2w + 12.0*cos2w*np.log(cos2w)
            - 7.5*(1.0 + 2.0*cos2w)
            - 3.0*m_ref1**2/m_gauge**2
              *(2.0*Z_aux(m_ref1**2/(m_gauge**2*ratio_sq))
                + 4.0*np.log(m_ref1**2/m_gauge**2) - 5.0))

def form_factor_m1(M):
    """Sub-sub-leading form factor."""
    return (6.0*np.log(M**2/m_gauge**2)*(1.0 + 2.0*cos2w**2 - 4.0*m_ref1**4/m_gauge**4)
            - 6.0*Z_aux(1.0/ratio_sq) - 12.0*cos2w**2*Z_aux(cos2w/ratio_sq)
            - 12.0*cos2w**2*np.log(cos2w) + 8.0*(1.0 + 2.0*cos2w**2)
            + 24.0*m_ref1**4/m_gauge**4
              *(np.log(m_ref1**2/m_gauge**2) - 2.0
                + Z_aux(m_ref1**2/(m_gauge**2*ratio_sq))))

def correction_func(M):
    """Multiplicative EW threshold correction to λ1 initial condition."""
    return (G_ref/np.sqrt(2.0) * m_gauge**2/(8.0*np.pi**2)
            * (ratio_sq*form_factor_1(M)
               + form_factor_0(M)
               + (1.0/ratio_sq)*form_factor_m1(M)))

# Pre-evaluate both corrections at s0 (used in every IC call)
_delta0     = delta_total(s0)
_correction0 = correction_func(s0)

print(f'delta_total(s0)    = {_delta0:.4e}')
print(f'correction_func(s0) = {_correction0:.4e}')


# ── Cell 4 : Initial-condition functions ──────────────────────────────────────
#
# The seven state variables are initialised at τ = τ0 (i.e. s = s0).
# Each initial value is a function of the five free parameters
# (M1, M2, M3, theta1, theta2).
#
# The structure:
#   y1_ic  — first interaction strength (top-sector analogue)
#   y2_ic  — second interaction strength (top-partner analogue)
#   y3_ic  — third interaction strength (bottom-partner analogue)
#   y4_ic  — singlet interaction strength (off-diagonal mixing analogue)
#   lam1_ic — first potential parameter
#   lam2_ic — second potential parameter
#   lam3_ic — portal/mixing potential parameter

def y4_ic(M1, M2, theta1):
    """
    Singlet coupling initial value.
    Proportional to the average of M1 and M2, scaled by v2.
    Mixing structure comes from cos_th(theta1) and r1(M1).
    """
    denom = np.sqrt(max(cos_th(theta1)**2 + r1(M1)**2 * theta1**2, 1e-30))
    return np.sqrt(2.0) * ((M1 + M2)/2.0) / v2 * denom

def y2_ic(M1, theta1):
    """
    Second interaction strength initial value.
    Proportional to M1/v1 with mixing suppression.
    Vanishes when theta1 → 0 (no mixing).
    """
    denom = np.sqrt(max(cos_th(theta1)**2 + r1(M1)**2 * theta1**2, 1e-30))
    return np.sqrt(2.0) * M1/v1 * theta1*cos_th(theta1)*(1.0 - r1(M1)**2) / denom

def y3_ic(M2, theta1):
    """
    Third interaction strength initial value.
    Same structure as y2_ic but driven by the second mass scale M2.
    """
    denom = np.sqrt(max(cos_th(theta1)**2 + r2(M2)**2 * theta1**2, 1e-30))
    return np.sqrt(2.0) * M2/v1 * theta1*cos_th(theta1)*(1.0 - r2(M2)**2) / denom

def y1_ic(M1, theta1):
    """
    First (reference) interaction strength initial value.
    Receives the total loop correction delta_total via (1 + _delta0).
    """
    denom = np.sqrt(max(cos_th(theta1)**2 + r1(M1)**2 * theta1**2, 1e-30))
    return np.sqrt(2.0) * m_ref1/v1 * (1.0 + _delta0) / denom

def lam1_ic(M3, theta2):
    """
    First potential parameter initial value.
    Receives the threshold correction (1 + correction_func(s0)).
    """
    return ((m_scalar**2*cos_phi(theta2)**2 + M3**2*theta2**2)
            / (2.0*v1**2) * (1.0 + _correction0))

def lam2_ic(M3, theta2):
    """
    Second potential parameter initial value.
    Driven by the mixing between the two scalar mass eigenstates.
    """
    return ((M3**2*cos_phi(theta2)**2 + m_scalar**2*theta2**2)
            / (2.0*v2**2))

def lam3_ic(M3, theta2):
    """
    Portal/mixing potential parameter initial value.
    Vanishes when theta2 → 0 (decoupled scalar sector).
    """
    return ((M3**2 - m_scalar**2) / (2.0*v2*v1)
            * 2.0 * theta2 * cos_phi(theta2))

print('Initial-condition functions defined.')


# ── Cell 5 : ODE right-hand side ─────────────────────────────────────────────
#
# This is the core of the model: the 7 coupled first-order ODEs.
#
# State vector:  Y = [y1, y2, y3, y4, lam1, lam2, lam3]
# Independent variable:  tau = ln(s)
#
# The equations have the schematic form:
#
#   dy_i / d(tau) = y_i * loop_y * beta_{y_i}(Y, G1, G2, G3)
#   dlam_j / d(tau) =      loop_l * beta_{lam_j}(Y, G1, G2, G3)
#
# where loop_y = 1/(4π)²  and  loop_l = 2/(4π)²  are the one-loop
# suppression factors, and each beta function is a specific polynomial
# in the state variables and background functions.
#
# The COUPLING between equations is visible in each beta: every beta_y_i
# contains terms from OTHER y_j and from the background G_k.  This is
# why the system must be solved simultaneously — you cannot decouple it.

def ode_rhs(tau, Y):
    """
    Right-hand side of the 7-component coupled ODE system.

    Parameters
    ----------
    tau : float
        Current log-scale  τ = ln(s).
    Y : list of 7 floats
        Current state  [y1, y2, y3, y4, lam1, lam2, lam3].

    Returns
    -------
    list of 7 floats
        Derivatives  [dy1/dτ, dy2/dτ, dy3/dτ, dy4/dτ,
                       dlam1/dτ, dlam2/dτ, dlam3/dτ].
    """
    y1, y2, y3, y4, lam1, lam2, lam3 = Y

    # ---- Evaluate background functions at current scale via splines ----------
    G1u = float(_G1_sp(tau))
    G2u = float(_G2_sp(tau))
    G3u = float(_G3_sp(tau))

    # ---- One-loop prefactors -------------------------------------------------
    loop_y = 1.0 / (4.0*np.pi)**2    # 1 / (16π²) — Yukawa-sector prefactor
    loop_l = 2.0 / (4.0*np.pi)**2    # 2 / (16π²) — scalar-sector prefactor
    # (The factor of 2 difference reflects the distinct combinatorics of
    #  self-coupling vs. Yukawa-type diagrams at one loop.)

    # ---- Beta functions for interaction strengths (y1 – y4) -----------------
    # Each beta is a sum of:
    #   + positive terms from self-coupling and other y_j  (growth)
    #   + negative terms from the background G_k           (suppression)

    beta_y1 = (9.0/2.0*y1**2 + 9.0/2.0*y2**2 + 3.0/2.0*y3**2 + 1.0/4.0*y4**2
               - 17.0/20.0*G1u**2 - 9.0/4.0*G2u**2 - 8.0*G3u**2)
    # y1 and y2 share the same gauge-suppression structure (same quantum numbers)

    beta_y2 = (9.0/2.0*y2**2 + 3.0/2.0*y3**2 + 9.0/2.0*y1**2 + 1.0/4.0*y4**2
               - 17.0/20.0*G1u**2 - 9.0/4.0*G2u**2 - 8.0*G3u**2)
    # identical structure to beta_y1: y1 and y2 are related by a symmetry

    beta_y3 = (3.0/2.0*y2**2 + 9.0/2.0*y3**2 + 3.0/2.0*y1**2 + 1.0/4.0*y4**2
               - 1.0/4.0*G1u**2 - 9.0/4.0*G2u**2 - 8.0*G3u**2)
    # y3 has weaker G1 suppression (different U(1) charge than y1/y2)

    beta_y4 = (y2**2 + y3**2 + 9.0/2.0*y4**2
               - 8.0/5.0*G1u**2 - 8.0*G3u**2)
    # y4 (singlet) does not couple to G2 — it is SU(2)-neutral

    # ---- Beta functions for potential parameters (lam1 – lam3) --------------
    # Note: lam_j enters its own beta quadratically (self-coupling),
    # AND appears in other betas (portal coupling).

    beta_lam1 = (lam1*(12.0*lam1 + 6.0*y1**2 + 6.0*y2**2 + 6.0*y3**2
                       - 9.0/10.0*G1u**2 - 9.0/2.0*G2u**2)
                 + 1.0/4.0*lam3**2
                 - 3.0*y1**4 - 3.0*y2**4 - 3.0*y3**4
                 - 6.0*y1**2*y2**2
                 + 27.0/100.0*G1u**4 + 9.0/16.0*G2u**4
                 + 9.0/40.0*G1u**2*G2u**2)
    # Quartic y terms drive lam1 negative at high scale → vacuum instability.
    # The gauge quartics partially counteract this.

    beta_lam2 = (9.0*lam2**2 + lam3**2
                 + 6.0*y4**2*lam2 - 6.0*y4**4)
    # lam2 is the singlet self-coupling; y4 drives it via Yukawa corrections.

    beta_lam3 = (lam3*(2.0*lam3 + 6.0*lam1 + 3.0*lam2
                       + 3.0*y1**2 + 3.0*y2**2 + 3.0*y3**2 + 6.0*y4**2
                       - 9.0/20.0*G1u**2 - 9.0/4.0*G2u**2)
                 - 6.0*y2**2*y4**2 - 6.0*y3**2*y4**2)
    # lam3 (portal) mixes lam1 and lam2 dynamics.

    # ---- Assemble derivative vector -----------------------------------------
    return [
        y1   * loop_y * beta_y1,
        y2   * loop_y * beta_y2,
        y3   * loop_y * beta_y3,
        y4   * loop_y * beta_y4,
        loop_l * beta_lam1,
        loop_l * beta_lam2,
        loop_l * beta_lam3,
    ]

print('ODE right-hand side defined.')


# ── Cell 6 : Single-sample solver ────────────────────────────────────────────
#
# For a given set of free parameters (M1, M2, M3, theta1, theta2):
#   1. Compute the 7 initial conditions at tau0
#   2. Integrate the ODE from tau0 to tau_max using RK45
#   3. Return (lam1, lam2, lam3) at tau_max, or None if integration failed
#
# The ODE can fail (return None) for parameter values where the system hits a
# singularity (a "Landau pole" — a divergence — before reaching tau_max).
# Such points are unphysical and are discarded by the Monte Carlo filter.

def solve_sample(M1, M2, M3, theta1, theta2):
    """
    Integrate the 7-ODE system for one parameter draw.

    Returns
    -------
    tuple (lam1_final, lam2_final, lam3_final)  or  None on failure.
    """
    # Build initial state vector
    Y0 = [
        y1_ic(M1, theta1),
        y2_ic(M1, theta1),
        y3_ic(M2, theta1),
        y4_ic(M1, M2, theta1),
        lam1_ic(M3, theta2),
        lam2_ic(M3, theta2),
        lam3_ic(M3, theta2),
    ]

    try:
        sol = solve_ivp(
            ode_rhs,
            [tau0, tau_max],
            Y0,
            method='RK45',       # explicit adaptive Runge-Kutta 4(5)
            rtol=1e-6,           # relative tolerance
            atol=1e-9,           # absolute tolerance
            dense_output=False,  # we only need the endpoint
            t_eval=[tau_max],    # only store the value at tau_max
        )
        if not sol.success:
            return None          # integrator failed — discard this draw
        # Return only the three potential parameters at the final scale
        return sol.y[4, 0], sol.y[5, 0], sol.y[6, 0]
    except Exception:
        return None

# ---- Sanity check: one known-good parameter set -----------------------------
_test = solve_sample(800., 900., 1000., 0.1, 0.1)
if _test:
    print(f'Sanity check passed → lam1={_test[0]:.4f}, lam2={_test[1]:.4f}, lam3={_test[2]:.4f}')
else:
    print('Sanity check FAILED — inspect the ODE or initial conditions.')


# ── Cell 7 : Monte Carlo scan ─────────────────────────────────────────────────
#
# Algorithm
# ---------
#   1.  Draw N_SAMPLES random parameter vectors (M1, M2, M3, theta1, theta2)
#       uniformly from the ranges below.
#   2.  For each draw, call solve_sample() to get (lam1, lam2, lam3) at S_MAX.
#   3.  Apply three stability / boundedness conditions:
#         Condition A:  lam1 > 0                (vacuum stability)
#         Condition B:  0 < lam2 < 4π           (perturbativity + positivity)
#         Condition C:  |lam3| < 4π             (perturbativity of portal)
#   4.  If all three conditions pass, record
#         (M1, theta1) → accepted_M1
#         (M2, theta1) → accepted_M2
#         (M3, theta2) → accepted_M3
#
# Interpreting the pass rate
# --------------------------
# With N_SAMPLES = 100 the pass rate may be 0–5%.  With N_SAMPLES = 500 000
# you will see 1 000–5 000 accepted points and the scatter plots will show
# a clear bounded region.  With N_SAMPLES = 3 000 000 (the production setting)
# the boundary of the stable region becomes sharply defined.
#
# ─────────────────────────────────────────────────────────────────────────────

# ── TO SCALE UP: change only the number below ─────────────────────────────────
N_SAMPLES = 100
# ─────────────────────────────────────────────────────────────────────────────

# Reproducible random draws (change seed for different realisations)
rng = np.random.default_rng(seed=42)

# ---- Parameter ranges -------------------------------------------------------
# M1, M2, M3 : mass scales in [300, 2200]  (same units as m_ref1 = 174)
# theta1, theta2 : dimensionless mixing parameters in [-1, 1]
M1_arr     = rng.uniform(300.,  2200., N_SAMPLES)
M2_arr     = rng.uniform(300.,  2200., N_SAMPLES)
M3_arr     = rng.uniform(300.,  2200., N_SAMPLES)
theta1_arr = rng.uniform(-1.,    1.,   N_SAMPLES)
theta2_arr = rng.uniform(-1.,    1.,   N_SAMPLES)

# ---- Accumulator lists ------------------------------------------------------
accepted_M1 = []   # will hold (M1, theta1) pairs
accepted_M2 = []   # will hold (M2, theta1) pairs
accepted_M3 = []   # will hold (M3, theta2) pairs

t_start = time.time()

for i in range(N_SAMPLES):
    result = solve_sample(
        M1_arr[i], M2_arr[i], M3_arr[i],
        theta1_arr[i], theta2_arr[i]
    )

    # Discard if ODE integration failed (singularity before S_MAX)
    if result is None:
        continue

    lam1_final, lam2_final, lam3_final = result

    # ---- Apply the three stability conditions --------------------------------
    condition_A = lam1_final > 0                              # vacuum stable
    condition_B = 0.0 < lam2_final < FOUR_PI                 # lam2 bounded
    condition_C = abs(lam3_final) < FOUR_PI                  # portal bounded

    if condition_A and condition_B and condition_C:
        accepted_M1.append((M1_arr[i],    theta1_arr[i]))
        accepted_M2.append((M2_arr[i],    theta1_arr[i]))
        accepted_M3.append((M3_arr[i],    theta2_arr[i]))

elapsed = time.time() - t_start

# Convert to numpy arrays for plotting
accepted_M1 = np.array(accepted_M1) if accepted_M1 else np.empty((0, 2))
accepted_M2 = np.array(accepted_M2) if accepted_M2 else np.empty((0, 2))
accepted_M3 = np.array(accepted_M3) if accepted_M3 else np.empty((0, 2))

n_acc = len(accepted_M1)
print(f'Scan complete in {elapsed:.1f} s')
print(f'Accepted: {n_acc} / {N_SAMPLES}  ({100*n_acc/N_SAMPLES:.2f}% pass rate)')


# ── Cell 8 : Results table ────────────────────────────────────────────────────
#
# Shows the accepted parameter vectors in a tidy DataFrame.
# Each row is one point in the stable parameter space.

if n_acc > 0:
    df_results = pd.DataFrame({
        'M1 (mass scale 1)' : accepted_M1[:, 0].round(1),
        'M2 (mass scale 2)' : accepted_M2[:, 0].round(1),
        'M3 (mass scale 3)' : accepted_M3[:, 0].round(1),
        'theta1 (mixing 1)' : accepted_M1[:, 1].round(4),
        'theta2 (mixing 2)' : accepted_M3[:, 1].round(4),
    })
    display(df_results)
else:
    print('No points passed — increase N_SAMPLES and try again.')


# ── Cell 9 : Scatter plots ────────────────────────────────────────────────────
#
# Three 2D projections of the accepted 5D parameter cloud.
#
# Reading the plots
# -----------------
# Each dot is one parameter vector that passed all three stability conditions.
# The SHAPE of the cloud — not just the number of dots — is the result.
# With enough samples (≥ 50 000) the boundary of the stable region becomes
# visible as a sharp edge in the scatter plot.

def scatter_plot(data, xlabel, ylabel, title):
    """
    Plot a 2D projection of the accepted parameter space.

    Parameters
    ----------
    data   : np.ndarray of shape (N, 2)
    xlabel : label for the horizontal axis
    ylabel : label for the vertical axis
    title  : plot title
    """
    fig, ax = plt.subplots(figsize=(6.5, 4.5))

    if len(data) > 0:
        ax.scatter(data[:, 0], data[:, 1],
                   s=25,                   # marker size
                   c='#1f77b4',            # blue
                   edgecolors='white',
                   linewidths=0.3,
                   alpha=0.85,
                   zorder=3)

    # ---- Axes and range (matching the physical parameter bounds) ------------
    ax.set_xlim(300, 2200)
    ax.set_ylim(-0.7, 0.7)
    ax.axhline(0, color='k', lw=0.6, ls='--', alpha=0.4)   # theta = 0 reference

    ax.set_xlabel(xlabel, fontsize=13)
    ax.set_ylabel(ylabel, fontsize=13)
    ax.set_title(f'{title}   (N_accepted = {len(data)})', fontsize=11)
    ax.tick_params(labelsize=11)

    ax.grid(True, which='major', ls='-',  lw=0.4, alpha=0.35)
    ax.grid(True, which='minor', ls='--', lw=0.2, alpha=0.25)

    # Annotate with total sample count for reproducibility
    ax.text(0.98, 0.02, f'N_samples = {N_SAMPLES}',
            transform=ax.transAxes, ha='right', va='bottom',
            fontsize=8, color='grey')

    plt.tight_layout()
    plt.show()


scatter_plot(
    accepted_M1,
    xlabel=r'$M_1$  (first mass scale, GeV-equivalent)',
    ylabel=r'$\theta_1$  (first mixing parameter)',
    title='Stable region — M1 vs θ₁'
)

scatter_plot(
    accepted_M2,
    xlabel=r'$M_2$  (second mass scale, GeV-equivalent)',
    ylabel=r'$\theta_1$  (first mixing parameter)',
    title='Stable region — M2 vs θ₁'
)

scatter_plot(
    accepted_M3,
    xlabel=r'$M_3$  (third mass scale, GeV-equivalent)',
    ylabel=r'$\theta_2$  (second mixing parameter)',
    title='Stable region — M3 vs θ₂'
)
```

---

## 6. How to run

Open the file in **VS Code** with the Jupyter extension, then run all cells
top-to-bottom with **Run All**.  Expected runtime at `N_SAMPLES = 100` is
under 30 seconds on any modern laptop.

```bash
# If running as a plain script instead:
python stochastic_stability_scanner.py
```

---

## 7. Understanding the output

| Output | What it means |
|---|---|
| `Pass rate ~1–5%` | Most random draws are unstable — the stable region is a small island |
| Dots clustered in a band | The stability conditions strongly constrain the mixing angles |
| Empty plot | Increase `N_SAMPLES`; at N=100 you may get zero accepted points by chance |
| Dot cloud with sharp edge | The boundary of the stable region — the scientific result |

---

## 8. Scaling up

Change one line in Cell 7:

```python
N_SAMPLES = 500_000    # ~25–40 min on a 6-core Intel laptop (single-threaded)
N_SAMPLES = 3_000_000  # ~2–4 hours; produces publication-quality boundary
```

For large runs, parallelise with `multiprocessing.Pool` (see the extended
version of this code in `parallel_scanner.py`).  On macOS Python 3.8+ you must
use a `Pool(initializer=...)` pattern to rebuild the spline interpolants in each
worker process — see the inline notes in `parallel_scanner.py` for details.
