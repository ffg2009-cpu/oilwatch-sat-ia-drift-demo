# drift_models_demo.py
"""
drift_models_demo.py
Didactic companion to the blog post on OilWatch SAT-IA (https://oilwatch-katangoji.vercel.app)

Two independent numerical solutions of the same physics, the 2-D
advection-diffusion-decay equation for an oil slick on the sea surface:

    dC/dt + u dC/dx + v dC/dy = D (d2C/dx2 + d2C/dy2) - k C

  1. Lagrangian particles: each particle is advected with Runge-Kutta 4 (RK4)
     and diffused with a random walk of standard deviation sqrt(2 D dt).
  2. Eulerian finite differences (FDM): first-order upwind advection,
     central-difference diffusion, explicit time stepping.

Both are checked against cases whose exact answer is known.
This is a simplified teaching version (flat local coordinates in metres,
uniform drift, no coastline). It is NOT the production code of the platform.

Authors: Prof. Floirán Fernández Gutiérrez (ISPK, Luanda, Angola),
in co-creation with Claude (Anthropic).  License: MIT.
Requires: Python 3.9+, numpy (matplotlib optional, for the figure).
"""
import numpy as np

WIND_DRAG = 0.03       # surface drift = current + 3 % of the wind (classic rule of thumb)
D_TURB    = 10.0       # horizontal eddy diffusivity, m2/s (GNOME default for coastal ocean)


def effective_drift(current_u, current_v, wind_u, wind_v):
    """Resulting surface drift (m/s): current plus wind drag."""
    return current_u + WIND_DRAG * wind_u, current_v + WIND_DRAG * wind_v


# ----------------------------------------------------------------------------
# 1. Lagrangian particles with RK4
# ----------------------------------------------------------------------------
def velocity(x, y, t, u, v):
    """Velocity field. Uniform here; replace with a gridded current to make RK4 earn its keep."""
    return np.full_like(x, u), np.full_like(y, v)


def run_particles(u, v, D, k, sigma0, hours, n=20000, dt=900.0, seed=20260719):
    rng = np.random.default_rng(seed)               # fixed seed -> reproducible runs
    x = rng.normal(0.0, sigma0, n)
    y = rng.normal(0.0, sigma0, n)
    mass = np.full(n, 1.0 / n)
    t = 0.0
    for _ in range(int(hours * 3600 / dt)):
        k1x, k1y = velocity(x, y, t, u, v)
        k2x, k2y = velocity(x + 0.5*dt*k1x, y + 0.5*dt*k1y, t + 0.5*dt, u, v)
        k3x, k3y = velocity(x + 0.5*dt*k2x, y + 0.5*dt*k2y, t + 0.5*dt, u, v)
        k4x, k4y = velocity(x + dt*k3x, y + dt*k3y, t + dt, u, v)
        x = x + dt/6*(k1x + 2*k2x + 2*k3x + k4x)
        y = y + dt/6*(k1y + 2*k2y + 2*k3y + k4y)
        step = np.sqrt(2*D*dt)                     # random walk = diffusion
        x += step * rng.standard_normal(n)
        y += step * rng.standard_normal(n)
        mass *= np.exp(-k*dt)                      # weathering, applied exactly
        t += dt
    return moments(x, y, mass)


# ----------------------------------------------------------------------------
# 2. Eulerian finite differences (upwind + central)
# ----------------------------------------------------------------------------
def run_fdm(u, v, D, k, sigma0, hours, dx=200.0, half_width=45000.0, decay_inside=False):
    xs = np.arange(-half_width, half_width + dx, dx)
    X, Y = np.meshgrid(xs, xs, indexing="xy")
    # centre the grid on the middle of the trajectory so the slick never reaches the edges
    T = hours * 3600
    Xc, Yc = X + u*T/2, Y + v*T/2
    C = np.exp(-(Xc**2 + Yc**2) / (2*sigma0**2))
    C /= C.sum()
    # Stable time step. In 2-D the explicit upwind + central scheme needs the SUM
    #   (Cx + Cy) + 2 (Fx + Fy) <= 1,  with C = |u| dt/dx (Courant), F = D dt/dx2 (Fourier).
    # Checking each number separately (e.g. C < 0.45 and F < 0.24) is NOT enough:
    # 0.45 + 0.15 + 2(0.15 + 0.15) = 1.2 > 1 blows up. We keep a 10 % margin.
    dt = min(0.9 / ((abs(u) + abs(v))/dx + 4*D/dx**2), 900.0)
    nsteps = int(np.ceil(T/dt)); dt = T/nsteps
    decay = np.exp(-k*dt)
    for _ in range(nsteps):
        # upwind advection (the direction of the difference follows the flow)
        ax = u*(C - np.roll(C, 1, axis=1))/dx if u >= 0 else u*(np.roll(C, -1, axis=1) - C)/dx
        ay = v*(C - np.roll(C, 1, axis=0))/dx if v >= 0 else v*(np.roll(C, -1, axis=0) - C)/dx
        lap = (np.roll(C, 1, 0) + np.roll(C, -1, 0) + np.roll(C, 1, 1) + np.roll(C, -1, 1) - 4*C)/dx**2
        # transport first, THEN the exact decay factor. Writing "- k*C" inside the same
        # explicit step biases the centroid forward by 1/(1 - k dt).
        if decay_inside:   # the WRONG way, kept only to show the bias
            C = np.maximum(0.0, C + dt*(-ax - ay + D*lap - k*C))
        else:
            C = np.maximum(0.0, C + dt*(-ax - ay + D*lap)) * decay
    courant = (abs(u)*dt/dx, abs(v)*dt/dx)
    return moments(Xc.ravel(), Yc.ravel(), C.ravel()), dt, courant


# ----------------------------------------------------------------------------
# Shared, threshold-free measurement: the same function for both models
# ----------------------------------------------------------------------------
def moments(x, y, w):
    m = w.sum()
    cx, cy = (w*x).sum()/m, (w*y).sum()/m
    sx = np.sqrt((w*(x-cx)**2).sum()/m)
    sy = np.sqrt((w*(y-cy)**2).sum()/m)
    return dict(mass=m, cx=cx, cy=cy, sx=sx, sy=sy)


def numerical_diffusion(speed, dx, courant):
    """Artificial diffusion added by first-order upwind: 0.5 |u| dx (1 - Courant)."""
    return 0.5*speed*dx*(1 - courant)


if __name__ == "__main__":
    hours, sigma0, D = 24, 500.0, D_TURB
    T = hours*3600
    cases = {
        "A  pure diffusion (no drift)":  (0.0, 0.0, 0.0),
        "B  wind-driven transport + weathering": None,
        "C  transport + diffusion":      None,
    }
    uB, vB = effective_drift(0.20, 0.05, 3.0, 1.0)   # current 0.2/0.05 m/s, wind 3/1 m/s
    cases["B  wind-driven transport + weathering"] = (uB, vB, 8e-6)
    cases["C  transport + diffusion"] = (0.30, 0.10, 0.0)

    print(f"Horizon {hours} h, initial sigma {sigma0:.0f} m, D = {D} m2/s\n")
    for name, (u, v, k) in cases.items():
        p = run_particles(u, v, D, k, sigma0, hours)
        f, dt, (cu, cv) = run_fdm(u, v, D, k, sigma0, hours)
        cx_true, cy_true = u*T, v*T
        s_true = np.sqrt(sigma0**2 + 2*D*T)
        sx_pred = np.sqrt(sigma0**2 + 2*(D + numerical_diffusion(abs(u), 200.0, cu))*T)
        sy_pred = np.sqrt(sigma0**2 + 2*(D + numerical_diffusion(abs(v), 200.0, cv))*T)
        print(name)
        print(f"  exact     centroid ({cx_true/1e3:8.3f}, {cy_true/1e3:7.3f}) km   sigma {s_true:7.1f} m"
              + (f"   mass {np.exp(-k*T):.4f}" if k else ""))
        print(f"  particles centroid ({p['cx']/1e3:8.3f}, {p['cy']/1e3:7.3f}) km   sigma_x {p['sx']:7.1f}  sigma_y {p['sy']:7.1f} m"
              + (f"   mass {p['mass']:.4f}" if k else ""))
        print(f"  FDM       centroid ({f['cx']/1e3:8.3f}, {f['cy']/1e3:7.3f}) km   sigma_x {f['sx']:7.1f}  sigma_y {f['sy']:7.1f} m"
              + (f"   mass {f['mass']:.4f}" if k else ""))
        print(f"  FDM sigma predicted WITH numerical diffusion: sigma_x {sx_pred:7.1f}  sigma_y {sy_pred:7.1f} m\n")

    # Lesson 1: where you put the decay term matters (light crude, k = 2e-5 1/s)
    u, v, k = 0.30, 0.0, 2e-5
    ok, dt_ok, _  = run_fdm(u, 0.0, D, k, sigma0, 72, half_width=60000.0)
    bad, _, _     = run_fdm(u, 0.0, D, k, sigma0, 72, half_width=60000.0, decay_inside=True)
    print("Lesson 1 - decay inside the explicit step vs exact factor (72 h, 0.3 m/s, light crude)")
    print(f"  exact centroid {u*72*3600/1e3:.3f} km | exact factor {ok['cx']/1e3:.3f} km | decay inside step {bad['cx']/1e3:.3f} km\n")

    # Lesson 2: numerical diffusion shrinks with the cell size
    print("Lesson 2 - FDM sigma_x vs cell size (case C, exact 1406.4 m)")
    for dxi in (400.0, 200.0, 100.0):
        f, dt, (cu, cv) = run_fdm(0.30, 0.10, D, 0.0, sigma0, hours, dx=dxi)
        pred = np.sqrt(sigma0**2 + 2*(D + numerical_diffusion(0.30, dxi, cu))*T)
        print(f"  dx {dxi:5.0f} m  Courant {cu:.2f}  sigma_x {f['sx']:7.1f} m  (predicted {pred:7.1f} m)  mass {f['mass']:.4f}")
