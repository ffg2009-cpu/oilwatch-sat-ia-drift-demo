# make_figure.py
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from drift_models_demo import run_fdm, D_TURB
u, v, D, s0, h = 0.30, 0.10, D_TURB, 500.0, 24
T = h*3600
rng = np.random.default_rng(20260719)
n = 4000
x = rng.normal(0, s0, n) + u*T + rng.normal(0, np.sqrt(2*D*T), n)  # exact solution of particles for uniform drift
y = rng.normal(0, s0, n) + v*T + rng.normal(0, np.sqrt(2*D*T), n)
fig, ax = plt.subplots(figsize=(7, 4.2), dpi=150)
ax.scatter(x/1e3, y/1e3, s=1.5, alpha=.35, color="#1f77b4", label="Particles (Lagrangian model, n = 4000)")
for dx, col in ((400., "#d62728"), (100., "#ff7f0e")):
    f, dt, cr = run_fdm(u, v, D, 0., s0, h, dx=dx)
    th = np.linspace(0, 2*np.pi, 200)
    ax.plot((f["cx"] + 2*f["sx"]*np.cos(th))/1e3, (f["cy"] + 2*f["sy"]*np.sin(th))/1e3, color=col, lw=2,
            label=f"FDM 2σ ellipse, cell {dx:.0f} m")
s = np.sqrt(s0**2 + 2*D*T)
ax.plot((u*T + 2*s*np.cos(th))/1e3, (v*T + 2*s*np.sin(th))/1e3, "k--", lw=1.5, label="Exact 2σ circle")
ax.plot(0, 0, "k^", ms=8, label="Initial position")
ax.annotate("", xy=(u*T/1e3, v*T/1e3), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="gray"))
ax.set_xlabel("East (km)"); ax.set_ylabel("North (km)"); ax.set_aspect("equal")
ax.set_xlim(-2, 33); ax.set_ylim(-2, 15)
ax.legend(loc="upper left", fontsize=8, frameon=True)
ax.grid(alpha=.3)
plt.tight_layout(); plt.savefig("figure_numerical_diffusion.png")
