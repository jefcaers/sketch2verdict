# -*- coding: utf-8 -*-
"""
SDF object-prior prototype  —  stages 2 & 3 of the pipeline, end to end.

  sketch params (dict)  ->  SDF object model  ->  voxel property grid
                        ->  forward gravity (gz) at surface stations  ->  profile

Demonstrated on an impact-crater geometry (Woodleigh/Tookoonooka style), but the
SDF primitives + CSG compose are generic: swap the `build_scene` body per case.
Plain numpy + matplotlib.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# 1. SDF PRIMITIVES  (signed distance; NEGATIVE inside the solid)
# ----------------------------------------------------------------------
def sdf_slab(Z, z0, z1):                       # horizontal layer z0..z1
    return np.maximum(z0 - Z, Z - z1)
def sdf_below(Z, surf):                         # half-space below a surface surf(x,y)
    return surf - Z                             # inside (Z>surf) -> negative
def sdf_sphere(X, Y, Z, c, r):                  # sphere / (scale for) ellipsoid
    return np.sqrt((X-c[0])**2 + (Y-c[1])**2 + (Z-c[2])**2) - r
def sdf_vcone(X, Y, Z, apex, base_z, r_top, r_base):
    r = np.sqrt(X**2 + Y**2)
    t = np.clip((Z-apex)/(base_z-apex), 0, 1)
    r_allow = r_top + t*(r_base-r_top)
    return np.maximum(np.maximum(r-r_allow, apex-Z), Z-base_z)
def sdf_torus(X, Y, Z, R, tube, z0):            # ring at radius R, tube radius, centre depth z0
    q = np.sqrt((np.sqrt(X**2+Y**2)-R)**2 + (Z-z0)**2)
    return q - tube
def op_union(*sdfs):        return np.minimum.reduce(sdfs)
def op_subtract(a, b):      return np.maximum(a, -b)
def op_smooth_union(a, b, k=0.5):
    h = np.clip(0.5 + 0.5*(b-a)/k, 0, 1)
    return b*(1-h) + a*h - k*h*(1-h)

# ----------------------------------------------------------------------
# 2. BUILD SCENE  (sketch params -> labelled voxel grid -> density)
#    younging / priority: later assignments override earlier ones.
# ----------------------------------------------------------------------
def build_scene(P, grid):
    """P: sketch parameters. grid: (X,Y,Z) meshgrids in km. Returns rho (g/cc)."""
    X, Y, Z = grid
    r = np.sqrt(X**2 + Y**2)

    # --- basement relief as a CSG union of SDF solids ---
    flat   = sdf_below(Z, np.full_like(Z, P["basement_z"]))          # flat basement
    # central uplift: a cone of basement pushed up to apex depth
    uplift = sdf_vcone(X, Y, Z, apex=P["uplift_apex_z"], base_z=P["basement_z"],
                       r_top=1.0, r_base=P["uplift_radius"])
    basement_sdf = op_union(flat, uplift)                            # <-- SDF union
    basement = basement_sdf < 0

    # annular low-density breccia collar (a torus in the target) -> the ring low
    breccia = (sdf_torus(X, Y, Z, R=P["ring_radius"], tube=P["ring_tube"],
                         z0=P["ring_depth"]) < 0) & (~basement)

    cover = sdf_slab(Z, 0.0, P["cover_thick"]) < 0

    # --- assign densities from the PETROPHYSICAL ranges (means here) ---
    rho = np.full(Z.shape, P["rho_target"])
    rho[basement] = P["rho_basement"]
    rho[breccia]  = P["rho_breccia"]
    rho[cover]    = P["rho_cover"]                 # cover applied last (on top)
    return rho

# ----------------------------------------------------------------------
# 3. FORWARD GRAVITY  (gz at surface stations along a profile)
# ----------------------------------------------------------------------
def forward_gz(rho, grid, spacing_km, stations_x, rho_ref_col):
    X, Y, Z = grid
    dx, dy, dz = spacing_km
    dV = (dx*1e3)*(dy*1e3)*(dz*1e3)                # m^3
    Gc = 6.674e-11
    drho = (rho - rho_ref_col) * 1000.0            # anomalous density, kg/m3
    m = drho != 0
    xf, yf, zf, df = X[m], Y[m], Z[m], drho[m]
    xf, yf, zf = xf*1e3, yf*1e3, zf*1e3            # m
    g = np.empty_like(stations_x, dtype=float)
    for i, xs in enumerate(stations_x):
        ddx, ddy, ddz = xf-xs*1e3, yf, zf          # station at (xs,0,0)
        d3 = (ddx*ddx + ddy*ddy + ddz*ddz)**1.5 + 1.0
        g[i] = Gc*np.sum(df*dV*ddz/d3) * 1e5       # mGal
    return g

# ----------------------------------------------------------------------
# demo
# ----------------------------------------------------------------------
P = dict(  # <-- these come from the STAGE-1 sketch (radii, depths, property ranges)
    basement_z=4.5, uplift_apex_z=1.7, uplift_radius=12.0,
    ring_radius=28.0, ring_tube=5.0, ring_depth=3.0, cover_thick=1.4,
    rho_target=2.45, rho_basement=2.67, rho_breccia=2.30, rho_cover=2.25,
)
xs = np.linspace(-70, 70, 141); ys = np.linspace(-70, 70, 141); zs = np.linspace(0.1, 8, 40)
X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
grid = (X, Y, Z)
rho = build_scene(P, grid)
# reference column (far corner) to isolate the structural anomaly
ref = rho[0, 0, :][None, None, :] * np.ones_like(rho)
stations = np.linspace(-70, 70, 71)
gz = forward_gz(rho, grid, (xs[1]-xs[0], ys[1]-ys[0], zs[1]-zs[0]), stations, ref)

# ---- figure: density section (y=0) + forward gravity profile ----
jy = np.argmin(np.abs(ys))
sec = rho[:, jy, :].T                              # (z, x)
fig, (a0, a1) = plt.subplots(2, 1, figsize=(9, 6.4), height_ratios=[1, 1.25],
                             gridspec_kw=dict(hspace=0.28))
a0.plot(stations, gz, color="#d1362f", lw=2.2)
a0.axhline(0, color="#bbb", lw=0.8, ls="--")
a0.set_ylabel("gz anomaly (mGal)"); a0.set_xlim(-70, 70)
a0.set_title("SDF object prior  →  forward gravity   (impact-crater demo)", fontweight="bold")
a0.annotate("central high", (0, gz.max()), textcoords="offset points", xytext=(0, 4), ha="center", color="#7a2018", fontsize=9)
im = a1.imshow(sec, extent=[-70, 70, 8, 0], aspect="auto", cmap="viridis")
a1.set_xlabel("radial distance (km)"); a1.set_ylabel("depth (km)")
a1.set_title("density model built by SDF CSG (g/cc)", fontsize=10)
cb = fig.colorbar(im, ax=a1, pad=0.01); cb.set_label("density g/cc")
fig.savefig("/tmp/pipe/sdf_forward_demo.png", dpi=150, bbox_inches="tight")
print("gz range: %.2f .. %.2f mGal" % (gz.min(), gz.max()))
print("central high at r=0: %.2f mGal ; annular low near r=28: %.2f mGal"
      % (gz[len(gz)//2], gz[np.argmin(np.abs(stations-28))]))
print("wrote /tmp/pipe/sdf_forward_demo.png")
