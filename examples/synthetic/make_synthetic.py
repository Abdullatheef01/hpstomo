"""Synthetic dataset for hpstomo, built with the stomo-adjoint Python code.

Same problem as stomo-adjoint/synthetic_problem.py: 52 events in a model with a
lateral gradient and a Gaussian anomaly, 1D initial model. Writes, in in_data/:
  vel_in.bin     initial velocity model (nz x nx, Fortran order, float64)
  vel_true.bin   true velocity model (for comparison only)
  picksfile.bin  picks (xs, zs, xr, zr, px_s, pz_s, px_r, pz_r, tsr) per event
  modelfile.bin  initial ray parameters (x0, z0, theta_s, theta_r, ts, tr) per event
and config.par. Usage: python make_synthetic.py /path/to/stomo-adjoint
"""
import os
import sys
import numpy as np
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.')
import adjointlib as adj
import synthetic_problem as sp

P = sp.build(quick=False)
setup, EV, D, EV0, w_true = P['setup'], P['EV'], P['D_obs'], P['EV0'], P['w_true']
n = P['n']
cm = adj.mirrorW2d(w_true)

picks = np.zeros((n, 9))
for i in range(n):
    x0, z0, ths, thr, ts, tr = EV[i]
    ends = []
    for th, tt in [(ths, ts), (thr, tr)]:
        r0, _ = adj.initial_state(x0, z0, th, w_true, setup.dg)
        _, rt, _ = adj.ray_tracer_rk2_t(setup.dt, tt, r0, setup.xLim, setup.zLim, w_true, setup.dg)
        ends.append(rt[-1])
    (xs, zs, pxs, pzs), (xr, zr, pxr, pzr) = ends
    # positions, slopes and time with the same noise as the Python example
    picks[i] = [D[i, 0], D[i, 1], D[i, 3], D[i, 4], D[i, 2], pzs, D[i, 5], pzr, D[i, 6]]

dx = 0.01
xg = np.arange(0, 3.6 + dx / 2, dx)
zg = np.arange(0, 1.8 + dx / 2, dx)
X, Z = np.meshgrid(xg, zg)
v_true = sp.v_true(X, Z) if hasattr(sp, 'v_true') else None
cm0 = adj.mirrorW2d(P['w_init'])
v0 = np.array([[adj.defvel(cm0, x, z, setup.dg)[0] for x in xg] for z in zg])
cmt = adj.mirrorW2d(w_true)
vt = np.array([[adj.defvel(cmt, x, z, setup.dg)[0] for x in xg] for z in zg])

os.makedirs('in_data', exist_ok=True)
v0.flatten(order='F').astype('<f8').tofile('in_data/vel_in.bin')
vt.flatten(order='F').astype('<f8').tofile('in_data/vel_true.bin')
picks.astype('<f8').tofile('in_data/picksfile.bin')
EV0.astype('<f8').tofile('in_data/modelfile.bin')
cfg = f"""npicks_r {n}
nz {len(zg)}
nx {len(xg)}
dz {dx}
dx {dx}
dg1 0.2
dg2 0.2
dt 0.002
iter_max_loc 100
iter_max_joint 200
h 0.05
lambda 1.0
sigmaX 0.01
sigmaZ 0.01
sigmaPx 0.01
sigmaPz 0.01
sigmaT 0.004
factr 1.0d+1
pgtol 1.0d-8
flag_bounded 1
v_down 1.4
v_up 4.0
t_down 0.0
t_up 4.0
theta_down 0.5
theta_up 1.5
flag_reg 2
flag_eqmodel 0
flag_loc 1
flag_joint 1
flag_debug_files 0
v0 1.5
flag_smooth_grad 0
L_z 2
L_x 2
indata_dir in_data
infile vel_in.bin
picksfile_r picksfile.bin
modelfile_r modelfile.bin
outdata_dir output_data
"""
open('config.par', 'w').write(cfg)
print(f"{n} events, velocity grid {len(zg)} x {len(xg)}")
