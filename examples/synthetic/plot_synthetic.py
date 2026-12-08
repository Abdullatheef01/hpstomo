"""Plot true, initial and inverted velocity of the synthetic example.
Usage: python plot_synthetic.py [run_dir]   (default: current directory)"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

run = sys.argv[1] if len(sys.argv) > 1 else '.'
nz, nx, d = 181, 361, 0.01
rd = lambda f: np.fromfile(f).reshape((nz, nx), order='F')
vt, v0, v = rd(f'{run}/in_data/vel_true.bin'), rd(f'{run}/in_data/vel_in.bin'), rd(f'{run}/output_data/v_out.bin')
m = np.fromfile(f'{run}/output_data/model_out.bin').reshape((-1, 6))
ext = [0, (nx - 1) * d, (nz - 1) * d, 0]
fig, ax = plt.subplots(2, 2, figsize=(12, 6))
for a, (img, t) in zip(ax.flat[:3], [(vt, 'True velocity'), (v0, 'Initial velocity'), (v, 'hpstomo result')]):
    im = a.imshow(img, extent=ext, vmin=vt.min(), vmax=vt.max(), cmap='viridis', aspect='auto')
    a.set_title(t); a.set_xlabel('x (km)'); a.set_ylabel('z (km)'); plt.colorbar(im, ax=a, label='km/s')
a = ax[1, 1]
im = a.imshow(1e3 * (v - vt), extent=ext, vmin=-300, vmax=300, cmap='RdBu_r', aspect='auto')
a.plot(m[:, 0], m[:, 1], 'k.', ms=3)
a.set_title('Error of the result (m/s) and inverted scatterers'); a.set_xlabel('x (km)'); a.set_ylabel('z (km)')
plt.colorbar(im, ax=a, label='m/s')
plt.tight_layout()
plt.savefig(f'{run}/synthetic_result.png', dpi=120)
print(f'figure saved to {run}/synthetic_result.png')
