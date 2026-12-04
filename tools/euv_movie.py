#!/usr/bin/env python3
"""Simple EUV movies from a run's euv_*.bin frames (euv_dt > 0).

Each channel has a fixed log range (1st-99.9th percentile of the last frame),
so brightening shows. Writes out_dir/movie/<name>.mp4 and .gif (ffmpeg needed)
and the PNG frames in out_dir/movie/<name>/. Views follow the euv_lon_deg /
euv_lat_deg order of casc047_seed2b_hb (lon 0, 90, 180, 270, N pole, S pole);
edit `movies` and `vname` for other view sets.

Usage: euv_movie.py <out_dir>
"""
import sys, glob, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from euv_plot import read, cmap
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
run = sys.argv[1]; out = os.path.join(run, 'movie'); os.makedirs(out, exist_ok=True)
fs = sorted(glob.glob(os.path.join(run, 'euv_*.bin')))
D = [read(f) for f in fs]; t0 = D[0]['t']; ch = list(D[0]['ch']); fov = D[0]['fov']
th = np.linspace(0, 2*np.pi, 400)
vname = ['lon 0', 'lon 90', 'lon 180', 'lon 270', 'north pole', 'south pole']
def rng(v, c):
    im = D[-1]['img'][v, ch.index(c)]; p = im[im > 0]
    return np.percentile(p, 1), np.percentile(p, 99.9)
movies = {
    'euv_lon0_4ch': [(0, c) for c in (171, 193, 211, 94)],
    'euv_193_4views': [(v, 193) for v in range(4)],
    'euv_211_poles': [(4, 211), (5, 211), (0, 211)],
}
for name, panels in movies.items():
    R = [rng(v, c) for v, c in panels]
    fdir = os.path.join(out, name); os.makedirs(fdir, exist_ok=True)
    for n, d in enumerate(D):
        fig, axs = plt.subplots(1, len(panels), figsize=(3.6*len(panels), 4.0), facecolor='black')
        for ax, (v, c), (lo, hi) in zip(axs, panels, R):
            ax.imshow(np.maximum(d['img'][v, ch.index(c)], lo), origin='lower', extent=[-fov, fov, -fov, fov],
                      cmap=cmap(c), norm=LogNorm(lo, hi))
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(f'AIA {c} A   {vname[v]}', color='white', fontsize=10)
        fig.suptitle(f't = {d["t"] - t0:6.0f} s since the first frame',
                     color='white', fontsize=11)
        fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(os.path.join(fdir, f'f{n:03d}.png'), dpi=100, facecolor='black'); plt.close(fig)
    # 1.5 frames/s, the last frame held 2 s; even size for H.264
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '1.5', '-i', os.path.join(fdir, 'f%03d.png'),
                    '-vf', 'scale=trunc(iw/2)*2:trunc(ih/2)*2,tpad=stop_mode=clone:stop_duration=2',
                    '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-r', '30', os.path.join(out, name + '.mp4')], check=True)
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '1.5', '-i', os.path.join(fdir, 'f%03d.png'),
                    '-vf', 'scale=900:-1:flags=lanczos', os.path.join(out, name + '.gif')], check=True)
    print('wrote', name, len(D), 'frames')
