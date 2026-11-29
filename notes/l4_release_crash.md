# L4 + atmosphere: why the coupled runs crash (casc047_l4*, 2026-11-28)

Goal: the 0.47 deg cascade's L4 (CZ up to the photosphere, 196 cells) with
the atmosphere on top (560 cells, join at cell 196), MHD, running stably.
Every MHD attempt so far has died within ~20 min to ~1 h of model time.
This file records what each attempt showed and what is known about the
failure, so the fix is chosen from evidence.

## 1. The attempts

| run | start | died | where / how |
|---|---|---|---|
| l4atm2 | L4 conductor-top export + field-free atm | ~90 s, 138 steps | one column (44.3, -33.5): evacuated beta ~0.3 tube at the old conductor top; gas-only pressure match put a 4.5x lighter atmosphere on it; pulse rising ~15 km/s, Mach 2.5 at 1 Mm, rho = 0 |
| l4atm3 | + import_mirror_b (field continued into the atm) | (abandoned: user rejected the mirror) | |
| l4atm4 | l4top export (surface field cleared by turb_top_km) + field-free atm, k = 1 | t = 1112 s | NaN column (-35.86, 1.64) top to bottom within 8 steps, 2 cells from the 177 G vertical tube, in a grid-scale mixed-polarity cluster (B_r +92, -44, +54, -177, +88 G); before that a Mach-9 cool (4400 K) jet to 2.9 Mm over the ~190 G spot at (-44.77, 117.89); TR_max 2 -> 9.9 Mm; v_A 0.3 -> 200 km/s |
| l4atm5 | l4atm4 + PFSS of the photospheric B_r above the join | within several steps | (output not analysed) |
| l4hd -> l4hdatm | hydro only, CZ frozen below cell 168 | fine | stage 1-2 of the staged start: steady layer, quiet HD atmosphere (TR 1.98-2.04 Mm, dt 1.3 s) for 2 h |
| **l4rel** | l4hdatm's gas + casc047_l3's field in cells <= 168, B = 0 above | **t = 3810 s, step 634519** | see section 2 |

Background facts (radial-cascade notes, l4hd analysis):
- The L3 top (cell 168, -1.47 Mm): rms B_r 0.9 G, rms B_h 6.7 G, max |B_r|
  136 G (5 cells > 50 G), beta ~5000. The strong spots are straight vertical
  tubes; a conductor top keeps B_r = 0 only at the face.
- The density pumping does not create B_r (it strips B_h); vertical flux
  survives any k.
- At 0.47 deg (5.7 Mm cells) the near-surface layer does not convect in a
  resolved way: MLT carries the flux, the resolved flow there is the deep
  cells' horizontal flow (~1 km/s).

## 2. casc047_l4rel (job 3770986), what the output shows

Output: output_stampede3/casc047_l4rel (log.txt, footpoints.txt, 16
profiles; no shell dumps, no crash dump).

Timeline (log.txt; t from the release):

| t [s] | dt [s] | min rho1/rho0 (log, whole domain) | max v_A [km/s] | TR_min..max [Mm] | max v_h [km/s] |
|---|---|---|---|---|---|
| 0 | - | -0.018 | 1.1 | 1.98..2.04 | 8.2 (wind) |
| 360 | 1.14 | -0.061 | 1.1 | 1.98..2.04 | 8.6 |
| 720 | 1.29 | -0.114 | 1.1 | 1.98..2.11 | 9.0 |
| 1100 | 1.33 | -0.152 | 1.8 | 2.04 | 9.3 |
| 1480 | 1.31 | -0.182 | 8.0 | 2.04 | 9.7 |
| 1860 | 1.29 | -0.207 | 35 | 1.98..2.24 | 12.6 |
| 2240 | 1.27 | -0.230 | 51 | 1.91..2.39 | 13.7 |
| 2620 | 1.25 | -0.253 | 69 | 1.91..2.47 | 14.9 |
| 3000 | 1.25 | -0.272 | 93 | 1.91..2.72 | 17.8 |
| 3370 | 1.22 | -0.288 | 117 | 1.85..2.91 | 20.4 |
| 3780 | 1.22 | -0.302 | 160 | 1.85..3.24 | 26.1 |
| 3810 | 0.016 | -1.000 | 7.7e17 | 1.52..3.24 | NaN/Inf |

- The blow-up is SUDDEN: step 634500 looks like the steps before it
  (dt 1.215 s, nothing abnormal in the log or dt limits); 19 steps later
  dt = 0.016 s, L = +-Inf, max |B| 3e11 G, min rho1/rho0 = -1.
- Before it, three things grow steadily for the whole hour, none of them
  saturating: max v_A (1 -> 160 km/s, from ~20 min on), min rho1/rho0
  (log.txt, place unknown; -0.02 -> -0.30, from the start),
  TR_max (2.0 -> 3.2 Mm, from ~30 min on).
- The field reaches the atmosphere within 30 min (profiles, rms over the
  sphere): at 1 h rms B_r 0.8 G at the photosphere, 0.5 G at 0.4 Mm, 0.16
  G at the TR base; B_h smaller than B_r above -0.5 Mm (vertical flux).
  The layer took the CZ's horizontal flow within ~30 min (rms v_h at cell
  196: 0.17 -> 0.43 -> 0.72 km/s).
- footpoints.txt: active places in the last half hour: (-11.02, -67.27)
  with downflows to -18 km/s at 2.2-2.9 Mm and Mach 1.5 at 1.3-1.6 Mm
  (6000-7000 K); (-22.2, 130.5) with Mach 1.7 at 1.4-1.7 Mm; (-44.3,
  117.4), the l4atm4 jet site (-44.77, 117.89), with the strongest
  downflow in the last steps; lowest 1 Mm pressure at (-21.79, 132.32),
  0.77 of the mean.
- The max |v_h| growth at the outer boundary is the Coriolis force on the
  wind (l4hdatm already; 2 Omega v_r), not part of the crash.
- dt is set by the wave cap / CFL in the TR (cells 238-257) the whole time;
  the horizontal fast speed there is 75-100 km/s at the end. No dt warning
  before the blow-up.

WHERE (stderr, cz3d.e3770986, found after the first write-up): rank 353
reported "NaN in the state" for the WHOLE column (-21.56, 130.78) (Yang
patch, level 2): the first NaN cell of every one of its 20 radial blocks,
cell 1 (-200 Mm) to cell 533 (5.4 Gm) - the whole-column implicit solves
spread one bad cell over the column (as l4atm4: NaN top to bottom). The
column sits ~1 deg (2 cells) from the footpoints' max Mach site (-22.17,
130.50) / (-22.48, 130.35): Mach 1.55 -> 1.69 at 1.44 -> 1.67 Mm, T
6500-6900 K, for the last ~450 steps (~9 min) before the blow-up, rising;
and from the lowest 1 Mm pressure (-21.79, 132.32), 0.77 of the mean, for
the last ~30 min. One region: a supersonic flow at the top of the
chromosphere / base of the TR that persisted and climbed, then the column
went NaN within 19 steps.

Not known: WHICH operator ran away, and what the field there is.

## 3. Hypotheses (to be tested, not conclusions)

H1. A vertical tube reaching low beta: the ~100 G spots at the photosphere
    expand into the field-free, low-pressure chromosphere; the evacuation
    (min rho1/rho0 -> -0.3, if it is there) and v_A -> 160 km/s are that tube. The same
    site as l4atm4's jet (-44.3, 117.4) appears in footpoints.
H2. Grid-scale mixed polarity: neighbouring cells of opposite B_r at the
    photosphere (l4atm4's NaN site) give a strongly sheared low-beta field
    in the chromosphere that the scheme cannot hold (one-cell current sheet).
H3. An operator instability that needs only moderate field: field-aligned
    conduction (cond_along_b, mc limiter) where B turns horizontal at low
    beta; the radial implicit Alfven solve (si_alfven) at large v_A; GLM.
    The suddenness (19 steps from normal to NaN) favours a numerical
    instability over a physical evolution.

## 4. Diagnostic plan

1. LOCATE + BOX (runs/casc047_l4rel_dbg1.nml; the box was added once the
   column was known, code 2026-11-28): restart from the
   last restart (t = 3600 s), every step logged; new out_dir/extremes.txt
   gives each step the place (lat, lon, z, T, rho, |B|) of the min (rho -
   rho0)/rho0 below the photosphere, max v_A (-2..20 Mm), max |B| above the
   photosphere, max Mach (-2..20 Mm). 600 steps. The MLT memory is not in
   the restart: if it blows up at about the same step and place, the cause
   is deterministic.
2. NAME THE OPERATOR: rerun from the same restart with a box around the
   site (box_lat/lon_deg, box_radius_deg ~2, box_z_km -2000..10000) and
   box_fine_from ~20 steps before the blow-up: per cell and step the change
   of s1 and v_r by each operator (RK hydro + column solves, transport,
   conduction, losses + heating, diffusion, rest).
3. Then test the fix on the restart (one change at a time), e.g. depending
   on what 2 shows: cond_along_b off / limiter, si_alfven off, the
   Smagorinsky-type eta for grid-scale field, b_smooth_cells at the
   photosphere, va_cap_horizontal + va_dt_target.

## 5. Log of results

### 2026-11-29: casc047_l4rel_dbg1 (replay from t = 3600 s): CAUSE FOUND

Blew up at step 634516 (l4rel: 634519), same column (-21.56, 130.78):
deterministic. extremes.txt + box (output_stampede3/casc047_l4rel_dbg1):

- For ~330 steps max v_A sits in this column at 3 Mm and grows slowly (120
  -> 161 km/s; |B| 3.1 -> 4.0 G, rho 5e-15 slowly falling): field arriving
  in a low-density TR. Nothing else abnormal; the crash column itself is
  quiet up to the end (|v| ~2 km/s, Mach 0.25, beta ~0.12).
- From step 634509 a RADIAL GRID-SCALE MODE IN B_r ONLY, in cells 243-256
  (z 1.48-2.25 Mm, T 2.5e4-1.1e5 K: the TRAC-broadened TR): B_r with a
  ~3-cell period (e.g. step 634512: -5.8, -5.3, -3.6, -5.8, -6.4, -2.3,
  -5.6, -6.6, -2.7 G; 634514: sign flips, -16 .. +7 G), B_h smooth and
  unchanged (~1.8 G), rho unchanged; amplitude ~2x per step, then x10 per
  step (|B| 6 -> 17 -> 135-235 G -> 1e9 G, 634513-634516); v_h follows
  (Lorentz force of the oscillating B_r).
- B_r alone with a radial pattern = a growing div B: only the GLM terms
  change B_r with a radial derivative (dB_r/dt = -dpsi/dr).
- The radial GLM Courant number c_h dt/dr (c_h = c_s0/xi + v_A, 'fast';
  dt 1.216 s; dr 45-70 km) in this column: 2.50 (step 634400), 2.68
  (634480), 2.74 (634505), 3.04 (634509), 3.51 (634512). The 4-stage RK
  (U(k) = U(0) + dt R/(5-k): the RK4 polynomial for linear problems) is
  stable for an explicit centred wave up to 2 sqrt 2 = 2.83. The crossing
  coincides with the mode's onset.
- Why nothing stopped it: in the si_radial range the time step leaves out
  the radial wave speeds; with si_alfven also the radial Alfven speed; the
  wave cap uses c_s only (wave_cfl_cs_only). The GLM wave is explicit and
  in none of these. dt stayed at 1.2 s (set by c_s in the TR) while v_A in
  the TR grew with the arriving field and the falling density.
- H3 confirmed (GLM), H1 is the trigger (vertical field reaching a low-beta
  TR), H2 not involved here. l4atm4 (v_A to 200 km/s at dt ~1 s) very
  likely died the same way (not verified).

Fix (code 2026-11-29): glm_cfl_cap (real, 0 = off): c_h <= glm_cfl_cap/
(sum_d 1/dx_d dt_cell) in the psi source and the psi damping. c_h is a free
parameter of the cleaning, so capping it only slows the cleaning where it
binds; dt unchanged. Off: l4tt, l4satt, hdr bit-identical. Test run:
runs/casc047_l4rel2.nml (glm_cfl_cap = 2.0, from l4rel's last restart to
the original t_end).

Other observations from dbg1 (not the crash): min (rho - rho0)/rho0 below
the photosphere -0.28 at (-42.42, -82.73), z = -9 km, |B| 1.4 G (thermal,
not a tube); max |B| above the photosphere 46 G at (-36.33, -0.70), 54 km:
the old 136 G L3 tube, now through the photosphere.

### 2026-11-29: casc047_l4rel2 (glm_cfl_cap = 2.0): FINISHED

From l4rel's restart (t = 3400 s after the release) to t = 10800 s (3 h),
7100 steps, no crash; export written (casc047_l4rel2/state_export_*). The
GLM fix holds: the old crash column carries the strongest field in the
TR for the whole run, with v_A far above the old limit.

- The old crash column (-21.56, 130.78) is a growing vertical flux
  concentration: B_r at -1.47 Mm -43 -> -93 -> -155 G, at the photosphere
  -17 -> -50 -> -91 G, at 2 Mm -3.6 -> -22 -> -48 G (steps 634200, 637400,
  641200); the profile falls smoothly with height (an expanding,
  mostly vertical tube, B_h/B_r ~0.4, beta 3e-4 at 1.6 Mm), no grid-scale
  pattern. The chromosphere there is extended (6500 K up to 1.6 Mm, TR ~2.2
  Mm). max v_A (there, 2.5-3 Mm): 120 -> 1600 km/s, still rising ~linearly.
  B at -1.5 Mm is still below equipartition (~600 G for 1 km/s), so it can
  grow further.
- The old L3 tube (-36.33, -0.70) at the photosphere: 41 -> 122 G.
- dt 1.21 -> 0.75 s over the last ~1.5 h: the horizontal fast speed over
  the concentration (2 v_A/dx_h with v_A 1600 km/s, dx_h 5.7 Mm gives ~0.9
  s at cfl 0.5). Not an instability: a cost that grows with the field.
  The GLM cap binds strongly there (c_h <= 2 dr/dt ~160 km/s vs c_s + v_A
  ~1600 km/s): cleaning ~10x slower in that column. Global rms(div B dx)/
  rms|B| unchanged (9.2e-4 -> 9.0e-4, dominated by the deep CZ); local div
  B in the TR not measured yet.
- Global near-surface field still building (rms over the sphere): B_h at
  -1.47 Mm 10.5 -> 23 G, B_r at the photosphere 0.75 -> 1.8 G, B at 1.8
  Mm 0.1 -> 1.0 G. The L3 top had k = 2 against a wall; L4 runs k = 1
  without one, so a new near-surface balance is forming (expected).
- min (rho - rho0)/rho0 below the photosphere -0.27 -> -0.34, levelling,
  at z = -9 km in places with |B| ~1-10 G (thermal, the top cell).
- L_top 0.994 -> 1.010. Corona still cooling slowly (rms T at 5.4 Mm 0.29
  -> 0.22 MK).

Open: (1) dt keeps falling as flux concentrates (single-cell concentrations
at 5.7 Mm; v_A in the TR over them); (2) local div B where the GLM cap
binds; (3) where the near-surface field saturates.
