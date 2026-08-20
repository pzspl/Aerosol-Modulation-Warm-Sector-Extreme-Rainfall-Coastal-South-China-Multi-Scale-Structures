"""Corrected Thompson Dm diagnostics — robust version with batching."""
import os, re, sys, time
import numpy as np
from netCDF4 import Dataset

Rd, Cp, P0 = 287.0, 1004.0, 100000.0
R_d_Cp = Rd / Cp
rx, ry, rxl, ryl = 150, 40, 175, 110

aerosol_list = ['MIN', '025', 'AVE', '075', 'MAX']

for aerosol in aerosol_list:
    folder = f'E:/wrfout/aerosol{aerosol}/'
    pat = re.compile(r'wrfout_d03_2022.*')
    files = sorted([f for f in os.listdir(folder) if pat.match(f)])

    t0 = time.time()
    shape_3d = (56, ryl, rxl)  # (levels, y, x)
    dm_evap  = np.zeros((55, *shape_3d), dtype=np.float32)
    dm_cond  = np.zeros((55, *shape_3d), dtype=np.float32)
    sw_evap_a = np.zeros((55, *shape_3d), dtype=np.float32)
    sw_cond_a = np.zeros((55, *shape_3d), dtype=np.float32)
    nw_evap  = np.zeros((55, *shape_3d), dtype=np.float32)
    nw_cond  = np.zeros((55, *shape_3d), dtype=np.float32)

    n_processed = 0
    for ii, i in enumerate(range(90, 145)):
        try:
            nc = Dataset(folder + files[i])

            P_val = nc.variables['P'][0, :, ry:ry+ryl, rx:rx+rxl]
            PB    = nc.variables['PB'][0, :, ry:ry+ryl, rx:rx+rxl]
            T_val = nc.variables['T'][0, :, ry:ry+ryl, rx:rx+rxl]
            qv    = nc.variables['QVAPOR'][0, :, ry:ry+ryl, rx:rx+rxl]
            qc    = nc.variables['QCLOUD'][0, :, ry:ry+ryl, rx:rx+rxl]
            qnc   = nc.variables['QNCLOUD'][0, :, ry:ry+ryl, rx:rx+rxl]
            rlam  = nc.variables['RLAMC3D'][0, :, ry:ry+ryl, rx:rx+rxl]
            nc.close()

            # Temperature (C)
            P_total = P_val + PB
            T_c = (T_val + 300.0) * (P_total / P0) ** R_d_Cp - 273.15

            # Saturation mixing ratio
            es = 6.112 * np.exp(17.67 * T_c / (T_c + 243.5))
            stqv = 0.622 * (es * 100.0) / (P_total - es * 100.0)

            sw = stqv - qv

            # Masks
            mask_evap = (sw > 0) & (qc > 1e-6)
            mask_cond = (sw < 0)

            # Thompson nu_c = MIN(15, NINT(1e9/nc) + 2)
            valid = qnc > 0
            nu_c = np.full_like(qnc, 2.0)
            nu_c[valid] = np.minimum(15, np.round(1.0e9 / qnc[valid]) + 2)

            # Dm = (3 + nu_c + 0.672) * RLAMC3D [m]
            Dm_c = (3.672 + nu_c) * rlam

            # Store (as float32 to save memory)
            dm_evap[ii]  = (Dm_c * mask_evap).astype(np.float32)
            dm_cond[ii]  = (Dm_c * mask_cond).astype(np.float32)
            nw_evap[ii]  = (qnc * mask_evap).astype(np.float32)
            nw_cond[ii]  = (qnc * mask_cond).astype(np.float32)

            # sw ratio: sw/stqv, safe guard
            stqv_s = np.where(stqv > 0, stqv, 1.0)
            sw_evap_a[ii] = np.where(mask_evap, sw / stqv_s, 0.0).astype(np.float32)
            sw_cond_a[ii] = np.where(mask_cond, sw / stqv_s, 0.0).astype(np.float32)

            n_processed += 1
            if (ii + 1) % 10 == 0:
                print(f'  {aerosol}: {ii+1}/55', flush=True)

        except Exception as e:
            print(f'  [{aerosol}] SKIP file {i}: {e}', flush=True)
            continue

    print(f'{aerosol}: {n_processed}/55 done in {time.time()-t0:.1f}s', flush=True)

    # Save per-aerosol files (safety: save incrementally)
    out_dir = r'<NPY_ROOT>\诊断_v2'
    os.makedirs(out_dir, exist_ok=True)
    np.save(os.path.join(out_dir, f'{aerosol}_dm_evap.npy'), dm_evap)
    np.save(os.path.join(out_dir, f'{aerosol}_dm_cond.npy'), dm_cond)
    np.save(os.path.join(out_dir, f'{aerosol}_sw_evap.npy'), sw_evap_a)
    np.save(os.path.join(out_dir, f'{aerosol}_sw_cond.npy'), sw_cond_a)
    np.save(os.path.join(out_dir, f'{aerosol}_nw_evap.npy'), nw_evap)
    np.save(os.path.join(out_dir, f'{aerosol}_nw_cond.npy'), nw_cond)

# ---- Combine into final 5D arrays -----------------------------------------
print('\nCombining...', flush=True)
out_dir = r'<NPY_ROOT>\诊断_v2'

dm_evap_all  = np.stack([np.load(f'{out_dir}/{a}_dm_evap.npy')  for a in aerosol_list])
dm_cond_all  = np.stack([np.load(f'{out_dir}/{a}_dm_cond.npy')  for a in aerosol_list])
sw_evap_all  = np.stack([np.load(f'{out_dir}/{a}_sw_evap.npy')  for a in aerosol_list])
sw_cond_all  = np.stack([np.load(f'{out_dir}/{a}_sw_cond.npy')  for a in aerosol_list])
nw_evap_all  = np.stack([np.load(f'{out_dir}/{a}_nw_evap.npy')  for a in aerosol_list])
nw_cond_all  = np.stack([np.load(f'{out_dir}/{a}_nw_cond.npy')  for a in aerosol_list])

# Save final files to the expected location
final_dir = r'<NPY_ROOT>\诊断'
os.makedirs(final_dir, exist_ok=True)
np.save(os.path.join(final_dir, 'aerosol_Dm_evap.npy'), dm_evap_all)
np.save(os.path.join(final_dir, 'aerosol_Dm_cond.npy'), dm_cond_all)
np.save(os.path.join(final_dir, 'aerosol_sw_evap.npy'), sw_evap_all)
np.save(os.path.join(final_dir, 'aerosol_sw_cond.npy'), sw_cond_all)
np.save(os.path.join(final_dir, 'aerosol_Nw_evap.npy'), nw_evap_all)
np.save(os.path.join(final_dir, 'aerosol_Nw_cond.npy'), nw_cond_all)

print(f'Final shapes: Dm_evap={dm_evap_all.shape}', flush=True)

# Verification
print('\n=== Verification (Dm in um, no-zero means) ===')
for i, name in enumerate(aerosol_list):
    dme = dm_evap_all[i, 10:30]
    dmc = dm_cond_all[i, 10:30]
    dme_nz = dme[dme > 0]
    dmc_nz = dmc[dmc > 0]
    print(f'{name}: Dm_evap={np.mean(dme_nz)*1e6:.2f}um  Dm_cond={np.mean(dmc_nz)*1e6:.2f}um')
print('Done.')
