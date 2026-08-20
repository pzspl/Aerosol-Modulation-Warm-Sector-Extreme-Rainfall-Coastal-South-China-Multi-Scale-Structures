"""Optimized: corrected Thompson Dm diagnostics (float32, minimal allocs)."""
import os, re, sys, time
import numpy as np
from netCDF4 import Dataset

Rd, Cp, P0 = 287.0, 1004.0, 100000.0
R_d_Cp = Rd / Cp
rx, ry, rxl, ryl = 150, 40, 175, 110

aerosol_list = ['MIN', '025', 'AVE', '075', 'MAX']
results = {}

for aerosol in aerosol_list:
    folder = f'E:/wrfout/aerosol{aerosol}/'
    pat = re.compile(r'wrfout_d03_2022.*')
    files = sorted([f for f in os.listdir(folder) if pat.match(f)])

    t0 = time.time()
    dm_evap, dm_cond, sw_evap, sw_cond, nw_evap, nw_cond = [], [], [], [], [], []

    for i in range(90, 145):
        nc = Dataset(folder + files[i])

        P_val  = nc.variables['P'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        PB     = nc.variables['PB'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        T_val  = nc.variables['T'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        qv     = nc.variables['QVAPOR'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        qc     = nc.variables['QCLOUD'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        qnc    = nc.variables['QNCLOUD'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        rlam   = nc.variables['RLAMC3D'][0, :, ry:ry+ryl, rx:rx+rxl].astype(np.float32)
        nc.close()

        # Temperature (Celsius)
        P_total = P_val + PB
        theta = T_val + 300.0
        T_c = theta * (P_total / P0) ** R_d_Cp - 273.15

        # Saturation mixing ratio (kg/kg)
        es = 6.112 * np.exp(17.67 * T_c / (T_c + 243.5))  # hPa
        es_Pa = es * 100.0
        stqv = 0.622 * es_Pa / (P_total - es_Pa)

        sw = stqv - qv

        # Masks
        mask_evap = (sw > 0) & (qc > 1e-6)
        mask_cond = (sw < 0)

        # Thompson: nu_c = MIN(15, NINT(1e9/nc) + 2)
        valid = qnc > 0
        nu_c = np.full_like(qnc, 2.0, dtype=np.float32)
        nu_c[valid] = np.minimum(15, np.round(1.0e9 / qnc[valid]) + 2)

        # Dm = (3 + nu_c + 0.672) * RLAMC3D  [metres]
        Dm_c = (3.672 + nu_c) * rlam

        # Masked variables
        dm_evap.append((Dm_c * mask_evap).astype(np.float32))
        dm_cond.append((Dm_c * mask_cond).astype(np.float32))
        nw_evap.append((qnc * mask_evap).astype(np.float32))
        nw_cond.append((qnc * mask_cond).astype(np.float32))

        # Saturation ratio (sw / stqv), safe division
        stqv_safe = np.where(stqv > 0, stqv, 1.0)
        sw_evap_var = np.where(mask_evap, sw / stqv_safe, 0.0).astype(np.float32)
        sw_cond_var = np.where(mask_cond, sw / stqv_safe, 0.0).astype(np.float32)
        sw_evap.append(sw_evap_var)
        sw_cond.append(sw_cond_var)

    results[aerosol] = {
        'dm_evap': np.array(dm_evap, dtype=np.float32),
        'dm_cond': np.array(dm_cond, dtype=np.float32),
        'sw_evap': np.array(sw_evap, dtype=np.float32),
        'sw_cond': np.array(sw_cond, dtype=np.float32),
        'nw_evap': np.array(nw_evap, dtype=np.float32),
        'nw_cond': np.array(nw_cond, dtype=np.float32),
    }
    print(f'{aerosol}: {len(dm_evap)} timesteps in {time.time()-t0:.1f}s')

# Stack to 5D arrays: (5, N_time, N_lev, N_y, N_x)
dm_evap_all  = np.stack([results[a]['dm_evap']  for a in aerosol_list])
dm_cond_all  = np.stack([results[a]['dm_cond']  for a in aerosol_list])
sw_evap_all  = np.stack([results[a]['sw_evap']  for a in aerosol_list])
sw_cond_all  = np.stack([results[a]['sw_cond']  for a in aerosol_list])
nw_evap_all  = np.stack([results[a]['nw_evap']  for a in aerosol_list])
nw_cond_all  = np.stack([results[a]['nw_cond']  for a in aerosol_list])

print(f'\nShapes: Dm_evap={dm_evap_all.shape}, etc.')
print(f'Dtype:  {dm_evap_all.dtype}')

# Verification
for i, name in enumerate(aerosol_list):
    dme = dm_evap_all[i, 10:30]
    dmc = dm_cond_all[i, 10:30]
    dme_nz = dme[dme > 0]
    dmc_nz = dmc[dmc > 0]
    print(f'{name}: Dm_evap(no0)={np.mean(dme_nz)*1e6:.2f}um  '
          f'Dm_cond(no0)={np.mean(dmc_nz)*1e6:.2f}um '
          f'(n_evap={len(dme_nz)}, n_cond={len(dmc_nz)})')

# Save
out_dir = r'<NPY_ROOT>\诊断'
os.makedirs(out_dir, exist_ok=True)
np.save(os.path.join(out_dir, 'aerosol_Dm_evap.npy'), dm_evap_all)
np.save(os.path.join(out_dir, 'aerosol_Dm_cond.npy'), dm_cond_all)
np.save(os.path.join(out_dir, 'aerosol_sw_evap.npy'), sw_evap_all)
np.save(os.path.join(out_dir, 'aerosol_sw_cond.npy'), sw_cond_all)
np.save(os.path.join(out_dir, 'aerosol_Nw_evap.npy'), nw_evap_all)
np.save(os.path.join(out_dir, 'aerosol_Nw_cond.npy'), nw_cond_all)
print('\nSaved.')
