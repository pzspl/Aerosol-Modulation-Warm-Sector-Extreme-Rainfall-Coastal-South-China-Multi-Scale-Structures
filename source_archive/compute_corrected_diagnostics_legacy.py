"""
Recalculating evaporation/condensation zone diagnostics with the
correct Thompson microphysics Dm formula.

Key corrections vs original code:
1. Dm = (3 + nu_c + 0.672) * RLAMC3D  (RLAMC3D is INVERT slope, units: m)
   -> convert to um via *1e6
2. nu_c = MIN(15, NINT(1000e6/nc) + 2)  (Thompson eq., varies with nc)
3. Excluding zeros from masked regions when computing means is handled
   at the plotting stage (see fix in target notebook).
"""
import os, re
import numpy as np
from netCDF4 import Dataset

# ---- Constants -----------------------------------------------------------
Rd, Cp, P0 = 287.0, 1004.0, 100000.0
R_d_Cp = Rd / Cp

# ---- Domain slicing (matching original code) ------------------------------
rec_x_start = 150
rec_y_start = 40
rec_x_len   = 175
rec_y_len   = 110

sl = (slice(None),
      slice(rec_y_start, rec_y_start + rec_y_len),
      slice(rec_x_start, rec_x_start + rec_x_len))

# ---- Helpers --------------------------------------------------------------
def compute_tc(T_var, P_var, PB_var):
    """Temperature in Celsius from WRF perturbation variables."""
    theta = T_var + 300.0
    P_total = P_var + PB_var
    T_K = theta * (P_total / P0) ** R_d_Cp
    return T_K - 273.15


def compute_sat_mix_ratio(P_total, T_c):
    """Saturation mixing ratio (kg/kg) via Bolton approx."""
    es = 6.112 * np.exp(17.67 * T_c / (T_c + 243.5))  # hPa
    es_Pa = es * 100.0
    return 0.622 * es_Pa / (P_total - es_Pa)


# ---- Main computation -----------------------------------------------------
aerosol_list = ['MIN', '025', 'AVE', '075', 'MAX']

aerosol_Dm_evap = []
aerosol_Dm_cond = []
aerosol_sw_evap  = []
aerosol_sw_cond  = []
aerosol_Nw_evap  = []
aerosol_Nw_cond  = []

for aerosol in aerosol_list:
    folder_path = f'E:/wrfout/aerosol{aerosol}/'
    pattern = re.compile(r'wrfout_d03_2022.*')
    matching_files = sorted([f for f in os.listdir(folder_path)
                             if pattern.match(f)])

    print(f'Processing {aerosol} ...', end=' ', flush=True)

    Dm_evap_list, Dm_cond_list = [], []
    sw_evap_list,  sw_cond_list  = [], []
    Nw_evap_list,  Nw_cond_list  = [], []

    for i in range(90, 145):
        if (i - 90) % 10 == 0:
            print(f'{i-90}..', end='', flush=True)
        ncfile = Dataset(folder_path + matching_files[i])

        # --- 3D fields (domain-sliced) ------------------------------------
        P_HYD  = ncfile.variables['P_HYD'][0, :,    # hydrostatic pressure
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        P_val  = ncfile.variables['P'][0, :,         # perturbation pressure
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        PB     = ncfile.variables['PB'][0, :,        # base-state pressure
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        T_val  = ncfile.variables['T'][0, :,         # perturbation pot. temp.
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        qv     = ncfile.variables['QVAPOR'][0, :,
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        qc     = ncfile.variables['QCLOUD'][0, :,
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        nc_arr = ncfile.variables['QNCLOUD'][0, :,
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]
        rlam   = ncfile.variables['RLAMC3D'][0, :,   # INVERT slope (m)
                   rec_y_start:rec_y_start+rec_y_len,
                   rec_x_start:rec_x_start+rec_x_len]

        # --- Temperature & saturation --------------------------------------
        P_total = P_val + PB
        T_c = compute_tc(T_val, P_val, PB)
        stqv = compute_sat_mix_ratio(P_total, T_c)

        sw = stqv - qv          # >0 subsaturated, <0 supersaturated

        # --- Masks ---------------------------------------------------------
        sw_gt_0 = (sw > 0) & (qc > 1e-6)   # evaporation (subsaturated)
        sw_lt_0 = (sw < 0)                  # condensation (supersaturated)

        # --- Thompson mvd_c:  nu_c = MIN(15, NINT(1000e6/nc) + 2) ---------
        #   mvd_c = (3 + nu_c + 0.672) * RLAMC3D   [m]
        #   Guard nc=0 to avoid division by zero.
        nc_safe = np.where(nc_arr > 0, nc_arr, np.nan)
        nu_c = np.minimum(15, np.round(1.0e9 / nc_safe) + 2)
        nu_c = np.nan_to_num(nu_c, nan=2.0)   # fallback shape when no droplets

        Dm_c = (3.0 + nu_c + 0.672) * rlam    # metres

        # --- Masked arrays (keeping the same structure as original) --------
        Dm_evap = Dm_c * sw_gt_0
        Dm_cond = Dm_c * sw_lt_0
        sw_evap_var  = sw * sw_gt_0 / np.where(stqv > 0, stqv, np.nan)
        sw_cond_var  = sw * sw_lt_0 / np.where(stqv > 0, stqv, np.nan)
        sw_evap_var  = np.nan_to_num(sw_evap_var, nan=0.0)
        sw_cond_var  = np.nan_to_num(sw_cond_var, nan=0.0)
        Nw_evap = nc_arr * sw_gt_0
        Nw_cond = nc_arr * sw_lt_0

        Dm_evap_list.append(np.array(Dm_evap))
        Dm_cond_list.append(np.array(Dm_cond))
        sw_evap_list.append(np.array(sw_evap_var))
        sw_cond_list.append(np.array(sw_cond_var))
        Nw_evap_list.append(np.array(Nw_evap))
        Nw_cond_list.append(np.array(Nw_cond))

        ncfile.close()

    aerosol_Dm_evap.append(Dm_evap_list)
    aerosol_Dm_cond.append(Dm_cond_list)
    aerosol_sw_evap.append(sw_evap_list)
    aerosol_sw_cond.append(sw_cond_list)
    aerosol_Nw_evap.append(Nw_evap_list)
    aerosol_Nw_cond.append(Nw_cond_list)

    print(f'done ({len(Dm_evap_list)} timesteps)')

# ---- Convert to numpy arrays ----------------------------------------------
aerosol_Dm_evap = np.array(aerosol_Dm_evap, dtype=np.float32)
aerosol_Dm_cond = np.array(aerosol_Dm_cond, dtype=np.float32)
aerosol_sw_evap = np.array(aerosol_sw_evap, dtype=np.float32)
aerosol_sw_cond = np.array(aerosol_sw_cond, dtype=np.float32)
aerosol_Nw_evap = np.array(aerosol_Nw_evap, dtype=np.float32)
aerosol_Nw_cond = np.array(aerosol_Nw_cond, dtype=np.float32)

print(f'\nFinal shapes:')
print(f'  Dm_evap:  {aerosol_Dm_evap.shape}')
print(f'  Dm_cond:  {aerosol_Dm_cond.shape}')
print(f'  sw_evap:  {aerosol_sw_evap.shape}')
print(f'  sw_cond:  {aerosol_sw_cond.shape}')
print(f'  Nw_evap:  {aerosol_Nw_evap.shape}')
print(f'  Nw_cond:  {aerosol_Nw_cond.shape}')

# ---- Quick verification ---------------------------------------------------
# Compute means EXCLUDING zeros (correct physics)
for i, name in enumerate(aerosol_list):
    dme = aerosol_Dm_evap[i, 10:30]  # 21:00-05:00
    dmc = aerosol_Dm_cond[i, 10:30]
    # non-zero means
    dme_nz = dme[dme > 0]
    dmc_nz = dmc[dmc > 0]
    print(f'{name}: Dm_evap(no0)={np.mean(dme_nz)*1e6:.2f}um  '
          f'Dm_cond(no0)={np.mean(dmc_nz)*1e6:.2f}um  '
          f'(n_evap={len(dme_nz)}, n_cond={len(dmc_nz)})')

# ---- Save ------------------------------------------------------------------
out_dir = r'<NPY_ROOT>\诊断'
os.makedirs(out_dir, exist_ok=True)
np.save(os.path.join(out_dir, 'aerosol_Dm_evap.npy'), aerosol_Dm_evap)
np.save(os.path.join(out_dir, 'aerosol_Dm_cond.npy'), aerosol_Dm_cond)
np.save(os.path.join(out_dir, 'aerosol_sw_evap.npy'), aerosol_sw_evap)
np.save(os.path.join(out_dir, 'aerosol_sw_cond.npy'), aerosol_sw_cond)
np.save(os.path.join(out_dir, 'aerosol_Nw_evap.npy'), aerosol_Nw_evap)
np.save(os.path.join(out_dir, 'aerosol_Nw_cond.npy'), aerosol_Nw_cond)
print('\nAll .npy files saved.')
