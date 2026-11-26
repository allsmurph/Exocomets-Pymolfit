#%%
import pandas as pd
import numpy as np
from datetime import datetime
# from utils import Task, FancyIter, cstr, Message, ccf_mask, FancyArg, Velocity
# from utils.cross_correlation_tools import cross_correlate
# #from cross_correlation_mod import cross_correlate
import matplotlib.pyplot as plt
from scipy.ndimage import binary_dilation
import glob
from pathlib import Path
from plotting_params import use_my_style
use_my_style()
# import re

# ##############################################
# #### Cross-correlate a single observation ####
# ##############################################


# ############################
# ## Testing interpolation ###
# ############################

T = 300
molec = 'SiO'
cross_sec = 1e18
cf = 0.9

#%%

tell_trans_files = glob.glob('clean_data/*/order_regions/tellurics_transmission_spec.dat')
spectra = glob.glob('clean_data/*/order_regions/tellurics_corrected_version*.dat')
print(len(tell_trans_files), len(spectra))

def interp_telluric_gaps(wl, flux, tellur_wl, tellur_trans, threshold=0.8):
    """
    Mask regions where tellurics dominate (given a threshold) and interpolate over them
    """
    trans = np.interp(wl, tellur_wl, tellur_trans, left=1.0, right=1.0)
    good = trans >= threshold
    print(f'[telluric] {(~good).mean():.1%} of pixels interpolated over')
    wl_lambda = np.median(np.diff(wl))
    wl_grid = np.arange(wl.min(), wl.max() + wl_lambda, wl_lambda)
    if (~good).mean() < 0.95:
        flux_uniform = np.interp(wl_grid, wl[good], flux[good])
        return wl_grid, flux_uniform
    else:
        return None


fig, axes = plt.subplots(4, 4, figsize=(18,16))
axes_flat = axes.ravel()

for ax, file_tell, file_data in zip(axes_flat, tell_trans_files, spectra):
    tell_trans = pd.read_csv(file_tell, delimiter=r'\s+', 
                            comment='#', names=('wavelength', 'transmission'))
    data_df = pd.read_csv(file_data, delimiter=r'\s+', 
                            comment='#', names=('wavelength', 'flux', 'err'))
    data_df = data_df.sort_values('wavelength')
    data_df['flux'] = data_df['flux'] / np.nanmedian(data_df['flux'])

    wl_uniform, flux_after_interp = interp_telluric_gaps(data_df['wavelength'], data_df['flux'],
                    tell_trans['wavelength'], tell_trans['transmission'])
    
    ax.scatter(data_df['wavelength'], data_df['flux'], s=3, label='data w/o tellurics')
    ax.scatter(tell_trans['wavelength'], tell_trans['transmission'], s=3, label='telluric transmission')
    #ax.set_xlim(5210, 5260)
    if flux_after_interp is not None:
        ax.scatter(wl_uniform, flux_after_interp, s=3, label='interpolated data')

    #ax.set_title(Path(file_tell).parent.parent)
fig.text(0.02, 0.5, 'Flux (nm)', ha='center', rotation='vertical')
fig.text(0.5, 0.02, 'Wavelength (nm)', va='center')
plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
plt.tight_layout(rect=[0.04, 0.04, 1, 1])  # leave room for the labels
plt.show()


#%%
# spectrum = pd.read_csv('/srv/nfs/alst3712/exocomet_project/clean_data/2022-04-11_M4368/order_regions/tellurics_corrected_version_0.8.3_2022-04-11_M4368_base_preprocessed.csv')
# spectrumog = pd.read_csv('/srv/nfs/alst3712/exocomet_project/clean_data/2022-04-11_M4368/order_regions/tellurics_corrected_version_0.8.3_2022-04-11_M4368_base_preprocessed_merged.csv')
# model = pd.read_csv(f'/srv/nfs/alst3712/exocomet_project/Opacity_spectra/{molec}_absorptions/{molec}_model_{T}K_1e+17_0.9cf.csv')

# # # base_chunk = '2022-04-05_M4368_2'

# spectrum_sorted = (
#     spectrum
#     #.replace([np.inf, -np.inf], np.nan)
#     #.dropna(subset=['wavelength', 'flux.deviation'])
#     .sort_values('wavelength')
#     #.drop_duplicates(subset='wavelength', keep='first')
#     #.reset_index(drop=True)
# )

# plt.plot(spectrum_sorted['wavelength'], spectrum_sorted['flux.deviation'], label='tellurics corrected spectrum')
# plt.plot(model['wavelength'], model['flux'], label=f'{molec} model')
# plt.xlim(4680, 4780)
# #plt.ylim(-4, 2)
# plt.legend()
# plt.title(f'2022-04-11_M4368 spectrum and {T} K {molec} model')
# plt.xlabel('Wavelength (nm)')
# plt.ylabel('Flux (arb. units)')
# plt.show()

#%%

''''''''''''''''''''''''
'''NEW CCF CODE!!!!!!'''
''''''''''''''''''''''''

import glob
import os
from plotting_params import use_my_style
use_my_style()
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, median_filter, uniform_filter1d

C_KMS = 299792.458

# =============================================================================
# CONFIG
# =============================================================================

OBS_FILES = sorted(glob.glob(
    '/srv/nfs/alst3712/exocomet_project/clean_data/*/order_regions/*base_preprocessed_merged.csv',
    recursive=True,
))
print(len(OBS_FILES), 'observations found')


MODEL_FILES = sorted(glob.glob(f'/srv/nfs/alst3712/exocomet_project/Opacity_spectra/{molec}_absorptions/{molec}_model*_{cross_sec}_{cf}cf.csv'))
print(MODEL_FILES)
VELOCITIES = np.arange(-300, 300.01, 0.5)   # km/s
FLUX_COL = 'flux.no_baseline'               # data column used (per chunk: '<label>.<FLUX_COL>')
USE_ERROR_COLUMN = True                     # False -> use the empirical point-to-point scatter per chunk
RESOLUTION = None                           # instrument R to broaden the model to (None = model already broadened)
CLIP_SIGMA = 5.0                            # drop positive outliers (hot pixels / cosmics) above this many sigma
EXCLUDE_KMS = 40.0                          # region around the peak excluded when estimating the empirical noise


RUN_TESTS = True                            # injection / noise tests before the real run
OUT_DIR = 'ccf_output'
MODELS_TO_PLOT = None                       # list of model file names to plot, or None -> top 3 by mean per-night S/N

TELLUR_THRESH = 0.95

# =============================================================================
# LOADING
# =============================================================================
def load_observation(path):
    from pathlib import Path
    """Read a wide 'merged' csv -> list of raw chunk dicts (one per '<label>.wavelength' column).
    Also clean up - remove nans, duplicate wavelengths, sort by wavelength."""
    my_path = Path(path)
    df = pd.read_csv(path)
    df2 = pd.read_csv(my_path.parent/'tellurics_transmission_spec.dat', comment='#', delimiter=r'\s+',
                    names=['wavelength', 'transmission'])
    print(df2)
    labels = sorted({c.rsplit('.', 1)[0] for c in df.columns if c.endswith('.wavelength')})
    print(labels)
    chunks = []
    for lab in labels:
        wl_c, fl_c, er_c = f'{lab}.wavelength', f'{lab}.{FLUX_COL}', f'{lab}.error'
        if fl_c not in df:
            continue
        cols = [wl_c, fl_c] + ([er_c] if er_c in df else [])
        d = (df[cols].replace([np.inf, -np.inf], np.nan).dropna()
            .sort_values(wl_c).drop_duplicates(subset=wl_c))
        wl_t = df2['wavelength']
        tr_c = df2['transmission']
        chunks.append(dict(
            label=lab,
            obs=lab.rsplit('_', 1)[0],           # 'date_setting' (drops the chunk number)
            wl=d[wl_c].to_numpy(float),
            flux=d[fl_c].to_numpy(float),
            err=d[er_c].to_numpy(float) if er_c in d else None,
            tell_wl = wl_t.to_numpy(float),
            tell_trans = tr_c.to_numpy(float)
        ))
    return chunks

def prepare_chunk(ch):
    """Noise estimate, outlier clipping, optional high-pass"""
    fl = ch['flux'].copy()
    dd = np.diff(fl)
    #check sigma formula 
    #take flux at every point, divide by sigma pointwise, take median of that => get rough snr at every data point
    #take median of flux/sigma for weighting. higher snr should have higher weights. be careful of negative fluxes - if snr is <0, clamp to zero
    sig = 1.4826 * np.median(np.abs(dd - np.median(dd))) / np.sqrt(2)   # robust point-to-point sigma
    if not np.isfinite(sig) or sig <= 0:
        return None
    err = ch['err']
    keep = np.isfinite(err) & (err > 0) & (fl < np.median(fl) + CLIP_SIGMA * sig)  # positive outliers only: don't clip real lines
    if keep.sum() < 50:
        return None
    corr = 0
    wl = ch['wl'][keep]
    return dict(label=ch['label'], obs=ch['obs'], wl=wl, wl_corr=wl / (1 + corr / C_KMS),
                flux=fl[keep], err=err[keep], sigma_emp=sig,
                tell_wl=ch['tell_wl'], tell_trans=ch['tell_trans'], all_wl=ch['wl'])

# def interp_telluric_gaps(wl, flux, tellur_wl, tellur_trans, threshold=TELLUR_THRESH):
#     """
#     Mask regions where tellurics dominate (given a threshold) and interpolate over them
#     """
#     trans = np.interp(wl, tellur_wl, tellur_trans, left=1.0, right=1.0)
#     good = trans >= threshold
#     print(f'[telluric] {(~good).mean():.1%} of pixels interpolated over')
#     return np.interp(wl, wl[good], flux[good])

def load_model(path):
    """-> (wavelength, feature) with absorption as negative dips around ~0."""
    m = pd.read_csv(path).replace([np.inf, -np.inf], np.nan)
    col = 'flux'
    m = m.dropna(subset=['wavelength', col]).sort_values('wavelength').drop_duplicates('wavelength')
    wl, f = m['wavelength'].to_numpy(float), m[col].to_numpy(float)
    f = f - 1

    if abs(f.max()) > abs(f.min()):
        print(f'  [warn] {os.path.basename(path)}: model looks like EMISSION (positive features dominate). '
            f'Flip its sign if you want absorption.')
    return wl, f


wl, f = load_model('Opacity_spectra/CO_absorptions/CO_model_10K_1e+17_0.9cf.csv')
print(abs(f.max()), abs(f.min()))
plt.plot(wl,f)  # test

# =============================================================================
# CORE
# =============================================================================
def chunk_ccf(wl, d, err, mw, mf, velocities=None):
    
    """
    Takes in the wavelength (wl), flux (d), and error  (err)of a single chunk,
    along with the model wavelength and flux (mw, mf).
    Return N(v), D(v) for one chunk (see module docstring)."""
    
    velocities = VELOCITIES if velocities is None else velocities
    weight = abs(np.median(d) / err)
    sw = weight.sum()
    d = d - np.sum(weight * d) / sw # subtract the weighted mean (that way, the outliers stand out)
    N = np.zeros(len(velocities))
    D = np.zeros(len(velocities))
    for i, v in enumerate(velocities):
        m = np.interp(wl, mw * (1 + v / C_KMS), mf, left=0.0, right=0.0) #slide the model to the velocity v
        m = m - np.sum(weight * m) / sw #subtract the weighted mean of the model
        N[i] = np.sum(weight * d * m) #CCF numerator: multiply the data and the model (considering again the weights) and sum up all pixels 
        D[i] = np.sum(weight * m * m) #CCF denominator: useful for comparing models - same sum but with the model itself (big D means strong lines => good model 👍)
    return N, D

def model_for_chunk(mwl, mfeat, wl):
    """Crop the model to the chunk (+ velocity margin) => for faster computations"""
    #convert the velocity range to a wavelength margin
    margin = 1.5 * np.max(np.abs(VELOCITIES)) / C_KMS + 1e-4
    mask = (mwl > wl.min() * (1 - margin)) & (mwl < wl.max() * (1 + margin))
    w, f = mwl[mask], mfeat[mask]
    if len(w) < 10:
        return None
    return w, f

def run_model(chunks, model_path, inject_v=None):
    """Per-observation (N, D) sums for one model. Optional injection."""
    mwl, mfeat = load_model(model_path)
    per_obs = {}
    n_used = 0
    for ch in chunks:
        mod = model_for_chunk(mwl, mfeat, ch['wl_corr'])
        if mod is None:
            continue
        mw, mf = mod
        d = ch['flux'].copy()
        if inject_v is not None:
            d = d + np.interp(ch['wl_corr'], mw * (1 + inject_v / C_KMS), mf, left=0.0, right=0.0)

        wl, err = ch['wl_corr'], ch['err']
        # if ch['tell_trans'] is not None:
        #     d = interp_telluric_gaps(wl, d, ch['tell_wl'], ch['tell_trans'])
        #     plt.plot(wl, d)
        N, D = chunk_ccf(wl, d, err, mw, mf)

        #this is where chunks are combined per observation (night) - the N and D arrays are summed up for all chunks of the same night
        acc = per_obs.setdefault(ch['obs'], [np.zeros(len(VELOCITIES)), np.zeros(len(VELOCITIES))])
        acc[0] += N
        acc[1] += D
        n_used += 1
    if n_used == 0:
        print(f'  [warn] no chunk overlaps with {os.path.basename(model_path)} (wavelength units?)')
    return per_obs

def combine(per_obs):
    keys = list(per_obs)
    N = sum(per_obs[k][0] for k in keys)
    D = sum(per_obs[k][1] for k in keys)
    return N, D


def summarize(N, D, v=None, exclude=None):
    v = VELOCITIES if v is None else v
    exclude = EXCLUDE_KMS if exclude is None else exclude
    ok = D > 0
    Dsafe = np.where(ok, D, 1.0)
    A = np.where(ok, N / Dsafe, np.nan)
    snr = np.where(ok, N / np.sqrt(Dsafe), np.nan)
    if not ok.any():
        return dict(v_peak=np.nan, A=np.nan, A_err=np.nan, snr_formal=np.nan, snr_emp=np.nan), A, snr
    i = np.nanargmax(snr)
    off = (np.abs(v - v[i]) > exclude) & ok
    emp = (snr[i] - np.nanmedian(snr[off])) / np.nanstd(snr[off]) if off.sum() > 10 else np.nan
    return dict(v_peak=v[i], A=A[i], A_err=1 / np.sqrt(D[i]), snr_formal=snr[i], snr_emp=emp), A, snr


# =============================================================================
# PLOTS
# =============================================================================
def plot_nights(name, per_obs, out_dir):
    keys = sorted(per_obs)                       # keys start with the date -> chronological
    settings = sorted(set(k.split('_')[-1] for k in keys)) #get settings for colors

    cmap = plt.get_cmap('Dark2')

    setting_colors = {
        setting: cmap(i % 10)
        for i, setting in enumerate(settings)
    }

    short = name.replace('', '').replace('.csv', '')

    stats = [summarize(*per_obs[k]) for k in keys]
    snr = np.array([st[2] for st in stats])
    v_peak = np.array([st[0]['v_peak'] for st in stats])

    # 1) one panel per night, each with its own y axis (S/N in units of its own empirical noise)
    n = len(keys)
    fig, axs = plt.subplots(n, 1, figsize=(11, 1.2 + 1.3 * n), sharex=True, squeeze=False)
    axs = axs[:, 0]
    norm_snr = []

    dates = [k.split('_')[0] for k in keys]
    t0 = datetime.strptime(dates[0], "%Y-%m-%d")


    for j, (ax, k, sn, vpeak, date) in enumerate(zip(axs, keys, snr, v_peak, dates)):

        bary_corrected_v = pd.read_csv(f'/srv/nfs/alst3712/exocomet_project/clean_data/{k}/velocity.txt', header=None).iloc[0, 0]
        print(bary_corrected_v)

        ipk = np.nanargmax(sn)
        sd = np.nanstd(sn[np.abs(VELOCITIES - VELOCITIES[ipk]) > EXCLUDE_KMS])
        y = sn / sd
        norm_snr.append(y)

        setting = k.split('_')[-1]
        t = datetime.strptime(date, "%Y-%m-%d")
        days_after = (t - t0).days

        color = setting_colors[setting]
        ax.plot(VELOCITIES, y, lw=1, color=color)

        ax.text(0.01, 0.95, f't = {days_after} d -- peak: {vpeak:.1f} km/s',
                transform=ax.transAxes, fontsize=10, va='top')
        ax.axvline(bary_corrected_v, color='navy', linestyle=':', lw=1.5, alpha=0.99, label='v sys')
        ax.axvline(0, color='k', linestyle='--', lw=1.5, alpha=0.99, label='model rest frame')
        ax.set_ylabel('norm S/N', fontsize=12)
        ax.set_title(f'{setting}')
    axs[0].legend(fontsize=10)
    axs[-1].set_xlabel('Velocity [km/s]')
    plt.suptitle(f'model {short}')
    fig.tight_layout()
    fig.savefig(f'{out_dir}/nights_ccf_{short}.png', dpi=150)

    # 1b) same curves on top of each other, no date labels
    # fig, ax = plt.subplots(figsize=(11, 4))
    # for j, y in enumerate(norm_snr):
    #     ax.plot(VELOCITIES, y, lw=1, alpha=0.7)
    # ax.set(xlabel='Velocity [km/s]', ylabel='norm S/N',
    #     title=f'All nights, {short}')
    # #ax.axvline(bary_corrected_v, color='navy', linestyle=':', lw=1.5, alpha=0.99, label='v sys')
    # ax.axvline(0, color='k', linestyle='--', lw=1.5, alpha=0.99, label='model rest frame')
    # ax.legend(fontsize=12)
    # ax.grid(alpha=0.3)
    # fig.tight_layout()
    # plt.ylim(0, 10)
    # fig.savefig(f'{out_dir}/nights_ccf_overlay_{short}.png', dpi=150)

#%%
# =============================================================================
# MAIN
# =============================================================================


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    raw = []
    for f in OBS_FILES:
        c = load_observation(f)
        print(f'{os.path.basename(f)}: {len(c)} chunks')
        raw += c
    chunks = [c for c in (prepare_chunk(r) for r in raw) if c is not None]
    obs_keys = sorted({c['obs'] for c in chunks})
    print(f'{len(chunks)} usable chunks in {len(obs_keys)} observations: {obs_keys}')
    if not chunks or not MODEL_FILES:
        raise SystemExit('No chunks or no models found - check paths.')

    mwl0, _ = load_model(MODEL_FILES[0])
    ratio = np.median(mwl0) / np.median(np.concatenate([c['wl'] for c in chunks]))
    if not 0.5 < ratio < 2:
        print(f'[warn] median model wavelength / data wavelength = {ratio:.3g}  -> unit mismatch (nm vs um vs AA)?')

    rows, results = [], {}
    for mp in MODEL_FILES:
        per_obs = run_model(chunks, mp)          # {night: [N(v), D(v)]}, chunks combined within a night only
        if not per_obs:
            continue
        name = os.path.basename(mp)
        results[name] = per_obs
        for k in sorted(per_obs):
            s, _, _ = summarize(*per_obs[k])
            rows.append(dict(model=name, obs=k, **s))

    table = pd.DataFrame(rows)
    table.to_csv(f'{OUT_DIR}/per_night_results.csv', index=False)
    pd.set_option('display.width', 200)
    print('\nEmpirical S/N per night (rows) and model (columns):')
    print(table.pivot(index='obs', columns='model', values='snr_emp').round(1).to_string())
    print('\nPeak velocity per night:')
    print(table.pivot(index='obs', columns='model', values='v_peak').round(1).to_string())

    # which model(s) to plot: ranking only, mean of per-night empirical S/N (nothing is combined)
    rank = table.groupby('model')['snr_emp'].mean().sort_values(ascending=False)
    print('\nModel ranking by mean per-night empirical S/N:\n', rank.round(2).to_string())
    for name in (MODELS_TO_PLOT or list(rank.index[:])):
        res = plot_nights(name, results[name], OUT_DIR)
        for k in sorted(results[name]):          # also save every night's CCF
            N, D = results[name][k]
            _, A, snr = summarize(N, D)
            pd.DataFrame({'velocity': VELOCITIES, 'A': A, 'snr': snr}).to_csv(
                f'{OUT_DIR}/ccf_{name.replace(".csv", "")}_{k}.csv', index=False)
    plt.show()


if __name__ == '__main__':
    main()
