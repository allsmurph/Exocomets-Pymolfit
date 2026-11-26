#%%
import os
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
import pymolfit
from pymolfit import Spectrum, correct, select_telluric_regions, AdvancedOptions, Observation
#from plotting_params import use_my_style
import time
#use_my_style()
from joblib import Parallel, delayed
pymolfit_version = pymolfit.__version__
print(pymolfit_version)

start_time = time.time()

# grab the file from one locatio
# n...
#FILE = Path(
#    "/srv/local/anba6163/Clean_Data/2022-04-05_M4368/extr/cr2res_obs_nodding_extracted_combined.fits"
#)

ans = input('Are you reducing M band data? (y/n):').strip().lower()
M_data = ans in ('y', 'yes', 'YES', 'true', 'True')

observations = []

if M_data:
    base_dir = Path("/srv/local/anba6163/Clean_Data/")

    fits_files = sorted(
        file for file in base_dir.rglob("cr2res_obs_nodding_extracted_combined.fits")
        if "old" not in file.parts)

    for file in fits_files:
        date_dir = file.parent.parent.name

        if "L" in date_dir:
            #print(f"Skipping {date_dir}: we don't care about L-band observations")
            continue

        region_dir = (
            Path("/srv/nfs/alst3712/exocomet_project/clean_data")
            / date_dir
        )
        region_dir.mkdir(parents=True, exist_ok=True)

        observations.append((file, region_dir))

    print(f"Found {len(observations)} observations")
    print(observations)

else:
    base_dir = Path("/srv/nfs/alst3712/exocomet_project/clean_data/")

    #path we neee: /srv/nfs/alst3712/exocomet_project/clean_data/2025-09-30_K2192/star.dat
    stellar_spectra = sorted(file for file in base_dir.rglob("star.dat"))
    print(stellar_spectra)
    for file in stellar_spectra:
        date_dir = file.parent.name

        observations.append(file)

    print(f"Found {len(observations)} observations")
    print(observations)
        
# %%
########################## FOR KHJ BAND DATA ##################################

def read_KHJ_spectra(path):
    spectrum = pd.read_csv(path, delimiter=r'\s+', names=['wavelength', 'flux', 'error'])
    wl_col = spectrum['wavelength']
    flux_col = spectrum['flux']
    
    wl_sep = np.diff(wl_col)
    med_wl_sep = np.median(wl_sep)
    print(med_wl_sep)
    gap_indices = np.where(wl_sep > 100*med_wl_sep)[0]
    split_points = gap_indices + 1 #the split point is the one before the split

    wl_chunks = np.split(wl_col, split_points)
    # same for flux:
    flux_chunks = np.split(flux_col, split_points)
    err_chunks = np.split(spectrum['error'], split_points)

    # for chunk1, chunk2 in zip(wl_chunks, flux_chunks):
    #     plt.plot(chunk1[50:], chunk2[50:])
    # plt.show()
    return wl_chunks, flux_chunks, err_chunks

for obs in observations:
    read_KHJ_spectra(obs)
#%%

def perform_tell_correction_KHJ(file):


    date_dir = file.parent.name
    output_dir = (Path("/srv/nfs/alst3712/exocomet_project/clean_data")
                    / date_dir)
    
    header = pd.read_csv(output_dir/'header.csv')

    output_file = output_dir / f"tellurics_corrected_version_{pymolfit_version}_{file.parent.name}_base.dat"

    telluric_transmission_output = output_dir / f"tellurics_transmission_spec.dat"

    wl_chunks, flux_chunks, err_chunks = read_KHJ_spectra(file)

    corrected_orders = []
    transmission_orders = []
    n_orders = len(wl_chunks)

    science = header[header['DPR.CATG'] == 'SCIENCE']
    h = science.iloc[0]  # first exposure; airmass won't change much across the OB


    # Paranal coordinates for CRIRES+ (VLT)
    obs = Observation(
        time=h['DATE-OBS'],                        # ISO string, fine as-is
        latitude_deg=-24.6272,                     # VLT Paranal
        longitude_deg=-70.4045,
        altitude_m=2635.0,
        airmass=science['TEL.AIRM.START'].mean(),  # or just h['TEL.AIRM.START']
        target_ra_deg=h['RA'],                     # 86.82...
        target_dec_deg=h['DEC'],                   # -51.06...
        pwv_mm=h['OBS.WATERVAPOUR'],               # you have this — 1.3–1.39 mm
        wavelength_frame='observatory')
    
    for i, (wl, spec, err) in enumerate(zip(wl_chunks, flux_chunks, err_chunks)):
        print(f"working on order {i} of {n_orders} ({date_dir})")
        try:
            spectrum = Spectrum(wavelength = wl,
                                flux = spec,
                                uncertainty = err,
                                wavelength_unit='nm',
                                wavelength_medium='vacuum',
                                observation=obs)


            result = correct(
                input_path = spectrum,
                wavelength_medium='vacuum',
                wavelength_unit='nm')   

        except Exception as exc:
                print(
                    f"FAILED: "
                    f"file={date_dir}, order={wl}, "
                    f"error={type(exc).__name__}: {exc}",
                    flush=True,
                )
                continue


        corrected = result.corrected.to_unit("nm")
        transmission_spectrum = result.transmission

        #there is no wavelength column, hopefully I can assume it's the same?!
        transmission_orders.append(np.column_stack((
                            corrected.wavelength,
                            transmission_spectrum)))                
        
        corrected_orders.append(np.column_stack((
                            corrected.wavelength,
                            corrected.flux,
                            corrected.uncertainty)))

    corrected_data = np.vstack(corrected_orders)
    trans_data = np.vstack(transmission_orders)

    with open(output_file, "w") as f:
        f.write("# wavelength flux error\n")
        for wavelength, flux, error in corrected_data:
                    f.write(f"{wavelength:.10f} {flux:.10e} {error:.10e}\n")

    with open(telluric_transmission_output, "w") as f:
        f.write("# wavelength transmission\n")
        for wavelength, transmission in trans_data:
            f.write(f"{wavelength:.10f} {transmission:.10e}\n")

    print(f"Saved corrected spectrum to {output_file}")

    return f'Success! {date_dir} completed'


#%%
################### FOR M BAND DATA WITH MULTIPLE ORDERS  ###################################
#for 1 file, you can do the following to correct all orders in one go:
def load_all_orders(path):
    orders = {}
    with fits.open(path) as hdus:
        for chip, hdu in enumerate(hdus[1:], 1): #for each of the three chips...
            for name in hdu.columns.names:
                if name.endswith("_WL"):
                    #for each of the 5/6 orders...
                    order = name.removesuffix("_WL")
                    orders[f"chip_{chip}_{order}"] = Spectrum(
                        wavelength=hdu.data[name][40:-40], # remove edges, values from trial and error
                        flux=hdu.data[f"{order}_SPEC"][40:-40],
                        uncertainty=hdu.data[f"{order}_ERR"][40:-40],
                        #group_id=np.zeros(hdu.data[name].size, dtype=int),
                        wavelength_unit="nm",
                        wavelength_medium="vacuum",
                        meta={"source": str(path)},
                    )

    return orders

def process_file(FILE, DIR, start_pixel, end_pixel):
    date_dir = FILE.parent.parent.name
    corrected_orders = []
    transmission_orders = []

    DIR.mkdir(exist_ok=True)

    output_file = DIR / f"tellurics_corrected_version_{pymolfit_version}_{FILE.parent.parent.name}_base.dat"

    temp_file = output_file.with_suffix(".dat.tmp")
    telluric_transmission_output = DIR / f"tellurics_transmission_spec.dat"

    # if output_file.exists() and os.access(output_file, os.R_OK):
    #     print(f"Corrected spectrum already exists at {output_file}. Skipping correction.")
    #     return "output exists"

    #for index, (name, spectrum) in enumerate(orders.items(), 1):
    with fits.open(FILE) as hdus:
        for chip, hdu in enumerate(hdus[1:], 1):
            wl_columns = []
            spec_columns = []
            err_columns = []
            for name in hdu.columns.names:
                if name.endswith("_WL"):
                    wl_columns.append(name)
                elif name.endswith("_SPEC"):
                    spec_columns.append(name)
                elif name.endswith("_ERR"):
                    err_columns.append(name)

            for wl, spec, err in zip(wl_columns[:], spec_columns[:], err_columns[:]):
                print(f"working on chip {chip}/{len(hdus[1:])}, order {wl.removesuffix("_01_WL")} ({date_dir})")
                try:
                    result = correct(
                        input_path=FILE,
                        hdu=chip,
                        wavelength_col=wl,
                        flux_col=spec,
                        uncertainty_col= err,
                        wavelength_medium='vacuum',
                        wavelength_unit='nm',
                        #advanced=AdvancedOptions(segment_size=0.01)
                        #min_transmission=0.1,
                        #advanced = AdvancedOptions(wavelength_shift_bounds=(-0.2, 0.2)),
                        #region_file=region_file, 
                        #auto_segment=True, #``True`` separates FITS orders/detectors and wavelength discontinuities into physical groups, then divides wide groups into bounded radiative-transfer chunks. Molecular columns remain global, continuum coefficients remain local to numerical chunks, and automatic wavelength polynomials are shared across every chunk from the same physical group. ``False`` fits the input as one segment and may exceed grid limits.
                        #segment_size=0.01, # in microns, maximum numerical radiative-transfer chunk width in microns
                        #continuum_order=2, #
                        #solve_continuum_linear=True, #`True`` always selects this stable profiled approach, while ``False`` includes continuum coefficients in the nonlinear parameter vector
                        ##loss="soft_l1", # soft_l1 is standard in new version; Controls how residuals influence the fit. ``linear`` is ordinary squared-residual least squares and is the statistically preferred default for a clean, well-masked spectrum with reliable uncertainties. ``soft_l1`` is usually appropriate for a mostly clean spectrum containing a limited number of cosmic rays, bad pixels, or unmasked spectral features because it reduces their influence without ignoring normal residuals. ``huber`` is another moderate robust loss, while ``cauchy`` and ``arctan`` suppress large outliers more strongly. Robust loss cannot repair generally poor calibration, wavelength misalignment, incorrect uncertainties, or an unsuitable atmospheric model.
                        #f_scale=1.0, #Residual scale separating normal points from downweighted outliers for robust losses;
                        #fit_wavelength_shift=False, #i.e., fit all the regions the same. This one is false so the next one can be true
                        #fit_segment_wavelength_polynomial=True, # ``True`` fits one wavelength-correction polynomial per detected physical order/detector group and shares it across that group's numerical chunks; use this when line residuals show within-order wavelength distortion, and do not combine it with global or constant per-group wavelength fitting.
                        #segment_wavelength_polynomial_order=2, #Degree of each physical-group wavelength polynomial
                        #wavelength_shift_bounds=(-0.0002, 0.0002),  # Microns: +/-0.2 nm. ``None`` uses ``(-3, 3)`` detector pixels for automatic model selection or the legacy micron bounds for explicit wavelength models; supplied values are pixels in automatic mode and microns in explicit mode.
                        #lsf_sigma_pixels="auto", #
                        #fit_lsf_sigma=True, # ``"auto"`` refines an automatically estimated ``lsf_sigma_pixels`` when telluric lines are available but keeps an explicitly numeric sigma fixed; ``True`` always fits Gaussian sigma and ``False`` always keeps the resolved value fixed.
                        #high_resolution_grid=True, # ``True`` computes, convolves, and rebins an oversampled internal model; ``False`` evaluates directly at observed samples.
                        #high_resolution_oversampling=5, #Approximate internal samples per observed pixel when ``high_resolution_grid=True``.
                        #min_transmission=0.1,  # Leave near-opaque absorption uncorrected (NaN).
                    )   

                except Exception as exc:
                        print(
                            f"FAILED: "
                            f"file={date_dir}, order={wl}, "
                            f"error={type(exc).__name__}: {exc}",
                            flush=True,
                        )
                        continue

                corrected = result.corrected.to_unit("nm")
                transmission_spectrum = result.transmission

                #there is no wavelength column, hopefully I can assume it's the same?!
                transmission_orders.append(np.column_stack((
                                    corrected.wavelength[start_pixel:end_pixel],
                                    transmission_spectrum[start_pixel:end_pixel])))                
                
                corrected_orders.append(np.column_stack((
                                    corrected.wavelength[start_pixel:end_pixel],
                                    corrected.flux[start_pixel:end_pixel],
                                    corrected.uncertainty[start_pixel:end_pixel])))

    corrected_data = np.vstack(corrected_orders)
    trans_data = np.vstack(transmission_orders)

    with open(temp_file, "w") as f:
        f.write("# wavelength flux error\n")
        for wavelength, flux, error in corrected_data:
                    f.write(f"{wavelength:.10f} {flux:.10e} {error:.10e}\n")

    os.replace(temp_file, output_file)

    with open(telluric_transmission_output, "w") as f:
        f.write("# wavelength transmission\n")
        for wavelength, transmission in trans_data:
            f.write(f"{wavelength:.10f} {transmission:.10e}\n")

    print(f"Saved corrected spectrum to {output_file}")

    return f'Success! {date_dir} completed'

#%%
################################### RUN THE TELLURIC CORRECTIONS #########################################

n_jobs = len(observations)

if __name__ == '__main__':

    if observations and M_data:
        results = Parallel(n_jobs = n_jobs)(delayed(process_file)(FILE, DIR, 40, -40) for FILE, DIR in observations[:])

    elif observations and not M_data:
        results = Parallel(n_jobs=n_jobs)(delayed(perform_tell_correction_KHJ)(obs) for obs in observations)
    print(
        f"\nTotal time taken: "
        f"{(time.time() - start_time) / 60:.2f} minutes"
    )



