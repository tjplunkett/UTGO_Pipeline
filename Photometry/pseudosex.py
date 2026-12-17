
"""
pseudosex.py

Author: Thomas Plunkett

Purpose:
    Performs aperture photometry on a series of images using
    either SExtractor or Prose.

    Both extraction methods produce:
        MAG_APER_SMALL
        MAG_APER_LARGE
        MAGERR_APER_SMALL
        MAGERR_APER_LARGE

    The large aperture is used for zeropoint calibration,
    while the small aperture is used for science photometry.
"""
# Import necessary packages
from prose import Sequence, blocks, FitsManager
from calibrate_phot import *
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import argparse
import os
import subprocess as sub
from astropy.wcs.utils import pixel_to_skycoord
from astropy.io import fits

# --------------------------------------------------
# Command-line arguments
# --------------------------------------------------
parser = argparse.ArgumentParser(description='Perform source extraction on images within specified directories.')
parser.add_argument('path', help='Path to folder containing FITS files.')
parser.add_argument('depth', type=int, help='How many subfolders to search.')
parser.add_argument('ap_size', type=float, help='Science aperture radius in pixels.')
parser.add_argument('sex', type=str, help='Use SExtractor instead? (y/n)')
parser.add_argument('plot', type=str, help='Make diagnostic plots? (y/n)')
args = parser.parse_args()

# --------------------------------------------------
# Aperture configuration
# --------------------------------------------------
SCIENCE_APERTURE_RADIUS = float(args.ap_size)
LARGE_APERTURE_RADIUS = float(REFERENCE_APERTURE_RADIUS)

if SCIENCE_APERTURE_RADIUS <= 0:
    raise ValueError('Science aperture radius must be positive.')

if LARGE_APERTURE_RADIUS <= 0:
    raise ValueError('Reference aperture radius must be positive.')

# Apertures must be supplied in this order:
# 1. Small science aperture
# 2. Large reference aperture

APERTURES = [SCIENCE_APERTURE_RADIUS, LARGE_APERTURE_RADIUS]

# --------------------------------------------------
# Directory configuration
# --------------------------------------------------
target_dir = os.path.abspath(args.path)

if not os.path.isdir(target_dir):
    print("This directory doesn't exist!")
    raise SystemExit(1)

code_path = os.path.abspath('/home/obs/UTGO_Pipeline/Photometry')
config_path = os.path.join(code_path, 'config')
sex_path = os.path.join(config_path, 'default.sex')
param_path = os.path.join(config_path, 'default_Taz50.param')
output_path = os.path.join(target_dir, 'Phot_Outputs')
os.makedirs(output_path, exist_ok=True)

plot = args.plot.lower() == 'y'
use_sextractor = args.sex.lower() == 'y'

# --------------------------------------------------
# Initialise Prose
# --------------------------------------------------
fm = FitsManager(target_dir, depth=args.depth)
print(fm)
image_list = fm.to_pandas('select path from files')['path'].to_numpy()

# --------------------------------------------------
# Define detection and PSF construction
# --------------------------------------------------
detection = Sequence([
    blocks.detection.PointSourceDetection(threshold = 5),
    blocks.Cutouts(),
    blocks.MedianPSF(),
    blocks.psf.Moffat2D(),
])

data = blocks.Get(
    'fluxes',
    'errors',
    'exposure',
    'airmass',
    'annulus_sky',
    'stars_coords',
    'skycoord',
    'wcs',
    'filter'
)

# --------------------------------------------------
# Define photometry sequence
# --------------------------------------------------
photometry = Sequence([
    *detection[0:-1],
    blocks.detection.LimitStars(min=5),
    blocks.COM(),
    blocks.PhotutilsAperturePhotometry(apertures=APERTURES, r_in=12.5, r_out=20.0, scale=False),
    blocks.Peaks(),
    data,
])

# --------------------------------------------------
# Process images
# --------------------------------------------------
for j, im in enumerate(image_list):
    try:
        print(f'\nProcessing image: {os.path.basename(im)}')
        # --------------------------------------------------
        # SExtractor photometry
        # --------------------------------------------------
        if use_sextractor:
            cat_name = os.path.basename(im).replace('.fits', '.cat')
            cat_path = os.path.join(output_path, cat_name)
            fltr = fits.getval(im, 'FILTER')

            # SExtractor requires aperture diameters,
            # rather than aperture radii.
            sex_apertures = ','.join([
                str(2.0 * SCIENCE_APERTURE_RADIUS),
                str(2.0 * LARGE_APERTURE_RADIUS)
            ])

            command = ['sex',im,
                       '-c', sex_path,
                       '-PARAMETERS_NAME', param_path,
                       '-PHOT_APERTURES', sex_apertures,
                       '-CATALOG_NAME', cat_path]

            # Run SExtractor and check for errors.
            sub.run(command, check=True)

            # Read both aperture measurements.
            df = read_sex(cat_path, im)

        # --------------------------------------------------
        # Prose / Photutils photometry
        # --------------------------------------------------
        else:
            photometry.run(im)

            # Retrieve image measurements.
            sky = np.asarray(data.annulus_sky[j])
            fluxes = np.asarray(data.fluxes[j], dtype=float)
            fluxes_er = np.asarray(data.errors[j], dtype=float)
            airmass = data.airmass[j]

            if airmass is None:
                airmass = 0.0

            pos = np.asarray(data.stars_coords[j])
            WCS = data.wcs[j]
            fltr = str(data.filter[j][0])

            # Expected array shape:
            # (number of apertures, number of stars)

            if fluxes.ndim != 2 or fluxes.shape[0] != 2:
                raise ValueError(f'Expected two aperture flux arrays, got {fluxes.shape}.')

            if fluxes_er.shape != fluxes.shape:
                raise ValueError('Flux and uncertainty arrays have different shapes.')

            # Extract small and large aperture fluxes.
            flux_small = fluxes[0]
            flux_large = fluxes[1]
            flux_small_err = fluxes_er[0]
            flux_large_err = fluxes_er[1]

            # Convert fluxes into instrumental magnitudes.
            with np.errstate(divide='ignore', invalid='ignore'):
                mag_small = -2.5 * np.log10(flux_small)
                mag_large = -2.5 * np.log10(flux_large)
                mag_small_err = (2.5 / np.log(10)) * (flux_small_err / flux_small)
                mag_large_err = (2.5 / np.log(10)) * (flux_large_err / flux_large)

            # Calculate sky coordinates using WCS.
            eq_coords = pixel_to_skycoord(pos[:, 0], pos[:, 1], WCS)
            length = len(flux_small)

            if len(pos) != length:
                raise ValueError('Number of source positions does not match photometry.')

            # Construct catalogue containing both apertures.
            d = {
                'RA': eq_coords.ra.deg,
                'DEC': eq_coords.dec.deg,
                'MAG_APER_SMALL': mag_small,
                'MAG_APER_LARGE': mag_large,
                'MAGERR_APER_SMALL': mag_small_err,
                'MAGERR_APER_LARGE': mag_large_err,
                'MAG_APER': mag_small,
                'MAGERR_APER': mag_small_err,
                'BACKGROUND': np.full(length, sky),
                'X_IMAGE': pos[:, 0],
                'Y_IMAGE': pos[:, 1],
                'AIRMASS': np.full(length, airmass)
            }

            df = pd.DataFrame(d)

        # --------------------------------------------------
        # Photometric calibration
        # --------------------------------------------------
        final_df = calibrate_phot(im, df, fltr, output_path, plot)

        if final_df is None:
            raise RuntimeError('Photometric calibration failed.')

        # Record aperture configuration in FITS header.
        fits.setval(im, keyword='APER_RAD', value=float(SCIENCE_APERTURE_RADIUS))
        fits.setval(im, keyword='ZP_APRAD', value=float(LARGE_APERTURE_RADIUS))

        # --------------------------------------------------
        # Save calibrated catalogue
        # --------------------------------------------------
        file_name = (os.path.basename(im).replace('.fits', '_phot.csv'))
        output_file = os.path.join(output_path, file_name)
        final_df.to_csv(output_file, index=False)
        print(f'Successfully processed: {os.path.basename(im)}')

    except Exception as e:
        print(f'Unable to process {os.path.basename(im)}: {e}')
        continue

print('\nSource extraction completed!')
print('Zeropoints have been written to images.')

