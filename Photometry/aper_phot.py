
"""
aper_phot.py

Author: Thomas Plunkett

Purpose:

Performs aperture photometry on a series of images, in order
to obtain a light curve. This will be more prone to error
than differential photometry.

Photometric calibration:
    - Zeropoint calculated using a fixed 10-pixel reference aperture.
    - Aperture correction converts the reference zeropoint
      to the science aperture.
    - Calibration and aperture correction uncertainties
      are propagated into the final photometry.

"""
# Import necessary packages
from prose import Image, Sequence, blocks, FitsManager, Observation
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import argparse
import subprocess as sub
import os
import glob

# Constants
gain = 1.28  # e-/ADU
rn = 7.10    # e-
D = 0.12     # e/pix/sec
REFERENCE_APERTURE_RADIUS = 10.0

ZP_ar = []
ZP_er_ar = []
AP_corr_ar = []
AP_corr_er_ar = []

# Define necessary functions
def get_zeropoint(impath, ap_size):
    """
    Obtain the zeropoint and aperture correction for an image.

    The zeropoint is calculated using the fixed reference aperture,
    while the aperture correction converts this zeropoint to the
    requested science aperture.

    If the existing calibration is missing or incompatible,
    pseudosex.py is called to rederive the calibration.

    Parameters
    ----------
    impath : str
        Path to the FITS image.
    ap_size : float
        Science aperture radius in pixels.

    Returns
    -------
    zp : float
        Photometric zeropoint.
    zp_er : float
        Zeropoint uncertainty.
    ap_corr : float
        Aperture correction.
    ap_corr_er : float
        Aperture correction uncertainty.
    """

    im = Image(impath)
    im_dir = os.path.dirname(impath)

    def check_calibration(im):
        """
        Check whether the existing FITS calibration is compatible.
        """
        required_keys = ['MAG_ZP', 'ZP_ER', 'AP_CORR', 'APC_ERR', 'APER_RAD', 'ZP_APRAD']

        # Check that all calibration keywords exist
        if not all(key in im.header for key in required_keys):
            return False

        # Check science aperture
        science_match = (abs(float(im.header['APER_RAD']) - float(ap_size)) < 0.1)

        # Check reference aperture
        reference_match = (abs(float(im.header['ZP_APRAD']) - REFERENCE_APERTURE_RADIUS) < 0.1)

        return science_match and reference_match

    # Check whether existing calibration is suitable
    if not check_calibration(im):
        print('Existing zeropoint or aperture correction is missing or incompatible. Rederiving calibration!')

        # Run pseudosex using the requested science aperture
        command = ['python', 'pseudosex.py', im_dir, '0', str(ap_size), 'y', 'n']

        # Run source extraction and calibration
        sub.run(command, check=True)

        # Reload FITS image to retrieve updated header
        im = Image(impath)

        # Ensure calibration was successfully updated
        if not check_calibration(im):
            raise RuntimeError(f'Unable to obtain compatible calibration for {impath}.')

    # Retrieve calibration values
    zp = float(im.header['MAG_ZP'])
    zp_er = float(im.header['ZP_ER'])
    ap_corr = float(im.header['AP_CORR'])
    ap_corr_er = float(im.header['APC_ERR'])

    return zp, zp_er, ap_corr, ap_corr_er

def plot_lc(phot_df, fltr, ap, target_dir, phot_type):
    """
    Convenience function to make a basic plot of the light curve.
    """
    plt.close('all')
    fig, ax = plt.subplots()
    ax.errorbar(x=phot_df['JD'].values, y=phot_df['H50_{:}'.format(fltr)].values,
                yerr=phot_df['H50_{:}_ERR'.format(fltr)].values, fmt='.', color='cornflowerblue')

    ax.invert_yaxis()
    ax.set_xlabel('JD [days]', fontsize=14)
    ax.set_ylabel('Magnitude', fontsize=14)
    ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(os.path.join(target_dir, '{:}Phot_{:}_{:}_LC.png'.format(phot_type, fltr, ap)))
    plt.close(fig)

# --------------------------------------------------
# Main script
# --------------------------------------------------
if __name__ == '__main__':

    # Set up the parser
    parser = argparse.ArgumentParser(description='Perform aperture photometry on images within specified directories and output LC and other plots')

    parser.add_argument('Path', help='The path to folder containing .fits files.')
    parser.add_argument('ID', type=str, help='The target ID.')
    parser.add_argument('AutoAperture', type=str, help='Use the automatic aperture? (y/n)')
    parser.add_argument('Threshold', type=int, help='The threshold for detection (sigmas above bkg)')
    parser.add_argument('Verbose', type=str, help='Want to know whats happening? (y/n)')
    args = parser.parse_args()

    target_dir = os.path.abspath(args.Path)

    if not os.path.isdir(target_dir):
        print("This directory doesn't exist!")
        raise SystemExit(1)

    # Define path to nightly summaries
    night_sum = os.path.join(target_dir, 'Nightly_Summaries')

    # Begin the action!
    fm = FitsManager(target_dir, depth=0)
    good_ims = []

    if args.Verbose.lower() == 'y':
        print(fm)

    # --------------------------------------------------
    # Stage 1 - Build PSF model and determine median FWHM
    # --------------------------------------------------
    detect = Sequence([
        blocks.detection.PointSourceDetection(threshold=args.Threshold),
        blocks.detection.LimitStars(10),
    ])

    # If summary files exist, use those to find the median
    if os.path.isdir(night_sum):
        try:
            sum_file = glob.glob(os.path.join(night_sum, 'Summary_*'))[0]
            sum_df = pd.read_csv(sum_file)
            best_img = sum_df[sum_df['FWHM [pix]'] == sum_df['FWHM [pix]'].min()]['File'].to_list()[0]
            med_fwhm = np.median(sum_df['FWHM [pix]'])

            ref = Image(best_img)
            detect.run(ref, show_progress=False)
            ref.show()
            plt.show()

            for im in fm.all_images:
                if args.Verbose.lower() == 'y':
                    print('Working on {:}'.format(im))
                try:
                    detect.run(im, show_progress=False)
                    good_ims += [im]
                except:
                    if args.Verbose.lower() == 'y':
                        print('Failed! Moving on.')

        except:
            print('No nightly summary found... Continuing manual search for best image...')
    else:
        try:
            ref = Image(fm.all_images[0])
            # Run this and then show us the stars to pick the target
            detect.run(ref, show_progress=True)
            ref.show()
            plt.show()
        except:
            ref = Image(fm.all_images[1])
            detect.run(ref, show_progress=True)
            ref.show()
            plt.show()
            
        fwhm_data = blocks.Get("fwhm")

        get_fwhm = Sequence([
            *detect[0:-1],
            blocks.Cutouts(clean=True),
            blocks.MedianPSF(),
            blocks.psf.Moffat2D(),
            fwhm_data,
        ])

        for im in fm.all_images:
            if args.Verbose.lower() == 'y':
                print('Working on {:}'.format(im))
            try:
                get_fwhm.run(im, show_progress=False)
                good_ims += [im]
            except:
                if args.Verbose.lower() == 'y':
                    print('Failed! Moving on.')

        fwhm = np.array(fwhm_data.fwhm)
        med_fwhm = np.median(fwhm)

    if len(good_ims) == 0:
        raise RuntimeError('No suitable images available for photometry.')

    # --------------------------------------------------
    # Choose target and aperture size
    # --------------------------------------------------
    target_no = int(input('Which is the target? '))
    print('Median FWHM [pix]: ', np.round(med_fwhm, 1))

    # --------------------------------------------------
    # Stage 2 - Photometry
    # --------------------------------------------------
    phot_data = blocks.Get(
        "jd_utc",
        "fluxes",
        "errors",
        "airmass",
        "exposure"
    )

    aps = np.arange(0.5, 2, 0.1)

    if args.AutoAperture.lower() == 'n':
        ap_size = float(input('What aperture size would you like? '))
        ap_index = 0

        fixed_photometry = Sequence([
            *detect[0:-1],
            blocks.detection.LimitStars(min=10),
            blocks.Twirl(ref.stars_coords, n=20),
            blocks.Set(stars_coords=ref.stars_coords),
            blocks.AffineTransform(data=False, inverse=True),
            blocks.COM(),
            blocks.PhotutilsAperturePhotometry(apertures=np.array([ap_size]), r_in=12.5, r_out=20.0, scale=False),
            phot_data,
        ])

    auto_photometry = Sequence([
        *detect[0:-1],
        blocks.detection.LimitStars(min=10),
        blocks.Twirl(ref.stars_coords, n=20),
        blocks.Set(stars_coords=ref.stars_coords),
        blocks.AffineTransform(data=False, inverse=True),
        blocks.COM(),
        blocks.PhotutilsAperturePhotometry(apertures=aps, r_in=12.5/med_fwhm, r_out=7.5/med_fwhm, scale=med_fwhm),
        phot_data,
    ])

    filt = ref.header['FILTER']
    if args.AutoAperture.lower() == 'n':
        fixed_photometry.run(good_ims)
    else:
        auto_photometry.run(good_ims)
        
    # --------------------------------------------------
    # Retrieve photometry measurements
    # --------------------------------------------------
    time = np.array(phot_data.jd_utc)
    exp = np.array(phot_data.exposure[0].value)
    fluxes = np.array(phot_data.fluxes)
    fluxes_er = np.array(phot_data.errors)

    # --------------------------------------------------
    # Select best aperture
    # --------------------------------------------------
    if args.AutoAperture.lower() == 'y':
        ap_index = np.argmax(fluxes[0, :, target_no] / fluxes_er[0, :, target_no])
        ap_size = med_fwhm * aps[ap_index]

    airmass = np.array(phot_data.airmass)
    flux = fluxes[:, ap_index, target_no]
    flux_er = fluxes_er[:, ap_index, target_no]

    # Instrumental magnitudes
    with np.errstate(divide='ignore', invalid='ignore'):
        mag = -2.5*np.log10(flux)
        mag_er = ((2.5/np.log(10)) * (flux_er/flux))
    # --------------------------------------------------
    # Retrieve zeropoints and aperture corrections
    # --------------------------------------------------
    ZP_ar = []
    ZP_er_ar = []
    AP_corr_ar = []
    AP_corr_er_ar = []

    for im in good_ims:
        ZP, ZP_er, AP_corr, AP_corr_er = get_zeropoint(im, ap_size)
        ZP_ar.append(ZP)
        ZP_er_ar.append(ZP_er)
        AP_corr_ar.append(AP_corr)
        AP_corr_er_ar.append(AP_corr_er)

    ZP_ar = np.asarray(ZP_ar)
    ZP_er_ar = np.asarray(ZP_er_ar)
    AP_corr_ar = np.asarray(AP_corr_ar)
    AP_corr_er_ar = np.asarray(AP_corr_er_ar)

    # --------------------------------------------------
    # Apply photometric calibration
    # --------------------------------------------------
    cal_mag = (mag + ZP_ar - AP_corr_ar)
    cal_er = np.sqrt(mag_er**2 + ZP_er_ar**2 + AP_corr_er_ar**2)

    # --------------------------------------------------
    # Stage 3 - Save results and plots
    # --------------------------------------------------

    d = {
        'JD': time,
        'Flux': flux,
        'Flux_Er': flux_er,
        'Inst_Mag': mag,
        'Inst_Mag_Er': mag_er,
        'Airmass': airmass,
        'Exposure': exp,
        'MAG_ZP': ZP_ar,
        'ZP_ER': ZP_er_ar,
        'AP_CORR': AP_corr_ar,
        'APC_ERR': AP_corr_er_ar,
        'H50_'+str(filt): np.round(cal_mag, 3),
        'H50_'+str(filt)+'_ERR': np.round(cal_er, 3)
    }

    df = pd.DataFrame(d)

    # --------------------------------------------------
    # Create output folder
    # --------------------------------------------------
    output_path = os.path.join(target_dir, 'Phot_Outputs')

    if not os.path.isdir(output_path):
        os.mkdir(output_path)

    # --------------------------------------------------
    # Save catalogue and plot light curve
    # --------------------------------------------------
    file_name = (
        str(os.path.basename(target_dir))
        + '_aperphot_'
        + str(args.ID)
        + '_ap'
        + str(np.round(ap_size, 2))
        + '_t'
        + str(target_no)
        + '.csv'
    )

    df.to_csv(os.path.join(output_path, file_name), index=False)
    plot_lc(df, filt, str(np.round(ap_size, 2)), output_path, 'Aper')

    print('\nAperture photometry completed successfully.')
    print('Science aperture [pix]:', np.round(ap_size, 2))
    print('Reference aperture [pix]:', REFERENCE_APERTURE_RADIUS)
    print('Light curve saved to:', output_path)
