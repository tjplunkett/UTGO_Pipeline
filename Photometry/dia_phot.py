"""
dia_phot.py 

Perform image subtraction photometry using AstroAlign, OIS and PhotUtils packages on H50 images (now in parallel!)

Author: Tom Plunkett

Date: Wed 9 Oct 2024

Organisation: UTAS

# To do - Global masks for variable stars, iteration to select reference frames

"""
# Import necessary package
from prose import Image, Sequence, blocks
import glob
import numpy as np
import argparse
import os
import astroalign as aa
from astropy.io import fits
from astropy.time import Time
from astropy import wcs
from astropy.wcs.utils import pixel_to_skycoord
from astropy.visualization import LinearStretch, ZScaleInterval, ImageNormalize
from astropy.stats import sigma_clipped_stats
import sep
from ois import optimal_system, eval_adpative_kernel
from scipy import ndimage
from photutils.aperture import CircularAnnulus, CircularAperture, ApertureStats, aperture_photometry
from photutils.centroids import centroid_sources, centroid_com
import pandas as pd
import matplotlib.pyplot as plt
import time
import datetime
import multiprocessing as mp
from multiprocessing import Pool
from calibrate_phot import *
import subprocess as sub

# Get some paths
code_path = os.path.abspath('/home/obs/UTGO_Pipeline/Photometry')
config_path = os.path.join(code_path, 'config')
sex_path = os.path.join(config_path, 'default.sex')
param_path = os.path.join(config_path, 'default_Taz50.param')

# Let's define any necessary functions

def find_ref(target_dir, norm_ims):
    """ 
    Finds the best reference image (or images) to use
    
    params:
    
    target_dir - The path to the directory with fits files
    
    returns:
    
    best_im - Path to the best image
    best_df - The best night of data in dataframe
    """
    night_dir = os.path.join(target_dir, 'Nightly_Summaries')
    if os.path.isdir(night_dir):
        sum_files = glob.glob(os.path.join(night_dir,'Summary_*.csv'))
        
        for i in range(0, len(sum_files)):
            df = pd.read_csv(sum_files[i])
            df = df.sort_values(['Bkg [adu/s]', 'FWHM [pix]']).reset_index()
            temp = df[df.index == 0]
            
            # Write FWHM/Bkg data to header
            for fl in df.File:
                fwhm = float(df[df.File == fl]['FWHM [pix]'].to_list()[0])
                bkg = float(df[df.File == fl]['Bkg [adu/s]'].to_list()[0])
                quality = 10*(1/fwhm)*(1/(bkg**2))
                
                new_fl = os.path.join(target_dir, os.path.basename(fl))
                fits.setval(new_fl, keyword = 'FWHM', value = fwhm, after = 'SEEING')
                fits.setval(new_fl, keyword = 'Bkg', value = bkg, after = 'SEEING')
                fits.setval(new_fl, keyword = 'QUALITY', after = 'SEEING', value = quality)
    
            if i == 0:
                best_im = temp
                best_df = df
            if float(temp['FWHM [pix]'][0]) < float(best_im['FWHM [pix]'][0]):
                best_im = temp
                best_df = df 
            
        best_im = os.path.join(target_dir, os.path.basename(best_im['File'][0]))
    else:
        print('Unable to find summary files... Manual mode engaged!')
        fl_choice = str(input('Please enter your desired reference frame (name only): '))
        best_im = os.path.join(target_dir,fl_choice)
        best_df = pd.DataFrame()
    
    return best_im, best_df

def make_stack(target_dir, best_df, best_im, n_ims): 
    """ 
    Finds the best reference image (or images) to use
    
    params:
    
    target_dir - The path to the directory with fits files
    
    best_df - The best night summary data in dataframe

    best_im - Astrometric reference (lowest FWHM/bkg)

    n_ims - The desired (upper limit) number of images to stack
    
    returns:
    
    Path to the reference frame file
    """
    print(best_df)
    best_im = os.path.join(target_dir, os.path.basename(best_im))
    exp_list = []
    best_files = []
    data_list = []
    bkg_values = []

    # Select images to include, choosing only matching exposure times (most common)
    if len(best_df) > 0 and len(best_df) > n_ims:
        best_list = best_df['File'][0:int(n_ims)].to_list()
    elif len(best_df) > 0:
        best_list = best_df['File'].to_list()
        
    for file in best_list:
        exp_list += [float(fits.getval(file, 'EXPTIME'))]

    exp_list = np.array(exp_list)
    unique_exp, counts = np.unique(exp_list, return_counts = True)
    best_exp = unique_exp[np.argmax(counts)]
    best_files = [fname for fname, exptime in zip(best_list, exp_list) if exptime == best_exp]

    # Write the files to be used for the reference to an ascii file
    ref_file = os.path.join(target_dir, 'ref_list')
    with open(ref_file, "w", encoding="ascii") as f:
        for filename in best_files:
            f.write(f"{filename}\n")

    # --- Load images, subtract background ---
    for im in best_files:
        new_fl = os.path.join(target_dir, os.path.basename(im))
        reg_file = new_fl.replace('.fits', '_reg.fits')

        img = fits.getdata(reg_file).astype(float)
        hdr = fits.getheader(reg_file)

        # Background subtraction
        bkg = sep.Background(img)
        img_sub = img - bkg.back()
        bkg_values.append(np.median(bkg.back()))
        data_list.append(img_sub)
    
    master_data = np.median(data_list, axis=0)

    # Re-add the median background
    global_bkg = np.median(bkg_values)
    master_data = master_data + global_bkg

    # --- Output to FITS ---
    master_header = fits.getheader(best_im.replace('.fits','_reg.fits'))
    master_header['STACK'] = f"Median stack of {len(best_files)} images"
    master_header['BKGADD'] = (global_bkg, "Median background added back")

    out_path = os.path.join(target_dir, 'ref.fits')
    fits.writeto(out_path, master_data, master_header, overwrite=True)

    return out_path

def get_date(im):
    """
    Get the date of an image from its header
    
    params:
    
    im - The name of the image
    
    return: 
    date - The string in ddmmyy format
    """
    localtime = fits.getval(im, 'LOCALTIM')
    date = localtime.split(' ')[0]
    return date.replace('/','')
           
def onclick(event):
    """
    Event handler for selecting star on image
    """
    global ix, iy 
    if event.dblclick:
        if event.xdata != None and event.ydata != None:
            ix, iy = event.xdata, event.ydata
            
def on_esc(event):
    """
    Event handler for selecting comps
    """
    if event.key == 'x' or event.key == 'escape':
        fig.canvas.mpl_disconnect(binding_id)
        plt.close('all')
                       
def register_ims_aa(im_list, ref_im, x, y, size, verbose):
    """
    Register images to the same pixel coordinate grid using AstroAlign,
    then crop to a square subframe centred on the target.

    Parameters:
    im_list - List of image paths
    ref_im - Reference image
    x, y - Target coordinates on the original reference image
    size - Desired square subframe size in pixels
    verbose - Print progress (y/n)
    """

    # Convert to integers for slicing
    x_int = int(x)
    y_int = int(y)

    # Calculate subframe boundaries
    half_size = size // 2
    x_min = x_int - half_size
    x_max = x_min + size
    y_min = y_int - half_size
    y_max = y_min + size

    # Load in the reference frame data
    ref_data = fits.getdata(ref_im).astype(float)
    ref_header = fits.getheader(ref_im)
    ref_wcs = wcs.WCS(ref_header)

    # Check that the requested subframe fits inside the reference image
    ny, nx = ref_data.shape
    if x_min < 0 or y_min < 0 or x_max > nx or y_max > ny:
        raise ValueError(
            f"Requested {size}x{size} subframe centred at "
            f"({x_int}, {y_int}) extends beyond the reference image "
            f"boundaries ({nx}, {ny})."
        )

    ref_mask = ref_data > 30000
    ref_mask = ndimage.binary_dilation(ref_mask, iterations=10)
    masked_ref = np.ma.masked_array(ref_data, ref_mask)

    # Iterate through frames in list and register
    for im in im_list:
        if verbose == 'y' or verbose == 'Y':
            print('Working on frame: {:} \n'.format(im))

        # Get the header information and data from current image
        im_header = fits.getheader(im)
        source = fits.getdata(im).astype(float)
        source_wcs = wcs.WCS(im_header)

        # Check image dimensions
        if source.shape != ref_data.shape:
            print('Image dimensions do not match reference: {:}. Skipping!\n'.format(im))
            continue

        source_mask = source > 30000
        source_mask = ndimage.binary_dilation(source_mask, iterations=10)
        masked_source = np.ma.masked_array(source, source_mask)

        # Check if WCS is present and remove, as now invalid
        if source_wcs.has_celestial:
            im_header = im_header[0:(im_header.index('WCSAXES') - 4)]

        # Register and crop images
        if im != ref_im:
            try:
                registered_image, footprint = aa.register(
                    masked_source,
                    masked_ref,
                    detection_sigma=10,
                    max_control_points=200
                )

                # Crop registered image
                registered_image = registered_image[y_min:y_max, x_min:x_max]
                new_im = os.path.join(dia_dir, os.path.basename(im).replace('.fits', '_reg.fits'))
                fits.writeto(new_im, registered_image, im_header, overwrite=True)

            except Exception as e:
                print('Failed to register frame: {:}... Moving on! \n'.format(im))
                print(e)

        else:
            # Crop the reference image
            source = source[y_min:y_max, x_min:x_max]

            # Update WCS for cropped reference image
            new_wcs = ref_wcs[y_min:y_max, x_min:x_max]
            ref_header.update(new_wcs.to_header(relax=True))
            new_im = os.path.join(dia_dir, os.path.basename(im).replace('.fits', '_reg.fits'))
            fits.writeto(new_im, source, ref_header, overwrite=True)
        
def perform_sub(reg_list, ref_im, x, y, size, verbose):
    """
    Perform image subtraction using the Adaptive Bramich algorithm.
    Saves difference images with _diff.fits at the end.

    Parameters:
    reg_list - List of registered image paths
    ref_im - Registered reference image
    x, y - Target coordinates on the original reference image
    size - Subframe size in pixels
    verbose - Print progress (y/n)
    """

    # Calculate centre of subframe
    half_size = size // 2

    # Get the reference image data and mask saturated pixels
    ref_data = fits.getdata(ref_im)
    ref_data = np.array(ref_data, dtype="float")

    ref_mask = ref_data > 30000
    ref_mask = ndimage.binary_dilation(ref_mask, iterations=10)
    ref_bkg = sep.Background(ref_data, mask=ref_mask, bw=100, bh=100, fw=10, fh=10).back()

    masked_ref = np.ma.masked_array(ref_data - ref_bkg, ref_mask)
    ref_fwhm = fits.getval(ref_im, 'FWHM')

    # Iterate through the list
    for im in reg_list:
        if im != ref_im:
            if verbose == 'y' or verbose == 'Y':
                print('Working on frame: {:} \n'.format(im))

            # Get target image data and mask saturated pixels
            im_data = fits.getdata(im).astype('float')
            im_header = fits.getheader(im)

            im_mask = im_data > 30000
            im_mask = ndimage.binary_dilation(im_mask, iterations=10)

            background = sep.Background(im_data, mask=im_mask, bw=100, bh=100, fw=10, fh=10).back()
            masked_im = np.ma.masked_array(im_data - background, im_mask)

            # Determine kernel size
            try:
                im_fwhm = fits.getval(im, 'FWHM')
                fwhm_diff = abs(float(im_fwhm) - float(ref_fwhm))
                kern_size = int(((np.ceil(4*fwhm_diff)//2)*2)+1)
            except:
                kern_size = 13

            if kern_size < 7:
                kern_size = 7

            if kern_size > 13:
                kern_size = 13

            # Perform image subtraction
            diff_image, optimal_image, kernel, _ = optimal_system(
                masked_im,
                masked_ref,
                kernelshape=(kern_size, kern_size),
                bkgdegree=None,
                method='AdaptiveBramich',
                poly_degree=2
            )

            # Get kernel at the object location
            source_kernel = eval_adpative_kernel(kernel, half_size + (x - int(x)), half_size + (y - int(y)))
            scale_factor = np.sum(source_kernel)

            im_header['x_ob'] = x
            im_header['y_ob'] = y
            im_header['SclFac'] = scale_factor

            # Mask bad pixels and save
            diff_image.data[diff_image.mask] = 0

            fits.writeto(str(im).replace('.fits', '_diff.fits'), diff_image.data, im_header, overwrite=True)
            fits.writeto(str(im).replace('.fits', '_kernel.fits'), source_kernel, im_header, overwrite=True)
            fits.writeto(str(im).replace('.fits', '_bkg.fits'), background, im_header, overwrite=True)

def calculate_metric(dia_dir, diff_ims):
    """
    Evaulate the quality of the image subtraction using Yang et al. 2023 metric

    params:
    dia_dir - The path to the DIA directory
    diff_ims - The list of difference image paths
    
    return:
    abs_fname - Path to the sum file
    """
    # First we iterate through the diff. images and calculate the sum and mean of their absolute values
    # Write the sum out for future use in centroiding
    for i in range(0, len(diff_ims)):
        diff = fits.getdata(diff_ims[i]).astype(float)
        if i == 0:
            s = abs(diff)
        if i > 0:
            s = s + abs(diff)

    av = s/len(diff_ims)
    dummy_header = fits.getheader(diff_ims[0])
    dummy_header['IMAGETYP'] = 'AbsDiffSum'
    abs_fname = os.path.join(dia_dir, 'abs.fits')
    mask_fname = os.path.join(dia_dir, 'global_mask.fits')
    fits.writeto(abs_fname, s, dummy_header, overwrite= True)

    # Use the average to find a mask for variable stars in the images
    variable_mask = av > 500
    variable_mask = ndimage.binary_dilation(variable_mask, iterations=10)

    # Now iterate through and calculate the Yang metric
    for diff_im in diff_ims:
        diff = fits.getdata(diff_im).astype(float)
        diff_mask = diff == 0
        im = diff_im.replace('_diff.fits','.fits')
        im_data = fits.getdata(im).astype('float')
        im_mask = im_data > 30000
        im_mask = ndimage.binary_dilation(im_mask, iterations=10)
        total_mask = im_mask | variable_mask
        total_mask = total_mask | diff_mask
        masked_im = np.ma.masked_array(im_data, total_mask)
        masked_diff = np.ma.masked_array(diff, total_mask)
        im_ratio = np.divide(masked_diff, np.ma.sqrt(masked_im))
        sigma_sub = np.nanstd(im_ratio)
        fits.setval(diff_im, keyword='SigmaSub', value = float(sigma_sub))

    # Write out the global mask for interest
    fits.writeto(mask_fname, total_mask.astype(int), overwrite = True)

    return abs_fname
            

def source_extract(ref_im, target_dir, sex=True):
    """
    Obtain a source catalogue and photometric zeropoint using either
    SExtractor or Photutils.

    Both methods produce dual-aperture photometry:
        MAG_APER_SMALL
        MAG_APER_LARGE
        MAGERR_APER_SMALL
        MAGERR_APER_LARGE

    The small aperture is used for science photometry.
    The large aperture is used for zeropoint calibration.

    SExtractor is attempted first when sex=True. If it fails,
    Photutils is used automatically.

    Parameters:
        ref_im: Path to reference image.
        target_dir: Directory for output catalogues.
        sex: Whether to attempt SExtractor.

    Returns:
        ap: Science aperture radius in pixels.
    """
    # Load reference image and determine FWHM
    ref = Image(ref_im)

    detection = Sequence([
        blocks.detection.PointSourceDetection(threshold=5, min_area=4),
        blocks.Cutouts(clean=True),
        blocks.MedianPSF(),
        blocks.psf.Moffat2D(),
    ])

    detection.run(ref)
    fwhm = float(ref.fwhm)

    if not np.isfinite(fwhm) or fwhm <= 0:
        raise ValueError('Unable to determine a valid FWHM.')

    fits.setval(ref_im, keyword='FWHM', value=fwhm)

    # Define aperture radii
    ap = SCIENCE_APERTURE_SCALE * fwhm
    small_diam = 2.0 * ap
    large_diam = 2.0 * REFERENCE_APERTURE_RADIUS

    if ap <= 0 or REFERENCE_APERTURE_RADIUS <= 0:
        raise ValueError('Invalid aperture radius.')

    fltr = str(fits.getval(ref_im, 'FILTER'))

    # Photutils fallback function
    def photutils_extract():
        print('Performing dual-aperture Photutils extraction...')
        data = blocks.Get(
            'fluxes',
            'errors',
            'airmass',
            'annulus_sky',
            'stars_coords',
            'wcs',
            'filter'
        )

        photometry = Sequence([
            *detection[0:-1],
            blocks.detection.LimitStars(min=5),
            blocks.COM(),
            blocks.PhotutilsAperturePhotometry(apertures=np.array([ap, REFERENCE_APERTURE_RADIUS]), scale=False),
            data,
        ])

        photometry.run(ref)

        # Retrieve measurements
        fluxes = np.asarray(data.fluxes[0], dtype=float)
        fluxes_er = np.asarray(data.errors[0], dtype=float)

        if fluxes.ndim != 2 or fluxes.shape[0] != 2:
            raise ValueError(f'Expected two aperture flux arrays, got {fluxes.shape}.')

        if fluxes_er.shape != fluxes.shape:
            raise ValueError('Flux and uncertainty arrays have different shapes.')

        # Extract small and large aperture measurements
        flux_small = fluxes[0]
        flux_large = fluxes[1]
        flux_small_err = fluxes_er[0]
        flux_large_err = fluxes_er[1]

        # Convert to instrumental magnitudes
        with np.errstate(divide='ignore', invalid='ignore'):
            mag_small = -2.5 * np.log10(flux_small)
            mag_large = -2.5 * np.log10(flux_large)
            mag_small_err = (2.5 / np.log(10)) * (flux_small_err / flux_small)
            mag_large_err = (2.5 / np.log(10)) * (flux_large_err / flux_large)

        # Retrieve positions and WCS
        pos = np.asarray(data.stars_coords[0])
        WCS = data.wcs[0]

        if len(pos) != len(flux_small):
            raise ValueError('Number of source positions does not match photometry.')

        eq_coords = pixel_to_skycoord(pos[:, 0],pos[:, 1], WCS)

        # Retrieve background and airmass
        sky = np.asarray(data.annulus_sky[0])

        if sky.size == 1:
            background = np.full(len(pos), float(sky.ravel()[0]))
        elif sky.size == len(pos):
            background = sky.ravel()
        else:
            raise ValueError('Unexpected background array dimensions.')

        airmass = data.airmass[0]
        if airmass is None:
            airmass = 0.0

        # Construct catalogue
        d = {
            'RA': eq_coords.ra.deg,
            'DEC': eq_coords.dec.deg,
            'MAG_APER_SMALL': mag_small,
            'MAG_APER_LARGE': mag_large,
            'MAGERR_APER_SMALL': mag_small_err,
            'MAGERR_APER_LARGE': mag_large_err,
            'MAG_APER': mag_small,
            'MAGERR_APER': mag_small_err,
            'BACKGROUND': background,
            'X_IMAGE': pos[:, 0],
            'Y_IMAGE': pos[:, 1],
            'AIRMASS': np.full(len(pos), airmass)
        }

        return pd.DataFrame(d)

    # --------------------------------------------------
    # Attempt SExtractor first
    # --------------------------------------------------
    if sex:
        try:
            print('Attempting SExtractor extraction...')
            cat_name = os.path.basename(ref_im).replace('.fits', '.cat')
            cat_path = os.path.join(target_dir, cat_name)

            command = ['sex', ref_im,
                       '-c', sex_path,
                       '-PARAMETERS_NAME', param_path,
                       '-PHOT_APERTURES', f'{small_diam},{large_diam}',
                       '-CATALOG_NAME', cat_path]

            sub.run(command, check=True)
            df = read_sex(cat_path, ref_im)
            print('SExtractor extraction successful.')
        except Exception as e:
            print(
                f'SExtractor failed: {e}\n'
                'Defaulting to Photutils extraction...'
            )
            df = photutils_extract()
    else:
        print('SExtractor disabled. Using Photutils.')
        df = photutils_extract()

    # --------------------------------------------------
    # Photometric calibration
    # --------------------------------------------------
    final_df = calibrate_phot(ref_im, df, fltr, target_dir, True)

    if final_df is None:
        raise RuntimeError('Photometric calibration failed for reference image.')

    # Record aperture configuration in FITS header
    fits.setval(ref_im, keyword='APER_RAD', value=float(ap))
    fits.setval(ref_im, keyword='ZP_APRAD', value=float(REFERENCE_APERTURE_RADIUS))

    # Save calibrated catalogue
    output_file = ref_im.replace('.fits', '_phot.csv')
    final_df.to_csv(output_file, index=False)

    print('Photometric calibration successful.')
    print(f'Science aperture radius: {ap:.2f} pixels')
    print('Reference aperture radius: '
          f'{REFERENCE_APERTURE_RADIUS:.2f} pixels')

    return ap
    
def refine_pos(abs_img, x,y):
    """
    Function to refine the position of the object in a simple way
    
    params:
    diff_ims - The list of difference images
    
    return: 
    pos_new - The centroided (x,y) position
    """
    s = fits.getdata(abs_img)
    pos_new = centroid_sources(s, float(x), float(y), box_size = 9, centroid_func=centroid_com)
    pos_new = [(pos_new[0][0], pos_new[1][0])]
    
    print('New centroid at: {:}'.format(pos_new))
    
    return pos_new

def target_photometry(target_dir, diff_ims, ref_im, abs_img, x,y, ap):
    """
    Perform aperture photometry on the difference images for the target object
    
    params:
    diff_ims - List of paths to the difference images
    ref_im - The path to the reference image
    x, y - The coordinates of the target
    
    return: 
    None - Saves the output to a .csv
    """
    master_df = pd.DataFrame()
    
    # Detector properties
    gain = 1.28        # electrons / ADU
    read_noise = 7.10  # electrons / pixel
    
    try:
        positions = refine_pos(abs_img, x,y)
    except:
        positions = [(x,y)]
    
    # Create aperture and annulus for bkg estimation
    aperture = CircularAperture(positions, r=ap)
    annulus_aperture = CircularAnnulus(positions, r_in=12.5, r_out=20.0)

    # Load in reference 
    ref_data = fits.getdata(ref_im).astype(float)                                                   
    ref_header = fits.getheader(ref_im)
    date_obs = fits.getval(ref_im, 'DATE-OBS')
    ref_exp = fits.getval(ref_im, 'EXPTIME') 
    
    # Zeropoint and aperture correction
    try:
        Zp = float(ref_header['MAG_ZP'])
        Zp_er = float(ref_header['ZP_ER'])
        ap_corr = float(ref_header['AP_CORR'])
    except:
        Zp = 0
        Zp_er = 0
        ap_corr = 0.0 
    
    ref_table = aperture_photometry(ref_data, aperture)
    ref_bkg = ApertureStats(ref_data, annulus_aperture).median
    ref_flux = ref_table['aperture_sum'] - ref_bkg*aperture.area
    ref_table['Diff. Flux'] = 0
    ref_table['Flux'] = ref_flux
    ref_table['JD'] = float(Time(date_obs, format='isot', scale='utc').jd)
    ref_table['Exp'] = float(ref_exp)
      
    # Iterate through diff images
    for diff in diff_ims:
        scale_factor = float(fits.getval(diff, 'SclFac'))
        sigma_sub = float(fits.getval(diff, 'SigmaSub'))
        data = fits.getdata(diff).astype(float)
        date_obs = fits.getval(diff, 'DATE-OBS')
        try:
            fwhm = fits.getval(diff, 'FWHM')
        except:
            fwhm = np.nan
        exp = fits.getval(diff, 'EXPTIME')
        
        # Load OIS kernel
        source_kernel = fits.getdata(str(diff).replace('_diff.fits', '_kernel.fits'))
        kernel_sq_sum = np.sum(source_kernel**2)
        n_pix = aperture.area
        
        # Do photometry! Suited to 50cm with rn = 7.1 and g = 1.8
        phot_table = aperture_photometry(data, aperture)
        diff_bkg = ApertureStats(data, annulus_aperture).median
        phot_table['Diff. Bkg'] = diff_bkg
        phot_table['Diff. Flux'] = (phot_table['aperture_sum'] - diff_bkg*aperture.area) / scale_factor
        phot_table['Flux'] = np.maximum(phot_table['Diff. Flux'] + ref_flux, 0)

        # -----------------------------------------
        # Uncertainty calculation
        # -----------------------------------------
        # Load corresponding SEP background image
        science_bkg_file = diff.replace('_diff.fits', '_bkg.fits')
        science_bkg_data = fits.getdata(science_bkg_file).astype(float)
        science_bkg = ApertureStats(science_bkg_data, annulus_aperture).median

        # Source photon noise (approximation)
        source_variance = (np.maximum(phot_table['Diff. Flux'] - diff_bkg*n_pix, 0) / (gain * scale_factor**2))

        # Science + convolved reference sky noise
        bkg_variance = (science_bkg + ref_bkg * kernel_sq_sum) * n_pix / (gain * scale_factor**2)

        # Science + convolved reference read noise
        read_variance = (n_pix * (read_noise / gain)**2 * (1 + kernel_sq_sum) / scale_factor**2)
        flux_variance = (source_variance + bkg_variance + read_variance)

        # Populate the rest of the table
        phot_table['Flux_Er'] = np.sqrt(flux_variance)
        phot_table['Mag'] = np.round(Zp - 2.5*np.log10(phot_table['Flux'] - ap_corr),3)
        phot_table['Mag_Er'] = np.round(np.sqrt((Zp_er**2) + ((2.5/np.log(10))*(phot_table['Flux_Er']/phot_table['Flux']))**2),3)
        phot_table['JD'] = float(Time(date_obs, format='isot', scale='utc').jd)
        phot_table['FWHM'] = np.round(fwhm,3)
        phot_table['Exp'] = float(exp)
        phot_table['ExpRatio'] = np.round(float(exp)/float(ref_exp),4)
        phot_table['SclFac'] = np.round(scale_factor,4)
        phot_table['SigmaSub'] = np.round(sigma_sub, 4)
        master_df = pd.concat([master_df, phot_table.to_pandas()])
    
    master_df.sort_values('JD').to_csv(os.path.join(target_dir, 'DIA_phot_ap{:}.csv'.format(np.round(ap, 2))))
    plot_lc(master_df, target_dir)
    
    return positions

def create_subplots(target_dir, norm_ims, diff_ims, positions, ap):
    """
    A function to create a figure to check difference ims against the registered ims
    
    params:
    target_dir - Path to the target directory
    norm_ims, diff_ims - List of paths to the registered and difference images
    pos - The (x,y) tuple of aperture photometry centroid on difference images
    """
    # Define iterators and arrays
    print(ap)
    dates = []
    j = 0
    
    # Get all the dates of observations 
    for im in norm_ims:
        date = get_date(im)
        if date not in dates:
            dates += [date]

    try:
        # Create the figure in order of date
        fig, ax = plt.subplots(2, len(dates), figsize = (30,10))

        for date in sorted(dates, key=lambda x: datetime.datetime.strptime(x, '%d%m%Y')):
            for i in range(0, len(diff_ims)):
                dt = get_date(diff_ims[i])
                if dt == date:
                    norm = fits.getdata(diff_ims[i].replace('_diff', '')).astype(float)
                    diff = fits.getdata(diff_ims[i]).astype(float)
                    date_obs = fits.getval(diff_ims[i], 'DATE-OBS')
                    n1 = ImageNormalize(diff, interval=ZScaleInterval(),stretch=LinearStretch())
                    n2 = ImageNormalize(norm, interval=ZScaleInterval(),stretch=LinearStretch())

                    ax[0,j].set_title(date_obs)
                    ax[0,j].imshow(norm, norm = n2, cmap = 'inferno')
                    ax[0,j].set_xlim(positions[0][0] - 19, positions[0][0] + 19)
                    ax[0,j].set_xticks(np.arange(positions[0][0] - 19, positions[0][0] + 19, 10))
                    ax[0,j].set_ylim(positions[0][1] - 19, positions[0][1] + 19)
                    ax[0,j].set_yticks(np.arange(positions[0][1] - 19, positions[0][1] + 19, 10))

                    ax[1,j].imshow(diff, norm = n1, cmap = 'inferno')
                    ax[1,j].set_xlim(positions[0][0] - 19, positions[0][0] + 19)
                    ax[1,j].set_xticks(np.arange(positions[0][0] - 19, positions[0][0] + 19, 10))
                    ax[1,j].set_ylim(positions[0][1] - 19, positions[0][1] + 19)
                    ax[1,j].set_yticks(np.arange(positions[0][1] - 19, positions[0][1] + 19, 10))
                    ax[1,j].add_artist(plt.Circle(positions[0], ap, color='cyan', fill=False, alpha = 1))

                    j = j + 1
                    break

        plt.tight_layout()
        fig.savefig(os.path.join(target_dir, 'Diff_Check.png'))
    except:
        print('Only one night of data detected... You can check with DS9 instead!')

def plot_lc(phot_df, target_dir):
    """
    Convenience function to make a basic plot of the light curve extracted with DIA
    """
    phot_df = phot_df[phot_df.Mag_Er < 0.2]
    plt.close('all')
    fig, ax = plt.subplots()
    ax.errorbar(x=phot_df['JD'].values, y = phot_df['Mag'].values, yerr = phot_df['Mag_Er'].values,\
                 fmt = '.', color = 'cornflowerblue')
    ax.invert_yaxis()
    ax.set_xlabel('JD [days]', fontsize = 14)
    ax.set_ylabel('Magnitude', fontsize = 14)
    ax.grid(alpha = 0.2)
    fig.tight_layout()
    fig.savefig(os.path.join(target_dir, 'DIA_LC.png'))
                       
if __name__ == '__main__':
    # ---------------------- Part 1 - SETUP ---------------------------------------------------------
     # Hacky shit to stop warnings on mac
    #try:
       # mp.set_start_method('fork', force=True)
   # except RuntimeError:
       # pass
    
    # Set up the parser
    parser = argparse.ArgumentParser(description='Perform DIA analysis on images in folder')
    parser.add_argument('Path', help='The path to folder containing .fits files.')
    parser.add_argument('Size', type=int, default=500, help='Size of square subframe in pixels (default = 500).')
    parser.add_argument('Visual', type=str, help='Visually choose object? (y/n)')
    parser.add_argument('AutoRef', type=str, help='Find the best reference automatically? (y/n)')
    parser.add_argument('Stack', type=str, help='Stack the best frames? If integer, will stack that amount of frames. (int or n/N)')
    parser.add_argument('Redo', type=str, help='Redo subtraction? (y/n)')
    parser.add_argument('Sex', type=str, help='Use Source Extractor for calibration? (y/n)')
    parser.add_argument('Verbose', type=str, help='Want to know whats happening? (y/n)')
    pargs = parser.parse_args()
    
    # Safety
    target_dir = os.path.abspath(pargs.Path)
    if not os.path.isdir(target_dir):
        print("This directory doesn't exist!")
        raise SystemExit(1)

    size = pargs.Size

    if size <= 0:
        parser.error('size must be a positive integer.')

    if size % 2 != 0:
        parser.error('size must be an even integer.')
    
    # Define some paths
    dia_dir = os.path.join(target_dir, 'DIA')
    if not os.path.isdir(dia_dir):
        os.mkdir(dia_dir)
    
    # Define some constants and arrays
    ref_auto = str(pargs.AutoRef)
    verbose = str(pargs.Verbose)
    vis = str(pargs.Visual)
    args, args2 = [],[]
    comp_coords = []
    
    if pargs.Redo == 'y':
        # Initiate the pools for multiprocessing
        n_proc = mp.cpu_count()
        print('The number of CPUs is {:}'.format(n_proc))
        p = Pool(int(n_proc/2))
        q = Pool(int(n_proc/2))

        # Remove old files if desired
        old_list = glob.glob(os.path.join(target_dir, '*reg*.fits')) + glob.glob(os.path.join(dia_dir, '*reg*.fits'))
        for old in old_list:
            os.remove(old)

        # Time the run
        start = time.time()

        # Get the paths to the images and choose ref image
        im_list = glob.glob(os.path.join(target_dir, '*_reduced.fits'))

        if ref_auto == 'n' or ref_auto == 'N' or ref_auto == 'No':
            fl_choice = str(input('Please enter your desired reference frame (name only): '))
            ref = os.path.join(target_dir,fl_choice)
        else:
            best_im, best_df = find_ref(target_dir, im_list)

        # Time to pick the coordinates - visual option, else just enter coords.
        ref = Image(best_im)
        if vis == 'y' or vis == 'Y' or vis == 'yes':
            ax = plt.gca()
            fig = plt.gcf()
            ref.show(ax=ax)
            binding_id = fig.canvas.mpl_connect('button_press_event', onclick)
            fig.canvas.mpl_connect('key_press_event', on_esc)
            plt.show()
            x = float(ix)
            y = float(iy)
        else:
            centre_str = input('Input the comma seperated coords. on the reference image (i.e x,y): ')
            x, y = int(centre_str.split(',')[0]), int(centre_str.split(',')[1])

        # ---------------------- Part 2 - Registration and Subtraction ---------------------------------

        # Start image registration in parallel
        print('Performing image registration. Please wait... \n')
        for im in im_list:
            args += [([im], best_im, x, y, size, 'y')]

        p.starmap(register_ims_aa, args)
        p.close()

        if str(pargs.Stack).isdigit():
            ref_im = make_stack(dia_dir, best_df, best_im, int(pargs.Stack))
        else:
            ref_im = os.path.join(dia_dir, os.path.basename(best_im).replace('.fits','_reg.fits'))

        if pargs.Sex == 'y' or pargs.Sex == 'Y':
            ap = source_extract(ref_im, dia_dir, True)
        else:
            ap = source_extract(ref_im, dia_dir, False)

        # Time to perform subtraction in parallel
        print('Performing image subtraction. Please wait... \n')
        reg_list = glob.glob(os.path.join(dia_dir, '*reg.fits'))
        
        for im in reg_list:
            args2 += [([im], ref_im, x, y, size, 'y')]

        q.starmap(perform_sub, args2)
        q.terminate()

        # Set it to be the centre of new images, i.e im.shape/2
        x, y = size // 2, size // 2
    
    # ---------------------- Part 3 - Photometry  ---------------------------------------------------------
    else:
        # If they don't want to re-run subtraction, re-choose the ref and proceed
        reg_list = glob.glob(os.path.join(dia_dir, '*reg.fits'))
        
        if ref_auto == 'n' or ref_auto == 'N' or ref_auto == 'No':
            fl_choice = str(input('Please enter the original reference frame chosen (name only): '))
            ref = os.path.join(target_dir,fl_choice)
        else:
            im_list = glob.glob(os.path.join(target_dir, '*_reduced.fits'))
            best_im, best_df = find_ref(target_dir, im_list)
        
        if str(pargs.Stack).isdigit():
            ref_im = os.path.join(dia_dir, 'ref.fits')
        else:
            ref_im = os.path.join(dia_dir, os.path.basename(best_im).replace('.fits','_reg.fits'))
        
        x,y = input('Please enter target position on reference (e.g, 127,125): ').split(',')
        
        if pargs.Sex == 'y' or pargs.Sex == 'Y':
            ap = source_extract(ref_im, dia_dir, True)
        else:
            ap = source_extract(ref_im, dia_dir, False)
    
    print('Performing photometry. Please wait... \n')
    diff_list = glob.glob(os.path.join(dia_dir, '*diff.fits'))
    abs_img = calculate_metric(dia_dir, diff_list)
    pos = target_photometry(dia_dir, diff_list, ref_im, abs_img, float(x), float(y), ap)
    create_subplots(dia_dir, reg_list, diff_list, pos, ap)
    print('Done!')
