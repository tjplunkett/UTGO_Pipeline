"""
moving_phot.py 

Extract aperture photometry of moving objects from difference images

Author: Tom Plunkett

Date: Friday 7 November 2025

Organisation: UTAS

"""

# Import necessary packages
import glob
import argparse 
import os
import sep
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from prose import Image, Sequence, blocks, FitsManager
from photutils.aperture import CircularAnnulus, CircularAperture, ApertureStats, aperture_photometry
from photutils.centroids import centroid_sources, centroid_com
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time
from dia_phot import *
from scipy import ndimage

def make_skip_stack(target_dir, best_df, best_im, skip): 
    """ 
    Creates a median of best images (to avoid residual signal of moving object)
    
    params:
    
    target_dir - The path to the directory with fits files
    
    best_df - The best night summary data in dataframe
    
    returns:
    
    Path to the reference frame file
    """
    data_list = []
    bkg_values = []
    
    print(best_df)
    best_im = os.path.join(target_dir, os.path.basename(best_im))
    
    # If you want a stack, then we will use a simple median using images of every (skip) interval
    if len(best_df) > 0:
        best_files = best_df['File'][::int(skip)]
       
    for im in best_files:
        new_fl = os.path.join(target_dir, os.path.basename(im))
        reg_file = new_fl.replace('.fits', '_reg.fits')

        img = fits.getdata(reg_file).astype(float)
        im_mask = img > 30000
        im_mask = ndimage.binary_dilation(im_mask, iterations=10)

        # Background subtraction
        bkg = sep.Background(img, mask = im_mask, bw = 32, bh = 32, fw = 3, fh = 3).back()
        img_sub = img - bkg
        bkg_values.append(np.median(bkg))
        data_list.append(img_sub)
    
    master_data = np.median(data_list, axis=0)

    # Re-add the median background
    global_bkg = np.median(bkg_values)
    master_data = master_data + global_bkg
    
    master_header = fits.getheader(best_im.replace('.fits','_reg.fits'))
    master_header['Stack'] = "Median stack of {:} images: {:}".format(len(best_files), best_files.to_list())
    fits.writeto(os.path.join(target_dir, 'ref.fits'), master_data, master_header, overwrite = True)
    
    return os.path.join(target_dir, 'ref.fits')


def register_ims_ast(im_list, ref_im, x_ref, y_ref, size, verbose):
    """
    Register images to the same pixel coordinate grid using AstroAlign,
    then crop to a square subframe centred on the target.

    Parameters:
    im_list - List of image paths
    ref_im - Reference image
    x_ref, y_ref - Target coordinates on the original reference image
    size - Desired square subframe size in pixels
    verbose - Print progress (y/n)
    """

    # Convert to integers for slicing
    x_int = int(x_ref)
    y_int = int(y_ref)

    # Calculate subframe boundaries
    half_size = size // 2

    x_min = x_int - half_size
    x_max = x_min + size
    y_min = y_int - half_size
    y_max = y_min + size

    # Load reference frame data
    ref_data = fits.getdata(ref_im).astype(float)
    ref_header = fits.getheader(ref_im)
    ref_wcs = WCS(ref_header)

    # Check that subframe fits inside reference image
    ny, nx = ref_data.shape

    if x_min < 0 or y_min < 0 or x_max > nx or y_max > ny:
        raise ValueError(
            f"Requested {size}x{size} subframe centred at "
            f"({x_int}, {y_int}) extends beyond reference image "
            f"boundaries ({nx}, {ny})."
        )

    ref_mask = ref_data > 30000
    ref_mask = ndimage.binary_dilation(ref_mask, iterations=10)
    masked_ref = np.ma.masked_array(ref_data, ref_mask)

    # Iterate through frames and register
    for im in im_list:

        if verbose == 'y' or verbose == 'Y':
            print('Working on frame: {:} \n'.format(im))

        # Get header and image data
        im_header = fits.getheader(im)
        source = fits.getdata(im).astype(float)
        source_wcs = WCS(im_header)

        # Check image dimensions
        if source.shape != ref_data.shape:
            print('Image dimensions do not match reference: {:}. Skipping!\n'.format(im))
            continue

        source_mask = source > 30000
        source_mask = ndimage.binary_dilation(source_mask, iterations=10)
        masked_source = np.ma.masked_array(source, source_mask)

        # Remove original WCS from registered image header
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
            # Crop reference image
            source = source[y_min:y_max, x_min:x_max]

            # Update WCS for cropped reference image
            new_wcs = ref_wcs[y_min:y_max, x_min:x_max]
            ref_header.update(new_wcs.to_header(relax=True))
            new_im = os.path.join(dia_dir, os.path.basename(im).replace('.fits', '_reg.fits'))
            fits.writeto(new_im, source, ref_header, overwrite=True)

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

def track_sources_v2(sources_list, initial_position, max_distance=10.0):
    """
    Track a moving object across frames using nearest neighbour matching
    and velocity-based prediction.
    """

    tracked_positions = [np.array(initial_position)]
    prev_pos = np.array(initial_position)
    velocity = np.array([0.0, 0.0])

    # Skip first image because its position is already established
    for sources in sources_list[1:]:
        best_match = None
        predicted_pos = prev_pos + velocity
        min_dist = np.inf

        for s in sources:
            pos = np.array(s.coords)
            dist = np.linalg.norm(pos - predicted_pos)

            if dist < min_dist and dist < max_distance:
                min_dist = dist
                best_match = pos

        if best_match is not None:
            velocity = best_match - prev_pos
            prev_pos = best_match
            tracked_positions.append(best_match)

        else:
            prev_pos = predicted_pos
            tracked_positions.append(None)

    return tracked_positions

def moving_photometry(target_dir, diff_ims, ref_im, x_coords, y_coords,
                      object_name, ap):
    """
    Perform aperture photometry on difference images for a moving object.

    Background estimation:
        Science image: SEP background map.
        Reference image: Local annulus median.

    Uncertainty:
        Includes science and reference photon noise and read noise.
        Ignores correlations introduced by image convolution.

    params:
    diff_ims - List of paths to difference images
    ref_im - Path to the reference image
    x_coords, y_coords - Target pixel coordinates
    object_name - Name of the target
    ap - Aperture radius

    return:
    DataFrame containing the photometry results
    """
    master_df = pd.DataFrame()

    # Detector properties
    gain = 1.28        # electrons / ADU
    read_noise = 7.10  # electrons / pixel

    # Reference frame information
    ref_header = fits.getheader(ref_im)
    ref_wcs = WCS(ref_header)
    ref_exp = fits.getval(ref_im, 'EXPTIME')

    # Zeropoint and astrometric errors
    try:
        Zp = float(ref_header['MAG_ZP'])
        Zp_er = float(ref_header['ZP_ER'])
        ra_er = float(ref_header['RA_ER'])
        dec_er = float(ref_header['DEC_ER'])
    except:
        Zp = 0
        Zp_er = 0
        ra_er = 1.0
        dec_er = 1.0

    # Load reference image 
    ref_data = fits.getdata(ref_im).astype(float)

    # Iterate through difference images
    for i in range(len(diff_ims)):
        diff = diff_ims[i]
        positions = [(x_coords[i], y_coords[i])]

        if not np.isnan(positions).any():
            # Convert pixel coordinates to sky coordinates
            sky_coord = ref_wcs.pixel_to_world(x_coords[i], y_coords[i])
            ra_deg = sky_coord.ra.deg
            dec_deg = sky_coord.dec.deg

            # Define apertures
            aperture = CircularAperture(positions, r=ap)
            annulus_aperture = CircularAnnulus(positions,r_in=int(ap * 2.0), r_out=int(ap * 5.0))

            # Load OIS kernel
            kernel = fits.getdata(str(diff).replace('_diff.fits', '_kernel.fits'))
            source_kernel = eval_adpative_kernel(kernel, x_coords[i], y_coords[i])
            scale_factor = np.sum(source_kernel)
            kernel_sq_sum = np.sum(source_kernel**2)
            n_pix = aperture.area

            # Diagnostic information
            date_obs = fits.getval(diff, 'DATE-OBS')
            exp = fits.getval(diff, 'EXPTIME')
            try:
                fwhm = fits.getval(diff, 'FWHM')
            except:
                fwhm = np.nan

            # Load difference image
            data = fits.getdata(diff).astype(float)
            diff_bkg = ApertureStats(data, annulus_aperture).median

            # Perform aperture photometry on difference image
            phot_table = aperture_photometry(data, aperture)
            phot_table['Diff. Flux'] = phot_table['aperture_sum']  - diff_bkg * aperture.area

            # Background-subtracted difference flux
            phot_table['Flux'] = (phot_table['Diff. Flux']) / scale_factor

            # -----------------------------------------
            # Uncertainty calculation
            # -----------------------------------------
            # Load corresponding SEP background image
            science_bkg_file = diff.replace('_diff.fits', '_bkg.fits')
            science_bkg_data = fits.getdata(science_bkg_file).astype(float)
            science_bkg = ApertureStats(science_bkg_data, annulus_aperture).median

            # Estimate reference background locally
            ref_bkg = ApertureStats(ref_data, annulus_aperture).median

            # Source photon noise (approximation)
            source_variance = (np.maximum(phot_table['Diff. Flux'] - diff_bkg*n_pix, 0) / (gain * scale_factor**2))

            # Science + convolved reference sky noise
            bkg_variance = (science_bkg + ref_bkg * kernel_sq_sum) * n_pix / (gain * scale_factor**2)

            # Science + convolved reference read noise
            read_variance = (n_pix * (read_noise / gain)**2 * (1 + kernel_sq_sum) / scale_factor**2)

            flux_variance = (source_variance + bkg_variance + read_variance)
            phot_table['Flux_Er'] = np.sqrt(flux_variance)

            # -----------------------------------------
            # Magnitude calculation
            # -----------------------------------------
            phot_table['Mag'] = (Zp - 2.5 * np.log10(phot_table['Flux']))
            phot_table['Mag_Er'] = np.sqrt(Zp_er**2 + ((2.5 / np.log(10)) * (phot_table['Flux_Er'] / phot_table['Flux']))**2)

            # -----------------------------------------
            # Additional information
            # -----------------------------------------
            snr = phot_table['Flux']/phot_table['Flux_Er']
            centroid_er = fwhm/(2.355*snr)

            phot_table['JD'] = float(Time(date_obs, format='isot', scale='utc').jd)
            phot_table['RA'] = ra_deg
            phot_table['RA_Er'] = np.sqrt(ra_er**2 + centroid_er**2) / 3600
            phot_table['DEC'] = dec_deg
            phot_table['DEC_Er'] = np.sqrt(dec_er**2 + centroid_er**2) / 3600
            phot_table['SNR'] = snr
            phot_table['ExpRatio'] = float(exp) / float(ref_exp)
            phot_table['SclFac'] = scale_factor
            phot_table['FWHM'] = fwhm

            master_df = pd.concat([master_df, phot_table.to_pandas()])

    # Sort and save results
    master_df = master_df.sort_values('JD')
    master_df.to_csv(os.path.join(target_dir, str(object_name + '_Ap' + str(np.round(ap, 1)) + '_phot.csv')))

    return master_df

if __name__ == '__main__':
    # Set up the parser
    parser = argparse.ArgumentParser(description='Perform moving object photometry on difference images')
    parser.add_argument('Path', help='The path to folder containing .fits files.')
    parser.add_argument('Size', type=int, default=500, help='Size of square subframe in pixels (default = 500).')
    parser.add_argument('Visual', type=str, help='Visually choose object? (y/n)')
    parser.add_argument('AutoRef', type=str, help='Make automatic reference frame? (y/n)')
    parser.add_argument('Skip', type=str, help='Interval of frames to stack (e.g., type 5 for every fifth image)')
    parser.add_argument('Redo', type=str, help='Redo subtraction? (y/n)')
    parser.add_argument('Distance', type=int, help='Max distance from expected position to consider a match (e.g 10 pix)')
    parser.add_argument('ID', type=str, help='Target name (to put into phot file name)')
    parser.add_argument('Verbose', type=str, help='Want to know whats happening? (y/n)')
    pargs = parser.parse_args()
    
    # Safety
    target_dir = os.path.abspath(pargs.Path)
    if not os.path.isdir(target_dir):
        print("This directory doesn't exist!")
        raise SystemExit(1)

    size = pargs.Size
    if size <= 0 or size % 2 != 0:
        parser.error('--size must be a positive, even integer.')
    
    # Define some paths
    dia_dir = os.path.join(target_dir, 'DIA')
    if not os.path.isdir(dia_dir):
        os.mkdir(dia_dir)

    # Define some constants and arrays
    ref_auto = str(pargs.AutoRef)
    skip = int(pargs.Skip)
    verbose = str(pargs.Verbose)
    vis = str(pargs.Visual)
    args, args2 = [],[]
    detected_sources = []
    good_ims = []

    # --------------------------- Part 1 - Image Subtraction --------------------------------------
    if pargs.Redo == 'y':
        # Initiate the pools for multiprocessing
        n_proc = mp.cpu_count()
        print('The number of CPUs is {:}'.format(n_proc))
        p = Pool(int(n_proc/3))
        q = Pool(int(n_proc/3))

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
            args += [([im], best_im, x, y, size, verbose)]

        p.starmap(register_ims_ast, args)
        p.close()

        ref_im = make_skip_stack(dia_dir, best_df, best_im, skip)
        ap = source_extract(ref_im, dia_dir, True)

        # Time to perform subtraction in parallel
        print('Performing image subtraction. Please wait... \n')
        reg_list = glob.glob(os.path.join(dia_dir, '*reg.fits'))

        for im in reg_list:
            args2 += [([im], ref_im, x, y, size, verbose)]

        q.starmap(perform_sub, args2)
        q.terminate()
    
    # ---------------------- Part 3 - Reference Phot  ---------------------------------------------------------
    else:
        # If they don't want to re-run subtraction, re-choose the ref and proceed
        reg_list = glob.glob(os.path.join(dia_dir, '*reg.fits'))
        
        if ref_auto == 'n' or ref_auto == 'N' or ref_auto == 'No':
            fl_choice = str(input('Please enter the original reference frame chosen (name only): '))
            ref = os.path.join(target_dir,fl_choice)
        else:
            im_list = glob.glob(os.path.join(target_dir, '*_reduced.fits'))
            best_im, best_df = find_ref(target_dir, im_list)
        
        ref_im = os.path.join(dia_dir, 'ref.fits')
        ap = source_extract(ref_im, dia_dir, True)

    # --------------------------------- Part 4 - Tracking and Photometry ---------------------------------------
    # Get the time ordered list of files
    fm = FitsManager(dia_dir, depth = 0)
    im_df = fm.files(path = True)
    diff_ims = im_df[im_df.path.str.contains('diff.fits')].path.to_numpy()
        
    
    # Stage 1 - Do detection and centroiding on difference images
    detect = Sequence([
    blocks.detection.PointSourceDetection(threshold=5),
    blocks.COM(),
    ])

    # Find the object on the first frame
    first = Image(diff_ims[0])
    detect.run(first)
    first.show()
    plt.show()

    source_num = int(input('\n Enter the target number (e.g 1): '))
    initial_position = first.sources[source_num].coords
    print('\n Initial position is: ', initial_position, '\n')

    # INCLUDE THE FIRST IMAGE IN THE PHOTOMETRY
    detected_sources = [first.sources]
    good_ims = [diff_ims[0]]

    # Detect sources in all subsequent images
    for diff in diff_ims[1:]:
        try:
            im = Image(diff)
            detect.run(im, show_progress=False)
            detected_sources.append(im.sources)
            good_ims.append(diff)
        except Exception as e:
            print('Issue with file {:}... Moving on!'.format(diff))

    # Track the object
    tracked_positions = track_sources_v2(detected_sources, initial_position, pargs.Distance)

    # Extract coordinates
    x_coords = [pos[0] if pos is not None else np.nan for pos in tracked_positions]
    y_coords = [pos[1] if pos is not None else np.nan for pos in tracked_positions]

    # Show the trajectory
    plt.close('all')
    first.show()
    plt.scatter(x_coords, y_coords, c = 'r', marker = 'x')
    plt.savefig(os.path.join(dia_dir,'{:}_Track.png'.format(str(pargs.ID))))
    plt.show()

    # Perform the photometry
    data_df = moving_photometry(dia_dir, good_ims, ref_im, x_coords, y_coords, str(pargs.ID), ap)
    data_df = data_df[data_df['Mag_Er'] < 0.2]
    plot_lc(data_df, dia_dir)
    print('Moving object photometry has been extracted! Time to call Bruce Willis')
