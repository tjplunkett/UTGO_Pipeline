"""
calibrate_phot.py

Author: Thomas Plunkett

Purpose: 

Defines functions to calibrate photometry catologues to GAIA DR3, along with finding zeropoints for images.

"""
# Import necessary packages
import argparse
from astropy.io import ascii, fits
import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, match_coordinates_sky, ICRS, FK5
from astropy import wcs
from astropy.wcs.utils import pixel_to_skycoord
from astropy.stats import SigmaClip
from astroquery.vizier import Vizier
from astroquery.gaia import Gaia
from astroquery.utils.tap.core import TapPlus
import pandas as pd
import os
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

# Aperture configuration
REFERENCE_APERTURE_RADIUS = 10 # pixels ~ 8 arcsec for H50
SCIENCE_APERTURE_SCALE = 1.5 # e.g., ap = 1.5 * FWHM

# Calibration star isolation
CALIBRATION_ISOLATION_RADIUS = 9.0 # arcsec
CALIBRATION_NEIGHBOUR_MAG_DIFF = 2.5 # Brighter star needs to be a factor of 10 x brighter than neighbour to keep

# Define functions
def exponential_func(x, a, b, c):
        return a * np.exp(b * x) + c
    
def inverse_exponential_func(y, a, b, c):
    if a == 0 or b == 0 or (y - c) / a <= 0:
        return np.nan 
    return (1 / b) * np.log((y - c) / a)

def query_vizier(coord, radius, catalog='I/360/syntphot'):
    """
    Query VizieR, falling back to the Harvard mirror if
    the primary French server is unavailable.
    """
    servers = ['vizier.cds.unistra.fr', 'vizier.cfa.harvard.edu']
    for server in servers:
        try:
            print(f'Trying VizieR server: {server}')
            v = Vizier(columns=['**'], catalog=catalog, row_limit=-1, vizier_server=server, timeout=120)
            gaia_cat = v.query_region(coord, radius=radius)

            # Check whether a response was actually returned
            if gaia_cat is None:
                raise RuntimeError('VizieR returned None.')

            # Check whether any tables were returned
            if len(gaia_cat) == 0:
                raise RuntimeError('VizieR returned no tables.')

            # Extract the first catalogue
            gaia_table = gaia_cat[0]

            # Check whether the catalogue contains any rows
            if len(gaia_table) == 0:
                raise RuntimeError('Catalogue contains no sources.')

            gaia_df = gaia_table.to_pandas()
            gaia_df['Catalogue'] = ['GAIA_DR3']*len(gaia_df)

            print(
                f'Successfully queried {server}: '
                f'{len(gaia_df)} sources retrieved.'
            )

            return gaia_df

        except Exception as e:
            print(f'Unable to access {server}: {e}')

    print('Unable to query Gaia from either VizieR server.')
    print('Falling back to Gaia DR3 archive...')
    gaia_df = query_gaia_archive(coord, radius)

    if not gaia_df.empty:
        return gaia_df

    print('Gaia archive unavailable.')
    print('Falling back to APASS DR9...')
    apass_df = query_apass(coord, radius)

    if not apass_df.empty:
        return apass_df

    print('Unable to retrieve any reference catalogue.')

    return pd.DataFrame()

def query_gaia_archive(coord, radius):
    """
    Query the Gaia DR3 archive directly for synthetic photometry.

    Returns a Pandas DataFrame formatted identically to
    VizieR I/360/syntphot.

    Parameters
    ----------
    coord : astropy.coordinates.SkyCoord
        Centre of the cone search.
    radius : astropy.units.Quantity
        Search radius.

    Returns
    -------
    pandas.DataFrame
        Gaia DR3 synthetic photometry in VizieR-compatible format.
    """
    try:
        print('Trying Gaia DR3 archive...')
        coord = coord.icrs
        ra = float(coord.ra.deg)
        dec = float(coord.dec.deg)
        radius_deg = float(u.Quantity(radius).to_value(u.deg))

        if not np.isfinite(radius_deg) or radius_deg <= 0:
            raise ValueError('Cone-search radius must be positive.')

        # Gaia DR3 GSPC column names and corresponding VizieR names.
        bands = {
            'U': 'u_jkc',
            'B': 'b_jkc',
            'V': 'v_jkc',
            'R': 'r_jkc',
            'I': 'i_jkc',
            'u': 'u_sdss',
            'g': 'g_sdss',
            'r': 'r_sdss',
            'i': 'i_sdss',
            'z': 'z_sdss',
            'y': 'y_ps1',
            'F606W': 'f606w_acswfc',
            'F814W': 'f814w_acswfc'
        }

        # Construct the photometry selection.
        phot_columns = []

        for prefix in bands.values():
            phot_columns.extend([
                f'gspc.{prefix}_flux',
                f'gspc.{prefix}_flux_error',
                f'gspc.{prefix}_mag',
                f'gspc.{prefix}_flag'
            ])

        phot_selection = ',\n            '.join(phot_columns)

        # Gaia archive ADQL cone search.
        
        query = f"""
            SELECT
                DISTANCE(
                    POINT('ICRS', ra, dec),
                    POINT('ICRS', {ra}, {dec})
                ) * 3600.0 AS dist_arcsec,

                source_id,
                ra,
                dec,
                c_star,

                {phot_selection}

            FROM gaiadr3.gaia_source AS dr3

            INNER JOIN gaiadr3.synthetic_photometry_gspc AS gspc
                USING (source_id)

            WHERE CONTAINS(
                POINT('ICRS', ra, dec),
                CIRCLE('ICRS', {ra}, {dec}, {radius_deg})
            ) = 1

            ORDER BY dist_arcsec
        """

        Gaia.ROW_LIMIT = -1
        
        # Submit asynchronous query.
        job = Gaia.launch_job_async(query, dump_to_file=False, verbose=False)

        print('Gaia query submitted successfully.')
        print('Retrieving Gaia results...')
        gaia_table = job.get_results()
        print(f'Gaia returned {len(gaia_table)} rows.')
        gaia_df = gaia_table.to_pandas()

        # Rename Gaia columns to match VizieR.
        rename = {
            'dist_arcsec': '_r',
            'source_id': 'Source',
            'ra': 'RA_ICRS',
            'dec': 'DE_ICRS',
            'c_star': 'E_BP_RP_corr'
        }

        for band, prefix in bands.items():
            rename.update({
                f'{prefix}_flux': f'F{band}',
                f'{prefix}_flux_error': f'e_F{band}',
                f'{prefix}_mag': f'{band}mag',
                f'{prefix}_flag': f'{band}Flag'
            })

        gaia_df.rename(columns=rename, inplace=True)

        # Reproduce the exact VizieR column ordering.
        columns = ['_r', 'Source', 'RA_ICRS', 'DE_ICRS', 'E_BP_RP_corr']

        for band in bands:
            columns.extend([
                f'F{band}',
                f'e_F{band}',
                f'{band}mag',
                f'{band}Flag'
            ])

        gaia_df = gaia_df[columns]
        gaia_df['Catalogue'] = ['GAIA_DR3']*len(gaia_df)

        print(
            f'Successfully queried Gaia DR3 archive: '
            f'{len(gaia_df)} sources retrieved.'
        )

        return gaia_df

    except Exception as e:
        print(f'Unable to access Gaia DR3 archive: {e}')
        return pd.DataFrame()

def query_apass(coord, radius):
    """
    Query APASS DR9 through SkyMapper's TAP service.

    Returns a DataFrame compatible with the existing
    Gaia calibration functions.
    """
    try:
        print('Querying APASS DR9...')
        coord = coord.icrs
        ra = float(coord.ra.deg)
        dec = float(coord.dec.deg)
        radius_deg = float(u.Quantity(radius).to_value(u.deg))

        tap = TapPlus(url='https://api.skymapper.nci.org.au/public/tap/')

        query = f"""
            SELECT
                raj2000 AS RA_ICRS,
                dej2000 AS DE_ICRS,

                recno AS Source,

                bmag AS Bmag,
                e_bmag AS e_Bmag,

                vmag AS Vmag,
                e_vmag AS e_Vmag,

                gmag AS gmag,
                e_gmag AS e_gmag,

                rmag AS rmag,
                e_rmag AS e_rmag,

                imag AS imag,
                e_imag AS e_imag

            FROM ext.apass_dr9

            WHERE CONTAINS(
                POINT('ICRS', raj2000, dej2000),
                CIRCLE('ICRS', {ra}, {dec}, {radius_deg})
            ) = 1
        """

        job = tap.launch_job_async(query, dump_to_file=False)
        results = job.get_results()
        apass_df = results.to_pandas()
        
        # Rename APASS columns to match Gaia catalogue conventions
        rename = {
        'ra_icrs': 'RA_ICRS',
        'de_icrs': 'DE_ICRS',
        'recno': 'Source',
        'bmag': 'Bmag',
        'e_bmag': 'e_Bmag',
        'vmag': 'Vmag',
        'e_vmag': 'e_Vmag',
        'gmag': 'gmag',
        'e_gmag': 'e_gmag',
        'rmag': 'rmag',
        'e_rmag': 'e_rmag',
        'imag': 'imag',
        'e_imag': 'e_imag'
        }

        apass_df.rename(columns=rename, inplace=True)
        apass_df['Catalogue'] = ['APASS']*len(apass_df)

        if apass_df.empty:
            raise RuntimeError('APASS returned no sources.')

        print(
            f'Successfully retrieved {len(apass_df)} '
            'APASS DR9 sources.'
        )

        return apass_df

    except Exception as e:
        print(f'APASS query failed: {e}')
        return pd.DataFrame()


def find_gaia(cat_df, phot_dir):
    """
    Obtain a DataFrame containing Gaia DR3 synthetic photometry.

    If a CSV file exists, load it; otherwise, query VizieR,
    falling back to the Gaia archive if both VizieR servers fail.
    """
    if phot_dir is not None:
        csv_path = os.path.join(phot_dir, 'gaia_cat.csv')
        if os.path.isfile(csv_path):
            print('Loading existing Gaia catalogue...')
            return pd.read_csv(csv_path)

    # Determine the field centre.
    field_coords = SkyCoord(ra=cat_df['RA'].to_numpy() * u.deg, dec=cat_df['DEC'].to_numpy() * u.deg, frame='icrs')
    coord = SkyCoord(ra=np.median(cat_df['RA']) * u.deg, dec=np.median(cat_df['DEC']) * u.deg, frame='icrs')

    # Calculate radius encompassing most of the entire field (ignore edges).
    fov = coord.separation(field_coords).max() * 0.975

    print(f'Querying Gaia within {fov.to(u.arcmin):.2f}.')
    gaia_df = query_vizier(coord, radius=fov)

    # Cache the downloaded catalogue.
    if not gaia_df.empty and phot_dir is not None:
        gaia_df.to_csv(csv_path)

    return gaia_df

def read_sex(sex_file, im):
    """
    Read a SExtractor catalogue containing two aperture measurements.
    The first aperture is the small science aperture.
    The second aperture is the large 10-pixel reference aperture.

    Parameters
    ----------
    sex_file : str
        Path to the SExtractor .cat catalogue.
    im : str
        Path to the corresponding FITS image.

    Returns
    -------
    cat_df : pandas.DataFrame
        Catalogue containing both aperture measurements.
    """
    cat_df = ascii.read(sex_file, format='sextractor')

    cat_df.rename_columns(
        ('MAG_APER', 'MAG_APER_1',
         'MAGERR_APER', 'MAGERR_APER_1'),
        ('MAG_APER_SMALL', 'MAG_APER_LARGE',
         'MAGERR_APER_SMALL', 'MAGERR_APER_LARGE')
    )

    # Maintain compatibility with existing functions
    cat_df['MAG_APER'] = cat_df['MAG_APER_SMALL']
    cat_df['MAGERR_APER'] = cat_df['MAGERR_APER_SMALL']

    # Remove spurious detections
    cat_df = cat_df[cat_df['ALPHA_J2000'] != 0.0]
    cat_df = cat_df[cat_df['DELTA_J2000'] != 0.0]

    # Convert to sky coordinates
    im_header = fits.getheader(im)
    im_wcs = wcs.WCS(im_header)
    eq_coords = pixel_to_skycoord(cat_df['X_IMAGE'] - 1, cat_df['Y_IMAGE'] - 1, im_wcs)

    names = ('NUMBER', 'ALPHA_J2000', 'DELTA_J2000')
    new_names = ('ID', 'RA', 'DEC')
    cat_df.rename_columns(names, new_names)

    # Replace catalogue coordinates with WCS coordinates
    cat_df['RA'] = eq_coords.ra.deg
    cat_df['DEC'] = eq_coords.dec.deg

    cat_df = cat_df.to_pandas()

    return cat_df

def cross_match(cat_df, gaia_df, dist):
    """
    Cross-match telescope and reference catalogues using sky
    coordinates, ensuring that each reference source is used
    at most once.

    If multiple telescope detections match the same reference
    source, retain the closest match.

    Parameters
    ----------
    cat_df : pandas.DataFrame
        Telescope source catalogue.
    gaia_df : pandas.DataFrame
        Reference catalogue.
    dist : float
        Maximum matching distance in arcseconds.

    Returns
    -------
    cat_match : pandas.DataFrame
        Matched telescope sources.
    gaia_match : pandas.DataFrame
        Corresponding unique reference sources.
    """
    coord_cat = SkyCoord(ra=cat_df['RA'].to_numpy() * u.deg, dec=cat_df['DEC'].to_numpy() * u.deg, frame='icrs')
    coord_gaia = SkyCoord(ra=gaia_df['RA_ICRS'].to_numpy() * u.deg, dec=gaia_df['DE_ICRS'].to_numpy() * u.deg, frame='icrs')

    # Find nearest reference source for each telescope detection
    idx, d2d, _ = match_coordinates_sky(coord_cat, coord_gaia)

    # Retain matches within the specified radius
    valid = d2d.arcsec <= float(dist)

    if not np.any(valid):
        raise ValueError('No catalogue matches found within tolerance.')

    matched = pd.DataFrame({'cat_idx': np.where(valid)[0], 'gaia_idx': idx[valid], 'distance': d2d.arcsec[valid]})

    # Retain closest telescope detection for each reference source
    matched = (matched.sort_values('distance').drop_duplicates(subset='gaia_idx', keep='first').sort_values('cat_idx'))

    # Extract corresponding catalogue entries
    cat_match = cat_df.iloc[matched['cat_idx']].copy()
    gaia_match = gaia_df.iloc[matched['gaia_idx']].copy()

    # Store matching separation
    cat_match['DISTANCE'] = matched['distance'].to_numpy()

    return (cat_match.reset_index(drop=True), gaia_match.reset_index(drop=True))

def get_reference_mag_error(ref_cat, fltr):
    """
    Calculate reference catalogue magnitude uncertainties.

    Gaia DR3:
        Convert synthetic photometry flux uncertainties
        into magnitude uncertainties.

    APASS:
        Use the catalogue-provided magnitude uncertainties.

    Parameters
    ----------
    ref_cat : pandas.DataFrame
        Reference catalogue.
    fltr : str
        Photometric filter.

    Returns
    -------
    mag_err : numpy.ndarray
        Reference magnitude uncertainties in magnitudes.
    """
    catalogue = ref_cat['Catalogue'].iloc[0]

    if catalogue == 'GAIA_DR3':
        flux = ref_cat['F' + fltr].to_numpy(dtype=float)
        flux_err = ref_cat['e_F' + fltr].to_numpy(dtype=float)
        mag_err = np.full(len(flux), np.nan)
        valid = (np.isfinite(flux) & np.isfinite(flux_err) & (flux > 0) & (flux_err > 0))
        mag_err[valid] = (2.5 / np.log(10) * flux_err[valid] / flux[valid])
    elif catalogue == 'APASS':
        mag_err = ref_cat['e_' + fltr +'mag'].to_numpy(dtype=float)
        valid = (np.isfinite(mag_err) & (mag_err > 0))
        mag_err[~valid] = np.nan
    else:
        raise ValueError(f'Unsupported reference catalogue: {catalogue}')

    return mag_err

def get_calibration_mask(gmag, mag_large, ra, dec, mag_large_err=None,
                         flags=None, isolation_radius=CALIBRATION_ISOLATION_RADIUS,
                         neighbour_mag_diff=CALIBRATION_NEIGHBOUR_MAG_DIFF):
    """
    Select reliable calibration stars using:
    1. Finite photometric measurements and coordinates.
    2. Valid Gaia and instrumental uncertainties.
    3. SExtractor extraction flags.
    4. Neighbour isolation criteria.
    5. Gaia magnitude percentile cuts.
    6. Sigma clipping of zeropoint residuals.

    Returns a boolean mask corresponding to the input arrays.
    """
    gmag = np.asarray(gmag)
    mag_large = np.asarray(mag_large)
    ra = np.asarray(ra)
    dec = np.asarray(dec)

    # Basic validity cuts
    valid = (np.isfinite(gmag) & np.isfinite(mag_large) & np.isfinite(ra) & np.isfinite(dec))

    # Check magnitude uncertainties
    if mag_large_err is not None:
        mag_large_err = np.asarray(mag_large_err)
        valid &= np.isfinite(mag_large_err) & (mag_large_err > 0)

    # Exclude sources with SExtractor extraction flags
    if flags is not None:
        valid &= (np.asarray(flags) == 0)

    if np.sum(valid) < 5:
        raise ValueError('Insufficient valid calibration stars.')

    # --------------------------------------------------
    # Neighbour isolation cut
    # --------------------------------------------------
    coords = SkyCoord(ra=ra[valid] * u.deg, dec=dec[valid] * u.deg, frame='icrs')
    mags = gmag[valid]

    # Find all source pairs within the isolation radius
    idx1, idx2, sep2d, _ = coords.search_around_sky(coords, isolation_radius * u.arcsec)

    # Exclude self-matches
    non_self = idx1 != idx2

    idx1 = idx1[non_self]
    idx2 = idx2[non_self]

    # Positive difference means neighbour is fainter
    mag_diff = mags[idx2] - mags[idx1]

    # Identify problematic neighbours
    close_neighbour = mag_diff < neighbour_mag_diff

    # Reject targets with problematic neighbours
    isolated = np.ones(len(mags), dtype=bool)
    isolated[idx1[close_neighbour]] = False

    # Map isolation mask back to original catalogue
    isolation_mask = np.zeros_like(valid, dtype=bool)
    isolation_mask[valid] = isolated
    valid &= isolation_mask

    if np.sum(valid) < 5:
        raise ValueError('Insufficient stars after isolation cut.')

    # --------------------------------------------------
    # Gaia brightness cuts
    # --------------------------------------------------
    bright_cut = np.nanpercentile(gmag[valid], 0.5)
    faint_cut = 16.0
    mask_percentile = (valid & (gmag >= bright_cut) & (gmag <= faint_cut))
    zp  = gmag - mag_large

    # --------------------------------------------------
    # Sigma clipping
    # --------------------------------------------------
    sig = SigmaClip(sigma=2.5, maxiters=10, cenfunc='median', stdfunc='mad_std')
    clipped = sig(zp[mask_percentile], masked=True)
    mask_sigma = np.zeros_like(valid, dtype=bool)
    mask_sigma[mask_percentile] = (~np.ma.getmaskarray(clipped))
    total_mask = mask_percentile & mask_sigma

    if np.sum(total_mask) < 5:
        raise ValueError('Insufficient stars after sigma clipping.')

    return total_mask

def get_zp(im, cat_match, gaia_match, fltr, phot_dir, plot=False):
    """
    Calculate the weighted large-aperture zeropoint and
    the correction required to calibrate small-aperture
    science photometry.

    Returns
    -------
    zp_mean : float
        Weighted zeropoint.
    zp_std : float
        Weighted scatter of individual zeropoints.
    zp_err : float
        Formal uncertainty on the weighted zeropoint.
    N : int
        Number of stars used for zeropoint calculation.
    ap_corr : float
        Small-to-large aperture correction.
    ap_corr_err : float
        Uncertainty in the aperture correction.
    """
    gmag = gaia_match[fltr + 'mag'].to_numpy(dtype=float)
    gmag_err = get_reference_mag_error(gaia_match, fltr)
    mag_large = cat_match['MAG_APER_LARGE'].to_numpy()
    mag_small = cat_match['MAG_APER_SMALL'].to_numpy()

    # Instrumental photometric uncertainties
    mag_large_err = cat_match['MAGERR_APER_LARGE'].to_numpy()
    mag_small_err = cat_match['MAGERR_APER_SMALL'].to_numpy()

    # Select appropriate stars for calibration
    flags = (
    cat_match['FLAGS'].to_numpy()
    if 'FLAGS' in cat_match.columns
    else None
    )

    total_mask = get_calibration_mask(gmag, mag_large, cat_match['RA'].to_numpy(), cat_match['DEC'].to_numpy(),
                                      mag_large_err=mag_large_err, flags=flags)

    # --------------------------------------------------
    # Weighted zeropoint calculation
    # --------------------------------------------------
    # Individual zeropoints
    zp_values = gmag[total_mask] - mag_large[total_mask]
    zp_errors = np.sqrt(gmag_err[total_mask]**2 + mag_large_err[total_mask]**2)

    # Remove invalid measurements and uncertainties
    valid_zp = (np.isfinite(zp_values) & np.isfinite(zp_errors) & (zp_errors > 0))
    zp_values = zp_values[valid_zp]
    zp_errors = zp_errors[valid_zp]
    N = len(zp_values)

    if N < 5:
        raise ValueError('Insufficient stars for weighted zeropoint.')

    # Inverse-variance weights
    weights = 1.0 / zp_errors**2
    
    # Weighted mean zeropoint
    zp_mean = np.average(zp_values, weights=weights)

    # Weighted scatter
    zp_std = np.sqrt(np.sum(weights * (zp_values - zp_mean)**2) / np.sum(weights))
    zp_err_formal = np.sqrt(1.0 / np.sum(weights))
    chi2_red = (np.sum(weights * (zp_values - zp_mean)**2) / (N - 1))

    # Corrected uncertainty
    zp_err = zp_err_formal * np.sqrt(max(1.0, chi2_red))

    # --------------------------------------------------
    # Aperture correction
    # --------------------------------------------------
    ac_values = (mag_small[total_mask] - mag_large[total_mask])

    # Aperture correction uncertainties
    ac_errors = np.sqrt(mag_small_err[total_mask]**2 + mag_large_err[total_mask]**2)

    # Remove outliers in aperture correction
    sig = SigmaClip(sigma=2.5, maxiters=10, cenfunc='median', stdfunc='mad_std')
    ac_clipped = sig(ac_values, masked=True)

    # Apply clipping mask to both values and uncertainties
    ac_mask = ~np.ma.getmaskarray(ac_clipped)
    ac_values = ac_values[ac_mask]
    ac_errors = ac_errors[ac_mask]

    if len(ac_values) < 5:
        raise ValueError('Insufficient stars for aperture correction.')

    # Inverse-variance weights
    ac_weights = 1.0 / ac_errors**2

    # Weighted mean aperture correction
    ap_corr = np.average(ac_values, weights=ac_weights)

    # Weighted scatter
    ac_scatter = np.sqrt(np.sum(ac_weights * (ac_values - ap_corr)**2) / np.sum(ac_weights))

    # Formal uncertainty on weighted mean
    ap_corr_err = np.sqrt(1.0 / np.sum(ac_weights))

    if plot:
        plot_zp_calibration(im, cat_match, gaia_match, fltr, phot_dir)

    return zp_mean, zp_std, zp_err, N, ap_corr, ap_corr_err

def plot_zp_calibration(im, tele_cat, gaia_cat, fltr, phot_dir):
    """
    Plot weighted zeropoint calibration using the large aperture.
    """
    name = os.path.basename(im)
    gmag = gaia_cat[fltr + 'mag'].to_numpy(dtype=float)
    gmag_err = get_reference_mag_error(gaia_cat, fltr)
    mag_large = tele_cat['MAG_APER_LARGE'].values
    mag_large_err = tele_cat['MAGERR_APER_LARGE'].values
    zps = gmag - mag_large

    flags = (
        tele_cat['FLAGS'].values
        if 'FLAGS' in tele_cat.columns
        else None
    )

    total_mask = get_calibration_mask(gmag, mag_large, tele_cat['RA'].values, tele_cat['DEC'].values,
                                      mag_large_err=mag_large_err, flags=flags)

    zp_values = zps[total_mask]
    clipped_tele = tele_cat.loc[total_mask]
    clipped_gaia = gaia_cat.loc[total_mask]
    N = len(zp_values)

    # Calculate combined uncertainties
    zp_errors = np.sqrt(gmag_err[total_mask]**2 + mag_large_err[total_mask]**2)
    weights = 1.0 / zp_errors**2

    # Weighted zeropoint
    zp_mean = np.average(zp_values, weights=weights)

    # Weighted scatter
    zp_std = np.sqrt(np.sum(weights * (zp_values - zp_mean)**2) / np.sum(weights))

    # Formal uncertainty
    zp_err_formal = np.sqrt(1.0 / np.sum(weights))

    # Reduced chi-squared
    chi2_red = np.sum(weights * (zp_values - zp_mean)**2) / (N - 1)

    # Corrected uncertainty
    zp_err = zp_err_formal * np.sqrt(max(1.0, chi2_red))

    # Figure layout
    fig = plt.figure(figsize=(8, 8))
    gs = GridSpec(4, 4)

    ax_scatter = fig.add_subplot(gs[1:4, 0:3])

    # All matched stars
    ax_scatter.scatter(gmag, zps, color='cornflowerblue', alpha=0.25, s=6, label='All stars')

    # Selected calibration stars
    ax_scatter.errorbar(
        clipped_gaia[fltr + 'mag'].values,
        zp_values,
        yerr=zp_errors,
        fmt='.',
        color='blue',
        alpha=0.7,
        label=f'Used stars (N={N})'
    )

    ax_scatter.axhline(zp_mean, linestyle='dashed', color='red', label='Weighted zeropoint')
    ax_scatter.set_xlabel(f'GAIA {fltr} [mag]', fontsize=13)
    ax_scatter.set_ylabel('Zeropoint [mag]', fontsize=13)
    ax_scatter.set_title(f'Zeropoint Calibration – {name}', fontweight='bold')
    ax_scatter.grid(alpha=0.15)
    ax_scatter.legend(loc='upper right', fontsize=9)

    ax_scatter.text(
        0.05, 0.95,
        f'Weighted ZP: {zp_mean:.3f} mag',
        transform=ax_scatter.transAxes,
        fontsize=10,
        va='top'
    )

    ax_scatter.text(
        0.05, 0.89,
        f'Weighted scatter: {zp_std:.3f} mag',
        transform=ax_scatter.transAxes,
        fontsize=10,
        va='top'
    )

    ax_scatter.text(
        0.05, 0.83,
        f'ZP error: {zp_err:.3f} mag',
        transform=ax_scatter.transAxes,
        fontsize=10,
        va='top'
    )

    # Histogram
    ax_histy = fig.add_subplot(gs[1:4, 3], sharey=ax_scatter)
    ax_histy.hist(zp_values[np.isfinite(zp_values)], bins=6, orientation='horizontal', color='blue',alpha=0.7)
    ax_histy.set_xlabel('Count')
    ax_histy.grid(alpha=0.1)
    ax_histy.tick_params(axis='y', labelleft=False)

    # Save
    plt.tight_layout()
    plt.savefig(os.path.join(phot_dir, 'Zeropoint_{:}.png'.format(name.replace('.fits', ''))))
    plt.close(fig)

def plot_astrometric_residuals(im, dec_res, ra_res, phot_dir):
    """
    A function to calculate and plot the astrometric residuals
    
    Input:
    
    dec_res - The residuals in declination (arcsec)
    ra_res - The residuals in right ascension (arcsec)
    """
    # Compute median (centroid) and standard deviations for RA and Dec residuals
    name = os.path.basename(im)
    centroid_x = np.median(dec_res)
    dec_std = np.std(dec_res)
    centroid_y = np.median(ra_res)
    ra_std = np.std(ra_res)

    # Create figure, with histograms on the sides
    fig = plt.figure(figsize=(8, 8))
    gs = GridSpec(4, 4)

    # Create the main scatter plot axes
    ax_scatter = fig.add_subplot(gs[1:4, 0:3])
    ax_scatter.scatter(dec_res, ra_res, s = 4, label = 'Stars (N= {:})'.format(len(dec_res)))
    ax_scatter.set_xlabel('Dec Residuals ["]', fontsize = 14)
    ax_scatter.set_ylabel('RA Residuals ["]', fontsize = 14)
    ax_scatter.scatter(centroid_x, centroid_y, marker = 'x', c = 'r', label = 'Centroid')
    ax_scatter.hlines(0, np.min(dec_res) - 0.1, np.max(dec_res) + 0.1,\
                      linestyle = 'dashed', color = 'k', alpha = 0.5)
    ax_scatter.vlines(0, np.min(ra_res) - 0.1, np.max(ra_res) + 0.1, \
                      linestyle = 'dashed', color = 'k', alpha = 0.5)
    ax_scatter.set_title('Astrometric Residuals - {:}'.format(name), fontweight = 'bold')
    ax_scatter.grid(alpha = 0.1)
    ax_scatter.set_xlim(np.min(dec_res) - 0.1, np.max(dec_res) + 0.1)
    ax_scatter.set_ylim(np.min(ra_res) - 0.1, np.max(ra_res) + 0.1)
    ax_scatter.legend(loc = 'upper right')
    
    # Display mean values as text on the plot
    ax_scatter.text(0.05, 0.25, 'Median Dec Offset ["]: {:.3f}'.format(centroid_x),\
                    transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')
    ax_scatter.text(0.05, 0.20, '$St. Dev_{Dec}$ ["]: '+str(np.round(dec_std,3)),\
                    transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')
    ax_scatter.text(0.05, 0.15, 'Median RA Offset ["]: {:.3f}'.format(centroid_y), \
                    transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')
    ax_scatter.text(0.05, 0.10, '$St. Dev_{RA}$ ["]: '+str(np.round(ra_std,3)),\
                    transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')

    # Create the marginal histogram axes
    ax_histx = fig.add_subplot(gs[0, 0:3], sharex=ax_scatter)
    ax_histy = fig.add_subplot(gs[1:4, 3], sharey=ax_scatter)

    # Plot the Dec (x-axis) histogram
    ax_histx.hist(dec_res, bins=10, color='cornflowerblue', alpha=0.7)
    ax_histx.set_ylabel('Count')
    ax_histx.tick_params(axis='x', labelbottom=False)  # Hide x-axis labels for marginal plot
    ax_histx.grid(alpha = 0.1)

    # Plot the RA (y-axis) histogram
    ax_histy.hist(ra_res, bins=10, orientation='horizontal', color='cornflowerblue', alpha=0.7)
    ax_histy.set_xlabel('Count')
    ax_histy.tick_params(axis='y', labelleft=False)  # Hide y-axis labels for marginal plot
    ax_histy.grid(alpha = 0.1)
    
    # Adjust layout to prevent overlap
    plt.tight_layout()
    plt.savefig(os.path.join(phot_dir,'Astrometric_Residuals_{:}.png'.format(name.replace('.fits',''))))

def get_astrometric_error(im,tele_match, gaia_match, phot_dir, plot = False):
    """
    A function calculate the astrometric errors for an image
    
    """
    # Calculate the residuals and convert from degrees to arcseconds
    ra_res = (gaia_match['RA_ICRS'] - tele_match['RA'])*3600
    dec_res = (gaia_match['DE_ICRS'] - tele_match['DEC'])*3600

    # Compute median (centroid) and standard deviations for RA and Dec residuals
    centroid_dec = np.median(dec_res)
    dec_std = np.std(dec_res)
    centroid_ra = np.median(ra_res)
    ra_std = np.std(ra_res)

    if plot == True:
        plot_astrometric_residuals(im,dec_res, ra_res, phot_dir)

    return centroid_dec, centroid_ra, ra_std, dec_std
    

def plot_maglim(im,tele_cat, param, lim_mag_10, lim_mag_5, fltr, phot_dir):
    """
    Function to plot the error as a function of magnitude and find the
    limiting magnitude at SNR = 10 and 5 (roughly).
    
    Uses the approximation: SNR ~ 1/mag_err
    
    Input:
    
    tele_cat - The calibrated input photometric catalogue from your telescope (i.e H50) 
    lim_mag_10, lim_mag_5 - The limiting magnitudes for SNR = 10 and 5. respectively
    fltr - The filter of observation, used to find the appropriate values in refernce catalogue
    """
    name = os.path.basename(im)
    mag_vec = np.arange(10,21,0.1)
    err_vec = exponential_func(mag_vec, *param)

    # Figure with residual plot on the bottom
    fig = plt.figure(figsize=(8, 6))
    gs = GridSpec(2, 1, height_ratios=[2, 1], hspace=0.1)

    # Create the main scatter plot axes
    ax_scatter = fig.add_subplot(gs[0])
    ax_scatter.scatter(tele_cat['H50_{:}'.format(fltr)], tele_cat['H50_{:}_ERR'.format(fltr)],\
                       label = 'Stars (N = {:})'.format(len(tele_cat)), color = 'blue', alpha = 0.5)
    ax_scatter.plot(mag_vec, err_vec, alpha = 0.5, color = 'k', label = 'Error Model', linestyle = 'dashed')
    ax_scatter.set_ylim(0, 0.105)
    ax_scatter.set_xlim(tele_cat['H50_{:}'.format(fltr)].min() - 0.1, 20)
    ax_scatter.grid(alpha = 0.1)
    ax_scatter.set_ylabel('Error [mag]', fontsize = 14)
    ax_scatter.hlines(0.1, tele_cat['H50_{:}'.format(fltr)].min() - 0.1, 21,\
                      label = 'SNR = 10', color = 'green', linestyle = 'dashed')
    ax_scatter.tick_params(axis='x', which='both',labelbottom=False) 
    ax_scatter.legend(loc = 'upper right')

    # Add the limiting magnitudes as text
    ax_scatter.text(0.05, 0.9, 'Limiting Magnitude (SNR = 10): {:.1f}'.format(lim_mag_10),\
                        transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')
    ax_scatter.text(0.05, 0.80, 'Limiting Magnitude (SNR ~ 5): {:.1f}'.format(lim_mag_5),\
                        transform=ax_scatter.transAxes, fontsize=10, verticalalignment='top')

    # Plot the residuals
    ax_res = fig.add_subplot(gs[1], sharex=ax_scatter)
    ax_res.scatter(tele_cat['H50_{:}'.format(fltr)],\
                   tele_cat['H50_{:}_ERR'.format(fltr)] - exponential_func(tele_cat['H50_{:}'.format(fltr)],*param),\
                   color='blue', alpha=0.5)
    ax_res.set_ylabel('Residuals', fontsize =14)
    ax_res.set_xlabel('{:} [mag]'.format(fltr), fontsize = 14)
    ax_res.grid(alpha = 0.1)
    ax_res.set_ylim(-0.002, 0.002)
    ax_res.hlines(0, 10, 20, linestyle = 'dashed', color = 'k', alpha = 0.5)
    ax_scatter.set_title('Limiting Magnitude - {:}'.format(name), fontweight = 'bold')

    plt.savefig(os.path.join(phot_dir,'LimitingMagnitude_{:}.png'.format(name.replace('.fits',''))))

def calc_maglim(im, tele_cat, fltr, phot_dir, plot = False):
    """
    A function to find the rough magnitude limit for an image at SNR = 10 and SNR = 5.
    """
    # Fit an exponential function to the errors
    param, pcov = curve_fit(exponential_func, tele_cat['H50_{:}'.format(fltr)],\
                            tele_cat['H50_{:}_ERR'.format(fltr)], p0=(0, 0.1, 0.1))
    
    a_fit, b_fit, c_fit = param

    # Calculate limiting magnitude for SNR = 10 and SNR = 5
    Err_SNR_10 = 0.1
    lim_10 = inverse_exponential_func(Err_SNR_10, a_fit, b_fit, c_fit)
    
    Err_SNR_5 = 0.2
    lim_5 = inverse_exponential_func(Err_SNR_5, a_fit, b_fit, c_fit)
    
    # If the detailed method fails, let us approximate with closest data points
    if np.isnan(lim_10) or np.isnan(lim_5):
        cat_sub = tele_cat[tele_cat['MAGERR_APER'] <= 0.1]
        lim_10 = cat_sub['H50_{:}'.format(fltr)].max()
        
        cat_sub = tele_cat[tele_cat['MAGERR_APER'] <= 0.2]
        lim_5 = cat_sub['H50_{:}'.format(fltr)].max()

    if plot == True:
        plot_maglim(im, tele_cat,param, lim_10, lim_5, fltr, phot_dir)

    try:
        fits.setval(im, keyword='LIM_10', value=lim_10)
        fits.setval(im, keyword='LIM_5', value=lim_5)
    except:
        raise
        print('Unable to find the magnitude limits...')
    
def add_zp2hdr(im, zp_mean, zp_err, N):
    """
    Add zeropoint information to a FITS image header.

    Parameters
    ----------
    im : str
        FITS image.
    zp_mean : float
        Weighted zeropoint.
    zp_err : float
        Formal uncertainty on weighted zeropoint.
    N : int
        Number of calibration stars.
    """
    fits.setval(im, keyword='MAG_ZP', value=float(zp_mean))
    fits.setval(im, keyword='ZP_ER', value=float(zp_err))
    fits.setval(im, keyword='ZP_N', value=int(N))

def add_asterr2hdr(im, ra_err, dec_err):
    """
    A convenience function to add astrometric errors to a fits image header.
    
    params:
    im - The fits image 
    ra_res - The standard deviation of RA residuals (arcsec)
    dec_err - The standard deviation of Dec residuals (arcsec)
    """
    fits.setval(im, keyword='RA_ER', value=float(ra_err))
    fits.setval(im, keyword='DEC_ER', value=float(dec_err))

def calibrate_phot(im, cat_df, fltr, phot_dir, plot=False):
    """
    Calibrate small-aperture photometry to Gaia using
    a fixed 15-pixel radius reference aperture.
    """
    gaia_df = find_gaia(cat_df, phot_dir)

    if gaia_df.empty:
        raise ValueError('No reference catalogue available.')

    try:
        # Match catalogues within 1 arcsec
        cat_match, gaia_match = cross_match(cat_df, gaia_df, 1.0)

        # Calculate weighted zeropoint and aperture correction
        zp, zp_std, zp_err, N, ap_corr, ap_corr_err = get_zp(im, cat_match, gaia_match,
                                                             fltr, phot_dir, plot)

        # Astrometric calibration
        offset_dec, offset_ra, ra_std, dec_std = (get_astrometric_error(im, cat_match, gaia_match, phot_dir, plot))

        # Write calibration information to FITS header
        add_zp2hdr(im, zp, zp_err, N)
        add_asterr2hdr(im, ra_std, dec_std)
        fits.setval(im, keyword='AP_CORR', value=float(ap_corr))
        fits.setval(im, keyword='APC_ERR', value=float(ap_corr_err))
        fits.setval(im, keyword='ZP_APRAD', value=float(REFERENCE_APERTURE_RADIUS))

        # Calibrate small-aperture magnitudes
        cat_df['H50_' + fltr] = (cat_df['MAG_APER_SMALL'] - ap_corr + zp)

        # 6. Propagate photometric uncertainties
        # Propagate photometric uncertainties
        cat_df['H50_' + fltr + '_ERR'] = np.sqrt(cat_df['MAGERR_APER_SMALL']**2 + ap_corr_err**2 + zp_err**2)

        # Calculate limiting magnitudes
        calc_maglim(im, cat_df, fltr, phot_dir, plot)

        return cat_df

    except Exception as e:
        print('Unable to calibrate photometry:', e)
        #raise

# Can be called on individual catalogues 
if __name__ == '__main__':
    # Set up the parser
    parser = argparse.ArgumentParser(description='Calibrate a photometry catalogue to GAIA DR2 synthetic photometry')
    parser.add_argument('path2cat', type=str, help='The path to the catalogue.')
    parser.add_argument('path2im', type=str, help='The path to the image that the catalogue was extracted from.')
    parser.add_argument('filter', type=str, help="The bandpass/filter of observation (i.e for SDSS r', type: r")
    parser.add_argument('sex', type=str, help = 'Is the file a Sextractor .cat file? (y/n)')
    args = parser.parse_args()
    
    # Safety check
    if not os.path.isfile(args.path2cat):
        print('Not a valid file! Check path and try again.')
        raise SystemExit(1)
    
    # Get the parent directory of file
    par_dir = os.path.dirname(args.path2cat)
    im = args.path2im
    fltr = args.filter
    phot_dir = par_dir
    
    # Read in catalogue, either a .cat from SExtractor or .csv from PhotUtils
    if args.sex == 'y' or args.sex == 'Y':
        cat_df = read_sex(args.path2cat, args.path2im)
    else:
        cat_df = pd.read_csv(args.path2cat)
    
    # Query gaia and save result for future use
    gaia_df = find_gaia(cat_df, par_dir)
    
    try:
        # Perform complete photometric calibration
        final_df = calibrate_phot(im,cat_df,fltr,phot_dir,True)

        # Save calibrated catalogue
        final_df.to_csv(
        args.path2cat.replace('.cat', '_phot.csv')
        if args.sex.lower() == 'y'
        else args.path2cat.replace('.csv', '_phot.csv'),
        index=False
        )

        print('Photometric calibration successful.')
    
    except Exception as e:
        print('Unable to calibrate photometry:', e)
        raise SystemExit(1)
    
    
    
    
    
    
    
