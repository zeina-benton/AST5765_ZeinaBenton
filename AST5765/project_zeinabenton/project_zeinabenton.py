#Zeina Benton
#Final Project
#11/23/26

#%%
import numpy as np
import gaussian as g
from project_zeinabenton_supportfunctions import splinterp

print("Problem 1")
#Write a routine, listed as splinterp
# Establish parameters; calling function
mag = 5.0 
lo = -2.0
hi = 2.0
shift = -0.2

xold = np.linspace(lo, hi, int(np.round(hi - lo + 1))) # Makes evenly spaced points and includes both endpoints
xnew = np.linspace(lo, hi, int(np.round((hi - lo) * mag + 1))) + shift

yold = g.gaussian(xold)
ynew = splinterp(xnew, xold, yold)


# %%
print("Problem 2")

# Example testing:
# 41 points with spacing 0.1.
x_test_old = np.linspace(-2.0, 2.0, 41)

# 181 points with spacing 0.02, shifted by -0.025.
x_test_new = np.linspace(-1.8, 1.8, 181) - 0.025

y_test_old = g.gaussian(x_test_old, width=1.0, center=0.35, height=1.0)
y_test_new = splinterp(x_test_new, x_test_old, y_test_old)
y_expected = g.gaussian(x_test_new, width=1.0, center=0.35, height=1.0)

max_error = np.max(np.abs(y_test_new - y_expected))
print(f"Maximum absolute error: {max_error:.3e}")
assert max_error < 1e-5, "Spline interpolation and shifting test failed"

"""
I tested definition splinterp using a Gaussian sampled at 41 points spaced 0.1 
units apart. I evaluated the spline on a finer grid with spacing 0.02 and 
shifted the grid by −0.025 units, one quarter of the original sample spacing. 
I calculated the expected values by evaluating the Gaussian directly at the 181 
shifted positions. The maximum absolute difference was \(7.75\times10^{-7}\), 
below the test tolerance of \(10^{-5}\). Because every shifted position fell
 between original sample locations, the test required the routine to estimate values 
 between samples. The error is the pass/fail check. Omitting the shift increased 
 the maximum error to \(1.52\times10^{-2}\). 

"""
# %%
print("Problem 3")
#Written routine for interp_xcorr

print("Problem 4")
from project_zeinabenton_supportfunctions import interp_xcorr

#Example testing:

pixels = np.arange(512) # Generate an array of pixel indices from 0 to 511
expected_shift = 0.347 # Shift in pixels to test the cross-correlation routine
tolerance = 0.01 # Tolerance for the shift measurement

reference = g.gaussian(pixels, width=3.0, center=200.0, height=1.0) # Generate a reference Gaussian spectrum centered at pixel 200
spectrum = g.gaussian(
    pixels, width=3.0, center=200.0 + expected_shift, height=1.0
) # Generate a spectrum that is the same Gaussian but shifted by expected_shift

# Execute the cross-correlation routine to measure the shift
measured = interp_xcorr(spectrum, reference, oversample=10, max_lag=2.0)
reversed_shift = interp_xcorr(reference, spectrum, oversample=10, max_lag=2.0)

# Calculate the absolute errors for both forward and reverse measurements
forward_error = abs(measured - expected_shift) # How close the routine got to the known shift
reverse_error = abs(reversed_shift + expected_shift) # Checks that switching which spectrum is the reference flips the sign and still gives the right magnitude.

print(f"Forward: expected {expected_shift:+.6f}, measured {measured:+.6f} pixels")
print(f"Reverse: expected {-expected_shift:+.6f}, measured {reversed_shift:+.6f} pixels")
print(f"Absolute errors: {forward_error:.6f}, {reverse_error:.6f} pixels")

assert forward_error < tolerance, "Forward shift test failed"
assert reverse_error < tolerance, "Reverse shift test failed"
print("Cross-correlation test passed.")

"""
I tested the interpolated cross-correlation routine using two 
Gaussian profiles sampled. The reference peak was centered at 
pixel 200.000, and the second peak was centered at pixel 200.347,
 giving a known offset of +0.347 pixels. I used 10* sigma oversampling 
 and searched lags within ±2 pixels. The routine recovered a shift 
 of +0.346397 pixels, with an absolute error of 0.000603 pixels. 
 Swapping the inputs returned −0.346397 pixels, confirming the sign
convention. Both results were within the 0.01-pixel tolerance. 
The test also checked the Gaussian refinement. Returning the best
 grid lag of +0.300 pixels would give an error of 0.047 pixels, 
 exceeding the 0.01-pixel tolerance.The forward grid peak alone was 
 +0.300 pixels, which would have failed the test.


"""
# %%

print("Problem 5")

import numpy as np
from astropy.io import fits

# Read in the bias files and stack them into a 3D array
import numpy as np
from astropy.io import fits

bias_files = [f"galaxy/data/bs{number:03d}n.fits" for number in range(334, 344)]
bias_stack = np.stack([fits.getdata(filename) for filename in bias_files])

master_bias = np.median(bias_stack, axis=0).astype(np.float32)

fits.writeto("master_bias.fits", master_bias, overwrite=True)
print("Master bias pixel [150, 150]:", master_bias[150, 150])

"""
Output:

 Problem 5
Master bias pixel [150, 150]: 0.5

"""
# %%
print("Problem 6")

flat_files = [f"galaxy/data/bs{number:03d}n.fits" for number in range(324, 334)]
flat_stack = np.stack([fits.getdata(filename) for filename in flat_files])

# Subtract the master bias from each dome flat.
flat_corrected = flat_stack - master_bias

# Divide each flat by its own median to put them on the same scale.
flat_medians = np.median(flat_corrected, axis=(1, 2), keepdims=True)
normalized_flats = flat_corrected / flat_medians

# Take the median across exposures at each pixel.
master_flat = np.median(normalized_flats, axis=0)

# Set the final image's median to 1 and save as 32-bit floating point.
master_flat /= np.median(master_flat)
master_flat = master_flat.astype(np.float32)

fits.writeto("master_flat.fits", master_flat, overwrite=True)
print("Master flat pixel [150, 150]:", master_flat[150, 150])

"""
Output:
Problem 6
Master flat pixel [150, 150]: 0.94663507
"""


# %%
print("Problem 7")

galaxy_image = fits.getdata("galaxy/data/bs397n.fits") # 600-second exposure of UGC 9039
lamp_image = fits.getdata("galaxy/data/bs395n.fits") # The NeAr lamp exposure associated with UGC 9039

# Subtract the bias first, then divide by the flat field.
galaxy_corrected = ((galaxy_image - master_bias) / master_flat).astype(np.float32)
lamp_corrected = ((lamp_image - master_bias) / master_flat).astype(np.float32)

fits.writeto("galaxy_corrected.fits", galaxy_corrected, overwrite=True)
fits.writeto("lamp_corrected.fits", lamp_corrected, overwrite=True)

print("Corrected galaxy pixel [150, 150]:", galaxy_corrected[150, 150])
print("Corrected lamp pixel [150, 150]:", lamp_corrected[150, 150])

"""
Output:
Problem 7
Corrected galaxy pixel [150, 150]: 49.121357
Corrected lamp pixel [150, 150]: 16.373787

"""


# %%

print("Problem 8")

# Plot the brightness profile
import matplotlib.pyplot as plt

brightness = np.median(galaxy_corrected, axis=1)
rows = np.arange(brightness.size)

plt.plot(rows, brightness)
plt.xlabel("Row index (y)")
plt.ylabel("Median brightness")
plt.title("UGC 9039 spatial brightness profile")
plt.grid(alpha=0.3)

plt.savefig("galaxy_brightness_profile.png", dpi=300)
plt.show()

# Focus and mark the galaxy region
first_good_row = 20 # Cut out the detector-edge or calibration effects
last_good_row = 268 # Cut out the detector-edge or calibration effects
galaxy_lower = 60 # Captures the main peak of the galaxy flux
galaxy_upper = 235 

brightness_clean = brightness.copy() # Copy to avoid modifying the original brightness array
brightness_clean[:first_good_row] = 0 # Zero the messy edges
brightness_clean[last_good_row + 1:] = 0

# Search only usable rows so a zeroed edge cannot be picked as the peak.
usable_rows = brightness_clean[first_good_row:last_good_row + 1]
galaxy_y = first_good_row + np.argmax(usable_rows)

plt.plot(rows, brightness_clean)
plt.axvspan(galaxy_lower, galaxy_upper, alpha=0.2, label="Galaxy flux region") # plt.axvspan() shades a range on the plot.
plt.axvline(galaxy_y, color="black", linestyle="--", label="Galaxy center")
plt.xlabel("Row index (y)")
plt.ylabel("Median brightness")
plt.title("UGC 9039 spatial brightness profile with edges zeroed")
plt.legend()

plt.savefig("galaxy_brightness_profile_cleaned.png", dpi=300)
plt.show()

print("Lower galaxy row:", galaxy_lower)
print("Upper galaxy row:", galaxy_upper)
print("Galaxy center y-index:", galaxy_y)

"""
Output:
Problem 8
Lower galaxy row: 60
Upper galaxy row: 235
Galaxy center y-index: 139

"""

# %%
print("Problem 9")


stripe_height = 5 # Horizontal stripe height
half_height = stripe_height // 2 # Find middle row of a stripe

# Align the stripes so galaxy_y is the middle row of one stripe.
center_stripe_start = galaxy_y - half_height
stripe_start = first_good_row + (
    (center_stripe_start - first_good_row) % stripe_height
)

# Keep only complete stripes within the usable detector rows.
n_stripes = (last_good_row + 1 - stripe_start) // stripe_height # Figure out how many full 5-row stripes fit and where to stop slicing.
stripe_stop = stripe_start + n_stripes * stripe_height

# Group the image into (stripe, row within stripe, wavelength pixel).
n_columns = galaxy_corrected.shape[1]
stripes = galaxy_corrected[stripe_start:stripe_stop, :].reshape(
    n_stripes, stripe_height, n_columns
)

# Take the median of the five rows at each wavelength pixel.
galaxy_reduced = np.median(stripes, axis=1)

# Converts the original image row to a stripe index
reference_row = (galaxy_y - stripe_start) // stripe_height # Find which stripe contains the galaxy center row
reference_spectrum = galaxy_reduced[reference_row] # Extract the reference spectrum from the reduced image

print("Number of rows in reduced image:", galaxy_reduced.shape[0])
print("Reference spectrum row index:", reference_row)

"""
Output: 
Number of rows in reduced image: 49
Reference spectrum row index: 23

"""
plt.figure() # Shows all the extracted spectra as a 2D image
plt.imshow(galaxy_reduced, origin="lower", aspect="auto", cmap="gray")
plt.axhline(reference_row, color="orange", linestyle="--", label="Reference row")
plt.xlabel("Wavelength pixel")
plt.ylabel("Stripe index")
plt.title("UGC 9039 reduced spectral image")
plt.colorbar(label="Median signal")
plt.legend()

plt.savefig("galaxy_reduced_spectra.png", dpi=300)
plt.show()

plt.figure() # Shows just the spectrum from that center stripe
plt.plot(np.arange(n_columns), reference_spectrum)
plt.xlabel("Wavelength pixel")
plt.ylabel("Median signal")
plt.title(f"UGC 9039 reference spectrum (stripe {reference_row})")

plt.savefig("galaxy_reference_spectrum.png", dpi=300)
plt.show()

# %%
print("Problem 10")

# Extract galaxy spectra from the reduced image; locate it
sky_low = 240
sky_high = 259

# 2D galaxy image before sky subtraction
plt.figure()
plt.imshow(galaxy_corrected, origin="lower", aspect="auto", cmap="gray")
plt.axhspan(sky_low - 0.5, sky_high + 0.5, alpha=0.25)
plt.xlabel("Wavelength pixel")
plt.ylabel("Original row index")
plt.title("UGC 9039 with sky rows marked")

plt.savefig("galaxy_sky_rows.png", dpi=300)
plt.show()

# Make new image
sky_image = galaxy_corrected[sky_low:sky_high + 1, :].copy()

# Median combine the sky rows to make a 1D spectrum, reduce bad pixels to NaN
sky_image[~np.isfinite(sky_image)] = np.nan
sky_spectrum = np.nanmedian(sky_image, axis=0)

print("Low sky row:", sky_low)
print("High sky row:", sky_high)
"""
Output:
Low sky row: 240
High sky row: 259
"""

# New image of sky subtracted galaxy
plt.figure()
plt.plot(sky_spectrum)
plt.xlabel("Wavelength pixel")
plt.ylabel("Median sky signal")
plt.title("Sky-subtracted Galaxy Spectrum")

plt.savefig("galaxy_sky_subtracted_spectrum.png", dpi=300)
plt.show()


# %%
print("Problem 11")
# NeAr lamp spectrum associated with UGC 9039 already bias and flat corrected as lamp_corrected.

#  Divide the corrected lamp image into the same 5-row stripes.
lamp_n_columns = lamp_corrected.shape[1]
lamp_stripes = lamp_corrected[stripe_start:stripe_stop, :].reshape(
    n_stripes, stripe_height, lamp_n_columns
)

# Take median of the five stripes
lamp_reduced = np.median(lamp_stripes, axis=1)

plt.figure()
plt.imshow(lamp_reduced, origin="lower", aspect="auto", cmap="gray")
plt.axhline(reference_row, color="orange", linestyle="--", # Compare each lamp stripe to the lamp stripe at the galaxy center
            label="Galaxy center stripe")
plt.xlabel("Wavelength pixel")
plt.ylabel("Stripe index")
plt.title("NeAr lamp spectra by stripe")
plt.colorbar(label="Median lamp signal")
plt.savefig("lamp_reduced_spectra.png", dpi=300)
plt.legend()
plt.show()

# Plot the lamp spectrum from the stripe at the galaxy center.
lamp_reference_spectrum = lamp_reduced[reference_row, :]
plt.figure()
plt.plot(lamp_reference_spectrum)
plt.xlabel("Wavelength pixel")
plt.ylabel("Median lamp signal")
plt.savefig("lamp_reference_spectrum.png", dpi=300)
plt.title(f"NeAr lamp spectrum at galaxy center stripe {reference_row}")
plt.show()

# %%
print("Problem 12")
lamp_reference_spectrum = lamp_reduced[reference_row] # Extract the 1Dlamp spectrum at the galaxy center stripe

# Use interp_xcorr to measure the shift of each stripe's lamp spectrum relative to the reference stripe.
lamp_shifts = np.empty(n_stripes)
for row in range(n_stripes):
    lamp_shifts[row] = interp_xcorr(
        lamp_reduced[row],
        lamp_reference_spectrum,
        max_lag=10.0, # Lags from −10 to +10 pixels.
    )

stripe_indices = np.arange(n_stripes)

plt.figure()
plt.plot(stripe_indices, lamp_shifts, "o-")
plt.axhline(0, color="gray", linestyle="--")
plt.xlabel("Stripe index")
plt.ylabel("Shift relative to reference (pixels)")
plt.savefig("lamp_shifts.png", dpi=300)
plt.title("Intrinsic shifts measured from the NeAr lamp")
plt.show()

# Calculate shifts for galaxy spectra using the same reference stripe.

# Subtract the same sky spectrum from every galaxy stripe.
galaxy_sky_reduced = galaxy_reduced - sky_spectrum
galaxy_reference = galaxy_sky_reduced[reference_row]

# Use interp_xcorr to measure the shift of each stripe's galaxy spectrum relative to the reference stripe.
galaxy_shifts = np.empty(n_stripes)
for row in range(n_stripes):
    galaxy_shifts[row] = interp_xcorr(
        galaxy_sky_reduced[row],
        galaxy_reference,
        max_lag=10.0,
    )


plt.figure()
plt.plot(stripe_indices, galaxy_shifts, "o-", label="Galaxy shifts")
plt.plot(stripe_indices, lamp_shifts, "--", label="Intrinsic lamp shifts")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(reference_row, color="gray", linestyle="--", label="Reference stripe")
plt.xlabel("Stripe index")
plt.ylabel("Shift relative to reference (original pixels)")
plt.savefig("galaxy_lamp_shifts.png", dpi=300)
plt.title("UGC 9039 shifts after initial sky subtraction")
plt.legend()
plt.show()

"""
The galaxy shifts differ from the smooth, smile-shaped
 instrumental shifts measured from the NeAr lamp. They 
 changed from negative to positive across the reference stripe, 
resembling the expected Doppler S-curve. Several measurements 
approached the lower cross-correlation search limit of −10 pixels, 
so their exact values are uncertain.
"""

# %%
print("Problem 13")

# Recall galaxy_reduced, the median of the spectrum stripes

stripe_first_rows = stripe_start + stripe_indices * stripe_height # Find lamp stripe limits within the original image limits
stripe_last_rows = stripe_first_rows + stripe_height - 1

sky_stripes = (stripe_first_rows >= sky_low) & (stripe_last_rows <= sky_high) # The limits called from galaxy spectra earlier

background_shift = np.mean(lamp_shifts[sky_stripes])  # Average shifts

print("Lamp stripes used for background:", stripe_indices[sky_stripes])
print(f"Average background shift: {background_shift:+.4f} pixels") # Still need to move or subtract the sky.

"""
Output:
Lamp stripes used for background: [44 45 46]
Average background shift: +0.3721 pixels
"""

sky_shifts = lamp_shifts - background_shift # Shift differences for each galaxy stripe

# Shift sky spectrum and subtract to remove the background from each galaxy stripe.
wavelength_pixels = np.arange(galaxy_reduced.shape[1], dtype=float) # Makes the horizontal pixel coordinates for one spectrum
galaxy_sky_aligned = galaxy_reduced.copy() # Reduce changes to original data.

for row in range(n_stripes): # Loop through each stripe and shift the sky spectrum to match the measured shift for that stripe.
    shifted_sky = splinterp(
        wavelength_pixels - sky_shifts[row],
        wavelength_pixels,
        sky_spectrum,
    )
    galaxy_sky_aligned[row] -= shifted_sky

# Use the same brightness scale in both panels.
vmin, vmax = np.nanpercentile(galaxy_sky_aligned, [5, 99])

# Plot the two sky-subtracted images side by side for comparison.
fig, axes = plt.subplots(2, 1, sharex=True)
axes[0].imshow(
    galaxy_sky_reduced, origin="lower", aspect="auto",
    cmap="gray", vmin=vmin, vmax=vmax,
)
axes[0].set_title("Initial sky subtraction")
axes[0].set_ylabel("Stripe index")

axes[1].imshow(
    galaxy_sky_aligned, origin="lower", aspect="auto",
    cmap="gray", vmin=vmin, vmax=vmax,
)
axes[1].set_title("Sky subtraction after aligning each stripe")
axes[1].set_ylabel("Stripe index")
axes[1].set_xlabel("Wavelength pixel")

plt.tight_layout()
plt.savefig("galaxy_sky_subtraction_comparison.png", dpi=300)
plt.show()

# Print value of a single pixel in the sky-subtracted galaxy image after alignment.
detector_y = 150
detector_x = 150
stripe_at_y = (detector_y - stripe_start) // stripe_height

sky_at_pixel = splinterp(
    np.array([detector_x - sky_shifts[stripe_at_y]]),
    wavelength_pixels,
    sky_spectrum,
)[0]
corrected_pixel = galaxy_corrected[detector_y, detector_x] - sky_at_pixel
print("Sky-subtracted galaxy pixel [150, 150]:", corrected_pixel)
"""
Output:
Sky-subtracted galaxy pixel [150, 150]: 27.92993305760097
"""

# %%
print("Problem 14")
# Recall variable galaxy_sky_aligned that is a copy of galaxy_reduced (the median of galaxy stripes)
galaxy_reference = galaxy_sky_aligned[reference_row]
max_doppler_lag = 20.0 # Tells interp_xcorr to search for the best match between −20 and +20 original pixels.

measured_shifts = np.empty(n_stripes)
for row in range(n_stripes): # Loop through each stripe and measure the Doppler shift relative to the reference stripe.
    measured_shifts[row] = interp_xcorr(
        galaxy_sky_aligned[row],
        galaxy_reference,
        max_lag=max_doppler_lag,
    )

# The galaxy lines themselves still carry the instrumental shift, so subtract the lamp shift measured relative to the center stripe.
doppler_shifts = measured_shifts - (lamp_shifts - lamp_shifts[reference_row])
stripe_indices = np.arange(n_stripes)

# Plot the Doppler shifts for each stripe relative to the reference stripe.
plt.figure()
plt.plot(stripe_indices, doppler_shifts, "o-")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(reference_row, color="gray", linestyle="--")
plt.xlabel("Stripe index")
plt.ylabel("Doppler shift (original pixels)")
plt.savefig("galaxy_doppler_shifts.png", dpi=300)
plt.title("UGC 9039 Doppler shifts before trimming")
plt.show()

# Trim the Doppler shifts to keep only those that are within the galaxy and not at the search limit.
stripe_center_rows = stripe_start + stripe_indices * stripe_height + stripe_height // 2
within_galaxy = (stripe_center_rows >= galaxy_lower) & ( # Stay within galaxy_lower and galaxy_upper to avoid edge effects and unreliable measurements.
    stripe_center_rows <= galaxy_upper
)
at_search_limit = np.isclose(np.abs(measured_shifts), max_doppler_lag) # np.isclosehecks whether each magnitude is equal to 20.0 within a small rounding tolerance.
good = within_galaxy & ~at_search_limit & np.isfinite(doppler_shifts)

# Clip edge, line above didn't catch the last stripe.
good &= stripe_indices <= 39

good_stripes = stripe_indices[good] # Fit into mask 'good'
good_detector_rows = stripe_center_rows[good]
good_shifts = doppler_shifts[good] # Pixel difference
print("Retained stripe indices:", good_stripes)
"""
Output:
Retained stripe indices: [ 8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
 32 33 34 35 36 37 38 39 40 41 42]
"""

# Plot the Doppler shifts for the retained stripes only "clipped".
plt.figure()
plt.plot(good_stripes, good_shifts, "o-")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(reference_row, color="gray", linestyle="--")
plt.xlabel("Stripe index")
plt.ylabel("Doppler shift (original pixels)")
plt.title("UGC 9039 Doppler shifts in the galaxy region")
plt.savefig("galaxy_doppler_shifts_clipped.png", dpi=300)
plt.show()

# %%
print("Problem 15")
# I already applied the lamp correction earlier in 'dopper_shifts'.
# Good_shifts are already corrected.

# Problem 15 is repetitive but plotting comparisons here:
plt.figure()
plt.plot(good_stripes, measured_shifts[good], "o-", label="Before lamp correction") # Good_shifts are already corrected earlier, the masked 'good' stripes.
plt.plot(good_stripes, good_shifts, "s--", label="After lamp correction")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(reference_row, color="gray", linestyle="--")
plt.xlabel("Stripe index")
plt.ylabel("Shift relative to galaxy center (original pixels)")
plt.title("UGC 9039 shifts before and after instrumental correction")
plt.savefig("galaxy_shifts_comparison.png", dpi=300)
plt.legend()
plt.show()


# %%
print("Problem 16")

# Plot the lamp reference spectrum for the stripe at the galaxy center.
lamp_pixels = np.arange(lamp_reference_spectrum.size)
fig, ax = plt.subplots(figsize=(12, 4))
ax.plot(lamp_pixels, lamp_reference_spectrum, color="black", linewidth=1) # Reference the lamp stripe at the same detector position.
ax.set_xlabel("Spectral pixel (x)")
ax.set_ylabel("Median lamp signal")
ax.set_title(f"Measured NeAr lamp spectrum — reference stripe {reference_row}")
ax.grid(alpha=0.25)
fig.tight_layout()
fig.savefig("lamp_reference_pixels.png", dpi=200, bbox_inches="tight")
plt.show()


# NIST Atomic Spectra Database Lines Data https://pml.nist.gov/cgi-bin/ASD/lines1.pl?spectra=Ne+I%3B+Ar+I&output_type=0&low_w=&upp_w=&unit=1&submit=Retrieve+Data&de=0&plot_out=0&I_scale_type=1&format=0&line_out=0&en_unit=0&output=0&bibrefs=1&page_size=15&show_obs_wl=1&show_calc_wl=1&unc_out=1&order_out=0&max_low_enrg=&show_av=2&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on
# Generate a NeAr line atlas: Ne I; Ar I
"""
Citation bibtex:

Kramida, A., Ralchenko, Yu., Reader, J., and NIST ASD 
Team (2024). NIST Atomic Spectra Database (ver. 5.12), 
[Online]. Available: https://physics.nist.gov/asd [2026,
 November 30]. National Institute of Standards and Technology, 
 Gaithersburg, MD. DOI: https://doi.org/10.18434/T4W30F

"""
# 'near_atlas_plot.png is the NeAr line atlas generated 

# %%
print("Problem 17")

# Plot the NeAr line atlas with the measured lamp spectrum for the stripe at the galaxy center.
left_guess = 6506.0
right_guess = 7178.0

approx_wavelength = np.linspace( # Gives each pixel in your measured lamp spectrum a guessed wavelength.
    left_guess, right_guess, lamp_reference_spectrum.size
)

plt.figure(figsize=(12, 4))
plt.plot(approx_wavelength, lamp_reference_spectrum, color="black")
plt.xlabel("Approximate air wavelength (Å)")
plt.ylabel("Median lamp signal")
plt.title("Measured NeAr lamp spectrum on an approximate wavelength axis")
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()


from scipy.optimize import curve_fit
from project_zeinabenton_supportfunctions import lamp_peak_model

# Exact observed air wavelengths from NIST line list.
atlas_wavelengths = [6532.8824, 7173.9380]
peak_centers = []

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, wavelength in zip(axes, atlas_wavelengths):

    # Find the measured peak within 3 Å of the atlas line on your adjusted axis.
    nearby = np.flatnonzero(np.abs(approx_wavelength - wavelength) <= 3.0) # Finds the detector pixel indices whose approximate wavelengths are within 3 Å.
    peak_pixel = nearby[np.argmax(lamp_reference_spectrum[nearby])] # Picks the brightest pixel in that region

    # Take the peak and up to four detector pixels on each side.
    start = max(0, peak_pixel - 4) # 4 is a try based on how narrow the plot looks.
    stop = min(lamp_pixels.size, peak_pixel + 5)
    x_fit = lamp_pixels[start:stop]
    y_fit = lamp_reference_spectrum[start:stop]

    baseline_guess = np.median([y_fit[0], y_fit[-1]]) # Signal values at the first and last pixels of the fit window.
    height_guess = lamp_reference_spectrum[peak_pixel] - baseline_guess

    params, _ = curve_fit(
        lamp_peak_model,
        x_fit,
        y_fit,
        p0=(baseline_guess, 1.0, peak_pixel, height_guess),
        bounds=(
            (-np.inf, 0.1, x_fit[0], 0.0),
            (np.inf, np.inf, x_fit[-1], np.inf),
        ),
    )

    center = params[2]
    peak_centers.append(center)
    print(f"Ne I {wavelength:.4f} Å: fitted center = {center:.4f} pixels")

    x_dense = np.linspace(x_fit[0], x_fit[-1], 200) # Creates 200 evenly spaced x-coordinates between the first and last detector pixels in the fit window.
    ax.plot(x_fit, y_fit, "o", label="Measured lamp")
    ax.plot(x_dense, lamp_peak_model(x_dense, *params), label="Gaussian fit")
    ax.axvline(center, color="gray", linestyle="--")
    ax.set_title(f"Ne I {wavelength:.4f} Å")
    ax.set_xlabel("Detector pixel")
    ax.set_ylabel("Lamp signal")
    ax.legend()

delta_wavelength = atlas_wavelengths[1] - atlas_wavelengths[0]
delta_pixels = peak_centers[1] - peak_centers[0]
dispersion = delta_wavelength / delta_pixels # Angstrom / pixel

print(f"Wavelength separation: {delta_wavelength:.4f} Å")
print(f"Pixel separation: {delta_pixels:.4f} pixels")
print(f"Dispersion: {dispersion:.6f} Å/pix")
plt.savefig("lamp_peak_model_dispersion.png", dpi=200, bbox_inches="tight")
fig.tight_layout()
plt.show()

"""
Output:
Ne I 6532.8824 Å: fitted center = 40.0029 pixels
Ne I 7173.9380 Å: fitted center = 1017.6302 pixels
Wavelength separation: 641.0556 Å
Pixel separation: 977.6273 pixels
Dispersion: 0.655726 Å/pix # Positive sign means wavelength increases toward the right

"""

# %%

print("Problem 18")
#Calculate velocity, aka radial velocity

# Measured Doppler shifts in pixels for the retained stripes

# Recall doppler_shifts, Q asks to check first galaxy center is 0.
center_shift = doppler_shifts[reference_row]
print(f"Galaxy-center shift: {center_shift:+.6f} pixels")

"""
Output:
Galaxy-center shift: +0.000000 pixels
"""

# Convert spectral pixel positions to wavelengths using the lamp calibration.
galaxy_pixels = np.arange(galaxy_sky_aligned.shape[1]) # galaxy_sky_aligned is the copy of  median of the five rows at each wavelength pixel, after sky subtraction and alignment.

galaxy_wavelengths = (
    atlas_wavelengths[0] # The first Ne I line in the NIST atlas, used as a reference point for the wavelength calibration.
    + (galaxy_pixels - peak_centers[0]) * dispersion # The difference in pixel position from the first Ne I line, multiplied by the dispersion, gives the wavelength offset for each pixel.
)

# Plot the galaxy-center spectrum to locate the reference feature.
plt.figure(figsize=(12, 4))
plt.plot(
    galaxy_wavelengths,
    galaxy_sky_aligned[reference_row],
    color="black"
)
plt.xlabel("Calibrated wavelength (Å)")
plt.ylabel("Galaxy signal")
plt.title("UGC 9039 galaxy-center spectrum")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()

# From plot above:
reference_wavelength = 6783

# Convert pixel shifts to angstroms
wavelength_shifts = good_shifts * dispersion # good_shifts are the Doppler shifts in pixels for the stripes.

# Calculate velocities relative to the galaxy center.
c = 299792.458  # km/s
v = c * wavelength_shifts / reference_wavelength

plt.figure()
plt.plot(good_stripes, v, "o-")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(
    reference_row,
    color="gray",
    linestyle="--",
    label="Galaxy center"
)
plt.xlabel("Stripe index")
plt.ylabel("Velocity relative to galaxy center (km/s)")
plt.title("UGC 9039 radial velocities")
plt.legend()
plt.tight_layout()
plt.savefig("galaxy_radial_velocities.png", dpi=300)
plt.show()



# %%
print("Problem 19")

# Calculate velocity residuals relative to a linear fit across the galaxy.

# Center the stripe coordinates at the galaxy center.
stripe_positions = good_stripes - reference_row # Need to center the stripe indices around the reference row for fitting.
coefficients = np.polyfit(stripe_positions, v, deg=3) # Polynomial fit of degree 3.
fitted_velocities = np.polyval(coefficients, stripe_positions)

# Residual = measured velocity minus fitted velocity.
residuals = v - fitted_velocities

residual_std = np.std(residuals, ddof=1)
print(f"Velocity uncertainty: {residual_std:.2f} km/s")
"""
Output:
Problem 19
Velocity uncertainty: 35.18 km/s
"""

# Plot the velocities and polynomial fit
smooth_positions = np.linspace(
    stripe_positions.min(), stripe_positions.max(), 300
)
smooth_velocities = np.polyval(coefficients, smooth_positions)

plt.figure()
plt.plot(good_stripes, v, "o", label="Measured velocities")
plt.plot(
    smooth_positions + reference_row,
    smooth_velocities,
    label="Cubic fit"
)
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(reference_row, color="gray", linestyle="--")
plt.xlabel("Stripe index")
plt.ylabel("Velocity relative to galaxy center (km/s)")
plt.title("UGC 9039 polynomial velocity fit")
plt.legend()
plt.tight_layout()
plt.savefig("galaxy_velocity_fit.png", dpi=300)
plt.show()

# Plot the residuals
plt.figure()
plt.plot(good_stripes, residuals, "o")
plt.axhline(0, color="gray", linestyle=":")
plt.axvline(
    reference_row, color="gray", linestyle="--",
    label="Galaxy center"
)
plt.xlabel("Stripe index")
plt.ylabel("Velocity residuals (km/s)")
plt.title("UGC 9039 radial velocity residuals")
plt.legend()
plt.tight_layout()
plt.savefig("galaxy_velocity_residuals.png", dpi=300)
plt.show()


# %%
print("Problem 20")

# Calculate distance using Hubble's law: distance = velocity / H0.
recession_velocity = 10100  # km/s
H0 = 67  # km/s/Mpc

distance = recession_velocity / H0
print(f"Distance to UGC 9039: {distance:.2f} Mpc")

"""
Output:
Problem 20
Distance to UGC 9039: 150.75 Mpc
"""

# %%
print("Problem 21")

galaxy_header = fits.getheader("galaxy/data/bs397n.fits")
for card in galaxy_header.cards: # card is a tuple of (keyword, value, comment).
    print(card)

"""
CCDSCALE=                0.468   
"""
spatial_scale = 0.468  # arcseconds per pixel

# Converting distance Mpc to kpc.
distance_kpc = distance * 1000

# Small-angle approximation: physical distance = distance * angle in radians. (Google)
kpc_per_pixel = distance_kpc * spatial_scale / 206265

# Recall galaxy_y, the row index of the galaxy center in the original image.
# Original detector-row offsets for spectra with good Doppler shifts.
pixel_offsets = good_detector_rows - galaxy_y

radial_distances = pixel_offsets * kpc_per_pixel # Convert pixel offsets to physical distances in kpc.

# Propagate the specified 0.5-pixel position uncertainty.
pixel_uncertainty = 0.5
radius_uncertainties = np.full( # np.full creates an array of the same shape as radial_distances, filled with the value pixel_uncertainty * kpc_per_pixel.
    radial_distances.shape,
    pixel_uncertainty * kpc_per_pixel,
    dtype=float
)

print(f"Spatial scale: {spatial_scale:.3f} arcsec/pixel")
print(f"Physical scale: {kpc_per_pixel:.3f} kpc/pixel")

"""
Output:
Spatial scale: 0.468 arcsec/pixel
Physical scale: 0.342 kpc/pixel

"""

for stripe, radius, uncertainty in zip( # zip combines the three arrays into tuples of (stripe, radius, uncertainty) for iteration.
    good_stripes, radial_distances, radius_uncertainties
):
    print(
        f"Stripe {stripe}: "
        f"{radius:+.3f} ± {uncertainty:.3f} kpc"
        
    )

"""
Problem 21
Stripe 8: -25.652 ± 0.171 kpc
Stripe 9: -23.942 ± 0.171 kpc
Stripe 10: -22.232 ± 0.171 kpc
Stripe 11: -20.522 ± 0.171 kpc
Stripe 12: -18.812 ± 0.171 kpc
Stripe 13: -17.102 ± 0.171 kpc
Stripe 14: -15.391 ± 0.171 kpc
Stripe 15: -13.681 ± 0.171 kpc
Stripe 16: -11.971 ± 0.171 kpc
Stripe 17: -10.261 ± 0.171 kpc
Stripe 18: -8.551 ± 0.171 kpc
Stripe 19: -6.841 ± 0.171 kpc
Stripe 20: -5.130 ± 0.171 kpc
Stripe 21: -3.420 ± 0.171 kpc
Stripe 22: -1.710 ± 0.171 kpc
Stripe 23: +0.000 ± 0.171 kpc
Stripe 24: +1.710 ± 0.171 kpc
Stripe 25: +3.420 ± 0.171 kpc
Stripe 26: +5.130 ± 0.171 kpc
Stripe 27: +6.841 ± 0.171 kpc
Stripe 28: +8.551 ± 0.171 kpc
Stripe 29: +10.261 ± 0.171 kpc
Stripe 30: +11.971 ± 0.171 kpc
Stripe 31: +13.681 ± 0.171 kpc
Stripe 32: +15.391 ± 0.171 kpc
Stripe 33: +17.102 ± 0.171 kpc
Stripe 34: +18.812 ± 0.171 kpc
Stripe 35: +20.522 ± 0.171 kpc
Stripe 36: +22.232 ± 0.171 kpc
Stripe 37: +23.942 ± 0.171 kpc
Stripe 38: +25.652 ± 0.171 kpc
Stripe 39: +27.363 ± 0.171 kpc
"""

# Radius is the positive distance from the galaxy center.
radii = np.abs(radial_distances)

# Chat GPT prompt: How to zoom in and show the uncertainty of a single point in matplotlib?
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
axes[0].errorbar(
    good_stripes, radii,
    yerr=radius_uncertainties,
    fmt="o", markersize=2,
    ecolor="black", elinewidth=1.5,
    capsize=4, capthick=1.5
)
axes[0].axvline(
    reference_row, color="gray", linestyle="--",
    label="Galaxy center"
)
axes[0].set_xlabel("Stripe index")
axes[0].set_ylabel("Projected radius (kpc)")
axes[0].set_title("All spectrum centers")
axes[0].legend()

# Zoom in on one spectrum to show its actual uncertainty.
zoom_index = np.flatnonzero(good_stripes == reference_row + 1)[0]

axes[1].errorbar(
    [good_stripes[zoom_index]], [radii[zoom_index]],
    yerr=[radius_uncertainties[zoom_index]],
    fmt="o", markersize=3,
    ecolor="black", elinewidth=1.5,
    capsize=6, capthick=1.5
)
axes[1].set_xlim(
    good_stripes[zoom_index] - 0.5,
    good_stripes[zoom_index] + 0.5
)
axes[1].set_ylim(
    radii[zoom_index] - 0.6,
    radii[zoom_index] + 0.6
)
axes[1].set_xticks([good_stripes[zoom_index]])
axes[1].set_xlabel("Stripe index")
axes[1].set_ylabel("Projected radius (kpc)")
axes[1].set_title(
    f"Zoom: uncertainty ±{radius_uncertainties[zoom_index]:.3f} kpc"
)

fig.suptitle("UGC 9039 spatial positions")
fig.tight_layout()
fig.savefig("radial_galaxy_positions.png", dpi=300)
plt.show()

"""
 Is this a reasonable scale for a spiral galaxy?

The measured spectra extend 25.652 kpc on one side of the 
center and 27.363 kpc on the other, spanning across approximately 
53 kpc ( measured diameter along the slit ). This is a reasonable scale for a large spiral galaxy.

"""

# %%
print("Problem 22")

# Googled circular-orbit relation.
G = 4.30091e-6 # kpc (km/s)^2 per solar mass
radii = np.abs(radial_distances) # Positive radii for mass calculation
enclosed_mass = v**2 * radii / G

for stripe, radius, mass in zip(good_stripes, radii, enclosed_mass):
    print(
        f"Stripe {stripe}: radius = {radius:.3f} kpc, "
        f"enclosed mass = {mass:.3e} solar masses"
    )

"""
Problem 22
Stripe 8: radius = 25.652 kpc, enclosed mass = 4.897e+11 solar masses
Stripe 9: radius = 23.942 kpc, enclosed mass = 4.747e+11 solar masses
Stripe 10: radius = 22.232 kpc, enclosed mass = 3.839e+11 solar masses
Stripe 11: radius = 20.522 kpc, enclosed mass = 3.342e+11 solar masses
Stripe 12: radius = 18.812 kpc, enclosed mass = 2.197e+11 solar masses
Stripe 13: radius = 17.102 kpc, enclosed mass = 1.938e+11 solar masses
Stripe 14: radius = 15.391 kpc, enclosed mass = 3.159e+11 solar masses
Stripe 15: radius = 13.681 kpc, enclosed mass = 2.620e+11 solar masses
Stripe 16: radius = 11.971 kpc, enclosed mass = 1.820e+11 solar masses
Stripe 17: radius = 10.261 kpc, enclosed mass = 1.049e+11 solar masses
Stripe 18: radius = 8.551 kpc, enclosed mass = 7.799e+10 solar masses
Stripe 19: radius = 6.841 kpc, enclosed mass = 5.801e+10 solar masses
Stripe 20: radius = 5.130 kpc, enclosed mass = 2.431e+10 solar masses
Stripe 21: radius = 3.420 kpc, enclosed mass = 1.086e+10 solar masses
Stripe 22: radius = 1.710 kpc, enclosed mass = 1.275e+09 solar masses
Stripe 23: radius = 0.000 kpc, enclosed mass = 0.000e+00 solar masses
Stripe 24: radius = 1.710 kpc, enclosed mass = 3.485e+08 solar masses
Stripe 25: radius = 3.420 kpc, enclosed mass = 9.648e+09 solar masses
Stripe 26: radius = 5.130 kpc, enclosed mass = 2.736e+10 solar masses
Stripe 27: radius = 6.841 kpc, enclosed mass = 5.444e+10 solar masses
Stripe 28: radius = 8.551 kpc, enclosed mass = 1.030e+11 solar masses
Stripe 29: radius = 10.261 kpc, enclosed mass = 1.417e+11 solar masses
Stripe 30: radius = 11.971 kpc, enclosed mass = 8.998e+10 solar masses
Stripe 31: radius = 13.681 kpc, enclosed mass = 1.428e+11 solar masses
Stripe 32: radius = 15.391 kpc, enclosed mass = 1.946e+11 solar masses
Stripe 33: radius = 17.102 kpc, enclosed mass = 2.428e+11 solar masses
Stripe 34: radius = 18.812 kpc, enclosed mass = 2.701e+11 solar masses
Stripe 35: radius = 20.522 kpc, enclosed mass = 3.156e+11 solar masses
Stripe 36: radius = 22.232 kpc, enclosed mass = 3.406e+11 solar masses
Stripe 37: radius = 23.942 kpc, enclosed mass = 4.118e+11 solar masses
Stripe 38: radius = 25.652 kpc, enclosed mass = 4.063e+11 solar masses
Stripe 39: radius = 27.363 kpc, enclosed mass = 4.178e+11 solar masses
"""

# Separate spectra by their original location on the detector.
side_1 = good_detector_rows <= galaxy_y # Include the center in both plots.
side_2 = good_detector_rows >= galaxy_y

# 2 sides because the galaxy is symmetric, the enclosed mass is plotted for each side separately.
for mask, side_name, filename in [
    (side_1, "Side 1: below the center row", "galaxy_mass_side1.png"), # Below references the detector row of the galaxy center, which is the bottom of the image.
    (side_2, "Side 2: above the center row", "galaxy_mass_side2.png"), # Above references the detector row of the galaxy center, which is the top of the image.
]:
    order = np.argsort(radii[mask]) # order the radii for plotting, so that the points are connected in increasing radius.

    plt.figure()
    plt.plot(
        radii[mask][order], # Puts them in order of increasing radius for plotting.
        enclosed_mass[mask][order] / 1e11, 
        "o-"
    )
    plt.xlabel("Projected radius (kpc)")
    plt.ylabel("Enclosed mass (10¹¹ solar masses)")
    plt.title(f"UGC 9039 — {side_name}")
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.show()

"""
The two sides give different enclosed-mass estimates, 
with dips near 13 and 16 kpc. Both sides are plotted 
separately using positive radii to preserve 
these differences. The dips may reflect velocity uncertainties
or departures from circular motion rather than actual 
decreases in enclosed mass. It is important to note the different 
sides from the center of the galaxy, as it can provide insights into the 
galaxy's dynamics and potential asymmetries in its mass distribution.
"""


# %%
print("Problem 23")

# Recall the velocity uncertainty is 'residual_std'

# Full propagation through M = v^2 * r / G.
mass_uncertainties = np.sqrt( # Written on seperate paper deriations, attached later as png.
    (2 * v * radii / G * residual_std)**2
    + (v**2 / G * radius_uncertainties)**2
)

for stripe, radius, mass, uncertainty in zip( # Adding uncertainty to the mass estimates.
    good_stripes, radii, enclosed_mass, mass_uncertainties
):
    print(
        f"Stripe {stripe}: radius = {radius:.3f} kpc, "
        f"mass = {mass:.3e} ± {uncertainty:.3e} solar masses"
    )

"""
Problem 23
Stripe 8: radius = 25.652 kpc, mass = 4.897e+11 ± 1.203e+11 solar masses
Stripe 9: radius = 23.942 kpc, mass = 4.747e+11 ± 1.144e+11 solar masses
Stripe 10: radius = 22.232 kpc, mass = 3.839e+11 ± 9.917e+10 solar masses
Stripe 11: radius = 20.522 kpc, mass = 3.342e+11 ± 8.891e+10 solar masses
Stripe 12: radius = 18.812 kpc, mass = 2.197e+11 ± 6.900e+10 solar masses
Stripe 13: radius = 17.102 kpc, mass = 1.938e+11 ± 6.181e+10 solar masses
Stripe 14: radius = 15.391 kpc, mass = 3.159e+11 ± 7.490e+10 solar masses
Stripe 15: radius = 13.681 kpc, mass = 2.620e+11 ± 6.433e+10 solar masses
Stripe 16: radius = 11.971 kpc, mass = 1.820e+11 ± 5.015e+10 solar masses
Stripe 17: radius = 10.261 kpc, mass = 1.049e+11 ± 3.524e+10 solar masses
Stripe 18: radius = 8.551 kpc, mass = 7.799e+10 ± 2.775e+10 solar masses
Stripe 19: radius = 6.841 kpc, mass = 5.801e+10 ± 2.142e+10 solar masses
Stripe 20: radius = 5.130 kpc, mass = 2.431e+10 ± 1.201e+10 solar masses
Stripe 21: radius = 3.420 kpc, mass = 1.086e+10 ± 6.563e+09 solar masses
Stripe 22: radius = 1.710 kpc, mass = 1.275e+09 ± 1.590e+09 solar masses
Stripe 23: radius = 0.000 kpc, mass = 0.000e+00 ± 0.000e+00 solar masses
Stripe 24: radius = 1.710 kpc, mass = 3.485e+08 ± 8.290e+08 solar masses
Stripe 25: radius = 3.420 kpc, mass = 9.648e+09 ± 6.183e+09 solar masses
Stripe 26: radius = 5.130 kpc, mass = 2.736e+10 ± 1.274e+10 solar masses
Stripe 27: radius = 6.841 kpc, mass = 5.444e+10 ± 2.075e+10 solar masses
Stripe 28: radius = 8.551 kpc, mass = 1.030e+11 ± 3.190e+10 solar masses
Stripe 29: radius = 10.261 kpc, mass = 1.417e+11 ± 4.099e+10 solar masses
Stripe 30: radius = 11.971 kpc, mass = 8.998e+10 ± 3.524e+10 solar masses
Stripe 31: radius = 13.681 kpc, mass = 1.428e+11 ± 4.746e+10 solar masses
Stripe 32: radius = 15.391 kpc, mass = 1.946e+11 ± 5.876e+10 solar masses
Stripe 33: radius = 17.102 kpc, mass = 2.428e+11 ± 6.918e+10 solar masses
Stripe 34: radius = 18.812 kpc, mass = 2.701e+11 ± 7.652e+10 solar masses
Stripe 35: radius = 20.522 kpc, mass = 3.156e+11 ± 8.639e+10 solar masses
Stripe 36: radius = 22.232 kpc, mass = 3.406e+11 ± 9.341e+10 solar masses
Stripe 37: radius = 23.942 kpc, mass = 4.118e+11 ± 1.066e+11 solar masses
Stripe 38: radius = 25.652 kpc, mass = 4.063e+11 ± 1.096e+11 solar masses
Stripe 39: radius = 27.363 kpc, mass = 4.178e+11 ± 1.148e+11 solar masses
"""

# Overplot new information on the previous enclosed-mass plot, now with uncertainties.
side_1 = good_detector_rows <= galaxy_y
side_2 = good_detector_rows >= galaxy_y

for mask, side_name, filename in [
    (
        side_1,
        "Side 1: smaller detector rows",
        "galaxy_mass_side1_with_uncertainties.png"
    ),
    (
        side_2,
        "Side 2: larger detector rows",
        "galaxy_mass_side2_with_uncertainties.png"
    ),
]:
    order = np.argsort(radii[mask])

    side_radii = radii[mask][order]
    side_mass = enclosed_mass[mask][order] / 1e11
    side_uncertainty = mass_uncertainties[mask][order] / 1e11

    plt.figure()

    # Original enclosed-mass curve from Q22.
    plt.plot(
        side_radii, side_mass, "o-",
        markersize=3, label="Enclosed mass"
    )

    plt.errorbar( # Error bars for the mass uncertainties, plotted on top of the enclosed-mass curve (new).
        side_radii, side_mass,
        yerr=side_uncertainty,
        fmt="none",
        ecolor="black",
        elinewidth=1,
        capsize=4,
        label="Mass uncertainty"
    )

    plt.xlabel("Projected radius (kpc)")
    plt.ylabel("Enclosed mass (10¹¹ solar masses)")
    plt.title(f"UGC 9039 — {side_name}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.show()


# %%
print("Problem 24")
"""
Googled about dark matter in relation to galactic enclosed mass.
# I will focus on proving the existence of dark matter in UGC 9039 based 
# on the contingency of enclosed mass always increasing with radius, 
# which is a key indicator of dark matter presence. However, it has to
# be compared to visible matter, which is the mass of stars and gas in the galaxy.
"""
# To start, light will be retrieved from sky-subtracted galaxy images, which is a proxy for the visible matter in the galaxy.
stripe_light = np.median(galaxy_sky_aligned, axis=1)

# Retain only the same spectra used for the velocity measurements earlier.
good_light = stripe_light[good_stripes]

print("Stripe | Radius (kpc) | Continuum signal")
for stripe, radius, light in zip(good_stripes, radii, good_light):
    print(f"{stripe:6d} | {radius:12.3f} | {light:16.3f}")

"""
Stripe | Radius (kpc) | Continuum signal
     8 |       25.652 |            1.904
     9 |       23.942 |            1.937
    10 |       22.232 |            3.461
    11 |       20.522 |            7.737
    12 |       18.812 |            8.132
    13 |       17.102 |            9.321
    14 |       15.391 |           11.514
    15 |       13.681 |           14.056
    16 |       11.971 |           18.770
    17 |       10.261 |           18.788
    18 |        8.551 |           19.739
    19 |        6.841 |           23.142
    20 |        5.130 |           32.404
    21 |        3.420 |           38.222
    22 |        1.710 |           57.284
    23 |        0.000 |           94.190
    24 |        1.710 |           56.678
    25 |        3.420 |           39.369
    26 |        5.130 |           32.306
    27 |        6.841 |           23.896
    28 |        8.551 |           18.873
    29 |       10.261 |           16.620
    30 |       11.971 |           15.298
    31 |       13.681 |           12.610
    32 |       15.391 |           11.516
    33 |       17.102 |           10.772
    34 |       18.812 |            9.415
    35 |       20.522 |            8.197
    36 |       22.232 |            6.333
    37 |       23.942 |            4.765
    38 |       25.652 |            3.082
    39 |       27.363 |            2.330

This shows the continuum signal declines strongly outward 
on both sides. To compare it to enclosed mass I need to
account for the increasing area of rings \(I(r)\,2\pi r\,dr\).
"""

 # Cumulative trapezoidal integration to compute the enclosed light as a function of radius.
try:
    from scipy.integrate import cumulative_trapezoid # EDIT: 12/2/26
except ImportError:
    from scipy.integrate import cumtrapz as cumulative_trapezoid

light_profiles = [] # List to store the light profiles for both sides of the galaxy.

for mask, label in [ # Labels for the two sides of the galaxy, based on their detector row positions relative to the galaxy center.
    (side_1, "Side 1"),
    (side_2, "Side 2"),
]:
    order = np.argsort(radii[mask]) # Repeated from earlier.

    r = radii[mask][order]
    intensity = good_light[mask][order]
    mass = enclosed_mass[mask][order]
    mass_error = mass_uncertainties[mask][order]

    # Ring-area weighting; light remains in arbitrary units. Formula is \(L(r) = \int_0^r I(r')\,2\pi r'\,dr'\).
    enclosed_light = cumulative_trapezoid(
        2 * np.pi * r * intensity, r, initial=0
    )

    light_profiles.append( # Store the results for later plotting.
        (label, r, enclosed_light, mass, mass_error)
    )


# Normalize the light-based model in the inner galaxy.
comparison_results = []

for label, r, light, mass, mass_error in light_profiles:
    inner = (r >= 3) & (r <= 8) # Limit of the inner galaxy and outer.

    weights = 1 / mass_error[inner]**2 # Weighting by the inverse square of the mass uncertainty.
    scale = ( # Scale factor to match the light-based mass to the dynamical mass in the inner galaxy.
        np.sum(weights * light[inner] * mass[inner])
        / np.sum(weights * light[inner]**2)
    )

    light_based_mass = scale * light # Scale the light profile to match the dynamical mass (dynamical refers to how it was estimated, same mass as before).

    print(f"\n{label}, outer radius {r[-1]:.2f} kpc")
    print(f"Dynamical mass: {mass[-1]:.3e} solar masses")
    print(
        f"Constant mass-to-light model: "
        f"{light_based_mass[-1]:.3e} solar masses"
    )
    print(
        f"Dynamical / light-based mass: "
        f"{mass[-1] / light_based_mass[-1]:.2f}"
    )

    comparison_results.append(
        (label, r, mass, mass_error, light_based_mass)
    )

"""
Output:
Side 1, outer radius 25.65 kpc
Dynamical mass: 4.897e+11 solar masses
Constant mass-to-light model: 1.834e+11 solar masses
Dynamical / light-based mass: 2.67

Side 2, outer radius 27.36 kpc
Dynamical mass: 4.178e+11 solar masses
Constant mass-to-light model: 1.947e+11 solar masses
Dynamical / light-based mass: 2.15
"""

# Plot the comparison of mass and light-based mass for both sides of the galaxy.
for label, r, mass, mass_error, light_based_mass in comparison_results:
    plt.figure()

    plt.errorbar(
        r, mass / 1e11,
        yerr=mass_error / 1e11, # Error calculated from the propagated uncertainties in the mass estimates.
        fmt="o", markersize=3, capsize=3,
        label="Dynamical mass"
    )
    plt.plot(
        r, light_based_mass / 1e11, "--",
        label="Constant mass-to-light model"
    )

    plt.xlabel("Projected radius (kpc)")
    plt.ylabel("Enclosed mass (10¹¹ solar masses)")
    plt.title(f"UGC 9039 — {label}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(
        f"galaxy_mass_light_{label.replace(' ', '_')}.png",
        dpi=300
    )
    plt.show()

"""
On both sides of UGC 9039, the enclosed mass inferred 
from orbital velocities exceeds the constant mass-to-light 
model at large radii. The outer mass ratios are 2.67 and 2.15
 respectively, indicating that mass is more extended than the
 observed stellar light. This supports the presence of dark matter, 
 subject to the model's assumptions about geometry, stellar
 mass-to-light ratio, and gas contribution. That suggests 
 additional matter contributing gravity without a corresponding 
 amount of stellar light, thus showing dark matter exists.
"""

# %%
