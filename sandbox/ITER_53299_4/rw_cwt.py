

import numpy as np
import matplotlib.pyplot as plt
import pywt
import h5py
from scipy.signal import savgol_filter, hilbert
from math import floor


# ============================================================
# User settings
# ============================================================

filename = "/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/n20_1e0/orb5_res.h5"

T_e = 31948.98043413
s_position = 0.3

# CWT settings
wavelet = "cmor1.5-1.0"
scales = np.geomspace(3, 100, 1000)

# Region affected by the early-time CWT boundary effect.
# This region is displayed but excluded from physical interpretation.
t_artifact_end = 5000.0

# Amplitude-saturation time, determined independently from the mode-amplitude
# evolution. It is a physical reference and does not have to coincide exactly
# with the beginning of the frequency-fit interval.
t_sat = 35000.0

# Manually entered fitting interval for the initial approximately monotonic
# frequency evolution in the vicinity of the saturation transition.
t_fit_start = 20000.0
t_fit_end = 40000.0

# Frequency limits used only for displaying the CWT panel.
frequency_plot_min = 5.0e-5
frequency_plot_max = 6e-4

# Set to True to normalize the CWT amplitude by its global maximum.
normalize_cwt_amplitude = True


# ============================================================
# CWT frequency extraction
# ============================================================

def extract_frequency_from_wavelet(
    phibar,
    s_array,
    t_array,
    s_position=0.3,
    wavelet="cmor1.5-1.0",
    scales=None,
):
    """Return the CWT spectrum and the smoothed maximum-amplitude ridge."""

    if scales is None:
        scales = np.geomspace(3, 100, 1000)

    position_index = floor(s_position * len(s_array))
    position_index = min(max(position_index, 0), len(s_array) - 1)

    signal = phibar[:, position_index]
    dt = t_array[1] - t_array[0]
    #########################__________________________________ADDED
    """
    cwt_matrix, frequencies = pywt.cwt(
        signal,
        scales,
        wavelet,
        sampling_period=dt,
    )
    """
    # --- START: Exponential growth removal & boundary reflection ---
    # 1. Estimate smooth zero-phase amplitude envelope (~2.5 wave periods)
    analytic = hilbert(signal)
    log_env = np.log(np.maximum(np.abs(analytic), 1e-300))
    win = int(round(2.5 / (3.7e-4 * dt))) | 1  # Ensure odd integer window
    win = min(max(win, 11), len(t_array) - (1 - len(t_array) % 2))
    smooth_env = np.exp(savgol_filter(log_env, window_length=win, polyorder=2))

    # 2. Divide out exponential growth
    norm_signal = signal / smooth_env

    # 3. Reflect boundaries before CWT so late-time edges don't bend the ridge
    pad = len(norm_signal) // 2
    padded_signal = np.pad(norm_signal, pad_width=pad, mode="reflect")

    cwt_matrix_pad, frequencies = pywt.cwt(
        padded_signal,
        scales,
        wavelet,
        sampling_period=dt,
    )
    cwt_matrix = cwt_matrix_pad[:, pad:pad + len(t_array)]
    # --- END: Exponential growth removal ---

    #__________________________________#####################Added to remove the growth__________


    amplitude = np.abs(cwt_matrix)

    maximum_indices = np.argmax(amplitude, axis=0)
    extracted_frequency = frequencies[maximum_indices]

    # Keep the original 21-point, second-order Savitzky-Golay smoothing.
    extracted_frequency_smooth = savgol_filter(
        extracted_frequency,
        window_length=21,
        polyorder=2,
    )

    print("Selected radial position s =", s_array[position_index])
    print("CWT frequency min/max =", frequencies.min(), frequencies.max())

    return (
        extracted_frequency_smooth,
        frequencies,
        amplitude,
        signal,
    )


# ============================================================
# Manual-window linear fit
# ============================================================

def fit_chirping_interval(t, frequency, t_fit_start, t_fit_end):
    """Fit the manually specified near-saturation monotonic interval."""

    if t_fit_start >= t_fit_end:
        raise ValueError("t_fit_start must be smaller than t_fit_end.")

    fit_mask = (
        (t >= t_fit_start)
        & (t <= t_fit_end)
        & np.isfinite(frequency)
    )

    if np.count_nonzero(fit_mask) < 2:
        raise ValueError("The selected fitting interval contains too few points.")

    t_selected = t[fit_mask]
    frequency_selected = frequency[fit_mask]

    coefficients = np.polyfit(
        t_selected,
        frequency_selected,
        deg=1,
    )

    slope = coefficients[0]
    intercept = coefficients[1]
    fitted_frequency = np.polyval(coefficients, t_selected)

    residuals = frequency_selected - fitted_frequency
    ss_residual = np.sum(residuals**2)
    ss_total = np.sum(
        (frequency_selected - np.mean(frequency_selected))**2
    )

    if ss_total > 0.0:
        r_squared = 1.0 - ss_residual / ss_total
    else:
        r_squared = np.nan

    print("\n========== Chirping fit ==========")
    print(f"Amplitude saturation time = {t_sat:.2f} Omega_i^(-1)")
    print(f"Fit start = {t_fit_start:.2f} Omega_i^(-1)")
    print(f"Fit end   = {t_fit_end:.2f} Omega_i^(-1)")
    print(f"Fitted slope df/dt = {slope:.6e} Omega_i^2")
    print(f"Fitted intercept   = {intercept:.6e} Omega_i")
    print(f"R^2                = {r_squared:.6f}")

    return {
        "mask": fit_mask,
        "time": t_selected,
        "frequency": frequency_selected,
        "fitted_frequency": fitted_frequency,
        "slope": slope,
        "intercept": intercept,
        "r_squared": r_squared,
    }


# ============================================================
#  CWT and fitting figure
# ============================================================

def plot_cwt_and_chirping_fit(
    t,
    frequencies,
    amplitude,
    extracted_frequency,
    fit_result,
    t_artifact_end,
    t_sat,
    t_fit_start,
    t_fit_end,
    frequency_plot_min,
    frequency_plot_max,
    normalize_amplitude=True,
):
    """Plot the two-dimensional CWT and the extracted ridge in one figure."""

    if normalize_amplitude:
        maximum_amplitude = np.nanmax(amplitude)
        if maximum_amplitude > 0.0:
            amplitude_to_plot = amplitude / maximum_amplitude
        else:
            amplitude_to_plot = amplitude
        colorbar_label = "Normalized CWT amplitude"
    else:
        amplitude_to_plot = amplitude
        colorbar_label = "CWT amplitude"

    # Plot only the selected display-frequency range. The full frequency
    # range is still used when extracting the maximum-amplitude ridge.
    frequency_mask = (
        (frequencies >= frequency_plot_min)
        & (frequencies <= frequency_plot_max)
    )

    fig, axes = plt.subplots(
        2,
        1,
        figsize=(11, 8),
        sharex=True,
        gridspec_kw={"height_ratios": [1.15, 1.0]},
    )

    # --------------------------------------------------------
    # Panel (a): two-dimensional CWT spectrum
    # --------------------------------------------------------

    color_mesh = axes[0].pcolormesh(
        t,
        frequencies[frequency_mask],
        amplitude_to_plot[frequency_mask, :],
        shading="auto",
        cmap="viridis",
    )

    axes[0].plot(
        t,
        extracted_frequency,
        color="white",
        lw=1.5,
        label="Maximum-amplitude CWT ridge",
    )

    axes[0].set_ylim(frequency_plot_min, frequency_plot_max)
    axes[0].set_ylabel(r"Frequency $f\,[\Omega_i]$")
    axes[0].set_title("(a) CWT time-frequency representation")
    axes[0].legend(loc="upper right", fontsize=10)

    colorbar = fig.colorbar(
        color_mesh,
        ax=axes[0],
        pad=0.015,
    )
    colorbar.set_label(colorbar_label)

    # --------------------------------------------------------
    # Panel (b): extracted ridge and linear fit
    # --------------------------------------------------------

    axes[1].plot(
        t,
        extracted_frequency,
        color="lightskyblue",
        lw=1.5,
        label="Complete CWT ridge",
    )

    axes[1].plot(
        fit_result["time"],
        fit_result["frequency"],
        color="blue",
        lw=2.5,
        label="Selected for fitting",
    )

    axes[1].plot(
        fit_result["time"],
        fit_result["fitted_frequency"],
        color="red",
        linestyle="--",
        lw=2.0,
        label=("Linear fit"),
        # label=("Linear fit"
        #     rf"Linear fit: $df/dt={fit_result['slope']:.2e}$, "
        #     rf"$R^2={fit_result['r_squared']:.3f}$"
        # ),
    )

    axes[1].set_xlabel(r"Time $t\,[\Omega_i^{-1}]$")
    axes[1].set_ylabel(r"Frequency $f\,[\Omega_i]$")
    axes[1].set_title("(b) Extracted frequency and chirping-rate fit")
    axes[1].grid(True, alpha=0.35)

    # --------------------------------------------------------
    # Regions and reference times shown consistently in both panels
    # --------------------------------------------------------

    for axis in axes:
        axis.axvspan(
            t[0],
            t_artifact_end,
            color="gray",
            alpha=0.18,
            label=(
                "CWT boundary-affected region"
                if axis is axes[1]
                else None
            ),
        )

        # axis.axvspan(
        #     t_fit_start,
        #     t_fit_end,
        #     color="orange",
        #     alpha=0.12,
        #     label=(
        #         "Fitting window"
        #         if axis is axes[1]
        #         else None
        #     ),
        # )

        axis.axvline(
            t_sat,
            color="green",
            linestyle="--",
            lw=1.8,
            label=(
                rf"Amplitude saturation $t_{{\rm sat}}={t_sat:.0f}$"
                if axis is axes[1]
                else None
            ),
        )

    axes[1].legend(
        loc="best",
        fontsize=10,
        frameon=True,
    )

    fig.tight_layout()
    plt.show()

def plot_chirping_fit(
    t,
    extracted_frequency,
    fit_result,
    t_artifact_end,
    t_sat,
):
    """Plot the extracted CWT ridge and chirping-rate fit."""

    fig, ax = plt.subplots(figsize=(9, 5))

    # Early-time region affected by the CWT boundary effect
    ax.axvspan(
        t[0],
        t_artifact_end,
        color="gray",
        alpha=0.18,
        label="CWT boundary-affected region",
    )

    # Complete CWT ridge
    ax.plot(
        t,
        extracted_frequency,
        color="lightskyblue",
        lw=1.5,
        label="Complete CWT ridge",
    )

    # Selected fitting interval
    ax.plot(
        fit_result["time"],
        fit_result["frequency"],
        color="blue",
        lw=2.5,
        label="Selected interval",
    )

    # Linear fit
    ax.plot(
        fit_result["time"],
        fit_result["fitted_frequency"],
        color="red",
        linestyle="--",
        lw=2.0,
        label="Linear fit",
    )

    # Amplitude-saturation time
    # ax.axvline(
    #     t_sat,
    #     color="green",
    #     linestyle="--",
    #     lw=1.8,
    #     label=rf"Amplitude saturation $t_{{\rm sat}}={t_sat:.0f}$",
    # )
    ax.set_title("Extracted frequency and chirping-rate fit")
    ax.set_xlabel(r"Time $t\,[\Omega_i^{-1}]$")
    ax.set_ylabel(r"Frequency $f\,[\Omega_i]$")
    ax.set_ylim(0.00036,0.000375)
    ax.grid(True, alpha=0.35)
    ax.legend(loc="best", fontsize=10, frameon=True)

    fig.tight_layout()
    plt.show()

# ============================================================
# Load ORB5 data
# ============================================================

with h5py.File(filename, "r") as h5file:
    phibar_time = np.asarray(
        h5file["/data/var2d/generic/potsc/time"]
    )
    phibar = np.asarray(
        h5file["/data/var2d/generic/potsc/data"]
    )[:,0]
    phibar_s = np.asarray(
        h5file["/data/var2d/generic/potsc/coord1"]
    )


# ============================================================
# Run CWT, fit the selected interval, and plot
# ============================================================

(
    extracted_frequency_smooth,
    cwt_frequencies,
    cwt_amplitude,
    selected_signal,
) = extract_frequency_from_wavelet(
    phibar,
    phibar_s,
    phibar_time,
    s_position=s_position,
    wavelet=wavelet,
    scales=scales,
)

fit_result = fit_chirping_interval(
    phibar_time,
    extracted_frequency_smooth,
    t_fit_start=t_fit_start,
    t_fit_end=t_fit_end,
)

plot_cwt_and_chirping_fit(
    t=phibar_time,
    frequencies=cwt_frequencies,
    amplitude=cwt_amplitude,
    extracted_frequency=extracted_frequency_smooth,
    fit_result=fit_result,
    t_artifact_end=t_artifact_end,
    t_sat=t_sat,
    t_fit_start=t_fit_start,
    t_fit_end=t_fit_end,
    frequency_plot_min=frequency_plot_min,
    frequency_plot_max=frequency_plot_max,
    normalize_amplitude=normalize_cwt_amplitude,
)

plot_chirping_fit(
    t=phibar_time,
    extracted_frequency=extracted_frequency_smooth,
    fit_result=fit_result,
    t_artifact_end=t_artifact_end,
    t_sat=t_sat,
)