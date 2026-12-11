import time
import numpy as np
import bilby
import gwsurrogate as gws
import matplotlib.pyplot as plt

from scipy.interpolate import CubicSpline
from gwpy.frequencyseries import FrequencySeries
from sequoiasxs.waveforms.nrybsur.nrh_waveform_conversion import nnsur_convert


def _planck_taper_time(t, taper_width):
    """Apply a smooth time-based Planck taper [0 -> 1] at the start of `t`."""
    if taper_width <= 0.0 or len(t) < 4:
        return np.ones_like(t, dtype=np.float64)
    t0 = float(t[0])
    t1 = t0 + float(taper_width)
    w = np.ones_like(t, dtype=np.float64)
    w[t <= t0] = 0.0
    mid = (t > t0) & (t < t1)
    if np.any(mid):
        x = (t[mid] - t0) / (t1 - t0)
        z = np.clip(1.0 / x + 1.0 / (x - 1.0), -700.0, 700.0)
        w[mid] = 1.0 / (np.exp(z) + 1.0)
    return w


nrh = gws.LoadSurrogate("NRHybSur3dq8")


def make_my_gen_func(dicc):
    """
    Build the time-domain source model used by the Bilby waveform generator.

    The function reads the low and reference frequencies from the
    configuration dictionary and returns a closure (my_gen_func) that
    evaluates the NRHybSur3dq8 surrogate for a given set of sampled
    parameters and resamples the result onto the time array of the data.

    INPUTS:
    -------

    -dicc: Configuration dictionary. The keys dicc["waveform"]["f_low"] and
    dicc["waveform"]["f_ref"] (Hz) are used.

    OUTPUTS:
    --------

    -my_gen_func: Function with signature my_gen_func(times, **kwargs) that
    returns a dictionary {"plus": h_plus, "cross": h_cross} with the two
    polarizations evaluated at "times". Specifically, it:
        1. Converts the sampled parameters to the LAL binary black hole
           convention (bilby.gw.conversion).
        2. Maps them to the surrogate arguments with nnsur_convert.
        3. Evaluates the surrogate with aligned spins [0, 0, chi] and
           the f_low and f_ref of the configuration, in SI units.
        4. Maps the surrogate time axis cyclically so that the merger peak
           (t = 0) sits at times[0], ringdown (0 <= tau <= t_post_max) sits
           at the start of times, and inspiral (tau < 0) wraps to the end.
        5. Applies a Planck taper at the start of the active inspiral window
           and interpolates the real and imaginary parts with cubic splines.
           Times outside the surrogate domain are set to zero.
    """
    wf_cfg = dicc.get("waveform", {})
    f_low_raw = wf_cfg.get("f_low", 0.0)
    f_ref_raw = wf_cfg.get("f_ref", 0.0)
    f_low = float(f_low_raw) if isinstance(f_low_raw, (int, float)) else 0.0
    f_ref = float(f_ref_raw) if isinstance(f_ref_raw, (int, float)) else 0.0

    def my_gen_func(times, **kwargs):

      
        converted_params = (
            bilby.gw.conversion
            .convert_to_lal_binary_black_hole_parameters(kwargs)[0]
        )

        out = nnsur_convert(times, **converted_params)

        domain, h, _ = nrh(
            q=out["q"],
            chiA0=[0.0, 0.0, out["chiA0"]],
            chiB0=[0.0, 0.0, out["chiB0"]],
            M=out["M"],
            dist_mpc=out["dist_mpc"],
            f_low=f_low,
            inclination=out["inclination"],
            f_ref=f_ref,
            phi_ref=out["phi_ref"],
            # mode_list=[(2, 2)],
            units="mks",
        )

        # plt.plot(h)
        # plt.savefig('despues2.png')
        # raise ValueError("Check the surrogate waveform. The plot has been saved as 'despues.png'.")
        domain = np.asarray(domain, dtype=np.float64)
        h = np.asarray(h).squeeze()

        # Cyclic relative time so merger peak (t=0) is at times[0] (index 0 modulo duration):
        # Ringdown (0 <= tau <= t_post_max) sits at the start of times.
        # Inspiral (tau < 0) wraps to the end of times.
        t_post_max = float(domain[-1]) + 0.01
        dt = times[1] - times[0]
        duration_local = len(times) * dt
        t_elapsed = times - times[0]
        times_rel = np.where(t_elapsed <= t_post_max, t_elapsed, t_elapsed - duration_local)

        t_win_min = -(duration_local - t_post_max)
        win_mask = domain >= t_win_min
        dom_win = domain[win_mask]
        h_win = h[win_mask]
        t_span = float(dom_win[-1] - dom_win[0]) if len(dom_win) > 1 else 0.0
        taper_w = min(0.15 * t_span, 1.5 / f_low if f_low > 0.0 else 0.05)
        w_taper = _planck_taper_time(dom_win, taper_w)
        hr = h_win.real * w_taper
        hi = h_win.imag * w_taper

        inside = (times_rel >= dom_win[0]) & (times_rel <= dom_win[-1])
        h_plus = np.zeros_like(times_rel, dtype=np.float64)
        h_cross = np.zeros_like(times_rel, dtype=np.float64)
        # if np.any(inside) and len(dom_win) >= 2:
        #     h_plus[inside] = np.interp(times_rel[inside], dom_win, hr)
        #     # In NR convention h = h_+ - i h_x, so h_cross = -Im(h)
        #     h_cross[inside] = np.interp(times_rel[inside], dom_win, -hi)
   
        if np.any(inside) and len(dom_win) >= 4:
            h_plus[inside] = CubicSpline(dom_win, hr)(times_rel[inside])
            # In NR convention h = h_+ - i h_x, so h_cross = -Im(h)
            h_cross[inside] = CubicSpline(dom_win, -hi)(times_rel[inside])

        return {
            "plus": h_plus,
            "cross": h_cross,
        }

    return my_gen_func

def nrh_waveform_generator(dicc, targ_keys):
    """
    Create the Bilby WaveformGenerator that uses the NRHybSur3dq8 surrogate.

    The generator works in the time domain, with the duration, sampling
    frequency and start time taken from the configuration dictionary, and
    uses the function built by make_my_gen_func as source model. The
    parameter conversion is the standard LAL binary black hole conversion
    of Bilby.

    INPUTS:
    -------

    -dicc: Configuration dictionary. The keys "duration", "sampling-frequency"
    and "start_time", plus the entries required by make_my_gen_func, are used.

    -targ_keys: Names of the parameters sampled in the inference. They are
    stored as the source parameter keys of the generator.

    OUTPUTS:
    --------

    -bilby.gw.waveform_generator.WaveformGenerator ready to be passed to the
    Bilby likelihood.
    """
    waveform_generator = bilby.gw.waveform_generator.WaveformGenerator(
        duration=float(dicc["duration"]),
        sampling_frequency=float(dicc["sampling-frequency"]),
        parameter_conversion=(
            bilby.gw.conversion
            .convert_to_lal_binary_black_hole_parameters
        ),
        time_domain_source_model=make_my_gen_func(dicc),
        frequency_domain_source_model=None,
        start_time=float(dicc["start_time"]),
    )

    waveform_generator.source_parameter_keys = set(targ_keys)

    return waveform_generator