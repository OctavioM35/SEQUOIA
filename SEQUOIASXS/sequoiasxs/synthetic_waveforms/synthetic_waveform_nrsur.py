import numpy as np
import bilby
import sxs
import matplotlib.pyplot as plt
from bilby.gw.detector import InterferometerList
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from gwsurrogate.surrogate import _sYlm

from sequoiasxs.waveforms.nrsur7dq4.nrsur_waveform_generator import nrsur, nrsur_waveform_generator
from sequoiasxs.waveforms.nrsur7dq4.nrsur_convert import nrsur_convert


# NRSur7dq4 permits modes 2 <= ell <= 4 (ellMax=4)
NRSUR_MODES = [(2, 2), (2, 1), (2, 0), (3, 3), (3, 2), (3, 1), (3, 0), (4, 4), (4, 3), (4, 2), (4, 1), (4, 0)]


def _get_float(d, key, default):
    val = d.get(key, default)
    try:
        return float(val)
    except (ValueError, TypeError):
        return float(default)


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


def synthetic_waveform_nrsur(dicc):
    """
    Inject (into H1 and L1, zero noise, flat PSD) a non-precessing,
    quasi-circular SXS waveform aligned with the one produced by
    `nrsur_waveform_generator` (NRSur7dq4) with the same parameters
    in the non-precessing regime.

    Time convention (identical to make_my_gen_func in nrsur_waveform_generator):
      - the NRSur7dq4 generator uses a cyclic convention placing the peak (t = 0) at
        `times[0]` (index 0), with the ringdown (0 <= tau <= T_end + 0.01) at the
        beginning and the inspiral (tau < 0) wrapped to the end of the array.
      - bilby shifts in frequency by (geocent_time - start_time), placing the
        peak at geocent_time.
    The SXS signal is constructed directly on that same grid; the orbital phase,
    fine time shift, global sign, and cross-polarization convention are tuned by
    maximizing the network overlap (H1+L1) against the NRSur7dq4 template.
    """
    # ---------------------------------------------------------
    # 1. Configuration
    # ---------------------------------------------------------
    total_mass = _get_float(dicc, "total_mass", 70.0)
    luminosity_distance_mpc = _get_float(dicc, "luminosity_distance", 50.0)
    fs = int(_get_float(dicc, "sampling-frequency", 4096))
    psd_value = _get_float(dicc, "psd_value", 1e-45)
    min_overlap = _get_float(dicc, "min_overlap", 0.99)

    theta = _get_float(dicc, "theta", 0.9)
    phi = _get_float(dicc, "phi", 0.0)
    ra = _get_float(dicc, "ra", 1.375)
    dec = _get_float(dicc, "dec", -1.21)
    psi = _get_float(dicc, "psi", 0.0)

    modes = dicc.get("modes", NRSUR_MODES)

    G = 6.67430e-11
    M_sun = 1.98847e30
    c = 299792458.0
    Mpc = 3.085677581e22
    M_sun_time = 4.9254909476412675e-6
    time_conversion = total_mass * M_sun_time

    gt_val = dicc.get("geocent_time", 1126259462.0)
    geocent_time = float(gt_val) if isinstance(gt_val, (int, float)) else 1126259462.0

    # ---------------------------------------------------------
    # 2. Load SXS + metadata + filters (non-precessing, quasi-circular, NRSur7dq4 domain)
    # ---------------------------------------------------------
    sxs_id = dicc["sxs"]
    try:
        sim_obj = sxs.load(sxs_id, ignore_deprecation=True)
    except Exception as e:
        print(e)
        sim_obj = sxs.load(sxs_id)
    h = sim_obj.h if hasattr(sim_obj, "h") else sim_obj

    m1_ref = h.metadata.get("reference_mass1")
    m2_ref = h.metadata.get("reference_mass2")
    if m1_ref is None or m2_ref is None:
        raise ValueError(f"Missing reference masses in SXS metadata for {sxs_id}.")
    m1_ref, m2_ref = float(m1_ref), float(m2_ref)

    spin1_ref = h.metadata.get("reference_dimensionless_spin1", [0.0, 0.0, 0.0])
    spin2_ref = h.metadata.get("reference_dimensionless_spin2", [0.0, 0.0, 0.0])

    in_plane_1 = float(np.hypot(spin1_ref[0], spin1_ref[1])) if hasattr(spin1_ref, "__getitem__") else 0.0
    in_plane_2 = float(np.hypot(spin2_ref[0], spin2_ref[1])) if hasattr(spin2_ref, "__getitem__") else 0.0
    if max(in_plane_1, in_plane_2) >= 1e-3:
        raise ValueError(
            f"{sxs_id} has precession (spin_xy = {max(in_plane_1, in_plane_2):.2e} >= 1e-3). Rejected"
        )

    ecc_raw = h.metadata.get("reference_eccentricity", None)
    ecc_str = str(ecc_raw).strip().lstrip("<") if ecc_raw is not None else "nan"
    try:
        ecc_val = float(ecc_str)
    except ValueError:
        ecc_val = np.inf
    if not np.isfinite(ecc_val) or ecc_val > 2e-3:
        raise ValueError(f"{sxs_id} is not quasi-circular (reference_eccentricity = {ecc_raw}). Rejected.")

    if m1_ref >= m2_ref:
        mass1 = total_mass * m1_ref / (m1_ref + m2_ref)
        mass2 = total_mass * m2_ref / (m1_ref + m2_ref)
        spin1, spin2 = spin1_ref, spin2_ref
    else:
        mass1 = total_mass * m2_ref / (m1_ref + m2_ref)
        mass2 = total_mass * m1_ref / (m1_ref + m2_ref)
        spin1, spin2 = spin2_ref, spin1_ref

    q_inj = float(mass2 / mass1)
    chirp_mass = float((mass1 * mass2) ** 0.6 / (mass1 + mass2) ** 0.2)
    chi_1 = float(spin1[2] if hasattr(spin1, "__getitem__") else spin1)
    chi_2 = float(spin2[2] if hasattr(spin2, "__getitem__") else spin2)

    # NRSur7dq4 validity domain: q <= 6 (trained on q <= 4), |chi| <= 0.8 (trained)
    if dicc.get("check_nrsur_domain", True):
        if q_inj < 1.0 / 6.0 - 1e-6:
            raise ValueError(f"{sxs_id}: q = 1/{1.0 / q_inj:.2f} fuera del dominio de NRSur7dq4 (q<=6). Rejected.")
        if max(abs(chi_1), abs(chi_2)) > 0.8 + 1e-3:
            raise ValueError(
                f"{sxs_id}: |chi| = {max(abs(chi_1), abs(chi_2)):.3f} > 0.8, fuera del dominio de NRSur7dq4. Rejected."
            )

    # Reference GW frequency (at the SXS reference time)
    f_orb_init = h.metadata.get("initial_orbital_frequency", None)
    if f_orb_init is None:
        f_orb_init = h.metadata.get("reference_orbital_frequency", 0.015)
    f_orb_val = float(f_orb_init[2] if hasattr(f_orb_init, "__getitem__") else f_orb_init)
    ref_orb_freq = h.metadata.get("reference_orbital_frequency", f_orb_val)
    ref_orb_z = abs(float(ref_orb_freq[2] if hasattr(ref_orb_freq, "__getitem__") else ref_orb_freq))
    f_ref_sxs = ref_orb_z * c**3 / (np.pi * G * total_mass * M_sun)
    if not np.isfinite(f_ref_sxs) or f_ref_sxs <= 0:
        raise ValueError(f"{sxs_id}: reference orbital frequency inválida ({f_ref_sxs}).")

    injection_parameters = {
        "mass_1": float(mass1),
        "mass_2": float(mass2),
        "mass_ratio": float(q_inj),
        "chirp_mass": float(chirp_mass),
        "luminosity_distance": float(luminosity_distance_mpc),
        "chi_1": float(chi_1),
        "chi_2": float(chi_2),
        "theta_jn": float(theta),
        "phase": float(phi),
        "ra": float(ra),
        "dec": float(dec),
        "psi": float(psi),
        "geocent_time": float(geocent_time),
    }

    # ---------------------------------------------------------
    # 3. SXS modes, peak (L2 norm of active modes), and SXS time window
    # ---------------------------------------------------------
    target_modes = set()
    for l_val, m_val in modes:
        target_modes.add((int(l_val), int(m_val)))
        target_modes.add((int(l_val), -int(m_val)))

    keep_indices = [i for i, (l_val, m_val) in enumerate(h.LM) if (int(l_val), int(m_val)) in target_modes]
    if not keep_indices:
        raise ValueError(f"None of the requested modes {modes} were found in {sxs_id}.")
    lm_active = [(int(h.LM[i][0]), int(h.LM[i][1])) for i in keep_indices]
    lm_index = {lm: k for k, lm in enumerate(lm_active)}
    if (2, 2) not in lm_index:
        raise ValueError("El modo (2,2) es necesario para el alineamiento.")

    h_data = np.array(h.ndarray, copy=True)
    keep_mask = np.zeros(len(h.LM), dtype=bool)
    keep_mask[keep_indices] = True
    h_data[:, ~keep_mask] = 0.0

    t_all = np.asarray(h.t)
    t_peak = t_all[np.argmax(np.linalg.norm(h_data, axis=1))]
    t_seconds_all = (t_all - t_peak) * time_conversion
    relaxation = float(h.metadata.get("relaxation_time", t_all[0]))
    t_start_sxs_s = (max(relaxation, float(t_all[0])) - t_peak) * time_conversion
    t_end_sxs_s = float((t_all[-1] - t_peak) * time_conversion)

    # ---------------------------------------------------------
    # 4. NRSur7dq4 side: surrogate f_low/f_ref and time domain
    #    (uses the same parameter conversion as nrsur_waveform_generator)
    # ---------------------------------------------------------
    t_prov = geocent_time + np.arange(int(2 * fs)) / fs
    conv0 = bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters(dict(injection_parameters))[0]
    out0 = nrsur_convert(t_prov, **conv0)
    chiA0_vec = np.asarray(out0["chiA0"], dtype=float)
    chiB0_vec = np.asarray(out0["chiB0"], dtype=float)
    chiA0_np = [0.0, 0.0, float(chiA0_vec[2])]
    chiB0_np = [0.0, 0.0, float(chiB0_vec[2])]

    def _call_nrsur(f_low_wf, f_ref_wf, with_modes=False):
        return nrsur(
            q=out0["q"],
            chiA0=chiA0_np,
            chiB0=chiB0_np,
            M=out0["M"],
            dist_mpc=out0["dist_mpc"],
            f_low=float(f_low_wf),
            f_ref=float(f_ref_wf),
            inclination=None if with_modes else out0["inclination"],
            dt=1.0 / fs,
            phi_ref=out0["phi_ref"],
            ellMax=int(dicc.get("ellMax", 4)),
            units="mks",
        )

    # NRSur7dq4 covers [-4300 M, +100 M]; using f_low=0.0 and f_ref=0.0 takes the full
    # surrogate domain without failing on omega_ref < omega_0 during sampling.
    f_low_wf, f_ref_wf = 0.0, 0.0
    try:
        domain_nrsur, _, _ = _call_nrsur(f_low_wf, f_ref_wf)
    except Exception as e:
        raise RuntimeError(f"NRSur7dq4 no pudo generar la waveform para {sxs_id}: {e}") from e

    domain_nrsur = np.asarray(domain_nrsur, dtype=float)
    t_start_nrsur = float(domain_nrsur[0])
    T_end = float(domain_nrsur[-1])
    if not (t_start_nrsur < 0.0 < T_end):
        raise ValueError(f"Dominio NRSur7dq4 inesperado: [{t_start_nrsur}, {T_end}] s (se esperaba pico en t=0).")

    dicc.setdefault("waveform", {})
    dicc["waveform"]["f_low"] = float(f_low_wf)
    dicc["waveform"]["f_ref"] = float(f_ref_wf)
    dicc["waveform"]["reference-frequency"] = float(f_ref_wf)

    # Useful SXS window and segment duration
    t_win_start = max(t_start_sxs_s, t_start_nrsur)
    t_win_end = min(t_end_sxs_s, T_end)
    if t_win_end <= t_win_start:
        raise ValueError(f"{sxs_id}: ventana SXS vacía.")

    signal_length = abs(t_start_nrsur) + T_end          # total length of NRSur7dq4 template
    min_required_duration = signal_length + 0.6
    if "duration" in dicc and isinstance(dicc["duration"], (int, float)) and dicc["duration"] >= min_required_duration:
        duration = float(dicc["duration"])
    else:
        duration = float(max(2.0, 2 ** int(np.ceil(np.log2(min_required_duration)))))

    N = int(round(duration * fs))
    N -= N % 2

    # The NRSur generator places the end of the surrogate at the last sample -> the entire signal
    # lies before geocent_time after bilby's time shift. 0.3 s margin after t_c.
    t_merger_offset = duration - 0.3
    start_time = geocent_time - t_merger_offset

    dicc["geocent_time"] = float(geocent_time)
    dicc["start_time"] = float(start_time)
    dicc["duration"] = float(duration)
    dicc["sampling-frequency"] = int(fs)
    dicc["t_merger_offset"] = float(t_merger_offset)
    dicc["nrsur_t_end"] = float(T_end)

    # Time (from peak) of each sample on the NRSur generator's cyclic grid:
    #   ringdown (0 <= tau <= T_end + 0.01) at the beginning; inspiral (tau < 0) wrapped at the end.
    t_elapsed = np.arange(N) / fs
    t_post_max = T_end + 0.01
    t_arr = np.where(t_elapsed <= t_post_max, t_elapsed, t_elapsed - duration)

    # ---------------------------------------------------------
    # 5. SXS modes -> uniform grid (cubic spline), taper, and f_min
    # ---------------------------------------------------------
    valid_sxs = (t_seconds_all >= t_win_start) & (t_seconds_all <= t_win_end)
    t_src = t_seconds_all[valid_sxs]
    if len(t_src) < 10:
        raise ValueError(f"{sxs_id}: muy pocas muestras SXS en la ventana.")
    t_u = np.arange(t_src[0], t_src[-1], 1.0 / fs)
    n_u = len(t_u)
    n_active = len(keep_indices)

    modes_u_r = np.zeros((n_active, n_u), dtype=np.float64)
    modes_u_i = np.zeros((n_active, n_u), dtype=np.float64)
    for k, idx_mode in enumerate(keep_indices):
        cs = CubicSpline(t_src, h_data[valid_sxs, idx_mode])
        hk = cs(t_u)
        modes_u_r[k] = hk.real
        modes_u_i[k] = hk.imag

    k22 = lm_index[(2, 2)]
    dphi_init = np.gradient(np.unwrap(np.angle(modes_u_r[k22] + 1j * modes_u_i[k22])), t_u)
    f_gw_start = abs(float(dphi_init[min(5, n_u - 2)])) / (2.0 * np.pi)

    t_span_u = float(t_u[-1] - t_u[0])
    taper_w_sxs = min(0.15 * t_span_u, max(0.04, 1.5 / max(f_gw_start, 10.0)))
    w_taper_sxs = _planck_taper_time(t_u, taper_w_sxs)
    modes_u_r *= w_taper_sxs
    modes_u_i *= w_taper_sxs
    modes_c = modes_u_r + 1j * modes_u_i            # (n_active, n_u) complex, already tapered

    h22_u = modes_c[k22]
    idx_fstart = int(np.searchsorted(t_u, t_u[0] + taper_w_sxs)) + 5
    idx_fstart = min(idx_fstart, n_u - 2)
    dphi_dt = np.gradient(np.unwrap(np.angle(h22_u)), t_u)
    f_start_trimmed = abs(float(dphi_dt[idx_fstart])) / (2.0 * np.pi)
    f_min = float(max(32.0, f_start_trimmed * 1.9))

    dicc["waveform"]["minimum-frequency"] = float(f_min)

    # Modes on the generator grid, grouped by m (orbital rotation only
    # depends on m): G_m(t) = factor * sum_l  sYlm(l,m) * h_lm(t)
    factor = (G * total_mass * M_sun) / (c**2 * luminosity_distance_mpc * Mpc)
    inside = (t_arr >= t_u[0]) & (t_arr <= t_u[-1])
    G_m = {}
    for k, (l_val, m_val) in enumerate(lm_active):
        arr = np.zeros(N, dtype=np.complex128)
        arr[inside] = CubicSpline(t_u, modes_c[k])(t_arr[inside])
        ylm = _sYlm(-2, int(l_val), int(m_val), float(theta), float(-phi))
        G_m[m_val] = G_m.get(m_val, 0.0) + factor * ylm * arr

    # ---------------------------------------------------------
    # 6. Interferometers, response kernels, and NRSur7dq4 template
    # ---------------------------------------------------------
    nf = N // 2 + 1
    freqs = np.linspace(0.0, fs / 2.0, nf)
    df = freqs[1] - freqs[0]
    psd_array = np.full(nf, psd_value)
    w = 4.0 * df / psd_value

    ifo_list = []
    for name in ("H1", "L1"):
        ifo = bilby.gw.detector.get_empty_interferometer(name)
        ifo.power_spectral_density = bilby.gw.detector.PowerSpectralDensity(
            frequency_array=freqs, psd_array=psd_array
        )
        ifo.minimum_frequency = float(f_min)
        ifo.maximum_frequency = float(fs / 2)
        ifo.strain_data.roll_off = 0.0
        ifo.set_strain_data_from_zero_noise(sampling_frequency=fs, duration=duration, start_time=start_time)
        ifo.strain_data.roll_off = 0.0
        ifo_list.append(ifo)
    names = [ifo.name for ifo in ifo_list]
    mask_f = np.asarray(ifo_list[0].strain_data.frequency_mask, dtype=bool)

    # Response is linear in (h+, hx): h_det = A*h+ + B*hx (includes time delay and bilby mask)
    ones = np.ones(nf, dtype=np.complex128)
    zeros = np.zeros(nf, dtype=np.complex128)
    A_k, B_k = {}, {}
    for ifo in ifo_list:
        A_k[ifo.name] = np.asarray(ifo.get_detector_response({"plus": ones, "cross": zeros}, injection_parameters))
        B_k[ifo.name] = np.asarray(ifo.get_detector_response({"plus": zeros, "cross": ones}, injection_parameters))

    def _det(hp_f, hc_f):
        return {n: A_k[n] * hp_f + B_k[n] * hc_f for n in names}

    def _ip(x, y, keys=None):
        keys = names if keys is None else keys
        return w * sum(float(np.real(np.sum(x[n][mask_f] * np.conj(y[n][mask_f])))) for n in keys)

    def _xcorr(x, y, keys=None):
        keys = names if keys is None else keys
        spec_pos = np.zeros(nf, dtype=np.complex128)
        for n in keys:
            spec_pos[mask_f] += w * x[n][mask_f] * np.conj(y[n][mask_f])
        spec = np.zeros(N, dtype=np.complex128)
        spec[:nf] = spec_pos
        return np.fft.ifft(spec) * N

    def _lag(idx):
        return (idx if idx < N // 2 else idx - N) / fs

    # Template: exact waveform seen by the likelihood
    wf_gen = nrsur_waveform_generator(dicc, list(injection_parameters.keys()))
    pols_nrsur = wf_gen.frequency_domain_strain(injection_parameters)
    n_sig = {ifo.name: np.asarray(ifo.get_detector_response(pols_nrsur, injection_parameters)) for ifo in ifo_list}
    norm_n = _ip(n_sig, n_sig)

    # Consistency check of the time domain used
    out_chk = nrsur_convert(wf_gen.time_array, **conv0)
    if abs(out_chk["M"] - out0["M"]) > 1e-9 * abs(out0["M"]):
        print("  [aviso] nrsur_convert depende de `times`; revisa el dominio del surrogate.")

    # ---------------------------------------------------------
    # 7. Alignment: orbital phase, global sign, hx convention, and time shift
    # ---------------------------------------------------------
    def _sxs_pols(dphi, csign):
        Hc = np.zeros(N, dtype=np.complex128)
        for m_val, Gm in G_m.items():
            Hc += Gm * np.exp(-1j * m_val * dphi)
        hp_f, _ = bilby.core.utils.nfft(Hc.real, fs)
        hc_f, _ = bilby.core.utils.nfft(-csign * Hc.imag, fs)
        return hp_f, hc_f

    # 7.1 Coarse sweep: 2 hx conventions x 72 orbital phases; for each one,
    #     maximize the correlation over time lag (real part => fixes global sign)
    best = {"score": -1.0}
    for csign in (1.0, -1.0):
        for dphi in np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False):
            hp_f, hc_f = _sxs_pols(dphi, csign)
            s = _det(hp_f, hc_f)
            corr = _xcorr(s, n_sig)
            re = corr.real
            idx = int(np.argmax(np.abs(re)))
            score = float(abs(re[idx]) / np.sqrt(_ip(s, s) * norm_n))
            if score > best["score"]:
                sgn = 1.0 if re[idx] >= 0 else -1.0
                y = sgn * re
                ym1, y0, yp1 = float(y[(idx - 1) % N]), float(y[idx]), float(y[(idx + 1) % N])
                den = ym1 - 2.0 * y0 + yp1
                frac = float(np.clip(0.5 * (ym1 - yp1) / den, -0.5, 0.5)) if abs(den) > 1e-30 else 0.0
                idx_signed = (idx if idx < N // 2 else idx - N) + frac
                best = {"score": score, "dphi": float(dphi), "csign": csign, "sgn": sgn, "tau": idx_signed / fs}

    csign, sgn = best["csign"], best["sgn"]

    # 7.2 Continuous refinement (orbital phase, time lag) on direct network overlap
    def _neg_overlap(x):
        dphi, tau_samp = x
        hp_f, hc_f = _sxs_pols(dphi, csign)
        sh = np.exp(2j * np.pi * freqs * (tau_samp / fs))      # advance signal by tau (aligns with template)
        s = _det(hp_f * sh, hc_f * sh)
        return -sgn * _ip(s, n_sig) / np.sqrt(_ip(s, s) * norm_n)

    x0 = np.array([best["dphi"], best["tau"] * fs])
    simplex = np.array([x0, x0 + [0.05, 0.0], x0 + [0.0, 0.3]])
    res = minimize(
        _neg_overlap, x0, method="Nelder-Mead",
        options={"initial_simplex": simplex, "xatol": 1e-7, "fatol": 1e-12, "maxiter": 800},
    )
    x_best = res.x if -res.fun >= -_neg_overlap(x0) else x0
    best_dphi, best_tau = float(x_best[0]), float(x_best[1] / fs)

    # 7.3 Final synthesis
    hp_f, hc_f = _sxs_pols(best_dphi, csign)
    sh = np.exp(2j * np.pi * freqs * best_tau)
    polarizations = {"plus": sgn * hp_f * sh, "cross": sgn * hc_f * sh}

    # ---------------------------------------------------------
    # 8. Injection into H1 and L1
    # ---------------------------------------------------------
    signals = {}
    for ifo in ifo_list:
        ifo.inject_signal(parameters=injection_parameters, injection_polarizations=polarizations)
        signals[ifo.name] = np.asarray(ifo.get_detector_response(polarizations, injection_parameters))
    ifos = InterferometerList(ifo_list)

    h_plus_sxs = bilby.core.utils.infft(polarizations["plus"], fs)
    h_cross_sxs = bilby.core.utils.infft(polarizations["cross"], fs)
    signal_h1_td = bilby.core.utils.infft(signals["H1"], fs)
    h_plus_nrsur = bilby.core.utils.infft(np.asarray(pols_nrsur["plus"]), fs)
    h_cross_nrsur = bilby.core.utils.infft(np.asarray(pols_nrsur["cross"]), fs)

    # ---------------------------------------------------------
    # 9. Diagnostics and overlap
    # ---------------------------------------------------------
    print("=== Injection Summary & Validation Tests (NRSur7dq4 non-precessing) ===")
    print(f"  SXS: {sxs_id} | q = {q_inj:.4f} | chi1 = {chi_1:+.4f} | chi2 = {chi_2:+.4f} | M = {total_mass:.1f} Msun")
    print(f"  Surrogate f_low = {f_low_wf:.2f} Hz | f_ref = {f_ref_wf:.2f} Hz | f_min(likelihood) = {f_min:.2f} Hz")
    print(f"  duration = {duration:.1f} s | T_end(NRSur) = {T_end*1e3:.2f} ms | pico NRSur en t_c - {T_end*1e3 + 1e3/fs:.2f} ms")
    print(f"  Alineamiento: dphi_orb = {best_dphi:+.4f} rad | dt = {best_tau*1e3:+.4f} ms | "
          f"signo global = {sgn:+.0f} | convención hx = {'-Im(h)  (h = h+ - i hx)' if csign > 0 else '+Im(h)  (como make_my_gen_func con h = h+ - i hx)'}")

    snr_dict = {}
    for ifo in ifos:
        snr_dict[ifo.name] = float(np.sqrt(np.real(ifo.optimal_snr_squared(signals[ifo.name]))))
        print(f"  {ifo.name} optimal SNR          : {snr_dict[ifo.name]:.4f}")
    print(f"  Network optimal SNR     : {np.sqrt(sum(s**2 for s in snr_dict.values())):.4f}")

    overlaps = {}
    for n in names:
        o = _ip(signals, n_sig, [n]) / np.sqrt(_ip(signals, signals, [n]) * _ip(n_sig, n_sig, [n]))
        overlaps[n] = float(o)
    norm_s = _ip(signals, signals)
    direct_overlap = float(_ip(signals, n_sig) / np.sqrt(norm_s * norm_n))

    corr = _xcorr(signals, n_sig)
    idx_max = int(np.argmax(np.abs(corr)))
    max_overlap = float(np.abs(corr[idx_max]) / np.sqrt(norm_s * norm_n))
    dt_res = _lag(idx_max)
    dphi_res = float(np.angle(corr[idx_max]))

    print(f"  Direct Overlap H1 / L1  : {overlaps['H1']:.6f} / {overlaps['L1']:.6f}")
    print(f"  Direct Overlap (net)    : {direct_overlap:.6f} (Mismatch: {1.0 - direct_overlap:.2e})")
    print(f"  Max Overlap (t_c, phi)  : {max_overlap:.6f} (dt: {dt_res*1e3:.3f} ms, dphi: {dphi_res:+.4f} rad)")

    # Verify linear kernel against bilby
    kern = _det(polarizations["plus"], polarizations["cross"])
    k_err = max(float(np.max(np.abs(kern[n] - signals[n]))) / (float(np.max(np.abs(signals[n]))) + 1e-300) for n in names)
    if k_err > 1e-8:
        print(f"  [aviso] núcleo lineal vs bilby: error relativo {k_err:.2e}")

    # Mode-by-mode comparison at t = -0.02 s relative to the NRSur7dq4 template peak
    try:
        dom_m, hm_nrsur, _ = _call_nrsur(f_low_wf, f_ref_wf, with_modes=True)
        dom_m = np.asarray(dom_m, dtype=float)
        if isinstance(hm_nrsur, dict):
            t_probe = -0.02
            for (l_v, m_v) in [(2, 2), (3, 3), (2, 1), (4, 4)]:
                if (l_v, m_v) in hm_nrsur and (l_v, m_v) in lm_index:
                    k = lm_index[(l_v, m_v)]
                    s_c = sgn * factor * modes_c[k] * np.exp(-1j * m_v * best_dphi)
                    s_val = np.interp(t_probe + best_tau, t_u, s_c.real) + 1j * np.interp(t_probe + best_tau, t_u, s_c.imag)
                    n_arr = np.asarray(hm_nrsur[(l_v, m_v)])
                    n_val = np.interp(t_probe, dom_m, n_arr.real) + 1j * np.interp(t_probe, dom_m, n_arr.imag)
                    amp_ratio = abs(s_val) / (abs(n_val) + 1e-35)
                    ph = f"{float(np.angle(s_val * np.conj(n_val))):+.4f} rad" if csign > 0 else "n/a (hx conjugada)"
                    print(f"  Mode ({l_v},{m_v})              -> amp_ratio: {amp_ratio:.4f} | dphi: {ph}")
    except Exception as e:
        print(f"  [aviso] comparación modo a modo no disponible: {e}")

    # if direct_overlap < min_overlap:
    #     raise ValueError(
    #         f"Simulation {sxs_id} rejected: Direct Overlap (net) = {direct_overlap:.6f} < {min_overlap:.4f} "
    #         f"(would cause systematic bias in mass_ratio and spins)."
    #     )

    dicc["signal"] = [signal_h1_td, h_cross_sxs, h_plus_sxs]
    dicc["signals_fd"] = signals
    dicc["inyection"] = injection_parameters
    dicc["chirp_mass"] = float(chirp_mass)
    dicc["overlap"] = {
        "direct_net": direct_overlap, "direct_H1": overlaps["H1"], "direct_L1": overlaps["L1"],
        "max_net": max_overlap, "dphi_orb": best_dphi, "dt": best_tau, "global_sign": sgn, "cross_sign": csign,
    }
    dicc["snr"] = {
        "H1": snr_dict.get("H1"),
        "L1": snr_dict.get("L1"),
        "network": float(np.sqrt(sum(s**2 for s in snr_dict.values()))),
    }

    # ---------------------------------------------------------
    # 10. Plots
    # ---------------------------------------------------------
    times = start_time + np.arange(N) / fs
    t_rel = times - geocent_time
    sig_h1_nrsur = bilby.core.utils.infft(n_sig["H1"], fs)
    plt.figure(figsize=(9, 4))
    plt.plot(t_rel, signal_h1_td, label="H1 (SXS inyectada)", lw=1.2)
    plt.plot(t_rel, sig_h1_nrsur, "--", label="H1 (template NRSur7dq4)", lw=1.0, alpha=0.85)
    plt.xlim(-(T_end + 0.5), 0.03)
    plt.xlabel(r"$t - t_c$ (s)")
    plt.ylabel("Strain")
    plt.title(f"H1: SXS vs NRSur7dq4 (overlap net = {direct_overlap:.5f})")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig("signal_H1_strain.png", dpi=200)
    plt.close()

    order = np.argsort(t_arr)
    t_plot = t_arr[order]
    plt.figure(figsize=(9, 4))
    plt.plot(t_plot, h_plus_sxs[order], label=r"$h_+$ (SXS)", lw=1.2)
    plt.plot(t_plot, h_cross_sxs[order], label=r"$h_\times$ (SXS)", lw=1.2, alpha=0.85)
    plt.plot(t_plot, h_plus_nrsur[order], "k--", label=r"$h_+$ (NRSur7dq4)", lw=0.9)
    plt.plot(t_plot, h_cross_nrsur[order], "r--", label=r"$h_\times$ (NRSur7dq4)", lw=0.9)
    plt.xlim(-0.5, T_end)
    plt.xlabel(r"$t - t_{\mathrm{peak}}$ (s)")
    plt.ylabel("Strain")
    plt.title("Polarizations: SXS vs NRSur7dq4")
    plt.grid(True, alpha=0.3)
    plt.legend(ncol=2, fontsize=8)
    plt.tight_layout()
    plt.savefig("signal_SXS_modes.png", dpi=200)
    plt.close()
    return ifos
