import json
import os
import numpy as np


def _safe_float(value):
    """Convert numeric value to a JSON-safe finite float, or None."""
    if value is None:
        return None
    val = float(value)
    return val if np.isfinite(val) else None


def _to_json_compatible(obj):
    """Recursively convert numpy types and non-finite floats for JSON."""
    if isinstance(obj, dict):
        return {str(k): _to_json_compatible(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json_compatible(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        return _safe_float(obj)
    return obj


def _extract_posterior_dict(outdir, label, result=None, posterior=None):
    """Return posterior samples as {param: np.ndarray} and raw result JSON data."""
    result_path = os.path.join(outdir, f"{label}_result.json")
    raw_data = {}
    if os.path.exists(result_path):
        with open(result_path, "r") as f:
            raw_data = json.load(f)

    if posterior is not None:
        samples = {}
        for col in posterior.columns:
            try:
                samples[col] = np.asarray(posterior[col], dtype=float)
            except (TypeError, ValueError):
                continue
        return samples, raw_data

    if result is not None and hasattr(result, "posterior"):
        samples = {}
        for col in result.posterior.columns:
            try:
                samples[col] = np.asarray(result.posterior[col], dtype=float)
            except (TypeError, ValueError):
                continue
        return samples, raw_data

    content = raw_data.get("posterior", {}).get("content", {})
    samples = {}
    for k, v in content.items():
        try:
            samples[k] = np.asarray(v, dtype=float)
        except (TypeError, ValueError):
            continue
    return samples, raw_data


def _compute_parameter_stats(values, injected_value=None, max_ll_value=None):
    """Compute posterior summary statistics and injection comparison metrics."""
    median = float(np.median(values))
    mean = float(np.mean(values))
    std = float(np.std(values))
    q16, q25, q75, q84 = np.percentile(values, [16, 25, 75, 84])
    q05, q95 = np.percentile(values, [5, 95])

    err_plus_68 = float(q84 - median)
    err_minus_68 = float(median - q16)

    computed = {
        "median": _safe_float(median),
        "mean": _safe_float(mean),
        "std": _safe_float(std),
        "iqr": _safe_float(q75 - q25),
        "lower_68": _safe_float(q16),
        "upper_68": _safe_float(q84),
        "err_plus_68": _safe_float(err_plus_68),
        "err_minus_68": _safe_float(err_minus_68),
        "lower_90": _safe_float(q05),
        "upper_90": _safe_float(q95),
        "ci_68_width": _safe_float(q84 - q16),
        "ci_90_width": _safe_float(q95 - q05),
        "max_log_likelihood_value": _safe_float(max_ll_value),
    }

    entry = {
        "injected": _safe_float(injected_value),
        "computed": computed,
    }

    if injected_value is not None and np.isfinite(injected_value):
        inj = float(injected_value)
        discrepancy = median - inj
        abs_discrepancy = abs(discrepancy)

        if inj != 0.0:
            rel_dev = discrepancy / inj
            abs_rel_dev = abs_discrepancy / abs(inj)
            rel_dev_pct = rel_dev * 100.0
        else:
            rel_dev = None
            abs_rel_dev = None
            rel_dev_pct = None

        z_score_std = (discrepancy / std) if std > 0.0 else None

        if discrepancy > 0.0:
            z_score_ci68 = (discrepancy / err_minus_68) if err_minus_68 > 0.0 else None
        elif discrepancy < 0.0:
            z_score_ci68 = (discrepancy / err_plus_68) if err_plus_68 > 0.0 else None
        else:
            z_score_ci68 = 0.0 if (err_plus_68 > 0.0 or err_minus_68 > 0.0) else None

        max_ll_disc = (float(max_ll_value) - inj) if max_ll_value is not None else None
        max_ll_rel_dev = (
            (max_ll_disc / inj)
            if (max_ll_disc is not None and inj != 0.0)
            else None
        )

        entry["comparison"] = {
            "discrepancy": _safe_float(discrepancy),
            "abs_discrepancy": _safe_float(abs_discrepancy),
            "relative_deviation": _safe_float(rel_dev),
            "abs_relative_deviation": _safe_float(abs_rel_dev),
            "relative_deviation_percent": _safe_float(rel_dev_pct),
            "z_score_std": _safe_float(z_score_std),
            "z_score_ci68": _safe_float(z_score_ci68),
            "in_68_ci": bool(q16 <= inj <= q84),
            "in_90_ci": bool(q05 <= inj <= q95),
            "injected_quantile": _safe_float(np.mean(values <= inj)),
            "max_ll_discrepancy": _safe_float(max_ll_disc),
            "max_ll_relative_deviation": _safe_float(max_ll_rel_dev),
        }

    return entry


def _build_snr_summary(snr_dict):
    """Build SNR summary dictionary from dicc['snr']."""
    if not snr_dict:
        return None
    summary = {}
    if snr_dict.get("H1") is not None:
        summary["H1_optimal_snr"] = _safe_float(snr_dict["H1"])
    if snr_dict.get("L1") is not None:
        summary["L1_optimal_snr"] = _safe_float(snr_dict["L1"])
    if snr_dict.get("network") is not None:
        summary["network_optimal_snr"] = _safe_float(snr_dict["network"])
    for k, v in snr_dict.items():
        if k not in ("H1", "L1", "network") and v is not None:
            summary[f"{k}_optimal_snr"] = _safe_float(v)
    return summary or None


def _build_injection_overlap_summary(overlap_dict):
    """Build general and per-detector overlap/mismatch summary from dicc['overlap']."""
    if not overlap_dict:
        return None

    general = {}
    for src_key in ("direct_net", "direct_overlap"):
        if src_key in overlap_dict and overlap_dict[src_key] is not None:
            val = _safe_float(overlap_dict[src_key])
            general["direct_overlap"] = val
            general["direct_mismatch"] = _safe_float(1.0 - val) if val is not None else None
            break
    for src_key in ("max_net", "max_overlap"):
        if src_key in overlap_dict and overlap_dict[src_key] is not None:
            val = _safe_float(overlap_dict[src_key])
            general["max_overlap"] = val
            general["max_mismatch"] = _safe_float(1.0 - val) if val is not None else None
            break

    detectors = {}
    for key, raw_val in overlap_dict.items():
        if raw_val is None:
            continue
        if key.startswith("direct_") and key not in ("direct_net", "direct_overlap"):
            det = key[len("direct_"):]
            val = _safe_float(raw_val)
            detectors.setdefault(det, {})["direct_overlap"] = val
            detectors[det]["direct_mismatch"] = _safe_float(1.0 - val) if val is not None else None
        elif key.startswith("max_") and key not in ("max_net", "max_overlap"):
            det = key[len("max_"):]
            val = _safe_float(raw_val)
            detectors.setdefault(det, {})["max_overlap"] = val
            detectors[det]["max_mismatch"] = _safe_float(1.0 - val) if val is not None else None

    alignment_keys = ("dphi", "dphi_orb", "dt", "global_sign", "cross_sign")
    alignment = {
        k: _to_json_compatible(overlap_dict[k])
        for k in alignment_keys
        if k in overlap_dict
    }

    summary = {}
    if general:
        summary["general"] = general
    if detectors:
        summary["detectors"] = detectors
    if alignment:
        summary["alignment"] = alignment
    return summary or None


def _compute_fd_overlap_metrics(s_fd_list, h_fd_list, mask_list, psd_list, df, fs):
    """Compute direct and maximized overlap/mismatch across one or more detectors."""
    norm_s = 0.0
    norm_h = 0.0
    ip_direct = 0.0
    n_full = (len(s_fd_list[0]) - 1) * 2
    full_pos = np.zeros(n_full, dtype=np.complex128)

    for s_fd, h_fd, mask, psd in zip(s_fd_list, h_fd_list, mask_list, psd_list):
        norm_s += float(4.0 * df * np.real(np.sum(s_fd[mask] * np.conj(s_fd[mask]) / psd)))
        norm_h += float(4.0 * df * np.real(np.sum(h_fd[mask] * np.conj(h_fd[mask]) / psd)))
        ip_direct += float(4.0 * df * np.real(np.sum(s_fd[mask] * np.conj(h_fd[mask]) / psd)))
        integrand = 4.0 * df * (s_fd[mask] * np.conj(h_fd[mask]) / psd)
        full_pos[: len(mask)][mask] += integrand

    if norm_s <= 0.0 or norm_h <= 0.0:
        return None

    denom = np.sqrt(norm_s * norm_h)
    direct_overlap = float(ip_direct / denom)

    corr = np.fft.ifft(full_pos) * n_full
    idx_max = int(np.argmax(np.abs(corr)))
    max_overlap = float(np.abs(corr[idx_max]) / denom)
    dt_res = (idx_max if idx_max < n_full // 2 else idx_max - n_full) / fs
    dphi_res = float(np.angle(corr[idx_max]))

    return {
        "direct_overlap": _safe_float(direct_overlap),
        "direct_mismatch": _safe_float(1.0 - direct_overlap),
        "max_overlap": _safe_float(max_overlap),
        "max_mismatch": _safe_float(1.0 - max_overlap),
        "dt": _safe_float(dt_res),
        "dphi": _safe_float(dphi_res),
    }


def _compute_reconstructed_overlap(ifos, generated_waveform, maxll_params, dicc):
    """Compute general (network) and per-detector overlap/mismatch for max-LL waveform."""
    if ifos is None or generated_waveform is None or not maxll_params:
        return None

    signals_fd = dicc.get("signals_fd")
    signal_list = dicc.get("signal")
    if not signals_fd and (not signal_list or len(signal_list) == 0):
        return None

    try:
        import bilby

        params = dict(maxll_params)
        wf_fd = generated_waveform.frequency_domain_strain(params)

        detectors = {}
        s_fd_list, h_fd_list, mask_list, psd_list = [], [], [], []
        fs = None
        df = None

        for ifo in ifos:
            s_fd = None
            if signals_fd and ifo.name in signals_fd:
                s_fd = np.asarray(signals_fd[ifo.name], dtype=np.complex128)
            elif ifo.name == "H1" and signal_list and len(signal_list) > 0:
                s_td = np.asarray(signal_list[0], dtype=float)
                s_fd, _ = bilby.core.utils.nfft(s_td, ifo.sampling_frequency)

            if s_fd is None:
                continue

            h_det = ifo.get_detector_response(wf_fd, params)
            mask = ifo.frequency_mask
            psd = ifo.power_spectral_density_array[mask]
            ifo_df = ifo.frequency_array[1] - ifo.frequency_array[0]

            det_metrics = _compute_fd_overlap_metrics(
                [s_fd], [h_det], [mask], [psd], ifo_df, ifo.sampling_frequency
            )
            if det_metrics is not None:
                detectors[ifo.name] = det_metrics
                s_fd_list.append(s_fd)
                h_fd_list.append(h_det)
                mask_list.append(mask)
                psd_list.append(psd)
                fs = ifo.sampling_frequency
                df = ifo_df

        if not detectors:
            return None

        output = {}
        if len(s_fd_list) >= 2:
            net_metrics = _compute_fd_overlap_metrics(
                s_fd_list, h_fd_list, mask_list, psd_list, df, fs
            )
            if net_metrics is not None:
                output["general"] = net_metrics
        elif len(s_fd_list) == 1:
            output["general"] = next(iter(detectors.values()))

        output["detectors"] = detectors
        return output
    except Exception:
        return None


def diference(
    outdir,
    label,
    dicc,
    timing=None,
    result=None,
    posterior=None,
    ifos=None,
    generated_waveform=None,
    maxll_params=None,
):
    """
    Save a single unified JSON file containing execution time, sampler
    statistics, injected and computed parameter summaries, and discrepancy /
    relative deviation metrics.

    INPUTS:
    ------
    - outdir: Output directory where the PE results are stored.
    - label: Surrogate label (e.g. 'DANSur', 'NRHybSur3dq8', 'NRSur').
    - dicc: Configuration dictionary created in config.py.
    - timing: Optional dict with execution time metrics.
    - result: Optional Bilby Result object.
    - posterior: Optional DataFrame of converted posterior parameters.
    """
    samples, raw_data = _extract_posterior_dict(
        outdir, label, result=result, posterior=posterior
    )
    injected_values = dicc.get("inyection") or raw_data.get("injection_parameters") or {}

    max_ll_idx = None
    if "log_likelihood" in samples and len(samples["log_likelihood"]) > 0:
        max_ll_idx = int(np.argmax(samples["log_likelihood"]))

    sampled_keys = []
    if result is not None and hasattr(result, "posterior"):
        sampled_keys = [
            k for k in result.posterior.columns
            if k not in ("log_likelihood", "log_prior")
        ]
    else:
        sampled_keys = [
            k for k in samples
            if k not in ("log_likelihood", "log_prior")
        ]

    extra_derived_keys = [
        "mass_1", "mass_2", "total_mass", "symmetric_mass_ratio", "chi_eff", "chi_p"
    ]
    ordered_keys = []
    for k in [*sampled_keys, *injected_values.keys(), *extra_derived_keys]:
        if k in samples and k not in ordered_keys and k not in ("log_likelihood", "log_prior"):
            ordered_keys.append(k)

    obtained_values = {}
    parameter_comparison = {}
    for key in ordered_keys:
        values = np.asarray(samples[key], dtype=float)
        if values.size == 0:
            continue
        inj_val = injected_values.get(key)
        max_ll_val = float(values[max_ll_idx]) if max_ll_idx is not None else None
        stats = _compute_parameter_stats(
            values, injected_value=inj_val, max_ll_value=max_ll_val
        )
        parameter_comparison[key] = stats
        comp = stats["computed"]
        obtained_values[key] = [
            comp["median"],
            comp["err_plus_68"],
            comp["err_minus_68"],
        ]

    sampler_statistics = {}
    if result is not None:
        for attr in ("log_evidence", "log_evidence_err", "log_noise_evidence", "log_bayes_factor"):
            if hasattr(result, attr):
                sampler_statistics[attr] = _safe_float(getattr(result, attr))
    elif raw_data:
        for attr in ("log_evidence", "log_evidence_err", "log_noise_evidence", "log_bayes_factor"):
            if attr in raw_data:
                sampler_statistics[attr] = _safe_float(raw_data.get(attr))

    if "log_likelihood" in samples and len(samples["log_likelihood"]) > 0:
        ll = samples["log_likelihood"]
        sampler_statistics["max_log_likelihood"] = _safe_float(np.max(ll))
        sampler_statistics["median_log_likelihood"] = _safe_float(np.median(ll))

    overlap_and_mismatch = {
        "injection_template": _build_injection_overlap_summary(dicc.get("overlap")),
        "reconstructed_max_likelihood": _compute_reconstructed_overlap(
            ifos, generated_waveform, maxll_params, dicc
        ),
    }

    n_samples = len(next(iter(samples.values()))) if samples else 0
    unified_output = {
        "metadata": {
            "event": dicc.get("sxs"),
            "surrogate_model": label,
            "n_posterior_samples": n_samples,
        },
        "execution_time": _to_json_compatible(timing) if timing is not None else None,
        "sampler_statistics": sampler_statistics,
        "snr": _build_snr_summary(dicc.get("snr")),
        "overlap_and_mismatch": overlap_and_mismatch,
        "obtained_values": obtained_values,
        "injected_values": _to_json_compatible(injected_values),
        "parameter_comparison": parameter_comparison,
    }

    output_path = os.path.join(
        outdir,
        f"Obtained vs inyected parameters for surrogate {label}.json",
    )
    with open(output_path, "w") as f:
        json.dump(unified_output, f, indent=4)

    return output_path