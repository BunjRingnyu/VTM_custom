#!/usr/bin/env python3
import math
import numpy as np

def _polyfit_integral(x, y, degree=3):
    """
    Fit polynomial y(x) and integrate it over [min(x), max(x)].
    Returns integral value and bounds.
    """
    # degree=3 is standard for Bjontegaard
    p = np.polyfit(x, y, degree)
    pint = np.polyint(p)
    x_min = float(np.min(x))
    x_max = float(np.max(x))
    integral = np.polyval(pint, x_max) - np.polyval(pint, x_min)
    return integral, x_min, x_max

def bd_rate(anchor_rates, anchor_psnr, test_rates, test_psnr, piecewise=False):
    """
    Compute BD-Rate (%): average bitrate difference between test and anchor
    over the common PSNR range.

    Inputs:
      rates in kbps (or bps, consistent units)
      psnr in dB
    """
    ar = np.asarray(anchor_rates, dtype=float)
    ap = np.asarray(anchor_psnr, dtype=float)
    tr = np.asarray(test_rates, dtype=float)
    tp = np.asarray(test_psnr, dtype=float)

    # Sort by PSNR (important)
    a_idx = np.argsort(ap)
    t_idx = np.argsort(tp)
    ap, ar = ap[a_idx], ar[a_idx]
    tp, tr = tp[t_idx], tr[t_idx]

    # Use log(rate) per standard definition
    la = np.log(ar)
    lt = np.log(tr)

    # Overlap range in PSNR
    p_min = max(float(np.min(ap)), float(np.min(tp)))
    p_max = min(float(np.max(ap)), float(np.max(tp)))
    if p_max <= p_min:
        raise ValueError("No overlapping PSNR range between anchor and test.")

    # Fit log(rate)=f(PSNR) and integrate over overlap
    # Standard: cubic polynomial
    ia, _, _ = _polyfit_integral(ap, la, degree=3)
    it, _, _ = _polyfit_integral(tp, lt, degree=3)

    # But the integral above is over each set's own min/max.
    # We need integral over [p_min, p_max] specifically.
    pa = np.polyfit(ap, la, 3)
    pt = np.polyfit(tp, lt, 3)
    ipa = np.polyint(pa)
    ipt = np.polyint(pt)
    ia = np.polyval(ipa, p_max) - np.polyval(ipa, p_min)
    it = np.polyval(ipt, p_max) - np.polyval(ipt, p_min)

    avg_diff = (it - ia) / (p_max - p_min)
    # Convert from average log-rate diff to percentage
    return (math.exp(avg_diff) - 1.0) * 100.0

def bd_psnr(anchor_rates, anchor_psnr, test_rates, test_psnr):
    """
    Compute BD-PSNR (dB): average PSNR difference between test and anchor
    over the common log-rate range.
    """
    ar = np.asarray(anchor_rates, dtype=float)
    ap = np.asarray(anchor_psnr, dtype=float)
    tr = np.asarray(test_rates, dtype=float)
    tp = np.asarray(test_psnr, dtype=float)

    # Sort by rate
    a_idx = np.argsort(ar)
    t_idx = np.argsort(tr)
    ar, ap = ar[a_idx], ap[a_idx]
    tr, tp = tr[t_idx], tp[t_idx]

    la = np.log(ar)
    lt = np.log(tr)

    r_min = max(float(np.min(la)), float(np.min(lt)))
    r_max = min(float(np.max(la)), float(np.max(lt)))
    if r_max <= r_min:
        raise ValueError("No overlapping rate range between anchor and test.")

    # Fit PSNR=f(log(rate)) and integrate
    pa = np.polyfit(la, ap, 3)
    pt = np.polyfit(lt, tp, 3)
    ipa = np.polyint(pa)
    ipt = np.polyint(pt)

    ia = np.polyval(ipa, r_max) - np.polyval(ipa, r_min)
    it = np.polyval(ipt, r_max) - np.polyval(ipt, r_min)
    avg_diff = (it - ia) / (r_max - r_min)
    return float(avg_diff)

if __name__ == "__main__":
    # Example usage with placeholder arrays.
    # Replace with your measured RD points at QP 22/27/32/37.
    # Baseline (anchor)
    anchor_rates = [100, 150, 200, 260]   # kbps
    anchor_ypsnr = [39.5, 38.2, 37.1, 36.0]

    # Test (HOG)
    test_rates = [105, 160, 210, 275]
    test_ypsnr = [39.3, 38.0, 37.0, 35.9]

    print("BD-Rate (%):", bd_rate(anchor_rates, anchor_ypsnr, test_rates, test_ypsnr))
    print("BD-PSNR (dB):", bd_psnr(anchor_rates, anchor_ypsnr, test_rates, test_ypsnr))
