#!/usr/bin/env python3
"""Decode all 6 public CaltechDATA SXS Table I head-on BBH runs (Lev1/2/3 N=2 and
Lev3 N=3,4) of De Amicis et al. (arXiv:2412.06887) from RPDMB HDF5 format with exact
Cayley-Klein Wigner-D^{(ell=2)} unrotation to the inertial frame and collision-axis
alignment (x -> z). Writes compact derived JSON summary (no raw HDF5 redistributed).

Usage:
  # Verify offline against embedded CaltechDATA catalog metadata and invariants:
  python3 -B src/extract_sxs.py --verify-summary

  # Download all 30 public input files (~234 MiB total) and verify MD5 + byte sizes:
  python3 -B src/extract_sxs.py --download --sxs-dir ./sxs_raw

  # Rebuild data/sxs_table1_summary.json byte-identically from local raw HDF5/JSON files:
  python3 -B src/extract_sxs.py --build --sxs-dir ./sxs_raw
"""

import argparse
import bz2
import hashlib
import json
import math
import pathlib
import sys
import urllib.request

if sys.flags.optimize:
    print("ERROR: Python -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

import h5py
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
DEFAULT_OUT = ROOT / "data" / "sxs_table1_summary.json"
U_SAMPLES = [140.0, 200.0, 300.0, 400.0, 480.0]

# Exact public CaltechDATA SXS v3.0 catalog records (30 input files, ~234 MiB total).
# Every MD5 and byte size verified directly against data.caltech.edu/api/records/<id>.
SXS_RECORDS = {
    "3991": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3991v3.0",
        "record_id": "f1236-gxx66",
        "url": "https://data.caltech.edu/records/f1236-gxx66",
        "R_out": 4000,
        "u_con": 1600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 2077544,
                "md5": "8672ffa07138195958168d91f78431af",
                "url": "https://data.caltech.edu/records/f1236-gxx66/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 2156613,
                "md5": "5c33d0a56da01f39dd794b4221fe4000",
                "url": "https://data.caltech.edu/records/f1236-gxx66/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 2114830,
                "md5": "e579b581561bd39855ffe88308b199a7",
                "url": "https://data.caltech.edu/records/f1236-gxx66/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 25345387,
                "md5": "ffe5184dc31160f4814c8c81d6ad25f4",
                "url": "https://data.caltech.edu/records/f1236-gxx66/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3448,
                "md5": "427e80090846040d08213f16d03cb0ed",
                "url": "https://data.caltech.edu/records/f1236-gxx66/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
    "3994": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3994v3.0",
        "record_id": "s1ca2-tjt44",
        "url": "https://data.caltech.edu/records/s1ca2-tjt44",
        "R_out": 8000,
        "u_con": 5600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 2299543,
                "md5": "ef1f657758f156558d4cc44bafe00bdf",
                "url": "https://data.caltech.edu/records/s1ca2-tjt44/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 2388115,
                "md5": "0ce328b46fe9c9288289e33fa3fc320c",
                "url": "https://data.caltech.edu/records/s1ca2-tjt44/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 2357981,
                "md5": "51d3391b39b96ba4a5c3b50490095c0a",
                "url": "https://data.caltech.edu/records/s1ca2-tjt44/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 26952350,
                "md5": "027a788607e3942ba37949f017bab5a2",
                "url": "https://data.caltech.edu/records/s1ca2-tjt44/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3449,
                "md5": "d6a93b2ca1b9340cd2110846f987a33b",
                "url": "https://data.caltech.edu/records/s1ca2-tjt44/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
    "3995": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3995v3.0",
        "record_id": "3y7j6-01w96",
        "url": "https://data.caltech.edu/records/3y7j6-01w96",
        "R_out": 8000,
        "u_con": 5600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 2839218,
                "md5": "4a1af248ba7cb119f23815c91d5a6263",
                "url": "https://data.caltech.edu/records/3y7j6-01w96/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 2911172,
                "md5": "544d60df292e401c2b575b9cdc07eae6",
                "url": "https://data.caltech.edu/records/3y7j6-01w96/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 2830690,
                "md5": "31359f2936eee1fa3a8fc70505737db0",
                "url": "https://data.caltech.edu/records/3y7j6-01w96/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 35509225,
                "md5": "1f77f949a80963fe392786c459abc32e",
                "url": "https://data.caltech.edu/records/3y7j6-01w96/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3419,
                "md5": "bd3fef16ed7b7b60d2f7464378702af7",
                "url": "https://data.caltech.edu/records/3y7j6-01w96/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
    "3996": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3996v3.0",
        "record_id": "kw701-eqm12",
        "url": "https://data.caltech.edu/records/kw701-eqm12",
        "R_out": 8000,
        "u_con": 5600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 3746546,
                "md5": "5c708f15b5ce29c52b30c0945bdfa01d",
                "url": "https://data.caltech.edu/records/kw701-eqm12/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 3636592,
                "md5": "fb62072bc7d6b43595f8e5ef7e054181",
                "url": "https://data.caltech.edu/records/kw701-eqm12/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 3662452,
                "md5": "3a01ece704d5114919bd41d29e577dca",
                "url": "https://data.caltech.edu/records/kw701-eqm12/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 45045840,
                "md5": "7a2d0661668f50467616099c865b2922",
                "url": "https://data.caltech.edu/records/kw701-eqm12/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3434,
                "md5": "35e247079221059bc6bcdb7fd44c06d2",
                "url": "https://data.caltech.edu/records/kw701-eqm12/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
    "3997": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3997v3.0",
        "record_id": "2pacq-ntj07",
        "url": "https://data.caltech.edu/records/2pacq-ntj07",
        "R_out": 4000,
        "u_con": 1600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 2803713,
                "md5": "b04b844b2da7f736aa4a6ddcacec3ed9",
                "url": "https://data.caltech.edu/records/2pacq-ntj07/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 2762387,
                "md5": "0abee3e3e3d5def7a8fc419041cb603f",
                "url": "https://data.caltech.edu/records/2pacq-ntj07/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 2733762,
                "md5": "1386d26f42befa7641d465b1dca7fef6",
                "url": "https://data.caltech.edu/records/2pacq-ntj07/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 30798596,
                "md5": "623b5c994fc89ca1f70eccc8d362c306",
                "url": "https://data.caltech.edu/records/2pacq-ntj07/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3451,
                "md5": "10faa4d941e9830b999be76ca031f0ce",
                "url": "https://data.caltech.edu/records/2pacq-ntj07/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
    "3998": {
        "doi": "https://doi.org/10.26138/SXS:BBH:3998v3.0",
        "record_id": "vab76-w7k42",
        "url": "https://data.caltech.edu/records/vab76-w7k42",
        "R_out": 4000,
        "u_con": 1600,
        "files": {
            "Lev1_Strain_N2.h5": {
                "remote_name": "Lev1:Strain_N2.h5",
                "size": 2778903,
                "md5": "70711cf42e8711736301282e326d8aec",
                "url": "https://data.caltech.edu/records/vab76-w7k42/files/Lev1%3AStrain_N2.h5?download=1",
            },
            "Lev2_Strain_N2.h5": {
                "remote_name": "Lev2:Strain_N2.h5",
                "size": 2718306,
                "md5": "7bd783aa359c7dc584262d9c1c9ac671",
                "url": "https://data.caltech.edu/records/vab76-w7k42/files/Lev2%3AStrain_N2.h5?download=1",
            },
            "Lev3_Strain_N2.h5": {
                "remote_name": "Lev3:Strain_N2.h5",
                "size": 2714076,
                "md5": "6e7537c89dd0e1d08200c471af1cbbf4",
                "url": "https://data.caltech.edu/records/vab76-w7k42/files/Lev3%3AStrain_N2.h5?download=1",
            },
            "Lev3_ExtraWaveforms.h5": {
                "remote_name": "Lev3:ExtraWaveforms.h5",
                "size": 31816633,
                "md5": "0b659b9cc731c6c556bfa1e308e74278",
                "url": "https://data.caltech.edu/records/vab76-w7k42/files/Lev3%3AExtraWaveforms.h5?download=1",
            },
            "Lev3_metadata.json": {
                "remote_name": "Lev3:metadata.json",
                "size": 3441,
                "md5": "0939866f37d330a102ee3e0c93a60b92",
                "url": "https://data.caltech.edu/records/vab76-w7k42/files/Lev3%3Ametadata.json?download=1",
            },
        },
    },
}

SHA256_KEY_MAP = {
    "Lev3_metadata.json": "Lev3_metadata_json",
    "Lev3_Strain_N2.h5": "Lev3_Strain_N2_h5",
    "Lev2_Strain_N2.h5": "Lev2_Strain_N2_h5",
    "Lev1_Strain_N2.h5": "Lev1_Strain_N2_h5",
    "Lev3_ExtraWaveforms.h5": "Lev3_ExtraWaveforms_h5",
}


def unshuffle_vec(b, shuffle_widths):
    b = np.ascontiguousarray(b, dtype=np.uint64)
    n = b.size
    a = np.zeros(n, dtype=np.uint64)
    rsw = list(reversed([int(x) for x in shuffle_widths]))
    b_bit = np.uint64(0)
    idx = np.arange(n, dtype=np.uint64)
    shift_acc = 0
    for sw in rsw:
        mask = np.uint64((1 << sw) - 1)
        pos = b_bit + idx * np.uint64(sw)
        word = pos >> np.uint64(6)
        ebit = pos & np.uint64(63)
        masked = (b[word] >> ebit) & mask
        cross = ebit + np.uint64(sw) > np.uint64(64)
        if np.any(cross):
            c_idx = np.nonzero(cross)[0]
            eb_c = ebit[c_idx]
            w_c = word[c_idx]
            hi = (b[w_c + np.uint64(1)] << (np.uint64(64) - eb_c)) & mask
            masked[c_idx] |= hi
        a |= masked << np.uint64(shift_acc)
        shift_acc += sw
        b_bit += np.uint64(n) * np.uint64(sw)
    return a


def wigner_D_ell2_from_quat(w, x, y, z):
    """Exact Wigner D^{(ell=2)}_{mp, m}(q) matrices for unit quaternion q = (w, x, y, z),
    shape (N, 5, 5) indexed by m in [-2, -1, 0, +1, +2].
    Uses Cayley-Klein parameters a = w + i*z, b = y + i*x (|a|^2 + |b|^2 = 1)."""
    a = w + 1j * z
    b = y + 1j * x
    ac = np.conj(a)
    bc = np.conj(b)
    n_pts = w.shape[0]
    D = np.zeros((n_pts, 5, 5), dtype=np.complex128)
    j = 2
    fac = [math.factorial(k) for k in range(5)]
    for im_p, mp in enumerate(range(-2, 3)):
        for im, m in enumerate(range(-2, 3)):
            norm = math.sqrt(fac[j + mp] * fac[j - mp] * fac[j + m] * fac[j - m])
            val = np.zeros(n_pts, dtype=np.complex128)
            k_min = max(0, mp - m)
            k_max = min(j + mp, j - m)
            for k in range(k_min, k_max + 1):
                denom = fac[j + mp - k] * fac[j - m - k] * fac[k] * fac[k + m - mp]
                term = (norm / denom) * (a ** (j + mp - k)) * (ac ** (j - m - k)) * ((-bc) ** k) * (b ** (k + m - mp))
                val += term
            D[:, im_p, im] = val
    return D


def load_rpdmb_inertial_ell2(h5_path, group=None):
    with h5py.File(h5_path, "r") as f:
        g = f[group] if group else f
        n_times = int(g.attrs["n_times"])
        ell_min = int(g.attrs["ell_min"])
        ell_max = int(g.attrs["ell_max"])
        sw = tuple(int(x) for x in g.attrs["shuffle_widths"])
        raw = bz2.decompress(g["data"][()].tobytes())
    n_modes = ell_max * (ell_max + 2) - ell_min**2 + 1
    i1 = n_times * 8
    i2 = i1 + n_times * 16 * n_modes
    t_u = unshuffle_vec(np.frombuffer(raw[:i1], dtype=np.uint64), sw)
    d_u = unshuffle_vec(np.frombuffer(raw[i1:i2], dtype=np.uint64), sw)
    lf_u = unshuffle_vec(np.frombuffer(raw[i2:], dtype=np.uint64), sw)
    t = np.bitwise_xor.accumulate(t_u).view(np.float64)
    d_f = np.ascontiguousarray(d_u.reshape((-1, n_times)).T).view(np.float64)
    d_rec = np.cumsum(np.vstack([d_f[0:1], -d_f[1:]]), axis=0).view(np.complex128)
    lf_f = np.ascontiguousarray(lf_u.reshape((-1, n_times)).T).view(np.float64)
    log_frame = np.cumsum(np.vstack([lf_f[0:1], -lf_f[1:]]), axis=0) if lf_f.size > 0 else np.zeros((n_times, 3))

    assert ell_min == 2
    inv_s2 = 1.0 / math.sqrt(2.0)
    h_corot = np.zeros((n_times, 5), dtype=np.complex128)
    h_corot[:, 2] = d_rec[:, 2]
    for m in (1, 2):
        cp = d_rec[:, 2 + m]
        cm = d_rec[:, 2 - m]
        h_corot[:, 2 + m] = (cp + 1j * cm) * inv_s2
        h_corot[:, 2 - m] = ((-1) ** m) * np.conj((cp - 1j * cm) * inv_s2)

    ang = np.linalg.norm(log_frame, axis=1)
    c = np.cos(ang)
    s = np.where(ang > 1e-14, np.sin(ang) / np.where(ang > 1e-14, ang, 1.0), 1.0)
    D = wigner_D_ell2_from_quat(c, log_frame[:, 0] * s, log_frame[:, 1] * s, log_frame[:, 2] * s)
    max_unit_err = max(
        float(np.max(np.abs(D[idx].conj().T @ D[idx] - np.eye(5))))
        for idx in (0, n_times // 2, n_times - 1)
    )
    assert max_unit_err < 1e-12, f"Wigner D unitarity failed: {max_unit_err}"
    h_inert = np.einsum("nji,nj->ni", np.conj(D), h_corot)
    norm_diff = float(np.max(np.abs(np.linalg.norm(h_inert, axis=1) - np.linalg.norm(h_corot, axis=1))))
    assert norm_diff < 1e-12, f"Norm mismatch: {norm_diff}"
    return t, h_inert, float(np.max(ang)), norm_diff


def file_digests(path):
    h256 = hashlib.sha256()
    hmd5 = hashlib.md5()
    size = 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h256.update(chunk)
            hmd5.update(chunk)
            size += len(chunk)
    return size, hmd5.hexdigest(), h256.hexdigest()


def resolve_input_path(sxs_dir, sim, loc_suf, remote_name):
    candidates = [
        sxs_dir / f"SXS_{sim}_{loc_suf}",
        sxs_dir / sim / remote_name,
        sxs_dir / f"{sim}_{remote_name}",
        sxs_dir / f"SXS_BBH_{sim}_{loc_suf}",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"Missing SXS:BBH:{sim} {remote_name} in {sxs_dir}; tried {[str(c.name) for c in candidates]}"
    )


def analyze_waveform(t, h_inert, Mf, nu):
    dh = np.gradient(h_inert, t, axis=0, edge_order=2)
    th = math.pi / 2.0
    D_x2z = wigner_D_ell2_from_quat(
        np.array([math.cos(th / 2.0)]), np.array([0.0]), np.array([math.sin(th / 2.0)]), np.array([0.0])
    )[0]
    dh_rot = dh @ D_x2z.T
    h20_frac = float(np.max(np.abs(dh_rot[:, 2])) / np.max(np.linalg.norm(dh, axis=1)))
    dh_norm = np.linalg.norm(dh, axis=1)
    ipk = int(np.argmax(dh_norm))
    tpk = float(t[ipk])
    pk = float(dh_norm[ipk])
    u = (t - tpk) / Mf

    rms_over_nu = []
    ratio_to_pk = []
    n_pts = []
    for u0 in U_SAMPLES:
        sel = (u >= u0 - 2.5) & (u <= u0 + 2.5)
        cnt = int(np.sum(sel))
        n_pts.append(cnt)
        if cnt >= 5:
            val = float(np.sqrt(np.mean(dh_norm[sel] ** 2)))
            rms_over_nu.append(val / nu)
            ratio_to_pk.append(val / pk)
        else:
            rms_over_nu.append(None)
            ratio_to_pk.append(None)

    def fit_p(u1, u2):
        sel = (u >= u1) & (u <= u2) & (dh_norm > 0.0)
        if int(np.sum(sel)) < 20:
            return None
        return float(1.0 + np.polyfit(np.log(u[sel]), np.log(dh_norm[sel]), 1)[0])

    sel400 = (u >= 397.5) & (u <= 402.5)
    m20_leak = None
    if int(np.sum(sel400)) >= 5:
        r_tot = float(np.sqrt(np.mean(dh_norm[sel400] ** 2)))
        r_20 = float(np.sqrt(np.mean(np.abs(dh_rot[sel400, 2]) ** 2)))
        m20_leak = float(abs(r_tot - r_20) / r_tot)

    return {
        "t_peak": tpk,
        "u_min": float(u[0]),
        "u_max": float(u[-1]),
        "pk_norm": pk,
        "pk_over_nu": pk / nu,
        "h20_frac_at_peak": h20_frac,
        "m20_vs_norm_rel_diff_u400": m20_leak,
        "rms_over_nu": rms_over_nu,
        "ratio_to_pk": ratio_to_pk,
        "window_counts": n_pts,
        "p_300_400": fit_p(300.0, 400.0),
        "p_350_450": fit_p(350.0, 450.0),
    }


def download_all(sxs_dir):
    sxs_dir.mkdir(parents=True, exist_ok=True)
    for sim, info in SXS_RECORDS.items():
        for loc_suf, fmeta in info["files"].items():
            dst = sxs_dir / f"SXS_{sim}_{loc_suf}"
            if dst.is_file():
                sz, md5, _ = file_digests(dst)
                if sz == fmeta["size"] and md5 == fmeta["md5"]:
                    print(f"CACHED {dst.name}")
                    continue
            print(f"FETCH  {fmeta['url']} -> {dst.name}", flush=True)
            req = urllib.request.Request(fmeta["url"], headers={"User-Agent": "pc2462-extract-sxs/1"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = resp.read()
            dst.write_bytes(data)
            sz, md5, _ = file_digests(dst)
            assert sz == fmeta["size"], f"Size mismatch for {dst.name}: {sz} vs {fmeta['size']}"
            assert md5 == fmeta["md5"], f"MD5 mismatch for {dst.name}: {md5} vs {fmeta['md5']}"
    print("SXS_DOWNLOAD_OK files=30")


def build_summary(sxs_dir, out_path):
    summary = {
        "schema": "pc2462-sxs-table1/1",
        "source_paper": "https://arxiv.org/abs/2412.06887",
        "extractor_script": "src/extract_sxs.py",
        "source_license_note": "Public CaltechDATA SXS v3.0 records (rights field unset in CaltechDATA API metadata); ~234 MiB raw HDF5 files are NOT redistributed.",
        "u_samples": U_SAMPLES,
        "window_half_width": 2.5,
        "note": "Inertial-frame ell=2 news norm after exact Wigner-D(q) unrotation from RPDMB corotating frame; raw HDF5 files NOT redistributed.",
        "simulations": {},
    }
    for sim, info in SXS_RECORDS.items():
        resolved = {}
        digests = {}
        for loc_suf, fmeta in info["files"].items():
            p = resolve_input_path(sxs_dir, sim, loc_suf, fmeta["remote_name"])
            sz, md5, sha256 = file_digests(p)
            assert sz == fmeta["size"], f"Size mismatch {sim} {loc_suf}: {sz} != {fmeta['size']}"
            assert md5 == fmeta["md5"], f"MD5 mismatch {sim} {loc_suf}: {md5} != {fmeta['md5']}"
            resolved[loc_suf] = p
            digests[loc_suf] = {"size": sz, "md5": md5, "sha256": sha256}

        meta = json.loads(resolved["Lev3_metadata.json"].read_text())
        m1, m2 = float(meta["initial_mass1"]), float(meta["initial_mass2"])
        M_tot = m1 + m2
        nu = (m1 * m2) / (M_tot * M_tot)
        Mf = float(meta["remnant_mass"])
        input_files = {
            SHA256_KEY_MAP[loc_suf]: {
                "caltechdata_filename": fmeta["remote_name"],
                "local_alias": f"SXS_{sim}_{loc_suf}",
                "url": fmeta["url"],
                "bytes": digests[loc_suf]["size"],
                "md5": digests[loc_suf]["md5"],
                "sha256": digests[loc_suf]["sha256"],
            }
            for loc_suf, fmeta in info["files"].items()
        }
        entry = {
            "id": f"SXS:BBH:{sim}",
            "doi": info["doi"],
            "record_id": info["record_id"],
            "url": info["url"],
            "q": m1 / m2,
            "nu": nu,
            "D0": float(meta["initial_separation"]),
            "R_out": info["R_out"],
            "u_con_table1": info["u_con"],
            "E_ADM": float(meta["initial_ADM_energy"]),
            "M1": m1,
            "M2": m2,
            "Mf": Mf,
            "chif": [float(x) for x in meta["remnant_dimensionless_spin"]],
            "initial_adot": float(meta["initial_adot"]),
            "relaxation_time": float(meta["relaxation_time"]),
            "input_files": input_files,
            "source_sha256": {
                SHA256_KEY_MAP[loc_suf]: digests[loc_suf]["sha256"]
                for loc_suf in SHA256_KEY_MAP
            },
            "runs": {},
        }
        for key, loc_suf, grp in [
            ("Lev3_N2", "Lev3_Strain_N2.h5", None),
            ("Lev2_N2", "Lev2_Strain_N2.h5", None),
            ("Lev1_N2", "Lev1_Strain_N2.h5", None),
            ("Lev3_N3", "Lev3_ExtraWaveforms.h5", "Strain_N3.dir"),
            ("Lev3_N4", "Lev3_ExtraWaveforms.h5", "Strain_N4.dir"),
        ]:
            t, h_inert, max_ang, ndiff = load_rpdmb_inertial_ell2(resolved[loc_suf], grp)
            aw = analyze_waveform(t, h_inert, Mf, nu)
            aw["max_log_frame_rad"] = max_ang
            aw["wigner_norm_diff"] = ndiff
            entry["runs"][key] = aw
            print(
                f"{sim} {key:7s} h20_pk={aw['h20_frac_at_peak']:.5f} m20_diff400={aw['m20_vs_norm_rel_diff_u400']:.2e} "
                f"u400={aw['rms_over_nu'][3]:.4e} u480={str(round(aw['rms_over_nu'][4], 10)) if aw['rms_over_nu'][4] else 'None':>12s} "
                f"p={aw['p_300_400']:.3f}",
                flush=True,
            )
        summary["simulations"][sim] = entry

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(f"SXS_BUILD_OK -> {out_path} ({out_path.stat().st_size} bytes)")


def verify_summary(summary_path):
    d = json.loads(summary_path.read_text())
    assert d["schema"] == "pc2462-sxs-table1/1"
    assert d["extractor_script"] == "src/extract_sxs.py"
    assert d["u_samples"] == U_SAMPLES
    sims = d["simulations"]
    assert sorted(sims.keys()) == sorted(SXS_RECORDS.keys())
    expected_runs = ["Lev1_N2", "Lev2_N2", "Lev3_N2", "Lev3_N3", "Lev3_N4"]
    n_files = 0
    n_runs = 0
    for sim, info in SXS_RECORDS.items():
        ent = sims[sim]
        assert ent["id"] == f"SXS:BBH:{sim}"
        assert ent["doi"] == info["doi"]
        assert ent["url"] == info["url"]
        assert ent["record_id"] == info["record_id"]
        assert ent["R_out"] == info["R_out"]
        assert ent["u_con_table1"] == info["u_con"]
        in_files = ent["input_files"]
        assert sorted(in_files.keys()) == sorted(SHA256_KEY_MAP.values())
        for loc_suf, fmeta in info["files"].items():
            skey = SHA256_KEY_MAP[loc_suf]
            rec = in_files[skey]
            assert rec["caltechdata_filename"] == fmeta["remote_name"], f"Filename mismatch {sim} {skey}"
            assert rec["url"] == fmeta["url"], f"URL mismatch {sim} {skey}"
            assert rec["bytes"] == fmeta["size"], f"Size mismatch {sim} {skey}"
            assert rec["md5"] == fmeta["md5"], f"MD5 mismatch {sim} {skey}"
            assert len(rec["sha256"]) == 64 and all(c in "0123456789abcdef" for c in rec["sha256"])
            assert ent["source_sha256"][skey] == rec["sha256"]
            n_files += 1
        assert sorted(ent["runs"].keys()) == expected_runs
        for rkey in expected_runs:
            run = ent["runs"][rkey]
            assert run["wigner_norm_diff"] < 1e-12, f"Norm diff too large: {sim} {rkey}"
            assert run["h20_frac_at_peak"] > 0.9999, f"h20 alignment failed: {sim} {rkey}"
            assert len(run["rms_over_nu"]) == 5
            assert run["rms_over_nu"][3] is not None and run["rms_over_nu"][3] > 0.0
            n_runs += 1
    print(f"SXS_SUMMARY_VERIFY_OK sims={len(sims)} input_files={n_files} runs={n_runs}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sxs-dir", type=pathlib.Path, default=None, help="Directory holding raw CaltechDATA SXS files")
    ap.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT, help="Output summary JSON path")
    ap.add_argument("--download", action="store_true", help="Download all 30 raw files from CaltechDATA and verify MD5")
    ap.add_argument("--build", action="store_true", help="Decode raw HDF5 files into sxs_table1_summary.json")
    ap.add_argument("--verify-summary", action="store_true", help="Verify summary JSON schema, catalog metadata, and invariants offline")
    args = ap.parse_args()
    if args.download:
        if args.sxs_dir is None:
            ap.error("--download requires --sxs-dir")
        download_all(args.sxs_dir)
    if args.build:
        if args.sxs_dir is None:
            ap.error("--build requires --sxs-dir")
        build_summary(args.sxs_dir, args.out)
    if args.verify_summary:
        verify_summary(args.out)


if __name__ == "__main__":
    main()
