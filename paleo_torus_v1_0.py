#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
PALEOGENOMICS & ANCIENT DNA TORIC AUDIT MODULE v1.0.1
File: paleo_torus_v1_0.py
================================================================================
Standalone Zero-RNG Paleogenomic Extension to Atlas-100 (`tortoise_longevity_torus_v1_0_6.py`):
  --preflight        : 10-second HEAD & directory-index check of all MPI-EVA, DNA Zoo,
                       NCBI, and local Atlas-100 checkpoint paths BEFORE overnight run.
  Track P1 [THM-P1]  : Exact Analytical Taphonomic Decay Calibration (All-orders
                       degree-6 post-mortem deamination + 45-10000 bp fragmentation).
  Track P2 [THM-P2]  : 122,000 BP -> Present Ancient Human & Archaic Hominin Time-Series
                       (Altai, Chagyrskaya, Denisovan, Mezmaiskaya 1, Vindija 33.19,
                       Ust'-Ishim 45 kyr H. sapiens, Loschbour 8 kyr, LBK Stuttgart 7 kyr)
                       with Zero Reference Bias + Transition-Shielded Firewall.
  Track P3 [THM-P3]  : Extinct Ice-Age & Historical Megafauna vs. Living Sisters
                       (Woolly Mammoth 52 kyr, Steller's Sea Cow, Thylacine, Little Bush Moa).

Authors: Victor Logvinovich (ORCID 0009-0007-2040-6955)
         Jean-Claude Perez  (ORCID 0000-0001-6446-2042)
================================================================================
"""
import argparse
import gc
import gzip
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import tortoise_longevity_torus_v1_0_7 as core

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAVE_MPL = True
except Exception:
    HAVE_MPL = False

PALEO_VERSION = "1.0.3"
UA = "paleo-torus/1.0.1 (zero-RNG paleogenomic Klein-V4 audit)"

_BASE_CODE_B = {65: 0, 67: 1, 71: 2, 84: 3, 97: 0, 99: 1, 103: 2, 116: 3}
_INFO_DP_RE = re.compile(rb"(?:^|;)DP=(\d+)(?:;|$)")


# =====================================================================
# 1. EXACT POST-MORTEM aDNA DAMAGE OPERATORS (THM-P1)
# =====================================================================
def build_adna_damage_tables():
    """Exact (64, 4) trinucleotide substitution rate tables for 3 post-mortem aDNA decay channels."""
    def _empty():
        return np.zeros((64, 4), dtype=np.float64)

    def _ctx(a, b, c):
        return (a << 4) | (b << 2) | c

    tables = {}
    t = _empty()
    for a in range(4):
        t[_ctx(a, 1, 2), 3] = 1.0
    for c in range(4):
        t[_ctx(1, 2, c), 0] = 1.0
    tables["aDNA_CpG_5mC_sym"] = {
        "rates": t, "strand_mode": "symmetric",
        "desc": "Post-mortem 5mC CpG C>T / G>A (UDG-resistant)",
    }

    t = _empty()
    for a in range(4):
        for c in range(4):
            t[_ctx(a, 1, c), 3] = 1.0
            t[_ctx(a, 2, c), 0] = 1.0
    tables["aDNA_Global_CT_GA_ds"] = {
        "rates": t, "strand_mode": "symmetric",
        "desc": "Un-UDG double-strand global C>T + G>A deamination",
    }

    t = _empty()
    for a in range(4):
        for c in range(4):
            t[_ctx(a, 1, c), 3] = 1.0
    tables["aDNA_Asym_5prime_CT"] = {
        "rates": t, "strand_mode": "strand_coord",
        "desc": "Asymmetric single-strand C>T only (breaks PR2, injects W_--)",
    }
    return tables


ADNA_DAMAGE_TABLES = build_adna_damage_tables()


def _metrics_from_pair_and_counts(B, D4=None, T3=None, W_ref_m2=None):
    """Exact Zero-RNG toric observable extractor from 64x64 pair table B (+ optional D4, T3)."""
    kv = core.klein_v4_pr2_audit(B)
    if kv is None or kv["N"] < 500:
        return None
    sc = core.two_sided_screen_full(B)
    a11 = core.thm_D11_arrow_screen_and_cpg_audit(B)
    W_obs = kv["_W_mp"]
    n_obs = float(np.sum(W_obs * W_obs))
    pal_share = float(np.sum(W_obs[np.arange(core.NC), core.MIRROR] ** 2)) / max(n_obs, core.TINY)

    if D4 is not None and float(D4.sum()) > 0:
        P2 = D4 / float(D4.sum())
        p1 = P2.sum(axis=1)
        gc_v = float(p1[1] + p1[2])
        cpg_oe = float(P2[1, 2] / max(p1[1] * p1[2], core.TINY))
        P_m1 = core.exact_markov1_from_dinuc_counts(D4)
    else:
        P_m1 = core.exact_markov1_from_pair_table(B)
        p_t = 0.5 * (B.sum(axis=1) + B.sum(axis=0))
        p_t = p_t / max(float(p_t.sum()), 1.0)
        p1 = np.array([float(p_t[core.C_N1 == b].sum()) for b in range(4)])
        gc_v = float(p1[1] + p1[2])
        cpg_p = float(p_t[(core.C_N1 == 1) & (core.C_N2 == 2)].sum() + p_t[(core.C_N2 == 1) & (core.C_N3 == 2)].sum()) * 0.5
        cpg_oe = float(cpg_p / max(p1[1] * p1[2], core.TINY))

    if T3 is not None and float(T3.sum()) > 0:
        P_m2 = core.exact_markov2_from_trinuc_counts(T3)
    else:
        P_m2 = core.exact_markov2_from_pair_table(B)

    W_m1 = core.klein_v4_pr2_audit(P_m1)["_W_mp"]
    W_m2 = core.klein_v4_pr2_audit(P_m2)["_W_mp"]
    bm1 = float(np.sum((W_obs - W_m1) ** 2)) / max(n_obs, core.TINY)
    bm2 = float(np.sum((W_obs - W_m2) ** 2)) / max(n_obs, core.TINY)
    W_perp_m2 = W_obs - W_m2
    cos_m2_ref = core._cos_mat_frob(W_perp_m2, W_ref_m2) if W_ref_m2 is not None else None

    return {
        "N_d3": int(kv["N"]),
        "gc": gc_v,
        "cpg_oe": cpg_oe,
        "I_nonbr_MM": sc["I_nonbridge_MM"] if sc else None,
        "nonenv_3600_unb": a11["pure_nonenv_arrow_share_unb"] if a11 else None,
        "cpg_free_share": a11["cpg_free_arrow_share"] if a11 else None,
        "PR2_ok_unb": kv.get("time_PR2_compliant_share_unb"),
        "PR2_ok_raw": kv.get("time_PR2_compliant_share"),
        "W_mp_unb": kv.get("norm2_W_mp_unb"),
        "W_mm_unb": kv.get("norm2_W_mm_unb"),
        "pal_Wmp_share": pal_share,
        "beyond_M1_ratio": bm1,
        "beyond_M2_ratio": bm2,
        "delta_E_M2_minus_M1_pp": 100.0 * (bm2 - bm1),
        "cos_beyond_M2_vs_ref": cos_m2_ref,
        "_W_mp": W_obs,
        "_W_perp_m2": W_perp_m2,
    }


def _metrics_from_nt(nt, W_ref_m2=None, run_cosmic=False):
    n_val = int(np.count_nonzero(nt < 4))
    if n_val < 10_000:
        return None
    D4 = core.count_dinuc_4x4(nt)
    T3 = core.count_triplets_1d(nt)
    B3 = core.count_triplet_pairs_lag(nt, d=3)
    m = _metrics_from_pair_and_counts(B3, D4=D4, T3=T3, W_ref_m2=W_ref_m2)
    if m is None:
        return None
    m["valid_bp"] = n_val
    m["total_bp"] = int(nt.size)
    if run_cosmic:
        m["cosmic_L5"] = core.chromosome_mutagenesis_audit_L5(nt)
    return m


# =====================================================================
# 2. TRACK P1 — EXACT TAPHONOMIC DECAY & FRAGMENTATION CALIBRATION
# =====================================================================
def run_track_P1_taphonomic_calibration(chr_cache_dir, out_dir, max_bp=25_000_000):
    """[THM-P1] Zero-RNG exact analytical calibration of how post-mortem deamination
    and 45-10000 bp fragmentation perturb every Klein V_4 / Atlas-100 observable."""
    out_dir = Path(out_dir)
    ckpt = out_dir / "track_P1_taphonomic_calibration.json"
    if ckpt.exists() and ckpt.stat().st_size > 1000:
        print(f"[TRACK P1] Cache hit -> {ckpt}")
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.time()
    print("\n[TRACK P1 — THM-P1] Exact Analytical aDNA Taphonomic Decay Calibration (Zero-RNG)...")
    grch37_21 = Path(chr_cache_dir) / "GRCh37_chr21_NC_000021.8.fna.gz"
    if not grch37_21.exists():
        grch37_21 = core.download_chromosome_fasta(
            "GRCh37_chr21", {"acc": "NC_000021.8"}, chr_cache_dir, chunk_bp=5_000_000
        )
    nt_full, _ = core.load_chromosome_nt(grch37_21)
    valid_pos = np.flatnonzero(nt_full < 4)
    if valid_pos.size == 0:
        raise RuntimeError("No valid ACGT bases in GRCh37 chr21")
    s0 = int(valid_pos[0])
    nt = nt_full[s0:min(nt_full.size, s0 + int(max_bp))].copy()
    del nt_full
    gc.collect()

    base_m = _metrics_from_nt(nt, run_cosmic=False)
    W_ref_m2 = base_m["_W_perp_m2"]
    print(f"  Baseline GRCh37 chr21 slice ({base_m['valid_bp']/1e6:.2f} Mb): "
          f"CpG={base_m['cpg_oe']:.3f} | 3600D={100*base_m['nonenv_3600_unb']:.2f}% | "
          f"Pal={100*base_m['pal_Wmp_share']:.2f}% | PR2={100*base_m['PR2_ok_unb']:.2f}%")

    doses = (0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.25)
    deam_curves = {}
    for op_name, op_meta in ADNA_DAMAGE_TABLES.items():
        print(f"  Evaluating exact degree-6 polynomial for {op_name}...")
        C = core.exact_finite_dose_polynomial_v12(nt, op_meta["rates"], chunk_size=500_000)
        pts = []
        for eps in doses:
            e = float(eps)
            B_e = C[0].copy()
            ep = e
            for deg in range(1, 7):
                B_e += ep * C[deg]
                ep *= e
            B_e = np.maximum(B_e, 0.0)
            me = _metrics_from_pair_and_counts(B_e, W_ref_m2=W_ref_m2)
            pts.append({
                "eps": e,
                "cpg_oe": me["cpg_oe"],
                "nonenv_3600_pct": 100.0 * core._fval(me["nonenv_3600_unb"], np.nan),
                "I_nonbr_MM": me["I_nonbr_MM"],
                "pal_Wmp_pct": 100.0 * me["pal_Wmp_share"],
                "PR2_ok_pct": 100.0 * core._fval(me["PR2_ok_raw"], np.nan),
                "delta_E_pp": me["delta_E_M2_minus_M1_pp"],
                "cos_beyond_M2_vs_undamaged": me["cos_beyond_M2_vs_ref"],
            })
        deam_curves[op_name] = {"desc": op_meta["desc"], "strand_mode": op_meta["strand_mode"], "curve": pts}

    frag_lens = (10000, 1000, 300, 100, 60, 45)
    frag_rows = []
    for fl in frag_lens:
        nt_f = nt.copy()
        nt_f[fl - 1::fl] = 255
        mf = _metrics_from_nt(nt_f, W_ref_m2=W_ref_m2, run_cosmic=False)
        frag_rows.append({
            "frag_len_bp": int(fl),
            "N_d3": mf["N_d3"],
            "cpg_oe": mf["cpg_oe"],
            "nonenv_3600_pct": 100.0 * core._fval(mf["nonenv_3600_unb"], np.nan),
            "I_nonbr_MM": mf["I_nonbr_MM"],
            "pal_Wmp_pct": 100.0 * mf["pal_Wmp_share"],
            "PR2_ok_pct": 100.0 * core._fval(mf["PR2_ok_unb"], np.nan),
            "delta_E_pp": mf["delta_E_M2_minus_M1_pp"],
            "cos_beyond_M2_vs_intact": mf["cos_beyond_M2_vs_ref"],
        })
        del nt_f

    del nt
    gc.collect()

    res = {
        "version": PALEO_VERSION,
        "reference": "GRCh37 NC_000021.8",
        "baseline": core.strip_private(base_m),
        "deamination_curves": deam_curves,
        "fragmentation_ladder": frag_rows,
        "runtime_s": time.time() - t0,
    }
    core.atomic_write(ckpt, json.dumps(core._clean(res), indent=2))
    print(f"[DONE TRACK P1] Saved calibration -> {ckpt} ({res['runtime_s']:.1f} s)")
    return res


# =====================================================================
# 3. TRACK P2 — ANCIENT HUMANS & ARCHAIC HOMININS (122,000 BP -> 0 BP)
# =====================================================================
ANCIENT_HOMININ_PANEL = [
    {
        "key": "Altai_Neanderthal",
        "label": "Altai Neanderthal",
        "taxon": "Homo neanderthalensis",
        "age_bp": 122000,
        "region": "Denisova Cave, Siberia",
        "coverage": "52x (UDG)",
        "group": "neanderthal",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/",
            "https://cdna.eva.mpg.de/neandertal/altai/AltaiNeandertal/VCF/",
        ],
        "min_dp": 10, "min_gq": 30,
    },
    {
        "key": "Chagyrskaya_Neanderthal",
        "label": "Chagyrskaya Neanderthal",
        "taxon": "Homo neanderthalensis",
        "age_bp": 80000,
        "region": "Chagyrskaya Cave, Altai",
        "coverage": "27x (UDG)",
        "group": "neanderthal",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Chagyrskaya/VCF/",
        ],
        "min_dp": 10, "min_gq": 30,
    },
    {
        "key": "Denisovan",
        "label": "Denisovan (Denisova 3)",
        "taxon": "Homo sp. Altai (Denisova)",
        "age_bp": 72000,
        "region": "Denisova Cave, Siberia",
        "coverage": "30x (UDG)",
        "group": "denisovan",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/",
            "https://cdna.eva.mpg.de/neandertal/altai/Denisovan/",
        ],
        "min_dp": 10, "min_gq": 30,
    },
    {
        "key": "Mezmaiskaya1_Neanderthal",
        "label": "Mezmaiskaya 1 Neanderthal",
        "taxon": "Homo neanderthalensis",
        "age_bp": 65000,
        "region": "Caucasus (damage control)",
        "coverage": "~2x (damage control)",
        "group": "neanderthal_lowcov",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Mez1/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Mezmaiskaya1/",
        ],
        "min_dp": 3, "min_gq": 20,
    },
    {
        "key": "Vindija33_19_Neanderthal",
        "label": "Vindija 33.19 Neanderthal",
        "taxon": "Homo neanderthalensis",
        "age_bp": 50000,
        "region": "Vindija Cave, Croatia",
        "coverage": "30x (UDG)",
        "group": "neanderthal",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/",
        ],
        "min_dp": 10, "min_gq": 30,
    },
    {
        "key": "Ust_Ishim_ModernHuman",
        "label": "Ust'-Ishim (45 kyr H. sapiens)",
        "taxon": "Homo sapiens (Upper Paleolithic)",
        "age_bp": 45000,
        "region": "Western Siberia",
        "coverage": "42x (UDG)",
        "group": "ancient_sapiens",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/ust-ishim/VCF/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Ust_Ishim/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/modern/Ust_Ishim/",
        ],
        "min_dp": 10, "min_gq": 30,
    },
    {
        "key": "Loschbour_HunterGatherer",
        "label": "Loschbour WHG (8 kyr)",
        "taxon": "Homo sapiens (Mesolithic)",
        "age_bp": 8000,
        "region": "Luxembourg",
        "coverage": "22x (UDG)",
        "group": "ancient_sapiens",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Loschbour/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/modern/Loschbour/",
            "https://cdna.eva.mpg.de/neandertal/Loschbour/",
        ],
        "min_dp": 8, "min_gq": 30,
    },
    {
        "key": "LBK_Stuttgart_Farmer",
        "label": "LBK Stuttgart (7 kyr)",
        "taxon": "Homo sapiens (Neolithic)",
        "age_bp": 7000,
        "region": "Germany",
        "coverage": "19x (UDG)",
        "group": "ancient_sapiens",
        "candidate_dirs": [
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/LBK/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Stuttgart/",
            "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/modern/LBK/",
        ],
        "min_dp": 8, "min_gq": 30,
    },
]

GRCH37_CHR_ACC = {
    "21": "NC_000021.8",
    "22": "NC_000022.10",
}

_DIR_HTML_CACHE = {}


def _fetch_dir_html(dir_url, timeout=25):
    if dir_url in _DIR_HTML_CACHE:
        return _DIR_HTML_CACHE[dir_url]
    try:
        req = urllib.request.Request(dir_url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            html = r.read().decode("utf-8", "ignore")
        _DIR_HTML_CACHE[dir_url] = html
        return html
    except Exception:
        _DIR_HTML_CACHE[dir_url] = None
        return None


def _pick_vcf_from_dir_html(html, chrom):
    hrefs = re.findall(r'href=["\']([^"\']+\.vcf\.gz)["\']', html, flags=re.IGNORECASE)
    cands = []
    pat = re.compile(rf'(?:^|[/_.-])(?:chr)?{re.escape(str(chrom))}(?:[^0-9]|$)', flags=re.IGNORECASE)
    for h in hrefs:
        hl = h.lower()
        if hl.endswith((".tbi", ".csi")) or "readme" in hl:
            continue
        if pat.search(h):
            rk = (
                3 if "mq25_mapab100" in hl else (2 if "norb" in hl else (1 if "chr" in hl else 0)),
                -len(h),
            )
            cands.append((rk, h))
    if not cands:
        return None
    cands.sort(key=lambda t: t[0], reverse=True)
    return cands[0][1]


def _resolve_mpi_vcf_url(sample_meta, chrom):
    """Auto-discovers exact HTTP 200 .vcf.gz URL from live cdna.eva.mpg.de Apache directory indexes."""
    for base_dir in sample_meta.get("candidate_dirs") or []:
        html = _fetch_dir_html(base_dir)
        if not html:
            continue
        picked = _pick_vcf_from_dir_html(html, chrom)
        if picked:
            return urllib.parse.urljoin(base_dir, picked)
    return None


def _stream_download_url(url, dest_path, timeout=300):
    dest_path = Path(dest_path)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    if dest_path.exists() and dest_path.stat().st_size > 100_000:
        return dest_path
    tmp = dest_path.with_suffix(dest_path.suffix + ".part")
    print(f"  [HTTPS] Downloading {url}")
    for attempt in range(1, 5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            written = 0
            t_last = time.time()
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as out:
                while True:
                    blk = r.read(1024 * 1024)
                    if not blk:
                        break
                    out.write(blk)
                    written += len(blk)
                    if time.time() - t_last >= 12.0:
                        print(f"    ... {written/1e6:.1f} MB downloaded")
                        t_last = time.time()
            os.replace(tmp, dest_path)
            print(f"  [HTTPS] Saved {dest_path.name} ({written/1e6:.1f} MB)")
            return dest_path
        except Exception as exc:
            if tmp.exists():
                try:
                    tmp.unlink()
                except Exception:
                    pass
            if attempt == 4:
                raise
            print(f"    [retry {attempt}/4] {exc}")
            time.sleep(2.5 * attempt)
    return dest_path


def parse_all_sites_vcf_to_matched_arrays(vcf_gz_path, nt_ref, min_dp=10, min_gq=30, max_ref_mismatch_frac=0.005):
    """[THM-P2 v1.0.1] Fast byte-level Zero-Reference-Bias streaming all-sites VCF parser:
      - Caches FORMAT column indices (~2x speedup on 35M-line chr21 VCFs)
      - Enforces FILTER in (PASS, .), FORMAT/DP or INFO/DP >= min_dp, GQ/RGQ >= min_gq
      - Hard coordinate-integrity guard: aborts if REF mismatch > 0.5% (prevents GRCh38/37 mixup)
      - Produces exact matched-mask homozygous & transition-shielded (C<->T, G<->A masked) arrays."""
    L = int(nt_ref.size)
    nt_anc_hom = np.full(L, 255, dtype=np.uint8)
    nt_ref_hom = np.full(L, 255, dtype=np.uint8)
    nt_anc_tv = np.full(L, 255, dtype=np.uint8)
    nt_ref_tv = np.full(L, 255, dtype=np.uint8)

    n_lines = n_filter_skip = n_callable_hom = n_het_masked = n_ref_mismatch = 0
    n_hom_alt = n_ti = n_tv = 0
    n_c_to_t = n_g_to_a = n_t_to_c = n_a_to_g = n_cpg_deam = n_noncpg_deam = 0

    last_fmt = b""
    dp_idx = gq_idx = rgq_idx = -1
    opener = gzip.open if str(vcf_gz_path).endswith(".gz") else open

    with opener(vcf_gz_path, "rb") as fh:
        for line in fh:
            if not line or line[0] == 35:  # '#'
                continue
            n_lines += 1
            parts = line.split(b"\t")
            if len(parts) < 10:
                continue
            if parts[6] not in (b".", b"PASS"):
                n_filter_skip += 1
                continue
            ref_s = parts[3]
            if len(ref_s) != 1:
                continue
            ref_b = _BASE_CODE_B.get(ref_s[0], 255)
            if ref_b >= 4:
                continue
            pos0 = int(parts[1]) - 1
            if pos0 < 0 or pos0 >= L:
                continue
            if int(nt_ref[pos0]) != ref_b:
                n_ref_mismatch += 1
                continue

            fmt_b = parts[8]
            if fmt_b != last_fmt:
                last_fmt = fmt_b
                fks = fmt_b.split(b":")
                dp_idx = fks.index(b"DP") if b"DP" in fks else -1
                gq_idx = fks.index(b"GQ") if b"GQ" in fks else -1
                rgq_idx = fks.index(b"RGQ") if b"RGQ" in fks else -1

            smp = parts[9].rstrip(b"\r\n").split(b":")
            if not smp:
                continue
            gt = smp[0]
            if b"." in gt:
                continue

            dp_v = None
            if dp_idx >= 0 and dp_idx < len(smp):
                try:
                    dp_v = int(smp[dp_idx])
                except ValueError:
                    dp_v = 0
            else:
                m_dp = _INFO_DP_RE.search(parts[7])
                if m_dp:
                    dp_v = int(m_dp.group(1))
            if dp_v is not None and dp_v < min_dp:
                continue

            gq_v = None
            if gq_idx >= 0 and gq_idx < len(smp):
                try:
                    gq_v = int(smp[gq_idx])
                except ValueError:
                    gq_v = None
            elif rgq_idx >= 0 and rgq_idx < len(smp):
                try:
                    gq_v = int(smp[rgq_idx])
                except ValueError:
                    gq_v = None
            if gq_v is not None and gq_v < min_gq:
                continue

            if gt in (b"0/0", b"0|0"):
                nt_anc_hom[pos0] = ref_b
                nt_ref_hom[pos0] = ref_b
                nt_anc_tv[pos0] = ref_b
                nt_ref_tv[pos0] = ref_b
                n_callable_hom += 1
            elif gt in (b"1/1", b"1|1", b"2/2", b"2|2"):
                alts = parts[4].split(b",")
                ai = 0 if gt[0] == 49 else 1
                if ai >= len(alts) or len(alts[ai]) != 1:
                    continue
                alt_b = _BASE_CODE_B.get(alts[ai][0], 255)
                if alt_b >= 4 or alt_b == ref_b:
                    continue
                nt_anc_hom[pos0] = alt_b
                nt_ref_hom[pos0] = ref_b
                n_callable_hom += 1
                n_hom_alt += 1

                is_ct_ga = (ref_b == 1 and alt_b == 3) or (ref_b == 2 and alt_b == 0)
                is_tc_ag = (ref_b == 3 and alt_b == 1) or (ref_b == 0 and alt_b == 2)
                if is_ct_ga or is_tc_ag:
                    n_ti += 1
                    if ref_b == 1 and alt_b == 3:
                        n_c_to_t += 1
                        if pos0 + 1 < L and int(nt_ref[pos0 + 1]) == 2:
                            n_cpg_deam += 1
                        else:
                            n_noncpg_deam += 1
                    elif ref_b == 2 and alt_b == 0:
                        n_g_to_a += 1
                        if pos0 - 1 >= 0 and int(nt_ref[pos0 - 1]) == 1:
                            n_cpg_deam += 1
                        else:
                            n_noncpg_deam += 1
                    elif ref_b == 3 and alt_b == 1:
                        n_t_to_c += 1
                    else:
                        n_a_to_g += 1
                else:
                    n_tv += 1
                    nt_anc_tv[pos0] = alt_b
                    nt_ref_tv[pos0] = ref_b
            else:
                n_het_masked += 1

    checked_ref = n_callable_hom + n_het_masked + n_ref_mismatch
    mismatch_frac = float(n_ref_mismatch) / max(float(checked_ref), 1.0)
    if checked_ref >= 1000 and mismatch_frac > max_ref_mismatch_frac:
        raise ValueError(
            f"Reference coordinate mismatch ({100*mismatch_frac:.2f}%): {vcf_gz_path} does not match GRCh37!"
        )

    ti_tv = (float(n_ti) / float(n_tv)) if n_tv > 0 else None
    deam_share = (float(n_c_to_t + n_g_to_a) / float(max(n_hom_alt, 1)))
    deam_excess_ratio = (float(n_c_to_t + n_g_to_a) / float(max(n_t_to_c + n_a_to_g, 1)))
    ct_ga_pr2_skew = abs(n_c_to_t - n_g_to_a) / float(max(n_c_to_t + n_g_to_a, 1))
    stats = {
        "n_vcf_lines": n_lines,
        "n_filter_skip": n_filter_skip,
        "n_callable_hom_bp": n_callable_hom,
        "n_het_masked": n_het_masked,
        "n_ref_mismatch": n_ref_mismatch,
        "ref_mismatch_frac": mismatch_frac,
        "n_hom_alt_snps": n_hom_alt,
        "divergence_per_kb": 1000.0 * float(n_hom_alt) / max(float(n_callable_hom), 1.0),
        "n_ti": n_ti,
        "n_tv": n_tv,
        "ti_tv_ratio": ti_tv,
        "n_C_to_T": n_c_to_t,
        "n_G_to_A": n_g_to_a,
        "n_T_to_C": n_t_to_c,
        "n_A_to_G": n_a_to_g,
        "deam_CT_GA_share": deam_share,
        "deam_CTGA_over_TCAG_ratio": deam_excess_ratio,
        "deam_CT_vs_GA_PR2_skew": ct_ga_pr2_skew,
        "n_CpG_deam": n_cpg_deam,
        "n_nonCpG_deam": n_noncpg_deam,
        "cpg_share_of_deam": float(n_cpg_deam) / max(float(n_cpg_deam + n_noncpg_deam), 1.0),
    }
    return nt_anc_hom, nt_ref_hom, nt_anc_tv, nt_ref_tv, stats


def run_track_P2_ancient_hominins(chr_cache_dir, paleo_cache_dir, ckpt_dir, out_dir,
                                  chroms=("21",), purge_raw=False, samples_filter=None):
    """[THM-P2] Zero-Reference-Bias Paleogenomic Time-Series across MPI-EVA ancient humans
    (122,000 BP -> 7,000 BP) vs matched modern GRCh37 reference."""
    out_dir = Path(out_dir)
    ckpt_dir = Path(ckpt_dir)
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    paleo_cache_dir = Path(paleo_cache_dir)
    paleo_cache_dir.mkdir(parents=True, exist_ok=True)

    chrom_list = [str(c).strip() for c in chroms if str(c).strip() in GRCH37_CHR_ACC]
    if not chrom_list:
        chrom_list = ["21"]

    ref_nt_map = {}
    for ch in chrom_list:
        acc = GRCH37_CHR_ACC[ch]
        fp = core.download_chromosome_fasta(f"GRCh37_chr{ch}", {"acc": acc}, chr_cache_dir, chunk_bp=5_000_000)
        nt_r, _ = core.load_chromosome_nt(fp)
        ref_nt_map[ch] = nt_r
        print(f"[REF] Loaded GRCh37 chr{ch} ({acc}): {nt_r.size/1e6:.2f} Mb")

    nt_ref_all = core.join_contigs_with_n_barrier([ref_nt_map[c] for c in chrom_list], barrier_bp=100)
    ref_base = _metrics_from_nt(nt_ref_all, run_cosmic=True)
    del nt_ref_all
    gc.collect()

    want_keys = set(s.strip() for s in samples_filter.split(",") if s.strip()) if samples_filter else None
    panel = [s for s in ANCIENT_HOMININ_PANEL if (want_keys is None or s["key"] in want_keys)]

    rows = []
    for idx, sm in enumerate(panel, 1):
        sk = sm["key"]
        ch_tag = "_".join(chrom_list)
        ck_path = ckpt_dir / f"hominin_{sk}_chr{ch_tag}.json"
        if ck_path.exists() and ck_path.stat().st_size > 500:
            print(f"  [{idx}/{len(panel)}] [CACHE HIT] {sk} -> {ck_path.name}")
            rows.append(json.loads(ck_path.read_text(encoding="utf-8")))
            continue

        print(f"\n  [{idx}/{len(panel)}] Auditing {sm['label']} ({sm['age_bp']:,} BP, {sm['coverage']})...")
        t1 = time.time()
        anc_hom_parts, ref_hom_parts = [], []
        anc_tv_parts, ref_tv_parts = [], []
        agg_stats = {}
        resolved_urls = {}
        try:
            for ch in chrom_list:
                url = _resolve_mpi_vcf_url(sm, ch)
                if not url:
                    raise FileNotFoundError(f"No live MPI-EVA VCF found for {sk} chr{ch} in {sm['candidate_dirs']}")
                resolved_urls[f"chr{ch}"] = url
                fname = Path(urllib.parse.urlparse(url).path).name
                vcf_fp = paleo_cache_dir / f"{sk}_{fname}"
                _stream_download_url(url, vcf_fp)
                print(f"    streaming {vcf_fp.name} (DP>={sm['min_dp']}, GQ>={sm['min_gq']})...")
                ah, rh, atv, rtv, st = parse_all_sites_vcf_to_matched_arrays(
                    vcf_fp, ref_nt_map[ch], min_dp=sm["min_dp"], min_gq=sm["min_gq"]
                )
                anc_hom_parts.append(ah)
                ref_hom_parts.append(rh)
                anc_tv_parts.append(atv)
                ref_tv_parts.append(rtv)
                agg_stats[f"chr{ch}"] = st
                if purge_raw and vcf_fp.exists():
                    vcf_fp.unlink()
                    print(f"    [SSD CLEAN] Purged {vcf_fp.name}")

            nt_ah = core.join_contigs_with_n_barrier(anc_hom_parts, barrier_bp=100)
            nt_rh = core.join_contigs_with_n_barrier(ref_hom_parts, barrier_bp=100)
            nt_atv = core.join_contigs_with_n_barrier(anc_tv_parts, barrier_bp=100)
            nt_rtv = core.join_contigs_with_n_barrier(ref_tv_parts, barrier_bp=100)
            del anc_hom_parts, ref_hom_parts, anc_tv_parts, ref_tv_parts
            gc.collect()

            m_ref_h = _metrics_from_nt(nt_rh, run_cosmic=True)
            if m_ref_h is None:
                raise ValueError(f"Insufficient callable hom sites for {sk} (<10 kb valid)")
            m_anc_h = _metrics_from_nt(nt_ah, W_ref_m2=m_ref_h["_W_perp_m2"], run_cosmic=True)
            m_ref_tv = _metrics_from_nt(nt_rtv, run_cosmic=False)
            m_anc_tv = _metrics_from_nt(nt_atv, W_ref_m2=m_ref_tv["_W_perp_m2"], run_cosmic=False) if m_ref_tv else None
            if m_anc_h is None or m_ref_tv is None or m_anc_tv is None:
                raise ValueError(f"Insufficient valid d=3 pairs for {sk}")

            tot_call = sum(v["n_callable_hom_bp"] for v in agg_stats.values())
            tot_alt = sum(v["n_hom_alt_snps"] for v in agg_stats.values())
            tot_ti = sum(v["n_ti"] for v in agg_stats.values())
            tot_tv = sum(v["n_tv"] for v in agg_stats.values())
            tot_ct = sum(v["n_C_to_T"] for v in agg_stats.values())
            tot_ga = sum(v["n_G_to_A"] for v in agg_stats.values())
            tot_tc = sum(v["n_T_to_C"] for v in agg_stats.values())
            tot_ag = sum(v["n_A_to_G"] for v in agg_stats.values())
            tot_cpg_d = sum(v["n_CpG_deam"] for v in agg_stats.values())
            tot_ncpg_d = sum(v["n_nonCpG_deam"] for v in agg_stats.values())

            rec = {
                "meta": sm,
                "chroms": chrom_list,
                "resolved_urls": resolved_urls,
                "vcf_stats_by_chr": agg_stats,
                "vcf_summary": {
                    "callable_hom_bp": tot_call,
                    "hom_alt_snps": tot_alt,
                    "divergence_per_kb": 1000.0 * float(tot_alt) / max(float(tot_call), 1.0),
                    "ti_tv_ratio": float(tot_ti) / max(float(tot_tv), 1.0),
                    "deam_CTGA_over_TCAG_ratio": float(tot_ct + tot_ga) / max(float(tot_tc + tot_ag), 1.0),
                    "deam_CT_vs_GA_PR2_skew": abs(tot_ct - tot_ga) / max(float(tot_ct + tot_ga), 1.0),
                    "cpg_share_of_deam": float(tot_cpg_d) / max(float(tot_cpg_d + tot_ncpg_d), 1.0),
                },
                "ancient_hom": core.strip_private(m_anc_h),
                "modern_ref_matched_hom": core.strip_private(m_ref_h),
                "delta_hom_anc_minus_mod": {
                    "d_cpg_oe": m_anc_h["cpg_oe"] - m_ref_h["cpg_oe"],
                    "d_3600D_pp": 100.0 * (core._fval(m_anc_h["nonenv_3600_unb"], 0) - core._fval(m_ref_h["nonenv_3600_unb"], 0)),
                    "d_I_nonbr": m_anc_h["I_nonbr_MM"] - m_ref_h["I_nonbr_MM"],
                    "d_pal_pp": 100.0 * (m_anc_h["pal_Wmp_share"] - m_ref_h["pal_Wmp_share"]),
                    "d_deltaE_pp": m_anc_h["delta_E_M2_minus_M1_pp"] - m_ref_h["delta_E_M2_minus_M1_pp"],
                    "d_PR2_pp": 100.0 * (core._fval(m_anc_h["PR2_ok_unb"], 0) - core._fval(m_ref_h["PR2_ok_unb"], 0)),
                    "cos_beyond_M2_anc_vs_mod": m_anc_h["cos_beyond_M2_vs_ref"],
                },
                "delta_tv_shielded_anc_minus_mod": {
                    "d_cpg_oe": m_anc_tv["cpg_oe"] - m_ref_tv["cpg_oe"],
                    "d_3600D_pp": 100.0 * (core._fval(m_anc_tv["nonenv_3600_unb"], 0) - core._fval(m_ref_tv["nonenv_3600_unb"], 0)),
                    "d_I_nonbr": m_anc_tv["I_nonbr_MM"] - m_ref_tv["I_nonbr_MM"],
                    "d_pal_pp": 100.0 * (m_anc_tv["pal_Wmp_share"] - m_ref_tv["pal_Wmp_share"]),
                    "cos_beyond_M2_tv_anc_vs_mod": m_anc_tv["cos_beyond_M2_vs_ref"],
                },
                "runtime_s": time.time() - t1,
            }
            core.atomic_write(ck_path, json.dumps(core._clean(rec), indent=2))
            rows.append(rec)
            dh = rec["delta_hom_anc_minus_mod"]
            print(f"    [OK] {sk} ({rec['runtime_s']:.1f} s) | call={tot_call/1e6:.2f} Mb | "
                  f"div={rec['vcf_summary']['divergence_per_kb']:.2f}/kb | "
                  f"cosM2={dh['cos_beyond_M2_anc_vs_mod']:.6f} | "
                  f"ΔCpG={dh['d_cpg_oe']:+.5f} | Δ3600D={dh['d_3600D_pp']:+.4f} pp | "
                  f"ΔPal={dh['d_pal_pp']:+.4f} pp | CTGA/TCAG={rec['vcf_summary']['deam_CTGA_over_TCAG_ratio']:.2f}")
            del nt_ah, nt_rh, nt_atv, nt_rtv
            gc.collect()
        except Exception as exc:
            print(f"    [WARN] Failed {sk}: {exc}")

    del ref_nt_map
    gc.collect()

    out = {
        "version": PALEO_VERSION,
        "chroms": chrom_list,
        "modern_grch37_unmasked": core.strip_private(ref_base),
        "hominin_rows": rows,
    }
    core.atomic_write(out_dir / "track_P2_ancient_hominins.json", json.dumps(core._clean(out), indent=2))
    return out


# =====================================================================
# 4. TRACK P3 — EXTINCT ICE-AGE MEGAFAUNA VS LIVING SISTERS
# =====================================================================
EXTINCT_AND_SISTER_PANEL = [
    {
        "key": "Woolly_Mammoth",
        "scientific_name": "Mammuthus primigenius",
        "status": "extinct",
        "extinction_age": "~4,000 BP (specimen 52,000 BP)",
        "est_lifespan_yr": 60.0,
        "clade": "Proboscidea",
        "sister_key": "Asian_Elephant",
        "source": "dnazoo",
        "dnazoo_page": "https://www.dnazoo.org/assemblies/mammuthus_primigenius",
    },
    {
        "key": "Asian_Elephant",
        "scientific_name": "Elephas maximus",
        "status": "living_sister",
        "extinction_age": "Living (0 BP)",
        "est_lifespan_yr": 86.0,
        "clade": "Proboscidea",
        "sister_key": "Woolly_Mammoth",
        "source": "ncbi",
    },
    {
        "key": "Stellers_Sea_Cow",
        "scientific_name": "Hydrodamalis gigas",
        "status": "extinct",
        "extinction_age": "Extinct 1768 (~258 BP)",
        "est_lifespan_yr": 90.0,
        "clade": "Sirenia",
        "sister_key": "Dugong",
        "source": "ncbi",
    },
    {
        "key": "Dugong",
        "scientific_name": "Dugong dugon",
        "status": "living_sister",
        "extinction_age": "Living (0 BP)",
        "est_lifespan_yr": 73.0,
        "clade": "Sirenia",
        "sister_key": "Stellers_Sea_Cow",
        "source": "ncbi",
    },
    {
        "key": "Thylacine",
        "scientific_name": "Thylacinus cynocephalus",
        "status": "extinct",
        "extinction_age": "Extinct 1936 (~90 BP)",
        "est_lifespan_yr": 14.0,
        "clade": "Dasyuromorphia",
        "sister_key": "Tasmanian_Devil",
        "source": "ncbi",
    },
    {
        "key": "Little_Bush_Moa",
        "scientific_name": "Anomalopteryx didiformis",
        "status": "extinct",
        "extinction_age": "Extinct ~600 BP",
        "est_lifespan_yr": 50.0,
        "clade": "Palaeognathae (Aves)",
        "sister_key": "Ostrich",
        "source": "ncbi",
    },
]


def _resolve_dnazoo_fasta_url(page_url, timeout=45, sci_name="Mammuthus primigenius"):
    # 1. Direct DNA Zoo public Wasabi S3 XML listing (bypasses Wix JS SPA)
    genus_sp = sci_name.strip().replace(" ", "_")
    genus = genus_sp.split("_")[0]
    for pref in (f"{genus_sp}/", f"{genus}/"):
        try:
            s3_url = f"https://dnazoo.s3.wasabisys.com/?list-type=2&prefix={urllib.parse.quote(pref)}"
            req = urllib.request.Request(s3_url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                xml = r.read().decode("utf-8", "ignore")
            keys = re.findall(r"<Key>([^<]+)</Key>", xml)
            fa_keys = [k for k in keys if k.lower().endswith((".fasta.gz", ".fa.gz", ".fna.gz"))]
            if fa_keys:
                fa_keys.sort(key=lambda k: (
                    2 if ("hic" in k.lower() or "paleohic" in k.lower()) else 0,
                    1 if genus_sp.lower() in k.lower() else 0,
                    -len(k),
                ), reverse=True)
                return "https://dnazoo.s3.wasabisys.com/" + urllib.parse.quote(fa_keys[0], safe="/")
        except Exception:
            pass
    # 2. Static HTML fallback
    try:
        req = urllib.request.Request(page_url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            html = r.read().decode("utf-8", "ignore")
        urls = re.findall(r'https?://[^\s"\'<>\\]+\.(?:fasta|fa|fna)\.gz', html, flags=re.IGNORECASE)
        if urls:
            for u in urls:
                if "hic" in u.lower():
                    return u
            return urls[0]
    except Exception:
        pass
    return None



def _extract_longest_scaffold_from_gz(in_gz, out_chr1_gz, max_bp=400_000_000):
    """[v1.0.1] 2-pass RAM-bounded extractor returning (Path, is_multi_pool).
    Guarantees fragmented assemblies (<20 Mb max scaffold) are flagged is_pool=True so
    load_multifasta_with_n_barrier loads all 40 Mb instead of truncating at record #2."""
    in_gz = Path(in_gz)
    out_chr1_gz = Path(out_chr1_gz)
    opener = gzip.open if str(in_gz).endswith(".gz") else open
    best_idx, best_len = -1, -1
    cur_idx, cur_len = -1, 0
    with opener(in_gz, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if cur_idx >= 0 and cur_len > best_len:
                    best_len, best_idx = cur_len, cur_idx
                cur_idx += 1
                cur_len = 0
            else:
                cur_len += len(line.strip())
    if cur_idx >= 0 and cur_len > best_len:
        best_len, best_idx = cur_len, cur_idx
    if best_idx < 0 or best_len < 50_000:
        raise RuntimeError(f"No valid scaffold found in {in_gz.name}")

    if best_len < 20_000_000:
        p_out = core.extract_top_scaffolds_from_genomic_gz(
            in_gz, out_chr1_gz, target_bp=40_000_000, min_scaffold_bp=500
        )
        return p_out, True

    if out_chr1_gz.exists() and out_chr1_gz.stat().st_size > 10_000:
        return out_chr1_gz, False

    tmp = out_chr1_gz.with_suffix(".part")
    cur_idx = -1
    keep = False
    written = 0
    with opener(in_gz, "rb") as fh, gzip.open(tmp, "wb", compresslevel=5) as gz_out:
        for line in fh:
            if line.startswith(b">"):
                cur_idx += 1
                if keep:
                    break
                if cur_idx == best_idx:
                    keep = True
                    gz_out.write(line)
            elif keep:
                s = line.strip()
                if not s:
                    continue
                if max_bp and (written + len(s) > max_bp):
                    rem = max_bp - written
                    if rem > 0:
                        gz_out.write(s[:rem] + b"\n")
                        written += rem
                    break
                gz_out.write(s + b"\n")
                written += len(s)
    os.replace(tmp, out_chr1_gz)
    print(f"  [EXTRACT] Extracted longest scaffold #{best_idx} ({written/1e6:.2f} Mb of {best_len/1e6:.1f} Mb) -> {out_chr1_gz.name}")
    return out_chr1_gz, False


def _find_atlas_ckpt_dir(user_arg):
    cands = [Path(user_arg)] if user_arg else []
    cands += [Path("ckpt_atlas100"), Path("chr_ckpt"), Path("chr_checkpoints"), Path("checkpoints"), Path("ckpt")]
    for sub in sorted(Path(".").iterdir()):
        if sub.is_dir() and not sub.name.startswith("."):
            cands.append(sub)
            try:
                for sub2 in sorted(sub.iterdir()):
                    if sub2.is_dir():
                        cands.append(sub2)
            except Exception:
                pass
    seen = set()
    for d in cands:
        rp = d.resolve()
        if rp in seen:
            continue
        seen.add(rp)
        if d.exists() and (any(d.glob("chr1_African_Elephant_*.json")) or any(d.glob("chr1_Aldabra_Tortoise_*.json"))):
            return d
    return Path(user_arg) if user_arg else Path("ckpt_atlas100")



def _audit_megafauna_nt(meta, nt, acc_label, mode_label, sector_bp=200_000):
    L = int(nt.size)
    euch_frac = 1.0
    bic_delta = None
    if mode_label.startswith("whole_chr1") and L >= 20_000_000:
        tr = core._fast_ideogram_scan_chr(nt, sector_bp=sector_bp)
        is_euch = np.asarray(tr["is_euch"], dtype=bool)
        is_sat = np.asarray(tr["is_sat"], dtype=bool)
        s_bp = int(tr["sector_bp"])
        # Mask satellite in-place to save ~300 MB RAM on 8 GB laptops
        for w in np.flatnonzero(is_sat):
            s0 = int(w) * s_bp
            nt[s0:min(L, s0 + s_bp)] = 255
        n_vsec = int(np.count_nonzero(is_euch | is_sat))
        euch_frac = float(np.count_nonzero(is_euch)) / max(n_vsec, 1)
        bic_delta = tr.get("bic_2vs1_delta")

    m = _metrics_from_nt(nt, run_cosmic=True)
    lag_spec = {}
    for d in core.DEEP_MEM_LAGS:
        Bd = core.count_triplet_pairs_lag(nt, d=int(d))
        scd = core.two_sided_screen_full(Bd)
        a11d = core.thm_D11_arrow_screen_and_cpg_audit(Bd)
        lag_spec[str(d)] = {
            "I_nonbr_MM": scd["I_nonbridge_MM"] if scd else None,
            "nonenv_3600_unb": a11d["pure_nonenv_arrow_share_unb"] if a11d else None,
        }
    return {
        "species": meta["key"],
        "scientific_name": meta["scientific_name"],
        "status": meta["status"],
        "extinction_age": meta["extinction_age"],
        "est_lifespan_yr": meta["est_lifespan_yr"],
        "clade": meta["clade"],
        "sister_key": meta["sister_key"],
        "acc": acc_label,
        "mode": mode_label,
        "euch_fraction": euch_frac,
        "kittler_bic_delta": bic_delta,
        "metrics": core.strip_private(m),
        "lag_spectrum": lag_spec,
        "W_mp_euch_64x64": m["_W_mp"].tolist(),
        "W_mp_perp_m2_64x64": m["_W_perp_m2"].tolist(),
    }


def run_track_P3_extinct_megafauna(paleo_cache_dir, ckpt_dir, out_dir, atlas_ckpt_dir=None,
                                   mammoth_url=None, mammoth_fasta=None, purge_raw=False):
    out_dir = Path(out_dir)
    ckpt_dir = Path(ckpt_dir)
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    paleo_cache_dir = Path(paleo_cache_dir)
    paleo_cache_dir.mkdir(parents=True, exist_ok=True)

    atlas_dir = _find_atlas_ckpt_dir(atlas_ckpt_dir)
    print(f"\n[TRACK P3 — THM-P3] Extinct Ice-Age & Historical Megafauna vs Living Sisters (Atlas ckpt: {atlas_dir})...")
    recs = []
    for idx, meta in enumerate(EXTINCT_AND_SISTER_PANEL, 1):
        sk = meta["key"]
        ck_path = ckpt_dir / f"megafauna_{sk}.json"
        if ck_path.exists() and ck_path.stat().st_size > 1000:
            print(f"  [{idx}/{len(EXTINCT_AND_SISTER_PANEL)}] [CACHE HIT] {sk} -> {ck_path.name}")
            recs.append(json.loads(ck_path.read_text(encoding="utf-8")))
            continue

        print(f"\n  [{idx}/{len(EXTINCT_AND_SISTER_PANEL)}] {sk} ({meta['scientific_name']}, {meta['extinction_age']})...")
        try:
            t1 = time.time()
            nt = None
            acc_lbl = "n/a"
            mode_lbl = "wgs_pool"

            if meta["source"] == "dnazoo":
                local_fa = Path(mammoth_fasta) if mammoth_fasta else None
                if local_fa and local_fa.exists():
                    chr1_gz = paleo_cache_dir / f"{sk}_extracted.fna.gz"
                    out_fa, is_pool = _extract_longest_scaffold_from_gz(local_fa, chr1_gz, max_bp=400_000_000)
                    if is_pool:
                        nt, n_sc = core.load_multifasta_with_n_barrier(out_fa, barrier_bp=100)
                        mode_lbl = f"wgs_pool_{n_sc}"
                    else:
                        nt, _ = core.load_chromosome_nt(out_fa)
                        mode_lbl = "whole_chr1_400mb_cap"
                    acc_lbl = local_fa.name
                else:
                    url = mammoth_url or _resolve_dnazoo_fasta_url(meta["dnazoo_page"])
                    if not url:
                        asm = core._pick_best_assembly(meta["scientific_name"])
                        seqs = core._discover_top_sequences(meta["scientific_name"], asm, max_seqs=6) if asm else []
                        if seqs and seqs[0].get("ftp_genomic_url"):
                            url = seqs[0]["ftp_genomic_url"]
                            acc_lbl = f"{asm['assembly_acc']}/{seqs[0]['acc']}"
                        else:
                            print(f"    [SKIP] {sk}: DNA Zoo link needs JS or --mammoth-url / --mammoth-fasta.")
                            continue
                    else:
                        acc_lbl = "DNAZoo_Mammuthus_PaleoHiC"
                    full_gz = paleo_cache_dir / f"{sk}_full_genome.fasta.gz"
                    chr1_gz = paleo_cache_dir / f"{sk}_extracted.fna.gz"
                    if not chr1_gz.exists():
                        _stream_download_url(url, full_gz, timeout=600)
                        out_fa, is_pool = _extract_longest_scaffold_from_gz(full_gz, chr1_gz, max_bp=400_000_000)
                        if purge_raw and full_gz.exists():
                            full_gz.unlink()
                            print(f"    [SSD CLEAN] Purged {full_gz.name}")
                    else:
                        out_fa = chr1_gz
                        # Detect if cached extracted file has multiple FASTA headers
                        with gzip.open(out_fa, "rb") as _fh:
                            n_hdr = sum(1 for _ln in _fh if _ln.startswith(b">"))
                        is_pool = (n_hdr > 1)
                    if is_pool:
                        nt, n_sc = core.load_multifasta_with_n_barrier(out_fa, barrier_bp=100)
                        mode_lbl = f"wgs_pool_{n_sc}"
                    else:
                        nt, _ = core.load_chromosome_nt(out_fa)
                        mode_lbl = "whole_chr1_400mb_cap"
                    if purge_raw and chr1_gz.exists():
                        chr1_gz.unlink()
            else:
                asm = core._pick_best_assembly(meta["scientific_name"])
                if not asm:
                    print(f"    [SKIP] No NCBI assembly found for {meta['scientific_name']}")
                    continue
                seqs = core._discover_top_sequences(meta["scientific_name"], asm, max_seqs=6)
                if not seqs:
                    print(f"    [SKIP] No sequences found for {meta['scientific_name']} ({asm['assembly_acc']})")
                    continue
                top0 = seqs[0]
                acc_lbl = f"{asm['assembly_acc']}/{top0['acc']}"
                if top0.get("source_mode") == "ftp_genomic_pool" or int(top0.get("slen") or 0) < 20_000_000:
                    gen_gz = paleo_cache_dir / f"{sk}_full_{top0['acc']}.fna.gz"
                    pool_gz = paleo_cache_dir / f"{sk}_pool_{top0['acc']}.fna.gz"
                    if not pool_gz.exists():
                        if top0.get("ftp_genomic_url"):
                            core._download_https_file(top0["ftp_genomic_url"], gen_gz, timeout=600)
                            core.extract_top_scaffolds_from_genomic_gz(gen_gz, pool_gz, target_bp=40_000_000, min_scaffold_bp=500)
                            if gen_gz.exists():
                                gen_gz.unlink()
                        else:
                            pool_gz = core._download_contig_pool_batched(sk, seqs[:80], paleo_cache_dir)
                    nt, n_sc = core.load_multifasta_with_n_barrier(pool_gz, barrier_bp=100)
                    mode_lbl = f"wgs_pool_{n_sc}"
                    if purge_raw and pool_gz.exists():
                        pool_gz.unlink()
                else:
                    chr_gz = paleo_cache_dir / f"{sk}_chr1_{top0['acc']}.fna.gz"
                    if not chr_gz.exists():
                        try:
                            core._download_chromosome_capped(f"{sk}_chr1", top0["acc"], paleo_cache_dir, max_bp=400_000_000)
                        except Exception as exc_ef:
                            gen_url = top0.get("ftp_genomic_url")
                            if not gen_url:
                                raise RuntimeError(f"efetch failed ({exc_ef}) and no ftp_genomic_url available")
                            gen_gz = paleo_cache_dir / f"{sk}_full_{top0['acc']}.fna.gz"
                            core._download_https_file(gen_url, gen_gz, timeout=600)
                            core.extract_single_acc_from_genomic_gz(gen_gz, top0["acc"], chr_gz, max_bp=400_000_000)
                            if gen_gz.exists():
                                gen_gz.unlink()
                    nt, _ = core.load_chromosome_nt(chr_gz)
                    mode_lbl = "whole_chr1_400mb_cap" if int(top0["slen"]) > 400_000_000 else "whole_chr1"
                    if purge_raw and chr_gz.exists():
                        chr_gz.unlink()

            if nt is None or int(np.count_nonzero(nt < 4)) < 100_000:
                print(f"    [SKIP] Too few valid ACGT bases for {sk}")
                continue
            rec = _audit_megafauna_nt(meta, nt, acc_lbl, mode_lbl)
            rec["runtime_s"] = time.time() - t1
            core.atomic_write(ck_path, json.dumps(core._clean(rec), indent=2))
            recs.append(rec)
            m = rec["metrics"]
            print(f"    [OK] {sk} ({rec['runtime_s']:.1f} s) | CpG={m['cpg_oe']:.3f} | "
                  f"3600D={100*core._fval(m['nonenv_3600_unb'],0):.1f}% | I_nonbr={m['I_nonbr_MM']:.4f} | "
                  f"Pal={100*m['pal_Wmp_share']:.2f}% | ΔE={m['delta_E_M2_minus_M1_pp']:+.1f} pp | "
                  f"PR2={100*core._fval(m['PR2_ok_unb'],0):.2f}%")
            del nt
            gc.collect()
        except Exception as exc:
            print(f"    [WARN] Failed {sk}: {exc}")

    sister_atlas = {}
    if atlas_dir.exists():
        for sp_sis in ("African_Elephant", "Tasmanian_Devil", "Ostrich", "Human_T2T", "Aldabra_Tortoise"):
            hits = sorted(atlas_dir.glob(f"chr1_{sp_sis}_*.json"))
            if hits:
                c = json.loads(hits[0].read_text(encoding="utf-8"))
                dh = sorted(atlas_dir.glob(f"deep_L8_{sp_sis}_*.json"))
                d8 = json.loads(dh[0].read_text(encoding="utf-8")) if dh else {}
                ntw = d8.get("null_tower") or {}
                bm1 = 100.0 * core._fval(ntw.get("beyond_M1_energy_ratio"), np.nan)
                bm2 = 100.0 * core._fval(ntw.get("beyond_M2_energy_ratio"), np.nan)
                sister_atlas[sp_sis] = {
                    "species": sp_sis,
                    "cpg_oe": c.get("cpg_oe_euch"),
                    "I_nonbr_MM": c.get("euch_I_nonbr_MM"),
                    "nonenv_3600_unb": c.get("euch_nonenv_3600_unb"),
                    "PR2_ok_unb": c.get("euch_PR2_ok_unb"),
                    "pal_Wmp_share": ntw.get("pal_Wmp_share"),
                    "delta_E_M2_minus_M1_pp": (bm2 - bm1) if (core._finite(bm1) and core._finite(bm2)) else None,
                    "W_mp_perp_m2_64x64": c.get("W_mp_euch_perp_m2_64x64"),
                }

    w_map = {r["species"]: np.array(r["W_mp_perp_m2_64x64"], dtype=np.float64) for r in recs}
    for sp_s, d_s in sister_atlas.items():
        if d_s.get("W_mp_perp_m2_64x64"):
            w_map[sp_s] = np.array(d_s["W_mp_perp_m2_64x64"], dtype=np.float64)

    for r in recs:
        sis = r["sister_key"]
        r["cos_beyond_M2_vs_sister"] = core._cos_mat_frob(w_map[r["species"]], w_map[sis]) if (sis in w_map) else None
        r["cos_beyond_M2_vs_African_Elephant"] = core._cos_mat_frob(w_map[r["species"]], w_map["African_Elephant"]) if ("African_Elephant" in w_map) else None
        r["cos_beyond_M2_vs_Human_T2T"] = core._cos_mat_frob(w_map[r["species"]], w_map["Human_T2T"]) if ("Human_T2T" in w_map) else None

    compact_recs = [{k: v for k, v in r.items() if not k.endswith("_64x64")} for r in recs]
    compact_sis = {k: {kk: vv for kk, vv in v.items() if not kk.endswith("_64x64")} for k, v in sister_atlas.items()}
    out = {
        "version": PALEO_VERSION,
        "atlas_ckpt_dir_used": str(atlas_dir),
        "megafauna_records": compact_recs,
        "atlas100_living_sisters": compact_sis,
    }
    core.atomic_write(out_dir / "track_P3_extinct_megafauna.json", json.dumps(core._clean(out), indent=2))
    return out


# =====================================================================
# 5. PREFLIGHT NETWORK & CHECKPOINT VERIFIER (--preflight)
# =====================================================================
def run_preflight_check(chroms=("21",), atlas_ckpt_dir=None, mammoth_url=None, mammoth_fasta=None):
    """Probes every MPI-EVA directory, NCBI assembly, DNA Zoo link, and local Atlas-100
    checkpoint BEFORE launching an overnight run (zero large downloads)."""
    print("\n" + "=" * 96)
    print(f"PREFLIGHT READINESS CHECK — paleo_torus v{PALEO_VERSION} (Zero Heavy Downloads)")
    print("=" * 96)

    atlas_dir = _find_atlas_ckpt_dir(atlas_ckpt_dir)
    sis_found = [s for s in ("African_Elephant", "Tasmanian_Devil", "Ostrich", "Human_T2T", "Aldabra_Tortoise")
                 if list(atlas_dir.glob(f"chr1_{s}_*.json"))] if atlas_dir.exists() else []
    print(f"[LOCAL] Atlas-100 ckpt dir: {atlas_dir} | Found {len(sis_found)}/5 living sisters: {', '.join(sis_found) or 'NONE'}")

    print("\n[TRACK P2] Probing MPI-EVA cdna.eva.mpg.de VCF directories:")
    ch_list = [str(c).strip() for c in chroms if str(c).strip()]
    n_p2_ok = 0
    for sm in ANCIENT_HOMININ_PANEL:
        urls = {c: _resolve_mpi_vcf_url(sm, c) for c in ch_list}
        ok_all = all(urls.values())
        status = "OK  " if ok_all else ("PART" if any(urls.values()) else "MISS")
        if ok_all:
            n_p2_ok += 1
        st_u = " | ".join(f"chr{c}:{'OK' if urls[c] else 'MISS'}" for c in ch_list)
        first_u = next((u for u in urls.values() if u), "NOT FOUND")
        print(f"  [{status}] {sm['key']:<26s} ({sm['age_bp']:>7,d} BP) [{st_u}] -> {first_u}")

    print("\n[TRACK P3] Probing Extinct Megafauna & Living Sisters (DNA Zoo + NCBI):")
    n_p3_ok = 0
    for meta in EXTINCT_AND_SISTER_PANEL:
        sk = meta["key"]
        if meta["source"] == "dnazoo":
            if mammoth_fasta and Path(mammoth_fasta).exists():
                print(f"  [OK  ] {sk:<20s} -> LOCAL FASTA: {mammoth_fasta}")
                n_p3_ok += 1
            else:
                u = mammoth_url or _resolve_dnazoo_fasta_url(meta["dnazoo_page"])
                if u:
                    print(f"  [OK  ] {sk:<20s} -> {u}")
                    n_p3_ok += 1
                else:
                    asm = core._pick_best_assembly(meta["scientific_name"])
                    if asm:
                        print(f"  [OK  ] {sk:<20s} -> NCBI fallback {asm['assembly_acc']} ({asm['assembly_status']}, N50={asm['scaffold_n50']:,})")
                        n_p3_ok += 1
                    else:
                        print(f"  [WARN] {sk:<20s} -> DNA Zoo needs --mammoth-url or --mammoth-fasta")
        else:
            try:
                asm = core._pick_best_assembly(meta["scientific_name"])
                if asm:
                    print(f"  [OK  ] {sk:<20s} -> {asm['assembly_acc']} | {asm['assembly_status']} | N50={asm['scaffold_n50']:,}")
                    n_p3_ok += 1
                else:
                    print(f"  [MISS] {sk:<20s} -> No NCBI assembly found")
            except Exception as exc:
                print(f"  [ERR ] {sk:<20s} -> {exc}")

    print("-" * 96)
    print(f"PREFLIGHT SUMMARY: Track P2 ready = {n_p2_ok}/{len(ANCIENT_HOMININ_PANEL)} | Track P3 ready = {n_p3_ok}/{len(EXTINCT_AND_SISTER_PANEL)}")
    print("=" * 96)


# =====================================================================
# 6. PUBLICATION-GRADE 2-PANEL FIGURES & MARKDOWN REPORT
# =====================================================================
def make_paleo_figures(p1, p2, p3, out_dir, dpi=300):
    """[v1.0.3] Publication-grade 2-panel (1x2) paleogenomics figures (Zero-Overlap):
      - fig_P1_taphonomic_decay_physics.png : Degree-6 deamination curves + 45-bp fragmentation callout
      - fig_P2_ancient_hominins_timeline.png: Toric Distance (1-cos)*1e6 ppm bars + clean delta phase plane
      - fig_P3_extinct_megafauna_vs_sisters.png: Amniote islands + CpG/3600-D with zero-overlap Elephant/Mammoth fan"""
    if not HAVE_MPL:
        return []
    from matplotlib.lines import Line2D

    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)
    saved = []

    # --- FIG P1 (1x2): Taphonomic Decay Calibration ---
    if p1 and p1.get("deamination_curves"):
        fig, axes = plt.subplots(1, 2, figsize=(20.2, 8.6))
        fig.subplots_adjust(left=0.06, right=0.97, top=0.84, bottom=0.145, wspace=0.24)
        fig.suptitle(
            "Theorem P1 — Exact Zero-RNG Post-Mortem aDNA Degradation & Fragmentation Firewall (GRCh37 Chr21)",
            fontsize=14.2, fontweight="bold", y=0.96,
        )
        styles = {
            "aDNA_CpG_5mC_sym": ("#1b9e77", "-", "5mC CpG C>T/G>A (UDG-resistant)"),
            "aDNA_Global_CT_GA_ds": ("#1f78b4", "--", "Global dsDNA C>T + G>A (un-UDG)"),
            "aDNA_Asym_5prime_CT": ("#e31a1c", "-.", "Asymmetric ssDNA C>T only (breaks PR2)"),
        }
        ax = axes[0]
        for op, (col, ls_s, lbl) in styles.items():
            pts = (p1["deamination_curves"].get(op) or {}).get("curve") or []
            xs = [100.0 * d["eps"] for d in pts]
            ys = [d["cos_beyond_M2_vs_undamaged"] for d in pts]
            ax.plot(xs, ys, color=col, ls=ls_s, lw=2.4, marker="o", ms=5.5, label=lbl)
        flad = p1.get("fragmentation_ladder") or []
        if flad:
            f45 = flad[-1]
            f10k = flad[0]
            frag_txt = (
                f"Fragmentation Immunity (10,000 → {f45['frag_len_bp']} bp):\n"
                f"• Beyond-M2 cos vs. intact = {f45['cos_beyond_M2_vs_intact']:.6f}\n"
                f"• Δ CpG O/E = {f45['cpg_oe'] - f10k['cpg_oe']:+.4f} | Δ 3600-D = {f45['nonenv_3600_pct'] - f10k['nonenv_3600_pct']:+.2f} pp\n"
                f"• PR2-ok = {f45['PR2_ok_pct']:.2f}% (invariant at 45 bp)"
            )
            ax.text(
                0.035, 0.34, frag_txt, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=8.5, color="#1a1a1a",
                bbox={"boxstyle": "round,pad=0.45", "facecolor": "#f4fbf7", "edgecolor": "#1b9e77", "lw": 0.9, "alpha": 0.95},
                zorder=10,
            )
        ax.set_xlabel("Post-Mortem Deamination Dose ε (% of eligible sites)", fontsize=10.8)
        ax.set_ylabel("Beyond-Markov-2 Cosine vs. Intact Modern Genome", fontsize=10.8)
        ax.set_title("A. Exact Degree-6 Deamination Stability of Higher-Order Toric Syntax", fontsize=11.4, fontweight="bold", pad=10)
        ax.legend(loc="lower left", fontsize=8.8, frameon=True, facecolor="white")
        core._style_clean_ax(ax, "both")

        ax = axes[1]
        for op, (col, ls_s, lbl) in styles.items():
            pts = (p1["deamination_curves"].get(op) or {}).get("curve") or []
            xs = [100.0 * d["eps"] for d in pts]
            ys = [d["PR2_ok_pct"] for d in pts]
            ax.plot(xs, ys, color=col, ls=ls_s, lw=2.4, marker="s", ms=5.5, label=lbl)
        ax.set_xlabel("Post-Mortem Deamination Dose ε (% of eligible sites)", fontsize=10.8)
        ax.set_ylabel(r"PR2-Compliant Time-Arrow Share $W_{-+} / (W_{-+} + W_{--})$ (%)", fontsize=10.8)
        ax.set_title("B. Algebraic PR2 Symmetry Separation: dsDNA Preserves PR2 vs ssDNA Breaks PR2", fontsize=11.2, fontweight="bold", pad=10)
        ax.legend(loc="lower left", fontsize=8.8, frameon=True, facecolor="white")
        core._style_clean_ax(ax, "both")

        fp1 = fd / "fig_P1_taphonomic_decay_physics.png"
        fig.savefig(fp1, dpi=dpi, bbox_inches="tight", pad_inches=0.25)
        plt.close(fig)
        saved.append(str(fp1))

    # --- FIG P2 (1x2): Ancient Humans & Archaic Hominins Timeline ---
    if p2 and p2.get("hominin_rows"):
        _HOMININ_SHORT = {
            "Altai_Neanderthal": "Altai Neand.\n(122 kyr)",
            "Chagyrskaya_Neanderthal": "Chagyrskaya\n(80 kyr)",
            "Denisovan": "Denisovan 3\n(72 kyr)",
            "Mezmaiskaya1_Neanderthal": "Mezmaiskaya 1\n(65 kyr, ~2× ctrl)",
            "Vindija33_19_Neanderthal": "Vindija 33.19\n(50 kyr)",
            "Ust_Ishim_ModernHuman": "Ust'-Ishim\n(45 kyr H. sap.)",
            "Loschbour_HunterGatherer": "Loschbour WHG\n(8 kyr H. sap.)",
            "LBK_Stuttgart_Farmer": "LBK Stuttgart\n(7 kyr H. sap.)",
        }
        _HOMININ_TAG = {
            "Altai_Neanderthal": "Altai (122k)",
            "Chagyrskaya_Neanderthal": "Chagyrskaya (80k)",
            "Denisovan": "Denisova 3 (72k)",
            "Mezmaiskaya1_Neanderthal": "Mezmaiskaya 1 (65k, ~2×)",
            "Vindija33_19_Neanderthal": "Vindija (50k)",
            "Ust_Ishim_ModernHuman": "Ust'-Ishim (45k H. sap.)",
            "Loschbour_HunterGatherer": "Loschbour (8k)",
            "LBK_Stuttgart_Farmer": "LBK Stuttgart (7k)",
        }
        rows = sorted(p2["hominin_rows"], key=lambda r: r["meta"]["age_bp"], reverse=True)
        fig, axes = plt.subplots(1, 2, figsize=(20.6, 9.0))
        fig.subplots_adjust(left=0.062, right=0.972, top=0.805, bottom=0.145, wspace=0.24)
        fig.suptitle(
            f"Theorem P2 — 122,000-Year Hominin Toric Time-Series (Zero Reference Bias, Chr{','.join(p2['chroms'])})",
            fontsize=14.4, fontweight="bold", y=0.968,
        )
        g_col = {
            "neanderthal": "#6a3d9a",
            "denisovan": "#1f78b4",
            "neanderthal_lowcov": "#8c8c8c",
            "ancient_sapiens": "#1b9e77",
        }
        top_leg = [
            Line2D([0], [0], marker="s", color="w", markerfacecolor="#6a3d9a", markeredgecolor="#111", markersize=9, label="Neanderthal (High-Cov UDG)"),
            Line2D([0], [0], marker="s", color="w", markerfacecolor="#1f78b4", markeredgecolor="#111", markersize=9, label="Denisovan (30× UDG)"),
            Line2D([0], [0], marker="s", color="w", markerfacecolor="#8c8c8c", markeredgecolor="#111", markersize=9, label="Low-Cov Damage Control (~2×)"),
            Line2D([0], [0], marker="s", color="w", markerfacecolor="#1b9e77", markeredgecolor="#111", markersize=9, label="Ancient Homo sapiens (45k→7k)"),
        ]
        fig.legend(
            handles=top_leg, loc="upper center", bbox_to_anchor=(0.515, 0.918),
            ncol=4, frameon=True, facecolor="#fafafa", edgecolor="#cccccc", fontsize=9.0, columnspacing=1.4,
        )

        # Panel A: Toric Distance (1 - cos) * 1e6 (ppm)
        ax = axes[0]
        x = np.arange(len(rows))
        w = 0.37
        d_raw = [1e6 * (1.0 - r["delta_hom_anc_minus_mod"]["cos_beyond_M2_anc_vs_mod"]) for r in rows]
        d_tv = [1e6 * (1.0 - r["delta_tv_shielded_anc_minus_mod"]["cos_beyond_M2_tv_anc_vs_mod"]) for r in rows]
        lbls = [_HOMININ_SHORT.get(r["meta"]["key"], r["meta"]["label"]) for r in rows]

        ax.bar(x - w / 2, d_raw, width=w, color=[g_col.get(r["meta"]["group"], "#555") for r in rows],
               edgecolor="#111111", lw=0.65, label="All Callable Hom Sites", zorder=4)
        ax.bar(x + w / 2, d_tv, width=w, color="#d95f02", alpha=0.82,
               edgecolor="#111111", lw=0.65, label="Transition-Shielded (C↔T, G↔A Masked)", zorder=4)

        ymax = max(d_raw + d_tv) * 1.24
        ax.set_ylim(0.0, ymax)
        ax.set_xticks(x)
        ax.set_xticklabels(lbls, rotation=24, ha="right", fontsize=8.6)
        for xi, vr, vt in zip(x, d_raw, d_tv):
            ax.text(xi - w / 2, vr + 0.018 * ymax, f"{vr:.1f}", ha="center", va="bottom",
                    fontsize=8.0, fontweight="bold", color="#181818")
            ax.text(xi + w / 2, vt + 0.018 * ymax, f"{vt:.1f}", ha="center", va="bottom",
                    fontsize=7.8, color="#8c3b00")
        ax.axvline(4.5, color="#333333", ls="--", lw=1.1, alpha=0.65, zorder=3)
        ax.text(2.0, ymax * 0.93, "ARCHAIC HOMININS\n(122–50 kyr; clean 9.7–11.0 ppm)",
                ha="center", va="top", fontsize=8.4, fontweight="bold", color="#4a1486",
                bbox={"boxstyle": "round,pad=0.28", "facecolor": "#f7f4fb", "edgecolor": "#bcbddc", "lw": 0.7})
        ax.text(6.0, ymax * 0.72, "ANCIENT H. SAPIENS\n(Ust'-Ishim 45k: 1.18 ppm\nTV-shielded: 0.39 ppm!)",
                ha="center", va="top", fontsize=8.4, fontweight="bold", color="#147a5b",
                bbox={"boxstyle": "round,pad=0.28", "facecolor": "#eef8f2", "edgecolor": "#66c2a4", "lw": 0.7})
        ax.set_ylabel(r"Beyond-Markov-2 Toric Distance $(1 - \cos) \times 10^6$ (ppm)", fontsize=10.6)
        ax.set_title("A. Higher-Order Toric Distance vs. Matched Modern GRCh37 (Lower = More Identical)",
                     fontsize=11.0, fontweight="bold", pad=10)
        ax.legend(loc="upper right", fontsize=8.6, frameon=True, facecolor="white")
        core._style_clean_ax(ax, "y")

        # Panel B: Paired Shifts ΔCpG O/E vs Δ3600-D (pp)
        ax = axes[1]
        pts_p2, all_xy_p2 = [], []
        for r in rows:
            dh = r["delta_hom_anc_minus_mod"]
            dtv = r["delta_tv_shielded_anc_minus_mod"]
            col = g_col.get(r["meta"]["group"], "#555")
            x1, y1 = dh["d_cpg_oe"] * 1e3, dh["d_3600D_pp"]
            x2, y2 = dtv["d_cpg_oe"] * 1e3, dtv["d_3600D_pp"]
            ax.scatter(x1, y1, s=120, color=col, edgecolors="#111", lw=0.85, zorder=6)
            ax.scatter(x2, y2, s=62, marker="x", color=col, lw=1.6, zorder=5)
            ax.plot([x1, x2], [y1, y2], color=col, ls=":", lw=1.1, alpha=0.75, zorder=4)
            pts_p2.append((x1, y1, _HOMININ_TAG.get(r["meta"]["key"], r["meta"]["label"])))
            all_xy_p2.extend([(x1, y1), (x2, y2), (0.0, 0.0)])

        ax.axhline(0.0, color="#333333", ls="--", lw=1.0, zorder=2)
        ax.axvline(0.0, color="#333333", ls="--", lw=1.0, zorder=2)
        xs_b = [t[0] for t in all_xy_p2]
        ys_b = [t[1] for t in all_xy_p2]
        core._annotate_xy_clean(
            ax, pts_p2, log_x=False, log_y=False, fontsize=8.0,
            xlim=(min(xs_b) - 0.16, max(xs_b) + 0.18),
            ylim=(min(ys_b) - 0.012, max(ys_b) + 0.015),
            all_data_xy=all_xy_p2,
        )
        p2b_leg = [
            Line2D([0], [0], marker="o", color="w", markerfacecolor="#333", markeredgecolor="#111", markersize=8, label="All Callable Hom Sites (●)"),
            Line2D([0], [0], marker="x", color="#333", lw=0, markeredgewidth=1.6, markersize=8, label="Transition-Shielded (×, C↔T/G↔A Masked)"),
        ]
        ax.legend(handles=p2b_leg, loc="upper right", fontsize=8.3, frameon=True, facecolor="white")
        ax.text(
            0.03, 0.04,
            "Scale Context (Anti-Overclaim):\nAll shifts are ≤ 0.03 pp — ~1,000× smaller\nthan Human vs. Giant Tortoise (~20 pp).",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.3, color="#1a1a1a",
            bbox={"boxstyle": "round,pad=0.38", "facecolor": "#fffdf5", "edgecolor": "#d4ac0d", "lw": 0.85, "alpha": 0.95},
            zorder=11,
        )
        ax.set_xlabel(r"Matched-Mask $\Delta$ CpG O/E (Ancient $-$ Modern) $\times 10^3$", fontsize=10.6)
        ax.set_ylabel(r"Matched-Mask $\Delta$ 3600-D Share (Ancient $-$ Modern, pp)", fontsize=10.6)
        ax.set_title("B. Direct Test of Ancient Genome Shift (Zero Reference Bias, Chr21+22)",
                     fontsize=11.0, fontweight="bold", pad=10)
        core._style_clean_ax(ax, "both")

        fp2 = fd / "fig_P2_ancient_hominins_timeline.png"
        fig.savefig(fp2, dpi=dpi, bbox_inches="tight", pad_inches=0.25)
        plt.close(fig)
        saved.append(str(fp2))

    # --- FIG P3 (1x2): Extinct Megafauna vs Living Sisters ---
    if p3 and p3.get("megafauna_records"):
        recs = p3["megafauna_records"]
        sis = p3.get("atlas100_living_sisters") or {}
        fig, axes = plt.subplots(1, 2, figsize=(20.6, 9.0))
        fig.subplots_adjust(left=0.06, right=0.97, top=0.805, bottom=0.145, wspace=0.24)
        fig.suptitle(
            "Theorem P3 — Extinct Ice-Age & Historical Megafauna vs. Living Sisters on Atlas-100 Invariants (Zero-RNG)",
            fontsize=14.2, fontweight="bold", y=0.968,
        )
        p3_leg = [
            Line2D([0], [0], marker="D", color="w", markerfacecolor="#e31a1c", markeredgecolor="#111", markersize=9.5, label="Extinct Megafauna (†)"),
            Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f78b4", markeredgecolor="#111", markersize=9.0, label="Living Sister (Track P3)"),
            Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markeredgecolor="#111", markersize=8.5, label="Atlas-100 Living Reference"),
        ]
        fig.legend(
            handles=p3_leg, loc="upper center", bbox_to_anchor=(0.515, 0.918),
            ncol=3, frameon=True, facecolor="#fafafa", edgecolor="#cccccc", fontsize=9.2, columnspacing=1.8,
        )

        # Panel A: Amniote Islands (Pal Share vs Delta-E)
        ax = axes[0]
        ax.axvline(3.125, color="#1b9e77", ls="--", lw=1.35, label="1/32 Isotropy Quantum (3.125%)", zorder=3)
        ax.axhline(0.0, color="#6a3d9a", ls=":", lw=1.35, label="Markov-2 Overshoot Boundary (ΔE = 0 pp)", zorder=3)
        pts_a, all_a = [], []
        for r in recs:
            m = r["metrics"]
            is_ex = (r["status"] == "extinct")
            xv, yv = 100.0 * m["pal_Wmp_share"], m["delta_E_M2_minus_M1_pp"]
            ax.scatter(xv, yv, s=175 if is_ex else 115, marker="D" if is_ex else "o",
                       color="#e31a1c" if is_ex else "#1f78b4", edgecolors="#111", lw=0.85, zorder=6)
            pts_a.append((xv, yv, r["species"].replace("_", " ") + (" †" if is_ex else "")))
            all_a.append((xv, yv))
        for sk, sd in sis.items():
            if core._finite(sd.get("pal_Wmp_share")) and core._finite(sd.get("delta_E_M2_minus_M1_pp")):
                xv, yv = 100.0 * sd["pal_Wmp_share"], sd["delta_E_M2_minus_M1_pp"]
                ax.scatter(xv, yv, s=100, marker="s", color="#666666", edgecolors="#111", lw=0.75, alpha=0.88, zorder=5)
                pts_a.append((xv, yv, sk.replace("_", " ")))
                all_a.append((xv, yv))
        core._annotate_xy_clean(
            ax, pts_a, log_x=False, log_y=False, fontsize=8.2, pad_x_pt=4.0, pad_y_pt=2.8,
            xlim=(1.32, 3.68), ylim=(-25.5, 19.5), all_data_xy=all_a,
        )
        ax.set_xlabel(r"64-Palindrome Share of $W_{-+}$ (%)", fontsize=10.6)
        ax.set_ylabel(r"Markov-2 Overshoot $\Delta E$ (pp)", fontsize=10.6)
        ax.set_title("A. Placement of Extinct Megafauna (†) on the Atlas-100 Amniote Islands", fontsize=11.2, fontweight="bold", pad=10)
        ax.legend(loc="lower right", fontsize=8.4, frameon=True, facecolor="white")
        core._style_clean_ax(ax, "both")

        # Panel B: CpG O/E vs 3600-D (%)
        ax = axes[1]
        pts_b, all_b = [], []
        for r in recs:
            m = r["metrics"]
            is_ex = (r["status"] == "extinct")
            xv, yv = m["cpg_oe"], 100.0 * core._fval(m["nonenv_3600_unb"], np.nan)
            ax.scatter(xv, yv, s=175 if is_ex else 115, marker="D" if is_ex else "o",
                       color="#e31a1c" if is_ex else "#1f78b4", edgecolors="#111", lw=0.85, zorder=6)
            lbl_b = r["species"].replace("_", " ") + (" †" if is_ex else "")
            if r["species"] == "Thylacine":
                lbl_b = "Thylacine † (0.107, min/106)"
            elif r["species"] == "Stellers_Sea_Cow":
                lbl_b = "Steller's Sea Cow † (GC 57.1%)"
            pts_b.append((xv, yv, lbl_b))
            all_b.append((xv, yv))
        for sk, sd in sis.items():
            if core._finite(sd.get("cpg_oe")) and core._finite(sd.get("nonenv_3600_unb")):
                xv, yv = sd["cpg_oe"], 100.0 * sd["nonenv_3600_unb"]
                ax.scatter(xv, yv, s=100, marker="s", color="#666666", edgecolors="#111", lw=0.75, alpha=0.88, zorder=5)
                pts_b.append((xv, yv, sk.replace("_", " ")))
                all_b.append((xv, yv))
        core._annotate_xy_clean(
            ax, pts_b, log_x=False, log_y=False, fontsize=8.1, pad_x_pt=4.0, pad_y_pt=2.8,
            xlim=(0.03, 0.79), ylim=(17.0, 42.8), all_data_xy=all_b,
        )
        forensic_box = (
            "Blind Forensic Audit Highlights:\n"
            "• Mammoth † (52 kyr): cos=+0.9995 vs Asian,\n"
            "  +0.9996 vs African (detects Loxafr3.0 scaffold!)\n"
            "• Steller's Sea Cow † (N50=1.4 kb): GC 57.1%,\n"
            "  cos=0.492 vs Dugong → fragmented GC/microbe bias\n"
            "• Dugong vs African Elephant: cos=+0.958 (Afrotheria)\n"
            "• Little Bush Moa † → Ostrich: cos=+0.969 (Aves)"
        )
        ax.text(
            0.975, 0.965, forensic_box, transform=ax.transAxes, ha="right", va="top",
            fontsize=8.1, color="#1a1a1a",
            bbox={"boxstyle": "round,pad=0.44", "facecolor": "#f7fbff", "edgecolor": "#6baed6", "lw": 0.9, "alpha": 0.95},
            zorder=11,
        )
        ax.set_xlabel("Euchromatin CpG O/E", fontsize=10.6)
        ax.set_ylabel("Euchromatin 3600-D Non-Envelope Share (%)", fontsize=10.6)
        ax.set_title("B. CpG Aging-Clock Fuel & Higher-Order Syntax: Extinct (†) vs Living Relatives", fontsize=11.2, fontweight="bold", pad=10)
        core._style_clean_ax(ax, "both")

        fp3 = fd / "fig_P3_extinct_megafauna_vs_sisters.png"
        fig.savefig(fp3, dpi=dpi, bbox_inches="tight", pad_inches=0.25)
        plt.close(fig)
        saved.append(str(fp3))
    return saved



def write_paleo_report_md(p1, p2, p3, out_dir):
    L = [
        f"# Paleogenomics & Ancient DNA Klein $V_4$ Toric Audit Report (v{PALEO_VERSION}, Zero-RNG)", "",
        "## 1. Theorem P1 — Exact Taphonomic Decay Calibration (GRCh37 Chr21)", "",
    ]
    if p1 and p1.get("fragmentation_ladder"):
        L += [
            "### Deterministic Fragmentation Ladder (Intact → 45 bp Ancient Fragments)", "",
            "| Fragment Len (bp) | CpG O/E | 3600-D % | I_nonbr | Pal Share % | PR2-ok % | Beyond-M2 cos vs Intact |",
            "|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for r in p1["fragmentation_ladder"]:
            L.append(
                f"| {r['frag_len_bp']:,} | {r['cpg_oe']:.4f} | {r['nonenv_3600_pct']:.2f}% | "
                f"{r['I_nonbr_MM']:.5f} | {r['pal_Wmp_pct']:.3f}% | {r['PR2_ok_pct']:.2f}% | {r['cos_beyond_M2_vs_intact']:.6f} |"
            )
        L.append("")

    if p2 and p2.get("hominin_rows"):
        L += [
            f"## 2. Theorem P2 — 122,000-Year Ancient Human & Archaic Hominin Time-Series (Chr{','.join(p2['chroms'])}, Zero Reference Bias)", "",
            "| Sample | Age (BP) | Callable Mb | Div / kb | Ti/Tv | CTGA/TCAG | Beyond-M2 cos (Hom) | Beyond-M2 cos (TV-Shield) | Δ CpG O/E | Δ 3600-D (pp) | Δ Pal (pp) | Δ PR2 (pp) |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for r in sorted(p2["hominin_rows"], key=lambda d: d["meta"]["age_bp"], reverse=True):
            vs = r["vcf_summary"]
            dh = r["delta_hom_anc_minus_mod"]
            dt = r["delta_tv_shielded_anc_minus_mod"]
            L.append(
                f"| **{r['meta']['label']}** | {r['meta']['age_bp']:,} | {vs['callable_hom_bp']/1e6:.2f} | "
                f"{vs['divergence_per_kb']:.2f} | {vs['ti_tv_ratio']:.2f} | {vs['deam_CTGA_over_TCAG_ratio']:.2f} | "
                f"**{dh['cos_beyond_M2_anc_vs_mod']:.6f}** | **{dt['cos_beyond_M2_tv_anc_vs_mod']:.6f}** | "
                f"{dh['d_cpg_oe']:+.5f} | {dh['d_3600D_pp']:+.4f} | {dh['d_pal_pp']:+.4f} | {dh['d_PR2_pp']:+.4f} |"
            )
        L.append("")

    if p3 and p3.get("megafauna_records"):
        L += [
            "## 3. Theorem P3 — Extinct Ice-Age & Historical Megafauna vs. Living Sisters", "",
            "| Species | Status | Age | Mode | GC % | CpG O/E | 3600-D % | I_nonbr | Pal % | ΔE (pp) | PR2-ok % | cos(M2) vs Sister |",
            "|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for r in p3["megafauna_records"]:
            m = r["metrics"]
            L.append(
                f"| **{r['species']}** | `{r['status']}` | {r['extinction_age']} | `{r['mode']}` | "
                f"{100*m['gc']:.2f}% | {m['cpg_oe']:.3f} | {100*core._fval(m['nonenv_3600_unb'],0):.1f}% | "
                f"{m['I_nonbr_MM']:.4f} | {100*m['pal_Wmp_share']:.2f}% | {m['delta_E_M2_minus_M1_pp']:+.1f} | "
                f"{100*core._fval(m['PR2_ok_unb'],0):.2f}% | {core.fnum(r.get('cos_beyond_M2_vs_sister'),3,True)} |"
            )
        L.append("")

    md_path = Path(out_dir) / "paleo_torus_report.md"
    core.atomic_write(md_path, "\n".join(L) + "\n")
    print(f"[REPORT] Saved -> {md_path}")
    return str(md_path)


# =====================================================================
# 7. 14-POINT ZERO-RNG PALEOGENOMICS SELF-TEST
# =====================================================================
def self_test_paleo():
    import tempfile
    print(f"[PALEO SELF-TEST v{PALEO_VERSION}] Running 14 exact Zero-RNG verification checks...")
    passed = 0

    for name in ("aDNA_CpG_5mC_sym", "aDNA_Global_CT_GA_ds", "aDNA_Asym_5prime_CT"):
        r = ADNA_DAMAGE_TABLES[name]["rates"]
        assert r.shape == (64, 4) and float(r.sum(axis=1).max()) <= 1.0 + 1e-15
        passed += 1
    for name in ("aDNA_CpG_5mC_sym", "aDNA_Global_CT_GA_ds"):
        r = ADNA_DAMAGE_TABLES[name]["rates"]
        for cid in range(64):
            rcid = int(core.MIRROR[cid])
            for bn in range(4):
                assert abs(r[cid, bn] - r[rcid, 3 - bn]) < 1e-15
        passed += 1

    seq = np.array([(i * 17 + (i // 3) * 7 + (i // 11) * 3) % 4 for i in range(6000)], dtype=np.uint8)
    mj = core.analyze_mutagenesis_signatures(seq, sig_tables=ADNA_DAMAGE_TABLES, eps_eval=0.05, compute_denovo=True)
    assert mj["aDNA_CpG_5mC_sym"]["chi_mm_denovo_x1e4"] < 1e-24
    passed += 1
    assert mj["aDNA_Global_CT_GA_ds"]["chi_mm_denovo_x1e4"] < 1e-24
    passed += 1
    assert mj["aDNA_Asym_5prime_CT"]["chi_mm_denovo_x1e4"] > 1e-4
    passed += 1

    with tempfile.TemporaryDirectory() as td:
        vcf_p = Path(td) / "test_adna.vcf"
        lines = ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSMP\n"]
        for i in range(seq.size):
            rb = "ACGT"[int(seq[i])]
            if i == 0:
                lines.append(f"21\t1\t.\t{rb}\tG\t10\tLowQual\tDP=30\tGT:GQ\t1/1:99\n")
            elif i == 1:
                lines.append(f"21\t2\t.\t{rb}\tA\t99\tPASS\tDP=5\tGT:GQ\t1/1:99\n")
            elif (i % 19 == 0) and rb == "C":
                lines.append(f"21\t{i+1}\t.\tC\tT\t99\tPASS\t.\tGT:DP:GQ\t1/1:30:99\n")
            elif (i % 23 == 0) and rb == "G":
                lines.append(f"21\t{i+1}\t.\tG\tA\t99\tPASS\t.\tGT:DP:GQ\t1/1:30:99\n")
            else:
                lines.append(f"21\t{i+1}\t.\t{rb}\t.\t99\tPASS\t.\tGT:DP:GQ\t0/0:30:99\n")
        vcf_p.write_text("".join(lines), encoding="ascii")
        ah, rh, atv, rtv, st = parse_all_sites_vcf_to_matched_arrays(vcf_p, seq, min_dp=10, min_gq=30)
        assert st["n_ref_mismatch"] == 0 and st["n_filter_skip"] == 1 and st["n_tv"] == 0 and st["n_ti"] > 100
        passed += 1
        assert ah[0] == 255 and ah[1] == 255  # LowQual & INFO/DP=5 rejected
        passed += 1
        assert not np.array_equal(ah, rh)
        passed += 1
        assert np.array_equal(atv, rtv)
        passed += 1
        # Check hard coordinate-mismatch guard catches swapped reference
        bad_ref = (seq + 1) % 4
        caught = False
        try:
            parse_all_sites_vcf_to_matched_arrays(vcf_p, bad_ref, min_dp=10, min_gq=30)
        except ValueError:
            caught = True
        assert caught
        passed += 1

    C_pol = core.exact_finite_dose_polynomial_v12(seq, ADNA_DAMAGE_TABLES["aDNA_Global_CT_GA_ds"]["rates"])
    for m_deg in range(1, 7):
        assert abs(float(C_pol[m_deg].sum())) < 1e-8
    passed += 1

    print(f"[PASS] {passed}/14 Paleogenomics Zero-RNG self-tests passed!")
    return passed


def main():
    ap = argparse.ArgumentParser(description=f"Paleogenomics & Ancient DNA Toric Module v{PALEO_VERSION}")
    ap.add_argument("--self-test", action="store_true", help="Run 14-point Zero-RNG paleogenomics self-test")
    ap.add_argument("--preflight", action="store_true", help="Check all MPI-EVA/NCBI/DNAZoo URLs & local checkpoints")
    ap.add_argument("--all", action="store_true", help="Run all 3 tracks (P1 Calibration + P2 Hominins + P3 Megafauna)")
    ap.add_argument("--track-p1", action="store_true", help="Run Track P1: Taphonomic decay & fragmentation calibration")
    ap.add_argument("--track-p2", action="store_true", help="Run Track P2: MPI-EVA ancient humans (122 kyr -> 7 kyr)")
    ap.add_argument("--track-p3", action="store_true", help="Run Track P3: Woolly Mammoth, Sea Cow, Thylacine, Moa")
    ap.add_argument("--chroms", default="21", help="GRCh37 chromosomes for Track P2 (e.g. '21' or '21,22')")
    ap.add_argument("--samples", default=None, help="Comma-separated Track P2 hominin subset")
    ap.add_argument("--mammoth-url", default=None, help="Optional direct URL to Woolly Mammoth .fasta.gz")
    ap.add_argument("--mammoth-fasta", default=None, help="Optional local path to Woolly Mammoth .fasta.gz")
    ap.add_argument("--purge-raw", action="store_true", help="Delete downloaded VCF/FASTA after JSON checkpointing")
    ap.add_argument("--chr-cache", default="chr_cache", help="Shared chromosome cache directory")
    ap.add_argument("--atlas-ckpt", default="ckpt_atlas100", help="Atlas-100 checkpoint directory for living sisters")
    ap.add_argument("--paleo-cache", default="paleo_cache", help="Temporary raw ancient DNA download cache")
    ap.add_argument("--paleo-ckpt", default="ckpt_paleo", help="Resumable paleogenomics checkpoint directory")
    ap.add_argument("--out-dir", default="results_paleo_v1_0", help="Output directory for JSON/MD/figures")
    ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args()

    if args.self_test:
        self_test_paleo()
    if args.preflight:
        run_preflight_check(
            chroms=args.chroms.split(","),
            atlas_ckpt_dir=args.atlas_ckpt,
            mammoth_url=args.mammoth_url,
            mammoth_fasta=args.mammoth_fasta,
        )
    if (args.self_test or args.preflight) and not (args.all or args.track_p1 or args.track_p2 or args.track_p3):
        return

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    p1 = p2 = p3 = None

    if args.all or args.track_p1:
        p1 = run_track_P1_taphonomic_calibration(args.chr_cache, out_dir)
    elif (out_dir / "track_P1_taphonomic_calibration.json").exists():
        p1 = json.loads((out_dir / "track_P1_taphonomic_calibration.json").read_text(encoding="utf-8"))

    if args.all or args.track_p2:
        p2 = run_track_P2_ancient_hominins(
            args.chr_cache, args.paleo_cache, args.paleo_ckpt, out_dir,
            chroms=args.chroms.split(","), purge_raw=args.purge_raw, samples_filter=args.samples,
        )
    elif (out_dir / "track_P2_ancient_hominins.json").exists():
        p2 = json.loads((out_dir / "track_P2_ancient_hominins.json").read_text(encoding="utf-8"))

    if args.all or args.track_p3:
        p3 = run_track_P3_extinct_megafauna(
            args.paleo_cache, args.paleo_ckpt, out_dir,
            atlas_ckpt_dir=args.atlas_ckpt,
            mammoth_url=args.mammoth_url, mammoth_fasta=args.mammoth_fasta,
            purge_raw=args.purge_raw,
        )
    elif (out_dir / "track_P3_extinct_megafauna.json").exists():
        p3 = json.loads((out_dir / "track_P3_extinct_megafauna.json").read_text(encoding="utf-8"))

    if p1 or p2 or p3:
        write_paleo_report_md(p1, p2, p3, out_dir)
        figs = make_paleo_figures(p1, p2, p3, out_dir, dpi=args.dpi)
        for fp in figs:
            print(f"[FIG] Saved -> {fp}")


if __name__ == "__main__":
    main()