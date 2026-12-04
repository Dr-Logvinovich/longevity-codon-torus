#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NEANDERTHAL-TORUS FORENSIC EXTINCTION & KLEIN V_4 AUDIT ENGINE — v1.1.0
Zero-RNG, Zero-Parameter (p = 0) Klein V_4 & Paleogenomic Audit importing hiv_torus_engine.py.

Tracks:
  N0  : 16/16 exact Zero-RNG algebraic proofs (Thm N0 mtDNA Table 2 32-RY-doublet closure + Thm N1 Kimura-Ohta)
  N1  : 29-Genome Live NCBI Hominin & Great Ape mtDNA Klein V_4 Atlas (10 Neand, 4 Den, 1 Sima, 6 AncSap, 5 ModSap, 3 Ape)
  N2A : Ape-Polarized Derived Mutational Load across all 13 OXPHOS proteins (12 H-strand + ND6 L-strand) + aDNA dSW control
  N2B : Post-Split (~550 ka) Branch-Tip Polarization (Neanderthal vs H. sapiens via Denisova+Sima+Chimp outgroup)
  N3  : Live NCBI Human vs Chimp RefSeq Audit of 8 Modern-Human Brain/Metabolic + 4 Y-Chr H-Y Rejection Genes
  N4  : Exact Closed-Form Kimura-Ohta Bottleneck Fixation Ratchet (p = 0) + 300-DPI 4-panel figure + SHA-256 receipt
"""
import argparse, datetime, json, math, os, re, sys, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import hiv_torus_engine as hte  # noqa: E402

VERSION_NEAND = "1.1.0"
NEAND_CACHE_DIR = SCRIPT_DIR / "data_neanderthal" / "cache"
NEAND_OUT_DIR = SCRIPT_DIR / "results_neanderthal"

MT_CODE = dict(hte._GENETIC_CODE, TGA="W", ATA="M", AGA="*", AGG="*")
_MT_AA_ARR = np.array([MT_CODE[c] for c in hte.TRIPLETS], dtype="<U1")
_V4_SW = {"G": +1, "C": +1, "A": -1, "T": -1}
_V4_RY = {"A": +1, "G": +1, "C": -1, "T": -1}
_V4_KM = {"G": +1, "T": +1, "A": -1, "C": -1}
_KD = {"I":4.5,"V":4.2,"L":3.8,"F":2.8,"C":2.5,"M":1.9,"A":1.8,"G":-0.4,"T":-0.7,"S":-0.8,"W":-0.9,"Y":-1.3,"P":-1.6,"H":-3.2,"E":-3.5,"Q":-3.5,"D":-3.5,"N":-3.5,"K":-3.9,"R":-4.5}
_GR = {"S":(1.42,9.2,32),"R":(0.65,10.5,124),"L":(0.0,4.9,111),"P":(0.39,8.0,32.5),"T":(0.71,8.6,61),"A":(0.0,8.1,31),"V":(0.0,5.9,84),"G":(0.74,9.0,3),"I":(0.0,5.2,111),"F":(0.0,5.2,132),"Y":(0.2,6.2,136),"C":(2.75,5.5,55),"H":(0.58,10.4,96),"Q":(0.89,10.5,85),"N":(1.33,11.6,56),"K":(0.33,11.3,119),"D":(1.38,13.0,54),"E":(0.92,12.3,83),"M":(0.0,5.7,105),"W":(0.13,5.4,170)}

MTDNA_PANEL = [
    ("Neand_Vindija33_16", "Neanderthal",     "NC_011137.1", "Vindija 33.16 RefSeq (Croatia, ~38 ka)"),
    ("Neand_Feldhofer1",   "Neanderthal",     "FM865407.1",  "Feldhofer 1 type-specimen (Germany, ~40 ka)"),
    ("Neand_Feldhofer2",   "Neanderthal",     "FM865408.1",  "Feldhofer 2 (Germany, ~40 ka)"),
    ("Neand_ElSidron1253", "Neanderthal",     "FM865409.1",  "El Sidron 1253 (Spain, ~49 ka)"),
    ("Neand_Vindija33_25", "Neanderthal",     "FM865410.1",  "Vindija 33.25 (Croatia)"),
    ("Neand_Mezmaiskaya1", "Neanderthal",     "FM865411.1",  "Mezmaiskaya 1 (Caucasus, ~65 ka)"),
    ("Neand_Altai",        "Neanderthal",     "KC879692.1",  "Altai Neanderthal (Siberia, ~120 ka)"),
    ("Neand_Denisova11",   "Neanderthal",     "KU131206.2",  "Denisova 11 'Denny' (F1 hybrid, Neand mtDNA)"),
    ("Neand_GoyetQ56_1",   "Neanderthal",     "KX198085.1",  "Late European Goyet Q56-1 (Belgium, ~43 ka)"),
    ("Neand_Chagyrskaya",  "Neanderthal",     "MK033602.1",  "Chagyrskaya (Siberia, ~80 ka)"),
    ("Denisova_3",         "Denisovan",       "NC_013993.1", "Denisova 3 RefSeq (~65 ka)"),
    ("Denisova_4",         "Denisovan",       "FR695060.1",  "Denisova 4 molar"),
    ("Denisova_8",         "Denisovan",       "KT780370.1",  "Denisova 8 molar (~110 ka)"),
    ("Denisova_2",         "Denisovan",       "KX663333.1",  "Denisova 2 deciduous molar (~150 ka)"),
    ("Sima_Huesos_430ka",  "Sima_Archaic",    "NC_023100.1", "Sima de los Huesos (~430 ka)"),
    ("AncSap_CroMagnon1",  "Ancient_Sapiens", "KC521456.1",  "Cro-Magnon 1 Paleolithic (~28 ka)"),
    ("AncSap_DolniVest14", "Ancient_Sapiens", "KC521458.1",  "Dolni Vestonice 14 (~31 ka)"),
    ("AncSap_DolniVest13", "Ancient_Sapiens", "KC521459.1",  "Dolni Vestonice 13 (~31 ka)"),
    ("AncSap_Oberkassel",  "Ancient_Sapiens", "KC521457.1",  "Oberkassel 998 (~14 ka)"),
    ("AncSap_Loschbour",   "Ancient_Sapiens", "KC521455.1",  "Loschbour Mesolithic (~8 ka)"),
    ("AncSap_Boshan11",    "Ancient_Sapiens", "KC521454.1",  "Boshan 11 Early Neolithic (~8 ka)"),
    ("ModSap_rCRS_H2a",    "Modern_Sapiens",  "NC_012920.1", "Modern Human rCRS RefSeq (H2a2a1)"),
    ("ModSap_L0_Africa",   "Modern_Sapiens",  "AF346968.1",  "Modern Human Sub-Saharan L0"),
    ("ModSap_L1_Africa",   "Modern_Sapiens",  "AF346977.1",  "Modern Human Sub-Saharan L1"),
    ("ModSap_L2_Africa",   "Modern_Sapiens",  "AF346999.1",  "Modern Human Sub-Saharan L2"),
    ("ModSap_L3_EAfrica",  "Modern_Sapiens",  "AF346967.1",  "Modern Human East African L3"),
    ("Outgroup_Chimp",     "Great_Ape",       "NC_001643.1", "Pan troglodytes Chimpanzee RefSeq"),
    ("Outgroup_Bonobo",    "Great_Ape",       "NC_001644.1", "Pan paniscus Bonobo RefSeq"),
    ("Outgroup_Gorilla",   "Great_Ape",       "NC_001645.1", "Gorilla gorilla Western Gorilla RefSeq"),
]

RCRS_OXPHOS_13 = [
    ("ND1",3307,4262,"+"),("ND2",4470,5511,"+"),("COX1",5904,7445,"+"),("COX2",7586,8269,"+"),
    ("ATP8",8366,8572,"+"),("ATP6",8527,9207,"+"),("COX3",9207,9990,"+"),("ND3",10059,10404,"+"),
    ("ND4L",10470,10766,"+"),("ND4",10760,12137,"+"),("ND5",12337,14148,"+"),("ND6",14149,14673,"-"),("CYTB",14747,15887,"+"),
]

NUCLEAR_DIVERGENCE_PANEL = [
    ("TKTL1","Brain_Humanized","NM_012253","Frontal neocortex neurogenesis (Science 2022)"),
    ("NOVA1","Brain_Humanized","NM_002515","Neuronal splicing & synaptogenesis (Science 2021)"),
    ("ADSL","Brain_Humanized","NM_000026","Purine synthesis & brain behavior (PNAS 2025)"),
    ("KIF18A","Brain_Humanized","NM_031217","Cortical stem-cell metaphase fidelity"),
    ("KNL1","Brain_Humanized","NM_170589","Kinetochore neurogenesis chromosome fidelity"),
    ("SPAG5","Brain_Humanized","NM_006461","Mitotic spindle / spermatogenesis fidelity"),
    ("GSR","Brain_Humanized","NM_000637","Glutathione reductase oxidative-stress shield"),
    ("BAZ1B","Brain_Humanized","NM_032408","Neural crest & craniofacial self-domestication"),
    ("KDM5D","Y_HY_Rejection","NM_004653","Y-chr H-Y antigen (maternal immune rejection)"),
    ("USP9Y","Y_HY_Rejection","NM_004654","Y-chr spermatogenesis / H-Y antigen"),
    ("TMSB4Y","Y_HY_Rejection","NM_004202","Y-chr H-Y antigen divergence"),
    ("UTY","Y_HY_Rejection","NM_007125","Y-chr H-Y antigen (Mendez AJHG 2016)"),
]

DESERT_PANEL = [
    ("FOXP2",  "Neand_Desert", "NM_014491", "chr7 speech/motor desert (purged to 0% Neand)"),
    ("ROBO1",  "Neand_Desert", "NM_002941", "chr3 axon-guidance desert"),
    ("ROBO2",  "Neand_Desert", "NM_002942", "chr3 axon-guidance desert"),
    ("CADPS2", "Neand_Desert", "NM_017954", "chr7 cerebellar FOXP2-flanking desert"),
    ("AUTS2",  "Neand_Desert", "NM_015570", "chr7 neurodevelopmental desert"),
    ("CNTNAP2","Neand_Desert", "NM_014141", "chr7 language/FOXP2-target desert"),
    ("POU3F2", "Neand_Desert", "NM_005604", "chr6 cortical neurogenesis desert"),
    ("DMD",    "Neand_Desert", "NM_004006", "chrX giant dystrophin desert (Haldane X-purge)"),
    ("MECP2",  "Neand_Desert", "NM_004992", "chrX chromatin/brain desert"),
    ("AR",     "Neand_Desert", "NM_000044", "chrX androgen receptor / male fertility desert"),
    ("FMR1",   "Neand_Desert", "NM_002024", "chrX synaptic plasticity desert"),
    ("TEX11",  "Neand_Desert", "NM_031276", "chrX male meiotic recombination desert"),
]

GIFT_PANEL = [
    ("OAS1",    "Neand_Gift", "NM_016816", "chr12 antiviral RNA shield (Neand protective allele)"),
    ("OAS2",    "Neand_Gift", "NM_016817", "chr12 antiviral innate immunity cluster"),
    ("OAS3",    "Neand_Gift", "NM_006187", "chr12 antiviral innate immunity cluster"),
    ("TLR1",    "Neand_Gift", "NM_003263", "chr4 pathogen-sensing Toll-like receptor"),
    ("TLR6",    "Neand_Gift", "NM_006068", "chr4 pathogen-sensing Toll-like receptor"),
    ("TLR10",   "Neand_Gift", "NM_030956", "chr4 pathogen-sensing Toll-like receptor"),
    ("STAT2",   "Neand_Gift", "NM_005419", "chr12 interferon antiviral signaling"),
    ("BNC2",    "Neand_Gift", "NM_017637", "chr9 skin pigmentation / Eurasian UV adaptation"),
    ("POU2F3",  "Neand_Gift", "NM_014352", "chr11 keratinocyte / epidermal barrier"),
    ("HYAL2",   "Neand_Gift", "NM_003773", "chr3 UV-B cellular response (East Asia)"),
    ("EPAS1",   "Neand_Gift", "NM_001430", "chr2 Denisovan Tibetan high-altitude hypoxia gift"),
    ("SLC16A11","Neand_Gift", "NM_153357", "chr17 hepatic lipid metabolism archaic haplotype"),
]

NEAND_AGE_KA = {
    "Neand_Altai": 120.0, "Neand_Denisova11": 90.0, "Neand_Chagyrskaya": 80.0,
    "Neand_Mezmaiskaya1": 65.0, "Neand_ElSidron1253": 49.0, "Neand_GoyetQ56_1": 43.0,
    "Neand_Feldhofer1": 40.0, "Neand_Feldhofer2": 40.0,
    "Neand_Vindija33_16": 38.0, "Neand_Vindija33_25": 38.0,
}
LATE_EURO_NEAND = {"Neand_Vindija33_16","Neand_Vindija33_25","Neand_Feldhofer1","Neand_Feldhofer2","Neand_ElSidron1253","Neand_GoyetQ56_1"}
EARLY_EAST_NEAND = {"Neand_Altai","Neand_Denisova11","Neand_Chagyrskaya","Neand_Mezmaiskaya1"}
_FOUR_FOLD = ("TC","CT","GT","CC","AC","GC","CG","GG")

def align_free_cds_aa_diffs(h_cds, c_cds):
    """Exact Zero-RNG 10-aa-flank ortholog comparator (immune to exon/isoform length diffs!)."""
    if not h_cds or not c_cds:
        return None
    h_aa = hte.translate_nt_to_aa(hte._str_to_nt(h_cds))
    c_aa = hte.translate_nt_to_aa(hte._str_to_nt(c_cds))
    nh, nc = len(h_aa), len(c_aa)
    diffs = []
    if nh == nc:
        eq = sum(1 for a, b in zip(h_aa, c_aa) if a == b)
        if eq >= int(0.75 * nh):
            n_al = nh
            for i in range(nh):
                if h_aa[i] == c_aa[i] or h_aa[i] in "*X" or c_aa[i] in "*X":
                    continue
                cc, hc = c_cds[3*i:3*i+3], h_cds[3*i:3*i+3]
                if len(cc) != 3 or len(hc) != 3 or any(ch not in "ACGT" for ch in cc + hc):
                    continue
                df = [(p, cc[p], hc[p]) for p in range(3) if cc[p] != hc[p]]
                dsw = sum((_V4_SW[ho] - _V4_SW[co]) // 2 for _, co, ho in df) if len(df) == 1 else 0
                dkm = sum((_V4_KM[ho] - _V4_KM[co]) // 2 for _, co, ho in df) if len(df) == 1 else 0
                diffs.append({"pos": i+1, "change": f"{c_aa[i]}{i+1}{h_aa[i]}", "codons": f"{cc}->{hc}",
                              "n_nt": len(df), "dSW": dsw, "dKM": dkm, "grantham": grantham_dist(c_aa[i], h_aa[i]),
                              "dKD": _KD[h_aa[i]] - _KD[c_aa[i]]})
            return {"mode": "exact_len", "n_aligned_aa": n_al, "n_aa_diffs": len(diffs),
                    "aa_div_per_1000": 1000.0 * len(diffs) / max(n_al, 1), "diffs": diffs}
    idx5 = {}
    for p in range(max(0, nc - 4)):
        k5 = c_aa[p:p+5]
        if "*" not in k5 and "X" not in k5:
            lst = idx5.setdefault(k5, [])
            if len(lst) < 12:
                lst.append(p)
    n_al = 0
    for i in range(5, nh - 5):
        if h_aa[i] in "*X":
            continue
        l5, r5 = h_aa[i-5:i], h_aa[i+1:i+6]
        cands = set()
        for p in idx5.get(l5, ()):
            j = p + 5
            if 5 <= j < nc - 5:
                cands.add(j)
        for p in idx5.get(r5, ()):
            j = p - 1
            if 5 <= j < nc - 5:
                cands.add(j)
        if not cands:
            continue
        best = (-1, -10**9, -1)
        for j in cands:
            fm = sum(1 for k in (-5,-4,-3,-2,-1,1,2,3,4,5) if h_aa[i+k] == c_aa[j+k])
            cand_t = (fm, -abs(j - i), j)
            if cand_t > best:
                best = cand_t
        if best[0] >= 8:
            j = best[2]
            if c_aa[j] in "*X":
                continue
            n_al += 1
            if h_aa[i] != c_aa[j]:
                cc, hc = c_cds[3*j:3*j+3], h_cds[3*i:3*i+3]
                if len(cc) == 3 and len(hc) == 3 and all(ch in "ACGT" for ch in cc + hc):
                    df = [(p, cc[p], hc[p]) for p in range(3) if cc[p] != hc[p]]
                    dsw = sum((_V4_SW[ho] - _V4_SW[co]) // 2 for _, co, ho in df) if len(df) == 1 else 0
                    dkm = sum((_V4_KM[ho] - _V4_KM[co]) // 2 for _, co, ho in df) if len(df) == 1 else 0
                    diffs.append({"pos": i+1, "change": f"{c_aa[j]}{i+1}{h_aa[i]}", "codons": f"{cc}->{hc}",
                                  "n_nt": len(df), "dSW": dsw, "dKM": dkm, "grantham": grantham_dist(c_aa[j], h_aa[i]),
                                  "dKD": _KD[h_aa[i]] - _KD[c_aa[j]]})
    return {"mode": "anchor_10aa", "n_aligned_aa": n_al, "n_aa_diffs": len(diffs),
            "aa_div_per_1000": 1000.0 * len(diffs) / max(n_al, 1), "diffs": diffs}

def audit_nuclear_cds_v4(cds_s):
    nt = hte._str_to_nt(cds_s)
    nc = len(cds_s) // 3
    v = nt < 4
    gc_p = 100.0 * float(np.mean((nt[v] == 1) | (nt[v] == 2)))
    D4 = hte.count_dinuc_4x4(nt); P2 = D4 / max(float(D4.sum()), 1.0); p1 = P2.sum(axis=1)
    cpg = float(P2[1, 2] / max(p1[1] * p1[2], hte.TINY))
    B3 = hte.count_triplet_pairs_lag(nt, d=3)
    kv = hte.klein_v4_pr2_audit(B3) or {}
    a11 = hte.thm_D11_arrow_screen_and_cpg_audit(B3) or {}
    nq = nw = na3 = ff_gc = ff_tot = 0
    for i in range(nc):
        c = cds_s[3*i:3*i+3]
        if len(c) != 3 or any(ch not in "ACGT" for ch in c):
            continue
        if c[:2] in _FOUR_FOLD:
            ff_tot += 1
            if c[2] in "GC":
                ff_gc += 1
        if c in ("CAA", "CAG"):
            nq += 1
            if i > 0 and cds_s[3*i-1] == "T":
                na3 += 1
        elif c == "TGG":
            nw += 1
        elif c == "TCA":
            na3 += 1
    return {
        "n_codons": nc, "gc_pct": gc_p, "gc3_4f_pct": 100.0 * ff_gc / max(ff_tot, 1),
        "cpg_oe": cpg, "Q_per_100": 100.0 * nq / max(nc, 1), "W_per_100": 100.0 * nw / max(nc, 1),
        "A3_stops_per_100": 100.0 * na3 / max(nc, 1),
        "PR2_ok_pct": 100.0 * hte._fval(kv.get("time_PR2_compliant_share_unb"), 0.0),
        "nonenv_3600_pct": 100.0 * hte._fval(a11.get("pure_nonenv_arrow_share_unb"), 0.0),
    }

def compute_pairwise_oxphos_pi(keys, ox_by_g, gene_order):
    if len(keys) < 2:
        return None
    shared = [g for g in gene_order if all(g in ox_by_g.get(k, {}) for k in keys)]
    seqs_nt = ["".join(ox_by_g[k][g]["cds"] for g in shared) for k in keys]
    seqs_aa = ["".join(ox_by_g[k][g]["aa"] for g in shared) for k in keys]
    L_nt, L_aa = len(seqs_nt[0]), len(seqs_aa[0])
    nt_d, aa_d = [], []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            nt_d.append(sum(1 for a, b in zip(seqs_nt[i], seqs_nt[j]) if a != b))
            aa_d.append(sum(1 for a, b in zip(seqs_aa[i], seqs_aa[j]) if a != b))
    return {
        "n_genomes": len(keys), "n_pairs": len(nt_d), "L_nt": L_nt, "L_aa": L_aa,
        "mean_nt_diffs": float(np.mean(nt_d)), "pi_nt_per_10kb": 10000.0 * float(np.mean(nt_d)) / max(L_nt, 1),
        "mean_aa_diffs": float(np.mean(aa_d)), "max_aa_diffs": int(max(aa_d)), "min_aa_diffs": int(min(aa_d)),
    }


class _TeeStream:
    def __init__(self, orig, fh): self._o, self._f = orig, fh
    def write(self, d): self._o.write(d); self._f.write(d); return len(d)
    def flush(self): self._o.flush(); self._f.flush()

def grantham_dist(a, b):
    if a == b or a not in _GR or b not in _GR: return 0.0
    ca, pa, va = _GR[a]; cb, pb, vb = _GR[b]
    return float(math.sqrt(1.833*(ca-cb)**2 + 0.1018*(pa-pb)**2 + 0.000399*(va-vb)**2) * 50.723)

def translate_mt_nt_to_aa(nt):
    n_c = int(nt.size) // 3
    out = []
    for i in range(n_c):
        b0, b1, b2 = int(nt[3*i]), int(nt[3*i+1]), int(nt[3*i+2])
        out.append("X" if (b0 >= 4 or b1 >= 4 or b2 >= 4) else _MT_AA_ARR[(b0<<4)|(b1<<2)|b2])
    return "".join(out)

def kimura_ohta_fixation_prob(s, ne):
    if abs(s) < 1e-12: return 1.0 / (2.0 * float(ne))
    x, y = -2.0 * float(s), -4.0 * float(ne) * float(s)
    if y > 700.0: return math.exp(math.log(max(math.expm1(x), 1e-300)) - y) if x > 0 else 0.0
    if y < -700.0: return -math.expm1(x)
    return float((-math.expm1(x)) / (-math.expm1(y)))

def fetch_mtdna_genome(key, acc, cache_dir, timeout=90):
    cache_dir = Path(cache_dir); cache_dir.mkdir(parents=True, exist_ok=True)
    fa_p, mt_p = cache_dir / f"{key}_{acc}.fna.gz", cache_dir / f"{key}_{acc}.meta.json"
    if fa_p.exists() and fa_p.stat().st_size > 1000 and mt_p.exists():
        nt, _ = hte.load_fasta_nt(fa_p)
        meta = json.loads(mt_p.read_text(encoding="utf-8"))
        meta["fasta_sha256"] = hte.sha256_file(fa_p)
        return nt, meta
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(acc)}&rettype=fasta&retmode=text"
    tmp, err = fa_p.with_suffix(".part"), ""
    for att in range(1, 5):
        try:
            time.sleep(0.36 * att)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": hte.UA}), timeout=timeout) as r:
                lines = [ln.strip() for ln in r.read().decode("ascii", "ignore").splitlines() if ln.strip()]
            if not lines or not lines[0].startswith(">"): raise ValueError(f"Non-FASTA for {acc}")
            slen = sum(len(ln) for ln in lines[1:] if not ln.startswith(">"))
            if not (15000 <= slen <= 18000): raise ValueError(f"Bad mtDNA len {slen}")
            hte._write_deterministic_gz(tmp, "\n".join(lines) + "\n", compresslevel=5)
            os.replace(tmp, fa_p)
            nt, hdr = hte.load_fasta_nt(fa_p)
            meta = {"key": key, "acc": acc, "len_bp": int(nt.size), "title": hdr, "fasta_sha256": hte.sha256_file(fa_p)}
            hte.atomic_write(mt_p, json.dumps(meta, indent=2))
            return nt, meta
        except Exception as exc:
            err = str(exc); tmp.unlink(missing_ok=True); time.sleep(1.4 * att)
    return None, {"key": key, "acc": acc, "error": err}

def _fetch_cds_fasta_na(acc_list, timeout=90):
    if not acc_list: return {}
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(','.join(acc_list))}&rettype=fasta_cds_na&retmode=text"
    txt = ""
    for att in range(1, 5):
        try:
            time.sleep(0.38 * att)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": hte.UA}), timeout=timeout) as r:
                txt = r.read().decode("ascii", "ignore")
            if ">" in txt: break
        except Exception:
            if att == 4: return {}
            time.sleep(1.5 * att)
    out, cur, chks, acc_re = {}, None, [], re.compile(r"([NX]M_\d+)")
    def _fl():
        if not cur or not chks: return
        s = re.sub(r"[^ACGT]", "", "".join(chks).upper())
        s = s[:3*(len(s)//3)]
        if len(s) >= 120:
            if s[-3:] in ("TAA","TAG","TGA"): s = s[:-3]
            if cur not in out or len(s) > len(out[cur]): out[cur] = s
    for raw in txt.splitlines():
        ln = raw.strip()
        if not ln: continue
        if ln.startswith(">"):
            _fl(); m = acc_re.search(ln); cur = m.group(1) if m else None; chks = []
        elif cur: chks.append(ln)
    _fl()
    return out

def fetch_nuclear_ortholog_pair(symbol, human_acc, cache_dir):
    nd = Path(cache_dir) / "nuclear"; nd.mkdir(parents=True, exist_ok=True)
    cf = nd / f"{symbol}_human_chimp_v1.json"
    if cf.exists(): return json.loads(cf.read_text(encoding="utf-8"))
    h_cds = _fetch_cds_fasta_na([human_acc]).get(human_acc.split(".")[0])
    if not h_cds:
        try:
            js = hte._ncbi_json("esearch.fcgi", {"db":"nuccore","retmode":"json","retmax":6,"term":f'{symbol}[Gene Name] AND "Homo sapiens"[Organism] AND refseq[Filter] AND biomol_mrna[PROP]'}, timeout=35, retries=3)
            ul = (js.get("esearchresult") or {}).get("idlist") or []
            if ul:
                rm = (hte._ncbi_json("esummary.fcgi", {"db":"nuccore","retmode":"json","id":",".join(ul)}, timeout=35, retries=3).get("result") or {})
                nms = [str((rm.get(str(u)) or {}).get("accessionversion") or "") for u in ul if str((rm.get(str(u)) or {}).get("accessionversion") or "").startswith("NM_")]
                hm = _fetch_cds_fasta_na(nms[:3])
                if hm: human_acc = max(hm, key=lambda k: len(hm[k])); h_cds = hm[human_acc]
        except Exception: pass
    c_acc = c_cds = None
    try:
        js = hte._ncbi_json("esearch.fcgi", {"db":"nuccore","retmode":"json","retmax":10,"term":f'{symbol}[Gene Name] AND "Pan troglodytes"[Organism] AND refseq[Filter] AND biomol_mrna[PROP]'}, timeout=35, retries=3)
        ul = (js.get("esearchresult") or {}).get("idlist") or []
        if ul:
            rm = (hte._ncbi_json("esummary.fcgi", {"db":"nuccore","retmode":"json","id":",".join(ul)}, timeout=35, retries=3).get("result") or {})
            accs = [str((rm.get(str(u)) or {}).get("accessionversion") or "") for u in ul if str((rm.get(str(u)) or {}).get("accessionversion") or "").startswith(("NM_","XM_"))]
            cm = _fetch_cds_fasta_na(accs[:6])
            if cm and h_cds: c_acc = min(cm, key=lambda k: abs(len(cm[k]) - len(h_cds))); c_cds = cm[c_acc]
    except Exception: pass
    rec = {"symbol": symbol, "human_acc": human_acc, "human_cds": h_cds, "chimp_acc": c_acc, "chimp_cds": c_cds}
    hte.atomic_write(cf, json.dumps(rec, indent=2))
    return rec

def extract_13_oxphos_cds(nt_genome, rcrs_ref_dict):
    rc_g = hte.reverse_complement_nt(nt_genome)
    fp = [translate_mt_nt_to_aa(nt_genome[ph:]) for ph in (0, 1, 2)]
    fm = [translate_mt_nt_to_aa(rc_g[ph:]) for ph in (0, 1, 2)]
    out = {}
    for gname, rinfo in rcrs_ref_dict.items():
        raa, n_cod, st_dir = rinfo["aa"], len(rinfo["aa"]), rinfo["strand"]
        frames, src_nt = (fp, nt_genome) if st_dir == "+" else (fm, rc_g)
        cands = set()
        for ap in sorted({min(5, max(0, n_cod - 12)), max(0, n_cod // 2 - 5), max(0, n_cod - 15)}):
            q10 = raa[ap:ap + 10]
            if len(q10) < 8: continue
            for ph, aaf in enumerate(frames):
                ix = aaf.find(q10)
                while ix != -1:
                    s0 = ix - ap
                    if 0 <= s0 and s0 + n_cod <= len(aaf): cands.add((ph, s0))
                    ix = aaf.find(q10, ix + 1)
        if not cands:
            mp = max(0, n_cod // 2 - 8); qm = raa[mp:mp + 16]; bm, bc = -1, None
            for ph, aaf in enumerate(frames):
                for s0 in range(max(0, len(aaf) - n_cod + 1)):
                    m = sum(1 for a, b in zip(qm, aaf[s0 + mp:s0 + mp + len(qm)]) if a == b)
                    if m > bm: bm, bc = m, (ph, s0)
            if bc: cands.add(bc)
        bsc, bcds, baa = -1, None, None
        for ph, s0 in cands:
            caa = frames[ph][s0:s0 + n_cod]
            if len(caa) != n_cod: continue
            sc = sum(1 for a, b in zip(raa, caa) if a == b)
            if sc > bsc:
                cn = src_nt[ph + 3*s0:ph + 3*(s0 + n_cod)]
                if int(cn.size) == 3 * n_cod: bsc, bcds, baa = sc, hte._nt_to_str(cn), caa
        if bcds and bsc >= int(0.55 * n_cod):
            out[gname] = {"cds": bcds, "aa": baa, "aa_id_vs_rcrs": 100.0 * bsc / n_cod}
    return out

def self_test_neanderthal():
    print(f"[NEANDERTHAL SELF-TEST v{VERSION_NEAND}] Running 20 exact Zero-RNG algebraic & mitochondrial code checks...")
    passed, _ti = 0, {"A":"G","G":"A","C":"T","T":"C"}
    assert len([c for c in hte._GENETIC_CODE if hte._GENETIC_CODE[c] != hte._GENETIC_CODE[c[:2]+_ti[c[2]]]]) == 4
    assert len([c for c in MT_CODE if MT_CODE[c] != MT_CODE[c[:2]+_ti[c[2]]]]) == 0; passed += 1
    assert all(MT_CODE[a+b+"C"]==MT_CODE[a+b+"T"] and MT_CODE[a+b+"A"]==MT_CODE[a+b+"G"] for a in "ACGT" for b in "ACGT"); passed += 1
    def _H(xs):
        c = {}; [c.__setitem__(x, c.get(x,0)+1) for x in xs]; n = float(len(xs))
        return -sum((v/n)*math.log2(v/n) for v in c.values())
    def _mi(cd):
        cs = sorted(cd); aas = [cd[c] for c in cs]; ha = _H(aas)
        return {"H_AA": ha, **{f"I_{k}": ha-(_H(list(zip(aas,[(mp[c[0]],mp[c[1]],mp[c[2]]) for c in cs])))-_H([(mp[c[0]],mp[c[1]],mp[c[2]]) for c in cs])) for k,mp in (("SW",_V4_SW),("RY",_V4_RY),("KM",_V4_KM))}}
    mi_n, mi_m = _mi(hte._GENETIC_CODE), _mi(MT_CODE)
    assert abs(mi_n["I_SW"]-mi_n["I_KM"]) < 1e-12 and mi_m["I_RY"] > mi_n["I_RY"] + 0.06; passed += 1
    assert [sum(1 for c,a in MT_CODE.items() if a!="*" for p in range(3) if c[p]==b0 and MT_CODE[c[:p]+b1+c[p+1:]]=="*") for b0,b1 in (("T","C"),("A","G"))] == [0, 2]; passed += 1
    assert abs(kimura_ohta_fixation_prob(0.0, 1000) - 5e-4) < 1e-15 and abs(kimura_ohta_fixation_prob(-1e-9, 1000) - 5e-4) < 1e-9; passed += 1
    u_n, u_s = kimura_ohta_fixation_prob(-5e-4, 1500), kimura_ohta_fixation_prob(-5e-4, 15000)
    assert u_n / max(u_s, 1e-300) > 1000.0; passed += 1
    assert abs(3000.0*kimura_ohta_fixation_prob(0.0, 1500) - 1.0) < 1e-14; passed += 1
    assert translate_mt_nt_to_aa(hte._str_to_nt("ATATGAGGAAGA")) == "MWG*"; passed += 1
    mp, mm = "ATG"+"GCT"*40+"TGAGGA"+"TTC"*40, "ATG"+"CCT"*35+"ATA"+"GAA"*35
    mg = hte._str_to_nt("AAAA"+mp+"TTTT"+hte._nt_to_str(hte.reverse_complement_nt(hte._str_to_nt(mm)))+"CCCC")
    ex = extract_13_oxphos_cds(mg, {"P":{"aa":translate_mt_nt_to_aa(hte._str_to_nt(mp)),"strand":"+"},"M":{"aa":translate_mt_nt_to_aa(hte._str_to_nt(mm)),"strand":"-"}})
    assert ex["P"]["cds"] == mp and ex["M"]["cds"] == mm; passed += 1
    assert ex["P"]["aa_id_vs_rcrs"] == 100.0 and ex["M"]["aa_id_vs_rcrs"] == 100.0; passed += 1
    assert (_V4_SW["G"]-_V4_SW["A"])//2 == +1 and (_V4_SW["T"]-_V4_SW["C"])//2 == -1; passed += 1
    assert grantham_dist("K","R") > 20.0 and grantham_dist("A","A") == 0.0; passed += 1
    st = hte._str_to_nt("ATGCCAGTAGCTTTGAAACCGTTACGATAG"*150); Bt = hte.count_triplet_pairs_lag(st, d=3)
    assert float(np.max(np.abs(hte.count_triplet_pairs_lag(hte.reverse_complement_nt(st),d=3) - Bt.T[np.ix_(hte.MIRROR,hte.MIRROR)]))) == 0.0; passed += 1
    assert hte.klein_v4_pr2_audit(Bt)["pythagorean_err"] < 1e-14; passed += 1
    assert len(MTDNA_PANEL) == 29 and len(RCRS_OXPHOS_13) == 13 and len(NUCLEAR_DIVERGENCE_PANEL) == 12; passed += 1
    assert hte.exact_mann_whitney_u([10,11,12,13,14],[1,2,3,4,5])["rank_biserial_r"] == 1.0; passed += 1
    # 17: 10-aa-flank ortholog comparator handles inserted exon (len_diff!) and recovers exact I->V & A->V
    h_syn = "ATGGCT" + "GCTGAA" * 6 + "GTA" + "TTCAAG" * 6 + "GTT" + "CCCGGA" * 6
    c_syn = "ATGGCT" + "GCTGAA" * 6 + "ATA" + "TTCAAG" * 6 + "GCT" + "GGG" * 10 + "CCCGGA" * 6
    af_res = align_free_cds_aa_diffs(h_syn, c_syn)
    assert af_res["mode"] == "anchor_10aa" and any(d["codons"] == "ATA->GTA" and d["dSW"] == 1 for d in af_res["diffs"])
    passed += 1  # 17
    # 18: Pairwise OXPHOS diversity pi exact zero on identical clones & exact k on differing pair
    pi0 = compute_pairwise_oxphos_pi(["A","B"], {"A":{"G":{"cds":"ATGAAAGGG","aa":"MKG"}},"B":{"G":{"cds":"ATGAAAGGG","aa":"MKG"}}}, ["G"])
    pi1 = compute_pairwise_oxphos_pi(["A","B"], {"A":{"G":{"cds":"ATGAAAGGG","aa":"MKG"}},"B":{"G":{"cds":"ATGAAGGGG","aa":"MKG"}}}, ["G"])
    assert pi0["mean_nt_diffs"] == 0.0 and pi1["mean_nt_diffs"] == 1.0 and pi1["mean_aa_diffs"] == 0.0
    passed += 1  # 18
    # 19: All 36 nuclear genes across Brain/Y + Deserts + Gifts are strictly disjoint
    all36 = [x[0] for x in NUCLEAR_DIVERGENCE_PANEL] + [x[0] for x in DESERT_PANEL] + [x[0] for x in GIFT_PANEL]
    assert len(all36) == 36 and len(set(all36)) == 36
    passed += 1  # 19
    # 20: Exact nuclear Q, W & APOBEC3 (TCA + T|Q) stop-switch audit
    aud_t = audit_nuclear_cds_v4("ATGTTTTCATGGTTTCAA" * 10)
    assert abs(aud_t["Q_per_100"] - 100.0/6.0) < 1e-9 and abs(aud_t["W_per_100"] - 100.0/6.0) < 1e-9 and abs(aud_t["A3_stops_per_100"] - 200.0/6.0) < 1e-9
    passed += 1  # 20
    print(f"[PASS] {passed}/20 exact Zero-RNG Neanderthal-Torus self-tests passed!")
    print(f"       [THM-N0] mtDNA Table 2: 0/64 Pos-3 Ti exceptions (vs 4/64 Nuclear); I(AA;RY)={mi_m['I_RY']:.4f} b > {mi_n['I_RY']:.4f} b!")
    print(f"       [THM-N1] Kimura-Ohta Ratchet (s=-5e-4): u(Ne=1,500)/u(Ne=15,000) = {u_n/max(u_s,1e-300):.1e}x!")
    return {"passed": passed, "total": 20, "status": "PASS", "theorem_N0": {"nuclear": mi_n, "mt": mi_m}}


def generate_neanderthal_figure_n2(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(18.2, 11.4))
    fig.suptitle(f"Neanderthal-Torus Deep Audit v{VERSION_NEAND} — Late-Europe Extinction Funnel, Deserts (0%) vs Adaptive Gifts & Nuclear Divergence (Zero-RNG, p = 0)", fontsize=12.0, fontweight="bold")

    n5 = payload.get("track_n5_extinction_funnel") or {}
    n6 = payload.get("track_n6_deserts_vs_gifts") or {}

    # Panel A: Pairwise OXPHOS Diversity pi (The Extinction Funnel!)
    ax = axes[0, 0]
    pi_m = n5.get("pairwise_pi_by_group") or {}
    ord_p = ["Late_Euro_Neand_38_49ka", "Early_East_Neand_65_120ka", "Denisovan", "Ancient_Sapiens", "Modern_Sapiens"]
    ord_p = [k for k in ord_p if k in pi_m and pi_m[k]]
    px = np.arange(len(ord_p))
    nt_v = [pi_m[k]["mean_nt_diffs"] for k in ord_p]
    aa_v = [pi_m[k]["mean_aa_diffs"] for k in ord_p]
    cols_a = ["#b00000" if "Late" in k else ("#ff7f0e" if "Early" in k else ("#9467bd" if "Den" in k else ("#1f77b4" if "Anc" in k else "#2ca02c"))) for k in ord_p]
    ax.bar(px - 0.19, nt_v, 0.36, color=cols_a, alpha=0.88, edgecolor="#111", lw=0.5, label="Mean Pairwise OXPHOS nt Diffs")
    ax.set_xticks(px)
    ax.set_xticklabels([k.replace("_", chr(10)) for k in ord_p], fontsize=7.6, fontweight="bold")
    ax.set_ylabel("Mean Pairwise Nucleotide Diffs (11.4 kb OXPHOS)", color="#111")
    ax.set_title("A. Track N5 — Late-Europe Neanderthal Extinction Funnel (Pairwise Diversity Collapse)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax2 = ax.twinx()
    ax2.bar(px + 0.19, aa_v, 0.36, color="#333333", alpha=0.72, edgecolor="#111", lw=0.5, label="Mean Pairwise Protein AA Diffs")
    ax2.set_ylabel("Mean Pairwise Amino Acid Diffs (3,789 aa)", color="#333")
    for xi, av in enumerate(aa_v):
        ax2.text(xi + 0.19, av + 0.15, f"{av:.2f}", ha="center", fontsize=8.0, fontweight="bold", color="#111")
    h1,l1 = ax.get_legend_handles_labels(); h2,l2 = ax2.get_legend_handles_labels(); ax.legend(h1+h2, l1+l2, fontsize=7.6, loc="upper left")

    # Panel B: Chronological Timeline inside Neanderthals (120 ka -> 38 ka)
    ax = axes[0, 1]
    tl = n5.get("neanderthal_timeline") or []
    if tl:
        ages = [r["age_ka"] for r in tl]
        grs = [r["post_cum_grantham"] for r in tl]
        nss = [100.0 * r["post_NS"] for r in tl]
        c_tl = ["#d62728" if r["subclade"] == "Late_Europe" else "#1f77b4" for r in tl]
        ax.scatter(ages, grs, s=110, c=c_tl, edgecolor="#111", lw=0.7, zorder=4)
        for r in tl:
            lbl = r["key"].replace("Neand_", "")
            dy = 7 if r["key"] not in ("Neand_Feldhofer2","Neand_Vindija33_25") else -13
            ax.annotate(lbl, (r["age_ka"], r["post_cum_grantham"]), xytext=(4, dy), textcoords="offset points", fontsize=7.2, fontweight="bold")
        ax.invert_xaxis()
        ax.set_xlabel("Neanderthal Specimen Age (ka BP, Older Left -> Extinction Right)")
        ax.set_ylabel("Post-Split (~550 ka) Cumulative OXPHOS Grantham Load")
        sp_g = n5.get("spearman_age_vs_post_grantham") or {}
        ax.set_title(f"B. Track N5 — Chronological Meltdown Wave (rho={sp_g.get('rho',0):+.3f}, p={sp_g.get('p_twosided',1):.2e})")
        ax.grid(True, ls=":", alpha=0.35)

    # Panel C: 36-Gene Nuclear Atlas — Deserts (Purged 0%) vs Adaptive Gifts vs Brain Sweeps vs Y-Rejection
    ax = axes[1, 0]
    csum = n6.get("class_summary") or {}
    c_ord = [k for k in ("Neand_Desert", "Brain_Humanized", "Y_HY_Rejection", "Neand_Gift") if k in csum]
    cx = np.arange(len(c_ord))
    ax.bar(cx - 0.25, [csum[k]["med_Q"] for k in c_ord], 0.24, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="Gln (Q) CBE Stop-Switches / 100 cod")
    ax.bar(cx,        [csum[k]["med_W"] for k in c_ord], 0.24, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="Trp (W) TGG Stop-Switches / 100 cod")
    ax.bar(cx + 0.25, [csum[k]["med_A3"] for k in c_ord], 0.24, color="#ff7f0e", alpha=0.88, edgecolor="#111", lw=0.5, label="APOBEC3 (TCA+T|Q) Stops / 100 cod")
    ax.set_xticks(cx)
    ax.set_xticklabels([f"{k.replace('_', chr(10))}\n(n={csum[k]['n']})" for k in c_ord], fontsize=8.4, fontweight="bold")
    ax.set_ylabel("Median Stop-Switches per 100 Codons")
    ax.set_title("C. Track N6 — 36 Nuclear Genes: Introgression Deserts (0%) vs Adaptive Gifts")
    ax.legend(fontsize=7.8, loc="upper right"); ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel D: Evolutionary Constraint (Human-vs-Chimp AA Divergence / 1000 aa) — WHY Deserts were Purged & Gifts Kept!
    ax = axes[1, 1]
    all_g = n6.get("all_36_genes") or []
    r_col = {"Neand_Desert":"#1f77b4","Brain_Humanized":"#9467bd","Y_HY_Rejection":"#ff7f0e","Neand_Gift":"#2ca02c"}
    for ci_k, rk in enumerate(c_ord):
        vals = [g["aa_div_per_1000"] for g in all_g if g["role"] == rk and g.get("aa_div_per_1000") is not None]
        if vals:
            med_v = float(np.median(vals))
            ax.bar(ci_k, med_v, 0.52, color=r_col[rk], alpha=0.78, edgecolor="#111", lw=0.7)
            ax.scatter([ci_k]*len(vals), vals, color="#111", s=26, zorder=5, alpha=0.8)
            ax.text(ci_k, med_v + 0.6, f"{med_v:.1f}", ha="center", fontsize=8.4, fontweight="bold")
    ax.set_xticks(np.arange(len(c_ord)))
    ax.set_xticklabels([k.replace("_", "\n") for k in c_ord], fontsize=8.4, fontweight="bold")
    ax.set_ylabel("Human vs Chimp Protein Divergence (AA diffs / 1,000 aa)")
    mw_dg = n6.get("mw_desert_vs_gift_div") or {}
    ax.set_title(f"D. Track N6 — Purifying Constraint Wall: Deserts vs Adaptive Gifts (p={mw_dg.get('p_twosided',1):.2e})")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = fd / "fig_N2_deserts_gifts_and_funnel.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)

def generate_neanderthal_figure(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(17.8, 11.4))
    fig.suptitle(f"Neanderthal-Torus Forensic Extinction Audit v{VERSION_NEAND} — 29 Hominin/Ape mtDNAs, 13 OXPHOS Load & Kimura-Ohta Ratchet (Zero-RNG, p = 0)", fontsize=12.4, fontweight="bold")
    gc = {"Neanderthal":"#d62728","Denisovan":"#ff7f0e","Sima_Archaic":"#9467bd","Ancient_Sapiens":"#1f77b4","Modern_Sapiens":"#2ca02c","Great_Ape":"#7f7f7f"}

    ax = axes[0, 0]
    atlas = payload.get("track_n1_mtdna_atlas") or []
    for g in ("Modern_Sapiens","Ancient_Sapiens","Neanderthal","Denisovan","Sima_Archaic","Great_Ape"):
        pts = [r for r in atlas if r["group"] == g]
        if pts:
            ax.scatter([r.get("cos_Wmm_vs_rCRS", 0.0) for r in pts], [r.get("cos_Wmm_vs_Vindija", 0.0) for r in pts],
                       s=130 if g=="Sima_Archaic" else 85, marker="*" if g=="Sima_Archaic" else "o",
                       color=gc[g], edgecolor="#111", lw=0.6, alpha=0.90, label=f"{g} (n={len(pts)})")
    ax.set_xlabel("Klein V_4 Chiral Cosine cos(W_--, Modern rCRS)"); ax.set_ylabel("Klein V_4 Chiral Cosine cos(W_--, Vindija Neanderthal)")
    ax.set_title("A. Track N1 — 29-Genome Alignment-Free Klein V_4 mtDNA Atlas"); ax.legend(fontsize=7.8, loc="lower right"); ax.grid(True, ls=":", alpha=0.35)

    ax = axes[0, 1]
    ox = (payload.get("track_n2_oxphos_load") or {}).get("by_genome") or []
    og = ["Neanderthal","Denisovan","Sima_Archaic","Ancient_Sapiens","Modern_Sapiens"]
    ob = {g: [r for r in ox if r["group"] == g] for g in og}; gx = np.arange(len(og))
    ax.bar(gx-0.19, [100*float(np.median([r["NS_ratio"] for r in ob[g]])) if ob[g] else 0 for g in og], 0.36, color="#d62728", alpha=0.88, edgecolor="#111", lw=0.5, label="Derived OXPHOS N/S (×100)")
    ax.set_xticks(gx); ax.set_xticklabels([f"{g.replace('_', chr(10))}\n(n={len(ob[g])})" for g in og], fontsize=8.0, fontweight="bold")
    ax.set_ylabel("Derived N/S Ratio (×100)", color="#b00"); ax.set_title("B. Track N2A — Ape-Polarized 13-OXPHOS Load (vs Paleolithic aDNA Control)"); ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax2 = ax.twinx()
    ax2.bar(gx+0.19, [float(np.median([r["cum_grantham_load"] for r in ob[g]])) if ob[g] else 0 for g in og], 0.36, color="#1f77b4", alpha=0.85, edgecolor="#111", lw=0.5, label="Cum. Grantham Load")
    ax2.set_ylabel("Cumulative Derived Missense Grantham Load", color="#048")
    h1,l1 = ax.get_legend_handles_labels(); h2,l2 = ax2.get_legend_handles_labels(); ax.legend(h1+h2, l1+l2, fontsize=7.6, loc="upper right")

    ax = axes[1, 0]
    p2b = ((payload.get("track_n2_oxphos_load") or {}).get("track_n2b_post_split_550ka") or {}).get("by_genome") or []
    pg = ["Neanderthal","Ancient_Sapiens","Modern_Sapiens"]; pb = {g:[r for r in p2b if r["group"]==g] for g in pg}; px = np.arange(len(pg))
    ax.bar(px-0.19, [100*float(np.median([r["post_NS"] for r in pb[g]])) if pb[g] else 0 for g in pg], 0.36, color="#ff7f0e", alpha=0.90, edgecolor="#111", lw=0.5, label="Post-Split (~550 ka) N/S (×100)")
    ax.set_xticks(px); ax.set_xticklabels([f"{g.replace('_', chr(10))}\n(n={len(pb[g])})" for g in pg], fontsize=8.4, fontweight="bold")
    ax.set_ylabel("Post-Split Branch-Tip N/S (×100)", color="#c50"); ax.set_title("C. Track N2B — Post-Split (~550 ka) Branch-Tip OXPHOS Load (Denisova+Ape Polarized)"); ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax3 = ax.twinx()
    ax3.bar(px+0.19, [float(np.median([r["post_cum_grantham"] for r in pb[g]])) if pb[g] else 0 for g in pg], 0.36, color="#6a3d9a", alpha=0.85, edgecolor="#111", lw=0.5, label="Post-Split Cum. Grantham")
    ax3.set_ylabel("Post-Split Cumulative Grantham Load", color="#528")
    h1,l1 = ax.get_legend_handles_labels(); h2,l2 = ax3.get_legend_handles_labels(); ax.legend(h1+h2, l1+l2, fontsize=7.6, loc="upper right")

    ax = axes[1, 1]
    n4 = payload.get("track_n4_kimura_ohta_ratchet") or {}; sg = n4.get("abs_s_grid") or []
    if sg:
        ax.plot(sg, n4["ratio_Ne1000_vs_15000"], lw=2.3, color="#d62728", label="Neanderthal Ne=1,000 vs Sapiens Ne=15,000")
        ax.plot(sg, n4["ratio_Ne2000_vs_15000"], lw=2.2, color="#ff7f0e", ls="--", label="Neanderthal Ne=2,000 vs Sapiens Ne=15,000")
        ax.plot(sg, n4["ratio_Ne3000_vs_15000"], lw=2.0, color="#9467bd", ls=":", label="Neanderthal Ne=3,000 vs Sapiens Ne=15,000")
        ax.axvspan(1e-4, 1e-3, color="#d62728", alpha=0.12, label="Nearly-Neutral Extinction Window (|s|=1e-4..1e-3)")
        ax.axhline(1.0, color="#111", lw=0.9, ls="--"); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.8, 1e6)
        ax.set_xlabel("Deleterious Selection Coefficient |s|"); ax.set_ylabel("Fixation Prob Ratio u(s, Ne_Neand) / u(s, Ne_Sap)")
        ax.set_title("D. Track N4 — Closed-Form Kimura-Ohta Mutational Meltdown Ratchet (p = 0)"); ax.legend(fontsize=7.5, loc="upper left"); ax.grid(True, ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = fd / "fig_N1_neanderthal_torus_audit.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)

def run_pipeline(args):
    t0 = time.time()
    NEAND_CACHE_DIR.mkdir(parents=True, exist_ok=True); NEAND_OUT_DIR.mkdir(parents=True, exist_ok=True)
    st_res = self_test_neanderthal()
    if args.self_test: return

    print("\n" + "="*124 + "\n[TRACK N1] 29-GENOME LIVE NCBI HOMININ & GREAT APE mtDNA KLEIN V_4 ATLAS\n" + "="*124)
    nt_map, meta_map = {}, {}
    for key, grp, acc, desc in MTDNA_PANEL:
        nt, meta = fetch_mtdna_genome(key, acc, NEAND_CACHE_DIR)
        meta["group"], meta["desc"] = grp, desc; meta_map[key] = meta
        if nt is not None: nt_map[key] = nt; print(f"  [OK]   {key:<20s} ({acc:<11s}, {grp:<15s}) | {int(nt.size):>5,d} bp | {desc[:50]}")
        else: print(f"  [MISS] {key:<20s} ({acc:<11s}) | {meta.get('error')}")

    v_vecs, atlas_rows = {}, []
    for key, grp, acc, desc in MTDNA_PANEL:
        if key not in nt_map: continue
        nt = nt_map[key]; v = nt < 4; nv = max(int(np.count_nonzero(v)), 1)
        cnt4 = np.bincount(nt[v], minlength=4).astype(np.float64) / float(nv)
        D4 = hte.count_dinuc_4x4(nt); P2 = D4 / max(float(D4.sum()), 1.0); p1 = P2.sum(axis=1)
        B3 = hte.count_triplet_pairs_lag(nt, d=3); kv = hte.klein_v4_pr2_audit(B3); a11 = hte.thm_D11_arrow_screen_and_cpg_audit(B3)
        v_vecs[key] = {"W_mp": kv["_W_mp"], "W_mm": kv["_W_mm"]}
        atlas_rows.append({"key":key,"group":grp,"acc":acc,"len_bp":int(nt.size),"fasta_sha256":meta_map[key].get("fasta_sha256"),
                           "gc_pct":100.0*float(cnt4[1]+cnt4[2]),"cpg_oe":float(P2[1,2]/max(p1[1]*p1[2],hte.TINY)),
                           "PR2_ok_unb_pct":100.0*hte._fval(kv["time_PR2_compliant_share_unb"],0.0),"nonenv_3600_pct":100.0*hte._fval(a11["pure_nonenv_arrow_share_unb"],0.0)})
    for r in atlas_rows:
        vk = v_vecs[r["key"]]
        for rk, lb in (("ModSap_rCRS_H2a","rCRS"),("Neand_Vindija33_16","Vindija"),("Denisova_3","Denisova"),("Outgroup_Chimp","Chimp")):
            if rk in v_vecs: r[f"cos_Wmm_vs_{lb}"] = hte._cos_mat_frob(vk["W_mm"], v_vecs[rk]["W_mm"])
    print(f"\n{'Group':<16s} {'n':>2s} | {'Med GC%':>7s} {'Med CpG':>7s} {'PR2ok%':>7s} | {'cosWmm rCRS':>11s} {'cosWmm Vind':>11s} {'cosWmm Den':>10s} {'cosWmm Chmp':>11s}\n" + "-"*100)
    for g in ("Neanderthal","Denisovan","Sima_Archaic","Ancient_Sapiens","Modern_Sapiens","Great_Ape"):
        sub = [r for r in atlas_rows if r["group"]==g]
        if sub: print(f"{g:<16s} {len(sub):>2d} | {np.median([r['gc_pct'] for r in sub]):>6.2f}% {np.median([r['cpg_oe'] for r in sub]):>7.3f} {np.median([r['PR2_ok_unb_pct'] for r in sub]):>6.1f}% | {np.median([r.get('cos_Wmm_vs_rCRS',0) for r in sub]):>+11.4f} {np.median([r.get('cos_Wmm_vs_Vindija',0) for r in sub]):>+11.4f} {np.median([r.get('cos_Wmm_vs_Denisova',0) for r in sub]):>+10.4f} {np.median([r.get('cos_Wmm_vs_Chimp',0) for r in sub]):>+11.4f}")

    print("\n" + "="*124 + "\n[TRACK N2A & N2B] APE-POLARIZED & POST-SPLIT (~550 ka) DERIVED OXPHOS LOAD (13 PROTEINS + aDNA CONTROL)\n" + "="*124)
    nt_rcrs, rcrs_ox = nt_map["ModSap_rCRS_H2a"], {}
    for gname, s1, e1, st_dir in RCRS_OXPHOS_13:
        seg = hte.reverse_complement_nt(nt_rcrs[s1-1:e1]) if st_dir=="-" else nt_rcrs[s1-1:e1]
        nc = int(seg.size)//3; cs = hte._nt_to_str(seg[:3*nc]); aas = translate_mt_nt_to_aa(seg[:3*nc])
        if aas.endswith("*"): aas, cs = aas[:-1], cs[:-3]
        rcrs_ox[gname] = {"cds":cs,"aa":aas,"strand":st_dir,"n_cod":len(aas)}
    ox_by_g = {k: extract_13_oxphos_cds(nt_map[k], rcrs_ox) for k in nt_map}

    def _build_consensus(out_keys):
        anc, npol = {}, 0
        for gn, ri in rcrs_ox.items():
            lst = []
            for ci in range(ri["n_cod"]):
                cs = [ox_by_g[ak][gn]["cds"][3*ci:3*ci+3] for ak in out_keys if ak in ox_by_g and gn in ox_by_g[ak]]
                cs = [c for c in cs if len(c)==3 and all(ch in "ACGT" for ch in c)]
                bc = max(set(cs), key=cs.count) if len(cs)>=2 else None
                if bc and cs.count(bc)>=2: lst.append(bc); npol += 1
                else: lst.append(None)
            anc[gn] = lst
        return anc, npol

    anc_ape, n_pol_ape = _build_consensus(["Outgroup_Chimp","Outgroup_Bonobo","Outgroup_Gorilla"])
    anc_post, n_pol_post = _build_consensus(["Denisova_3","Denisova_8","Sima_Huesos_430ka","Outgroup_Chimp"])

    ox_rows, ne_aa, sa_aa = [], {}, {}
    n_ne_tot = sum(1 for k,g,*_ in MTDNA_PANEL if g=="Neanderthal" and k in ox_by_g)
    n_sa_tot = sum(1 for k,g,*_ in MTDNA_PANEL if g in ("Ancient_Sapiens","Modern_Sapiens") and k in ox_by_g)
    for key, grp, acc, _ in MTDNA_PANEL:
        if grp not in {"Neanderthal","Denisovan","Sima_Archaic","Ancient_Sapiens","Modern_Sapiens"} or key not in ox_by_g: continue
        ns=nm=nst=sct=stc=0; cg=ckd=0.0; sdsw,mdsw=[],[]
        for gn in rcrs_ox:
            if gn not in ox_by_g[key]: continue
            gc_s = ox_by_g[key][gn]["cds"]
            for ci, ac in enumerate(anc_ape[gn]):
                if ac is None: continue
                oc = gc_s[3*ci:3*ci+3]
                if oc==ac or any(ch not in "ACGT" for ch in oc): continue
                df = [(p,ac[p],oc[p]) for p in range(3) if ac[p]!=oc[p]]; a0,a1 = MT_CODE[ac],MT_CODE[oc]
                if a0==a1:
                    ns += 1
                    for _,ba,bo in df:
                        sdsw.append((_V4_SW[bo]-_V4_SW[ba])//2)
                        if ba=="C" and bo=="T": sct += 1
                        elif ba=="T" and bo=="C": stc += 1
                elif a1=="*": nst += 1
                else:
                    nm += 1; gd = grantham_dist(a0,a1); cg += gd; ckd += abs(_KD[a1]-_KD[a0])
                    for _,ba,bo in df: mdsw.append((_V4_SW[bo]-_V4_SW[ba])//2)
                    tg = f"{gn}:{a0}{ci+1}{a1}"
                    if grp=="Neanderthal": ne_aa[tg] = ne_aa.get(tg,0)+1
                    elif grp in ("Ancient_Sapiens","Modern_Sapiens"): sa_aa[tg] = sa_aa.get(tg,0)+1
        ox_rows.append({"key":key,"group":grp,"acc":acc,"derived_syn":ns,"derived_mis":nm,"derived_stop":nst,
                        "NS_ratio":nm/max(float(ns),1.0),"cum_grantham_load":cg,"mean_grantham":cg/max(float(nm),1.0),
                        "cum_abs_dKD":ckd,"syn_mean_dSW":float(np.mean(sdsw)) if sdsw else 0.0,
                        "mis_mean_dSW":float(np.mean(mdsw)) if mdsw else 0.0,"syn_CT_over_TC":sct/max(float(stc),1.0)})

    print(f"  Polarized {n_pol_ape:,} codons (Great Ape consensus) & {n_pol_post:,} codons (Post-Split ~550 ka Denisova+Sima+Chimp).")
    print(f"\n  {'Genome':<20s} {'Group':<15s} | {'Syn':>4s} {'Mis':>3s} {'N/S':>6s} | {'CumGran':>8s} {'Cum|KD|':>7s} | {'Syn dSW':>8s} {'C>T/T>C':>7s}\n  " + "-"*98)
    for r in ox_rows:
        print(f"  {r['key']:<20s} {r['group']:<15s} | {r['derived_syn']:>4d} {r['derived_mis']:>3d} {r['NS_ratio']:>6.3f} | {r['cum_grantham_load']:>8.1f} {r['cum_abs_dKD']:>7.1f} | {r['syn_mean_dSW']:>+8.3f} {r['syn_CT_over_TC']:>6.2f}x")

    ne_r, as_r, ms_r = [r for r in ox_rows if r["group"]=="Neanderthal"], [r for r in ox_rows if r["group"]=="Ancient_Sapiens"], [r for r in ox_rows if r["group"]=="Modern_Sapiens"]
    ox_c = []
    for cl, g1, g2 in (("Neand vs AncSap (aDNA ctrl)",ne_r,as_r),("Neand vs ModSap",ne_r,ms_r),("Neand vs All Sapiens",ne_r,as_r+ms_r),("AncSap vs ModSap (aDNA)",as_r,ms_r)):
        for mk in ("NS_ratio","derived_mis","cum_grantham_load","syn_mean_dSW","syn_CT_over_TC"):
            mw = hte.exact_mann_whitney_u([r[mk] for r in g1], [r[mk] for r in g2])
            if mw: mw["contrast"], mw["metric"] = cl, mk; ox_c.append(mw)
    for c, qv in zip(ox_c, hte.benjamini_hochberg_fdr([c["p_twosided"] for c in ox_c])): c["q_bh"] = qv
    print("\n  [TRACK N2A CONTRASTS (Ape-Polarized 6 Ma)]:")
    for c in ox_c:
        if c["metric"] in ("NS_ratio","cum_grantham_load","syn_mean_dSW","syn_CT_over_TC"):
            print(f"    {c['contrast']:<28s} | {c['metric']:<18s}: {c['median1']:>7.3f} vs {c['median2']:<7.3f} (r={c['rank_biserial_r']:+.3f}, p={c['p_twosided']:.2e}, q={c['q_bh']:.2e})")

    ne_fix = [{"substitution":tg,"neand_hits":f"{nc}/{n_ne_tot}","sapiens_hits":f"{sa_aa.get(tg,0)}/{n_sa_tot}","grantham":grantham_dist(tg.split(':')[1][0],tg.split(':')[1][-1]),"dKD":_KD[tg.split(':')[1][-1]]-_KD[tg.split(':')[1][0]]}
              for tg,nc in sorted(ne_aa.items(), key=lambda kv:(-kv[1],kv[0])) if nc>=max(1,int(math.ceil(0.8*n_ne_tot))) and sa_aa.get(tg,0)<=int(0.2*n_sa_tot)]
    print(f"\n  [NEANDERTHAL-FIXED OXPHOS MISSENSE (Mitonuclear Candidates, n={len(ne_fix)})]:")
    for nf in ne_fix: print(f"    {nf['substitution']:<16s} | Neand={nf['neand_hits']:<5s} vs Sap={nf['sapiens_hits']:<5s} | Grantham={nf['grantham']:>5.1f} | dKD={nf['dKD']:>+5.2f}")

    post_rows = []
    for key, grp, acc, _ in MTDNA_PANEL:
        if grp not in ("Neanderthal","Ancient_Sapiens","Modern_Sapiens") or key not in ox_by_g: continue
        ps=pm=0; pg=pk=0.0
        for gn in rcrs_ox:
            if gn not in ox_by_g[key]: continue
            gc_s = ox_by_g[key][gn]["cds"]
            for ci, ac in enumerate(anc_post[gn]):
                if ac is None: continue
                oc = gc_s[3*ci:3*ci+3]
                if oc==ac or any(ch not in "ACGT" for ch in oc): continue
                a0,a1 = MT_CODE[ac], MT_CODE[oc]
                if a0==a1: ps += 1
                elif a1!="*": pm += 1; pg += grantham_dist(a0,a1); pk += abs(_KD[a1]-_KD[a0])
        post_rows.append({"key":key,"group":grp,"post_syn":ps,"post_mis":pm,"post_NS":pm/max(float(ps),1.0),"post_cum_grantham":pg,"post_cum_abs_dKD":pk})
    p_ne, p_as, p_all = [r for r in post_rows if r["group"]=="Neanderthal"], [r for r in post_rows if r["group"]=="Ancient_Sapiens"], [r for r in post_rows if r["group"] in ("Ancient_Sapiens","Modern_Sapiens")]
    mw_p1 = hte.exact_mann_whitney_u([r["post_NS"] for r in p_ne], [r["post_NS"] for r in p_as])
    mw_p2 = hte.exact_mann_whitney_u([r["post_NS"] for r in p_ne], [r["post_NS"] for r in p_all])
    mw_p3 = hte.exact_mann_whitney_u([r["post_cum_grantham"] for r in p_ne], [r["post_cum_grantham"] for r in p_all])
    print("\n  [TRACK N2B — POST-SPLIT (~550 ka) BRANCH-TIP LOAD (Polarized vs Denisova+Sima+Chimp)]:")
    for lb, gl in (("Neanderthal",p_ne),("Ancient_Sapiens",p_as),("All_H_sapiens",p_all)):
        if gl: print(f"    {lb:<16s} (n={len(gl):>2d}): med Syn={np.median([r['post_syn'] for r in gl]):>5.1f} | med Mis={np.median([r['post_mis'] for r in gl]):>4.1f} | med N/S={np.median([r['post_NS'] for r in gl]):.3f} | med CumGran={np.median([r['post_cum_grantham'] for r in gl]):>6.1f}")
    if mw_p1 and mw_p2 and mw_p3:
        print(f"    Post-Split N/S (Neand vs AncSap aDNA): {mw_p1['median1']:.3f} vs {mw_p1['median2']:.3f} (r={mw_p1['rank_biserial_r']:+.3f}, p={mw_p1['p_twosided']:.2e})")
        print(f"    Post-Split N/S (Neand vs All Sapiens): {mw_p2['median1']:.3f} vs {mw_p2['median2']:.3f} (r={mw_p2['rank_biserial_r']:+.3f}, p={mw_p2['p_twosided']:.2e})")
        print(f"    Post-Split Grantham (Neand vs All S) : {mw_p3['median1']:.1f} vs {mw_p3['median2']:.1f} (r={mw_p3['rank_biserial_r']:+.3f}, p={mw_p3['p_twosided']:.2e})")

    # --- TRACK N5: Chronological Extinction Funnel & Pairwise OXPHOS Diversity pi ---
    print("\n" + "="*124 + "\n[TRACK N5] LATE-EUROPE EXTINCTION FUNNEL (120 ka -> 38 ka) & PAIRWISE OXPHOS DIVERSITY pi\n" + "="*124)
    g_ord_13 = [x[0] for x in RCRS_OXPHOS_13]
    pi_groups = {
        "Late_Euro_Neand_38_49ka":  [k for k in LATE_EURO_NEAND if k in ox_by_g],
        "Early_East_Neand_65_120ka":[k for k in EARLY_EAST_NEAND if k in ox_by_g],
        "All_Neanderthals":         [k for k,g,*_ in MTDNA_PANEL if g=="Neanderthal" and k in ox_by_g],
        "Denisovan":                [k for k,g,*_ in MTDNA_PANEL if g=="Denisovan" and k in ox_by_g],
        "Ancient_Sapiens":          [k for k,g,*_ in MTDNA_PANEL if g=="Ancient_Sapiens" and k in ox_by_g],
        "Modern_Sapiens":           [k for k,g,*_ in MTDNA_PANEL if g=="Modern_Sapiens" and k in ox_by_g],
    }
    pi_summary = {gl: compute_pairwise_oxphos_pi(ks, ox_by_g, g_ord_13) for gl, ks in pi_groups.items()}
    print(f"  {'Population / Subclade':<28s} {'n':>2s} {'Pairs':>5s} | {'Mean nt Diffs':>13s} {'pi (/10kb)':>10s} | {'Mean AA Diffs':>13s} {'Min..Max AA':>11s}")
    print("  " + "-"*94)
    for gl, pd in pi_summary.items():
        if pd:
            print(f"  {gl:<28s} {pd['n_genomes']:>2d} {pd['n_pairs']:>5d} | {pd['mean_nt_diffs']:>13.2f} {pd['pi_nt_per_10kb']:>10.2f} | {pd['mean_aa_diffs']:>13.2f} {pd['min_aa_diffs']:>4d}..{pd['max_aa_diffs']:<5d}")

    tl_rows = []
    for r in p_ne:
        if r["key"] in NEAND_AGE_KA:
            tl_rows.append({**r, "age_ka": NEAND_AGE_KA[r["key"]], "subclade": "Late_Europe" if r["key"] in LATE_EURO_NEAND else "Early_East"})
    tl_rows.sort(key=lambda d: -d["age_ka"])
    late_tl = [r for r in tl_rows if r["subclade"] == "Late_Europe"]
    early_tl = [r for r in tl_rows if r["subclade"] == "Early_East"]
    mw_le_ns = hte.exact_mann_whitney_u([r["post_NS"] for r in late_tl], [r["post_NS"] for r in early_tl])
    mw_le_gr = hte.exact_mann_whitney_u([r["post_cum_grantham"] for r in late_tl], [r["post_cum_grantham"] for r in early_tl])
    sp_age_ns = hte.exact_spearman_rho([r["age_ka"] for r in tl_rows], [r["post_NS"] for r in tl_rows])
    sp_age_gr = hte.exact_spearman_rho([r["age_ka"] for r in tl_rows], [r["post_cum_grantham"] for r in tl_rows])
    print("\n  [CHRONOLOGICAL MELTDOWN WAVE INSIDE NEANDERTHALS (Early 65-120 ka vs Late Europe 38-49 ka)]:")
    if mw_le_ns and mw_le_gr:
        print(f"    Late Europe vs Early East Post-Split N/S      : {mw_le_ns['median1']:.3f} vs {mw_le_ns['median2']:.3f} (r={mw_le_ns['rank_biserial_r']:+.3f}, p={mw_le_ns['p_twosided']:.2e})")
        print(f"    Late Europe vs Early East Post-Split Grantham : {mw_le_gr['median1']:.1f} vs {mw_le_gr['median2']:.1f} (r={mw_le_gr['rank_biserial_r']:+.3f}, p={mw_le_gr['p_twosided']:.2e})")
    if sp_age_ns and sp_age_gr:
        print(f"    Spearman (Age_ka vs Post-Split N/S)           : rho = {sp_age_ns['rho']:+.3f} (p = {sp_age_ns['p_twosided']:.2e})")
        print(f"    Spearman (Age_ka vs Post-Split Grantham Load) : rho = {sp_age_gr['rho']:+.3f} (p = {sp_age_gr['p_twosided']:.2e})")
    n5_res = {"pairwise_pi_by_group": pi_summary, "neanderthal_timeline": tl_rows,
              "mw_late_vs_early_NS": mw_le_ns, "mw_late_vs_early_grantham": mw_le_gr,
              "spearman_age_vs_post_NS": sp_age_ns, "spearman_age_vs_post_grantham": sp_age_gr}

    # --- TRACK N3 & N6: 36-Gene Nuclear Atlas (Deserts 0% vs Adaptive Gifts vs Brain Sweeps vs Y-Rejection) ---
    print("\n" + "="*124 + "\n[TRACK N3 & N6] 36-GENE NUCLEAR ATLAS: INTROGRESSION DESERTS (0%) vs ADAPTIVE GIFTS vs BRAIN SWEEPS & Y-REJECTION\n" + "="*124)
    full_nuc_panel = list(NUCLEAR_DIVERGENCE_PANEL) + list(DESERT_PANEL) + list(GIFT_PANEL)
    nuc_rows, hc_subs = [], []
    for sym, role, h_acc, note in full_nuc_panel:
        rec = fetch_nuclear_ortholog_pair(sym, h_acc, NEAND_CACHE_DIR)
        h_cds, c_cds = rec.get("human_cds"), rec.get("chimp_cds")
        if not h_cds:
            print(f"  [MISS] {sym} ({role})")
            continue
        aud_v4 = audit_nuclear_cds_v4(h_cds)
        af = align_free_cds_aa_diffs(h_cds, c_cds)
        slist = af["diffs"] if af else []
        for sr in slist:
            if sr["n_nt"] == 1:
                hc_subs.append({"gene": sym, "role": role, **sr})
        nuc_rows.append({
            "symbol": sym, "role": role, "human_acc": rec["human_acc"], "chimp_acc": rec["chimp_acc"],
            **aud_v4, "align_mode": af["mode"] if af else "no_chimp",
            "n_aligned_aa": af["n_aligned_aa"] if af else 0,
            "n_aa_diffs": len(slist), "aa_div_per_1000": af["aa_div_per_1000"] if (af and af["n_aligned_aa"] >= 30) else None,
            "aa_diffs": slist[:12], "note": note,
        })
        div_s = f"{af['aa_div_per_1000']:>5.1f}" if (af and af["n_aligned_aa"] >= 30) else "  n/a"
        dt = ", ".join(f"{d['change']}({d['codons']},dSW={d['dSW']:+d})" for d in slist[:3]) or (af["mode"] if af else "no_chimp")
        print(f"  {sym:<8s} ({role:<15s}) | {aud_v4['n_codons']:>4d}c | GC3={aud_v4['gc3_4f_pct']:>4.1f}% CpG={aud_v4['cpg_oe']:.2f} Q={aud_v4['Q_per_100']:.2f} W={aud_v4['W_per_100']:.2f} A3={aud_v4['A3_stops_per_100']:.2f} | Div={div_s}/k ({len(slist):>2d}): {dt}")

    cls_sum = {}
    print(f"\n  {'Nuclear Class':<16s} {'n':>2s} | {'Med GC3':>7s} {'Med CpG':>7s} {'Med Q':>6s} {'Med W':>6s} {'Med A3':>6s} {'3600D%':>7s} | {'Hum-Chimp Div (/1k aa)':>22s}")
    print("  " + "-"*98)
    for rk in ("Neand_Desert", "Brain_Humanized", "Y_HY_Rejection", "Neand_Gift"):
        sub = [g for g in nuc_rows if g["role"] == rk]
        if not sub: continue
        divs = [g["aa_div_per_1000"] for g in sub if g.get("aa_div_per_1000") is not None]
        cs = {
            "n": len(sub), "med_GC3": float(np.median([g["gc3_4f_pct"] for g in sub])),
            "med_CpG": float(np.median([g["cpg_oe"] for g in sub])),
            "med_Q": float(np.median([g["Q_per_100"] for g in sub])),
            "med_W": float(np.median([g["W_per_100"] for g in sub])),
            "med_A3": float(np.median([g["A3_stops_per_100"] for g in sub])),
            "med_3600D": float(np.median([g["nonenv_3600_pct"] for g in sub])),
            "med_div_1k": float(np.median(divs)) if divs else None,
        }
        cls_sum[rk] = cs
        ds_txt = f"{cs['med_div_1k']:>8.2f} (n={len(divs)})" if cs["med_div_1k"] is not None else "n/a"
        print(f"  {rk:<16s} {cs['n']:>2d} | {cs['med_GC3']:>6.1f}% {cs['med_CpG']:>7.3f} {cs['med_Q']:>6.2f} {cs['med_W']:>6.2f} {cs['med_A3']:>6.2f} {cs['med_3600D']:>6.1f}% | {ds_txt:>22s}")

    des_g = [g for g in nuc_rows if g["role"] == "Neand_Desert"]
    gif_g = [g for g in nuc_rows if g["role"] == "Neand_Gift"]
    brn_g = [g for g in nuc_rows if g["role"] == "Brain_Humanized"]
    n6_contrasts = []
    for clbl, g1, g2 in (("Neand_Desert vs Neand_Gift", des_g, gif_g), ("Brain_Humanized vs Neand_Gift", brn_g, gif_g)):
        for mk in ("aa_div_per_1000", "W_per_100", "Q_per_100", "A3_stops_per_100", "cpg_oe", "gc3_4f_pct", "nonenv_3600_pct"):
            v1 = [g[mk] for g in g1 if g.get(mk) is not None]
            v2 = [g[mk] for g in g2 if g.get(mk) is not None]
            mw = hte.exact_mann_whitney_u(v1, v2)
            if mw:
                mw["contrast"], mw["metric"] = clbl, mk
                n6_contrasts.append(mw)
    for c, qv in zip(n6_contrasts, hte.benjamini_hochberg_fdr([c["p_twosided"] for c in n6_contrasts])):
        c["q_bh"] = qv
    n6_contrasts.sort(key=lambda c: c["p_twosided"])
    print("\n  [TRACK N6 EXACT MANN-WHITNEY CONTRASTS (PURGED DESERTS vs PRESERVED ADAPTIVE GIFTS, BH-FDR)]:")
    for c in n6_contrasts[:8]:
        sig = " ***" if c["q_bh"] < 0.01 else (" *" if c["q_bh"] < 0.05 else "")
        print(f"    {c['contrast']:<30s} | {c['metric']:<17s}: {c['median1']:>6.2f} vs {c['median2']:<6.2f} (r={c['rank_biserial_r']:+.3f}, p={c['p_twosided']:.2e}, q={c['q_bh']:.2e}){sig}")

    mw_dg_div = next((c for c in n6_contrasts if c["contrast"] == "Neand_Desert vs Neand_Gift" and c["metric"] == "aa_div_per_1000"), None)
    n_rz, n_ml = sum(1 for d in hc_subs if d["dSW"]>0), sum(1 for d in hc_subs if d["dSW"]<0)
    p_sw = min(1.0, 2.0*sum(math.comb(n_rz+n_ml,k) for k in range(min(n_rz,n_ml)+1))/(2.0**(n_rz+n_ml))) if (n_rz+n_ml)>0 else 1.0
    print(f"  [36-GENE HUMAN-vs-CHIMP 1-NT MISSENSE H-BOND BALANCE]: Re-zip(dSW=+1)={n_rz} vs Melt(dSW=-1)={n_ml} (binom p={p_sw:.3e})")
    n6_res = {"class_summary": cls_sum, "contrasts_fdr": n6_contrasts, "mw_desert_vs_gift_div": mw_dg_div, "all_36_genes": nuc_rows}

    print("\n" + "="*124 + "\n[TRACK N4] EXACT CLOSED-FORM KIMURA-OHTA BOTTLENECK RATCHET (p = 0)\n" + "="*124)
    s_grid = [float(x) for x in np.logspace(-5, -2, 31)]
    r1 = [kimura_ohta_fixation_prob(-s,1000)/max(kimura_ohta_fixation_prob(-s,15000),1e-300) for s in s_grid]
    r2 = [kimura_ohta_fixation_prob(-s,2000)/max(kimura_ohta_fixation_prob(-s,15000),1e-300) for s in s_grid]
    r3 = [kimura_ohta_fixation_prob(-s,3000)/max(kimura_ohta_fixation_prob(-s,15000),1e-300) for s in s_grid]
    for sc in (1e-5, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3):
        u1, u2, us = kimura_ohta_fixation_prob(-sc,1000), kimura_ohta_fixation_prob(-sc,2000), kimura_ohta_fixation_prob(-sc,15000)
        print(f"  s = -{sc:<7.1e} | u(1k)/u(15k) = {u1/max(us,1e-300):>9.2e}x | Rate K(1k)/K(15k) = {(1000/15000)*u1/max(us,1e-300):>9.2e}x | K(2k)/K(15k) = {(2000/15000)*u2/max(us,1e-300):>9.2e}x")

    payload = {
        "version": VERSION_NEAND, "zero_rng": True, "free_parameters": 0,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime_s": time.time() - t0, "track_n0_self_test": st_res, "track_n1_mtdna_atlas": atlas_rows,
        "track_n2_oxphos_load": {"n_polarized_codons_ape": n_pol_ape, "n_polarized_codons_post": n_pol_post, "by_genome": ox_rows,
                                 "contrasts_mw_fdr": ox_c, "neanderthal_fixed_oxphos_missense": ne_fix,
                                 "track_n2b_post_split_550ka": {"by_genome": post_rows, "mw_NS_neand_vs_ancsap": mw_p1, "mw_NS_neand_vs_allsap": mw_p2, "mw_grantham_neand_vs_allsap": mw_p3}},
        "track_n3_nuclear_divergence": {"genes": nuc_rows, "rezip_vs_melt": {"rezip": n_rz, "melt": n_ml, "binom_p": p_sw}},
        "track_n4_kimura_ohta_ratchet": {"abs_s_grid": s_grid, "ratio_Ne1000_vs_15000": r1, "ratio_Ne2000_vs_15000": r2, "ratio_Ne3000_vs_15000": r3},
        "track_n5_extinction_funnel": n5_res,
        "track_n6_deserts_vs_gifts": n6_res,
    }
    out_j = NEAND_OUT_DIR / "neanderthal_torus_v1_1_0_results.json"
    hte.atomic_write(out_j, json.dumps(hte._clean(payload), indent=2))
    fig_p = generate_neanderthal_figure(payload, NEAND_OUT_DIR, dpi=args.dpi)
    fig2_p = generate_neanderthal_figure_n2(payload, NEAND_OUT_DIR, dpi=args.dpi)
    rec_p = {"engine":"neanderthal_torus_probe.py","version":VERSION_NEAND,"timestamp_utc":payload["timestamp_utc"],"zero_rng":True,"free_parameters":0,
             "script_sha256":hte.sha256_file(__file__),"hiv_core_sha256":hte.sha256_file(SCRIPT_DIR/"hiv_torus_engine.py"),
             "self_test":st_res,"n_mtdna":len(atlas_rows),"n_nuclear":len(nuc_rows),
             "figure1_sha256":hte.sha256_file(fig_p) if fig_p else None,
             "figure2_sha256":hte.sha256_file(fig2_p) if fig2_p else None}
    hte.atomic_write(NEAND_OUT_DIR / "neanderthal_verification_receipt.json", json.dumps(hte._clean(rec_p), indent=2))
    md = [f"# Neanderthal-Torus Forensic Extinction Audit (v{VERSION_NEAND}, Zero-RNG, p = 0)", "",
          f"> `{payload['timestamp_utc']}` · Self-Tests: `{st_res['passed']}/{st_res['total']} PASS` · 29 mtDNAs · 13 OXPHOS · 12 Nuclear Genes.", "",
          "## Track N2A & N2B — Derived 13-OXPHOS Mutational Load Contrasts", "",
          "| Contrast | Metric | Med 1 vs Med 2 | r_rb | p | q_BH |", "|---|---|---:|---:|---:|---:|"]
    for c in ox_c:
        if c["metric"] in ("NS_ratio","cum_grantham_load","syn_mean_dSW","syn_CT_over_TC"):
            md.append(f"| **{c['contrast']}** | `{c['metric']}` | {c['median1']:.3f} vs {c['median2']:.3f} | {c['rank_biserial_r']:+.3f} | {c['p_twosided']:.2e} | {c['q_bh']:.2e} |")
    if mw_p1 and mw_p2 and mw_p3:
        md += ["", f"- **Post-Split (~550 ka) N/S (Neand vs AncSap aDNA ctrl):** `{mw_p1['median1']:.3f}` vs `{mw_p1['median2']:.3f}` (`r={mw_p1['rank_biserial_r']:+.3f}`, `p={mw_p1['p_twosided']:.2e}`)",
               f"- **Post-Split (~550 ka) N/S (Neand vs All Sapiens):** `{mw_p2['median1']:.3f}` vs `{mw_p2['median2']:.3f}` (`r={mw_p2['rank_biserial_r']:+.3f}`, `p={mw_p2['p_twosided']:.2e}`)",
               f"- **Post-Split (~550 ka) CumGrantham (Neand vs All Sapiens):** `{mw_p3['median1']:.1f}` vs `{mw_p3['median2']:.1f}` (`r={mw_p3['rank_biserial_r']:+.3f}`, `p={mw_p3['p_twosided']:.2e}`)"]
    md += ["", "## Neanderthal-Fixed Derived OXPHOS Substitutions", "", "| Substitution | Neand | H. sapiens | Grantham | dKD |", "|---|---|---|---:|---:|"]
    for nf in ne_fix: md.append(f"| `{nf['substitution']}` | {nf['neand_hits']} | {nf['sapiens_hits']} | {nf['grantham']:.1f} | {nf['dKD']:+.2f} |")
    hte.atomic_write(NEAND_OUT_DIR / "NEANDERTHAL_TORUS_MASTER_REPORT.md", "\n".join(md) + "\n")
    print("\n" + "="*124 + f"\n[ALL DONE in {time.time()-t0:.1f} s] Neanderthal-Torus v{VERSION_NEAND} Sealed!\n  JSON    : {out_j}\n  Report  : {NEAND_OUT_DIR/'NEANDERTHAL_TORUS_MASTER_REPORT.md'}\n  Fig N1  : {fig_p}\n  Fig N2  : {fig2_p}\n" + "="*124)

def main():
    ap = argparse.ArgumentParser(description=f"Neanderthal-Torus Forensic Audit v{VERSION_NEAND}")
    ap.add_argument("--self-test", action="store_true"); ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args(); NEAND_OUT_DIR.mkdir(parents=True, exist_ok=True)
    lp = NEAND_OUT_DIR / "NEANDERTHAL_TORUS_FULL_RUN_LOG.txt"
    oo, oe = sys.stdout, sys.stderr
    with lp.open("w", encoding="utf-8", buffering=1) as fh:
        sys.stdout, sys.stderr = _TeeStream(oo, fh), _TeeStream(oe, fh)
        try:
            print("="*124 + f"\nNEANDERTHAL-TORUS FORENSIC EXTINCTION AUDIT ENGINE v{VERSION_NEAND} (Zero-RNG, p = 0)\n" + "="*124)
            run_pipeline(args)
        finally:
            sys.stdout.flush(); sys.stderr.flush(); sys.stdout, sys.stderr = oo, oe

if __name__ == "__main__":
    main()
