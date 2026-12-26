#!/usr/bin/env python3
"""Independent verification script for AI Peer View of reviews/pmid-40267983/r3l1c7-1.

Rebuilds workbook counts, BH q-values, PDF vector coordinates (Figs. 2e-f, 3d-e, 4a, 4c),
static checks across all 54 Mutographs_CRC R/Python scripts (without executing third-party code),
external source wording, and three additional findings missed by r3l1c7-1.

Usage:
  python verify_diaz_gay.py --sources <sources_dir> [--repo <Mutographs_CRC_dir>]
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import os
import re
from collections import Counter
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np
import openpyxl
from scipy import stats


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def katz_rr_ci(a: int, n: int, b: int, m: int, z: float = 1.96) -> tuple[float, float, float]:
    rr = (a / n) / (b / m)
    se = np.sqrt(1.0 / a - 1.0 / n + 1.0 / b - 1.0 / m)
    return float(rr), float(np.exp(np.log(rr) - z * se)), float(np.exp(np.log(rr) + z * se))


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    return stats.false_discovery_control(np.asarray(pvals, dtype=float), method="bh")


def load_table(wb: openpyxl.Workbook, num: int) -> tuple[list[str], list[list]]:
    ws = wb[f"Supplementary Table {num}"]
    rows = list(ws.iter_rows(values_only=True))
    header = [str(c).strip() if c is not None else "" for c in rows[2]]
    data = [list(r) for r in rows[3:] if any(v is not None for v in r)]
    return header, data


def run_audit(src_dir: Path, repo_dir: Path) -> None:
    print("=== 0. SOURCE FILE SHA-256 VERIFICATION ===")
    expected_hashes = {
        "PMC12221974.1.pdf": "a0eb78c4823c9357a60af8719f7a2616f7fb3b0ffabe51300dff3ab385344caf",
        "41586_2025_9025_MOESM1_ESM.pdf": "124754a59fedf9eff0b3ef52318c46bd94bd2b9bd3ab75aefad38dcb9b9cb6d2",
        "41586_2025_9025_MOESM2_ESM.pdf": "2c1d1c7258bbbc662bbf8eaed46c987cadced8c55e41623bd810de0c2381bf00",
        "41586_2025_9025_MOESM3_ESM.xlsx": "b56bb4a30669ae5f9bb5408d05de06d2a8035263de0de974d3a11dca4dd53bfa",
        "PMC12221974.1.xml": "4e47348cbe7f81f28081a9540900ce787b86705a461bf5ebf1dd24067ddb549b",
        "PMC11875255.1.xml": "41b82530a017cb28e1a53160e57d2acd6db108b869105db010a6e8fff1448409",
    }
    for fname, exp in expected_hashes.items():
        fp = src_dir / fname
        got = sha256_file(fp)
        assert got == exp, f"SHA-256 mismatch for {fname}: {got} != {exp}"
        print(f"  OK {fname}: {got}")

    # ------------------------------------------------------------------
    print("\n=== 1. SUPPLEMENTARY WORKBOOK (MOESM3) REBUILD ===")
    wb = openpyxl.load_workbook(src_dir / "41586_2025_9025_MOESM3_ESM.xlsx", read_only=True, data_only=True)
    t1_rows = list(wb["Supplementary Table 1"].iter_rows(values_only=True))
    countries = list(t1_rows[2][2:13])
    asr_crc = np.array(t1_rows[3][2:13], dtype=float)
    asr_colon = np.array(t1_rows[4][2:13], dtype=float)
    asr_rectum = np.array(t1_rows[5][2:13], dtype=float)
    total_all = int(t1_rows[6][13])
    mss_n = int(t1_rows[33][13])
    msi_n = int(t1_rows[34][13])
    other_n = sum(int(t1_rows[r][13]) for r in range(35, 42))
    assert total_all == 981 and mss_n == 802 and msi_n == 153 and other_n == 26
    for r in [6, *range(8, 42)]:
        assert sum(t1_rows[r][2:13]) == t1_rows[r][13], f"Row {r+1} sum mismatch"
    print(f"  Table 1 totals verified: all={total_all}, MSS={mss_n}, MSI={msi_n}, other={other_n}")
    print(f"  Sex: Female={t1_rows[8][13]}, Male={t1_rows[9][13]}")
    print(f"  Subsites: Prox={t1_rows[15][13]}, Dist={t1_rows[16][13]}, Rect={t1_rows[17][13]}, Unspec={t1_rows[18][13]}")

    # Table 27 included vs excluded
    t27_rows = [r for r in wb["Supplementary Table 27"].iter_rows(values_only=True) if any(v is not None for v in r)]
    t27_tot = next(r for r in t27_rows if r[0] == "Total")
    t27_med = next(r for r in t27_rows if r[1] == "Median (IQR)")
    t27_st_unk = [r for r in t27_rows if r[1] == "Unknown"][-1]
    print(f"  Table 27: Included={t27_tot[2]}, Excluded={t27_tot[4]}; "
          f"Median age={t27_med[2]} vs {t27_med[4]}; Unknown stage={t27_st_unk[2]} vs {t27_st_unk[4]}")

    # MSS high-prevalence (>70%) signatures across Tables 11-15
    high_prev = []
    mss_tables = {}
    for j in range(11, 16):
        hdr, data = load_table(wb, j)
        samples = [r[0] for r in data]
        assert len(samples) == len(set(samples))
        mat = {hdr[c]: np.array([float(r[c]) for r in data]) for c in range(1, len(hdr))}
        mss_tables[j] = (samples, mat)
        for sig, vals in mat.items():
            prev = float(np.mean(vals > 0))
            if prev > 0.7:
                high_prev.append(sig)
                med = float(np.median(vals))
                print(f"  High-prev (>70%) T{j} {sig:6s}: n={len(vals)}, pos={int(np.sum(vals>0))} ({prev:.4f}), "
                      f"median={med:.1f}, >med={int(np.sum(vals>med))}, ==med={int(np.sum(vals==med))}")
    assert high_prev == ["SBS1", "SBS5", "SBS18", "ID1", "ID2", "ID14", "CN2"]
    print(f"  High-prevalence (>70%) MSS signatures ({len(high_prev)}): {high_prev}")

    # SBS88 x ID18 contingency table joined by sample ID
    s11_ids, s11_mat = mss_tables[11]
    s12_ids, s12_mat = mss_tables[12]
    id18_by_sample = dict(zip(s12_ids, s12_mat["ID18"]))
    sbs88_pos = s11_mat["SBS88"] > 0
    id18_pos = np.array([id18_by_sample[s] > 0 for s in s11_ids])
    ct = [[int(np.sum(sbs88_pos & id18_pos)), int(np.sum(sbs88_pos & ~id18_pos))],
          [int(np.sum(~sbs88_pos & id18_pos)), int(np.sum(~sbs88_pos & ~id18_pos))]]
    assert ct == [[93, 16], [60, 633]]
    fp_co = stats.fisher_exact(ct).pvalue
    print(f"  SBS88 x ID18 MSS join: {ct}, union={int(np.sum(sbs88_pos | id18_pos))}, Fisher P={fp_co:.6e}")

    # Verify all 3,912 BH q-values across 22 regression tables
    bh_tables = [16, 17, 18, 19, 22, 23, 24, 25, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 56, 57]
    total_bh_rows = 0
    max_bh_err = 0.0
    for j in bh_tables:
        hdr, data = load_table(wb, j)
        p_idx = hdr.index("p-value")
        q_idx = hdr.index("q-value")
        groups: dict[str, list[int]] = {}
        for idx, row in enumerate(data):
            if "Signature" in hdr:
                sig = str(row[hdr.index("Signature")])
                m = re.match(r"^([A-Z]+)", sig)
                g = m.group(1) if m else ""
                if j == 18:
                    g += "|" + str(row[hdr.index("Tumor subsite")])
            elif j in (56, 57):
                g = str(row[hdr.index("Analysis")])
            else:
                g = "all"
            groups.setdefault(g, []).append(idx)
        for idxs in groups.values():
            ps = np.array([float(data[i][p_idx]) for i in idxs])
            qs = np.array([float(data[i][q_idx]) for i in idxs])
            err = float(np.max(np.abs(bh_adjust(ps) - qs)))
            max_bh_err = max(max_bh_err, err)
        total_bh_rows += len(data)
    assert total_bh_rows == 3912 and max_bh_err < 1e-12
    print(f"  BH q-values verified: {total_bh_rows} rows across {len(bh_tables)} tables, max abs err={max_bh_err:.3e}")

    # Table 17 (ASR CRC) & Table 18 (Colon/Rectum) significant rows
    h17, d17 = load_table(wb, 17)
    sig17 = [(r[0], float(r[1]), float(r[2]), float(r[3])) for r in d17 if float(r[3]) < 0.05]
    print(f"  Table 17 significant rows (q<0.05): {[(s, round(b, 4), round(q, 5)) for s, b, p, q in sig17]}")
    between_0_1 = [s for s, b, p, q in sig17 if 0 < b < 1]
    print(f"  Table 17 significant rows with 0 < beta < 1: {between_0_1}")

    # Table 19 & Table 20 key signatures
    h19, d19 = load_table(wb, 19)
    t19_map = {r[0]: (float(r[1]), float(r[2]), float(r[3]), r[4]) for r in d19}
    h20, d20 = load_table(wb, 20)
    t20_p = np.array([float(r[1]) for r in d20])
    t20_pool_q = bh_adjust(t20_p)
    t20_type_q = np.zeros_like(t20_p)
    by_type: dict[str, list[int]] = {}
    for idx, r in enumerate(d20):
        by_type.setdefault(re.match(r"^([A-Z]+)", str(r[0])).group(1), []).append(idx)
    for idxs in by_type.values():
        t20_type_q[idxs] = bh_adjust(t20_p[idxs])
    t20_map = {d20[i][0]: (float(t20_p[i]), float(t20_type_q[i]), float(t20_pool_q[i])) for i in range(len(d20))}
    print(f"  Table 20 (n={len(d20)}): nominal<0.05={int(np.sum(t20_p<0.05))}, "
          f"BH_by_type<0.05={int(np.sum(t20_type_q<0.05))}, BH_pooled<0.05={int(np.sum(t20_pool_q<0.05))}")
    fig3c_counts = {
        "SBS88": [9, 16, 27, 28, 29],
        "ID18": [13, 27, 28, 46, 39],
        "SBS89": [1, 2, 2, 2, 2],
        "ID14": [26, 68, 123, 242, 245],
        "SBS_M": [5, 11, 18, 16, 21],
    }
    for sig in ["SBS88", "ID18", "ID14", "SBS89", "ID2", "SBS_M"]:
        or19, p19, q19, mod19 = t19_map[sig]
        pt20, qt20, qp20 = t20_map[sig]
        extra = ""
        if sig in fig3c_counts:
            vec = fig3c_counts[sig]
            a, b = sum(vec[:2]), sum(vec[2:])
            rr, lo, hi = katz_rr_ci(a, 97, b, 705)
            crude_or = (a * (705 - b)) / ((97 - a) * b)
            extra = f" | {a}/97 vs {b}/705: PR={rr:.4f} (95%CI {lo:.2f}-{hi:.2f}), crudeOR={crude_or:.4f}"
        print(f"  {sig:6s}: T19 OR={or19:.6f} (1/OR={1/or19:.4f}), p={p19:.4g}, q={q19:.4g} | "
              f"T20 p={pt20:.4g}, q_type={qt20:.4g}, q_pool={qp20:.4g}{extra}")

    # Clock-like MSI/MSS ID2, ID1, SBS1, SBS5
    _, msi11 = load_table(wb, 37)
    h37, _ = load_table(wb, 37)
    _, msi12 = load_table(wb, 38)
    h38, _ = load_table(wb, 38)
    msi_map = {
        11: {h37[c]: np.array([float(r[c]) for r in msi11]) for c in range(1, len(h37))},
        12: {h38[c]: np.array([float(r[c]) for r in msi12]) for c in range(1, len(h38))},
    }
    for j, sig in [(12, "ID2"), (12, "ID1"), (11, "SBS1"), (11, "SBS5")]:
        a = mss_tables[j][1][sig]
        b = msi_map[j][sig]
        mwu_p = stats.mannwhitneyu(a, b, method="asymptotic", use_continuity=True).pvalue
        print(f"  MSI/MSS {sig:4s}: mean_ratio={b.mean()/a.mean():.4f}, "
              f"median_ratio={np.median(b)/np.median(a):.4f} ({np.median(b):.1f}/{np.median(a):.1f}), MWU p={mwu_p:.4e}")

    # Hotspots (T23, T50, T54) & BRAF sensitivity
    for j in (23, 50, 54):
        hdr, data = load_table(wb, j)
        cnts = [int(r[1]) for r in data]
        print(f"  Hotspots T{j}: n={len(cnts)}, min={min(cnts)}, count_eq_10={sum(c==10 for c in cnts)}")
    _, d54 = load_table(wb, 54)
    braf_i = [i for i, r in enumerate(d54) if r[0] == "BRAF_c.1799T>A"][0]
    p54 = np.array([float(r[3]) for r in d54])
    print(f"  T54 BRAF_c.1799T>A q: orig={bh_adjust(p54)[braf_i]:.6f}, "
          f"+3x1={bh_adjust(np.r_[p54, [1,1,1]])[braf_i]:.6f}, "
          f"+1x0.001={bh_adjust(np.r_[p54, [0.001]])[braf_i]:.6f}")

    # Driver counts, ddPCR, CHORD, Germline, Fig 5e-f fractions
    _, d21 = load_table(wb, 21)
    _, d42 = load_table(wb, 42)
    _, d28 = load_table(wb, 28)
    _, d4 = load_table(wb, 4)
    _, d55 = load_table(wb, 55)
    t21_genes = [str(r[0]) for r in d21]
    ddpcr_cnt = Counter(str(r[1]).split()[0] for r in d28)
    chord_cnt = Counter(str(r[4]) for r in d4)
    germ_genes = len({str(r[2]) for r in d55})
    print(f"  Driver tables: T21(MSS)={len(d21)} genes, T42(MSI)={len(d42)} genes")
    print(f"  T28 ddPCR={dict(ddpcr_cnt)}, T4 CHORD={dict(chord_cnt)}, T55 germline={len(d55)} rows in {germ_genes} genes")
    print(f"  Fig 5e-f fractions: APC IDs=21/83 ({21/83:.4f}), APC all=35/226 ({35/226:.4f}), "
          f"all drivers=62/743 ({62/743:.4f})")

    # ------------------------------------------------------------------
    print("\n=== 2. PDF VECTOR AUDIT (FIG 3d, 3e, 4c, 4a, 2e-f, 5a) ===")
    doc = fitz.open(src_dir / "PMC12221974.1.pdf")

    def extract_circles(page_idx: int, min_h: float, max_h: float) -> list[tuple[float, float]]:
        pts = []
        for r in doc[page_idx].get_drawings():
            if r["type"] == "fs" and r["items"][0][0] == "c" and min_h < r["rect"].height < max_h:
                x0, y0, x1, y1 = r["rect"]
                pts.append(((x0 + x1) / 2.0, (y0 + y1) / 2.0))
        return pts

    p6_pts = extract_circles(5, 2.30, 2.40)
    a3d = np.array([(x, y) for x, y in p6_pts if y < 500])
    raw3d = 100.0 - (a3d[:, 1] - 382.650) * 25.0 / 26.509
    err3d = float(np.max(np.abs(np.rint(raw3d) - raw3d)))
    age3d = np.rint(raw3d).astype(int)
    pos3d = age3d[a3d[:, 0] < 494]
    neg3d = age3d[a3d[:, 0] >= 494]
    assert len(pos3d) == 169 and len(neg3d) == 633 and err3d < 0.005
    print(f"  Fig 3d: n=({len(pos3d)},{len(neg3d)}), max_err={err3d:.5f} yr, medians=({np.median(pos3d):.1f},{np.median(neg3d):.1f})")

    a3e = np.array([(x, y) for x, y in p6_pts if y > 500])
    raw3e = 100.0 - (a3e[:, 1] - 548.103) * 25.0 / 25.907
    err3e = float(np.max(np.abs(np.rint(raw3e) - raw3e)))
    age3e = np.rint(raw3e).astype(int)
    b3e = np.digitize(a3e[:, 0], [443, 469, 493, 519, 544])
    g3e = [age3e[b3e == i] for i in range(6)]
    assert [len(g) for g in g3e] == [17, 172, 61, 237, 91, 224]
    assert Counter(pos3d) == Counter(np.concatenate(g3e[0::2]))
    assert Counter(neg3d) == Counter(np.concatenate(g3e[1::2]))
    print(f"  Fig 3e: n={[len(g) for g in g3e]}, max_err={err3e:.5f} yr, exact multiset match=True")
    for sname, sp, sn in zip(["Proximal", "Distal", "Rectum"], g3e[0::2], g3e[1::2]):
        mwu = stats.mannwhitneyu(sp, sn, alternative="two-sided").pvalue
        print(f"    {sname:8s}: mean_diff={sp.mean()-sn.mean():.3f} yr, unadjusted MWU p={mwu:.6g}")

    p8_pts = np.array(extract_circles(7, 2.30, 2.40))
    raw4c = 100.0 - (p8_pts[:, 1] - 241.300) * 25.0 / 30.357
    err4c = float(np.max(np.abs(np.rint(raw4c) - raw4c)))
    age4c = np.rint(raw4c).astype(int)
    b4c = np.digitize(p8_pts[:, 0], [261, 293, 328])
    g4c = [age4c[b4c == i] for i in range(4)]
    assert [len(g) for g in g4c] == [549, 82, 148, 21]
    assert Counter(pos3d) == Counter(np.concatenate(g4c[2:]))
    missing_neg = Counter(neg3d) - Counter(np.concatenate(g4c[:2]))
    assert sum(missing_neg.values()) == 2
    pks_fisher = stats.fisher_exact([[21, 148], [82, 549]]).pvalue
    u40_pks_pos = int(np.sum(g4c[3] < 40))
    u40_pks_all = int(np.sum(g4c[1] < 40) + np.sum(g4c[3] < 40))
    print(f"  Fig 4c: n={[len(g) for g in g4c]}, max_err={err4c:.5f} yr, missing_from_neg={dict(missing_neg)}, "
          f"pks Fisher p={pks_fisher:.4f}, <40 pks+={u40_pks_pos}/14 gen+ ({u40_pks_all}/27 all)")

    # Combined age ratios
    for label, cond_lo, cond_hi in [
        ("<40 vs >=70", lambda x: x < 40, lambda x: x >= 70),
        ("<40 vs >70 ", lambda x: x < 40, lambda x: x > 70),
        ("<50 vs >=50", lambda x: x < 50, lambda x: x >= 50),
        ("<50 vs >50 ", lambda x: x < 50, lambda x: x > 50),
    ]:
        a, n_lo = int(np.sum(cond_lo(pos3d))), int(np.sum(cond_lo(pos3d)) + np.sum(cond_lo(neg3d)))
        b, n_hi = int(np.sum(cond_hi(pos3d))), int(np.sum(cond_hi(pos3d)) + np.sum(cond_hi(neg3d)))
        rr, lo, hi = katz_rr_ci(a, n_lo, b, n_hi)
        fp = stats.fisher_exact([[a, n_lo - a], [b, n_hi - b]]).pvalue
        print(f"  Combined {label}: {a}/{n_lo} ({100*a/n_lo:.2f}%) vs {b}/{n_hi} ({100*b/n_hi:.2f}%) -> "
              f"PR={rr:.4f} (95%CI {lo:.2f}-{hi:.2f}), abs_gap={100*(a/n_lo-b/n_hi):.2f}pp, Fisher p={fp:.4e}")
    print(f"  Boundary ages: age 70 has {int(np.sum(pos3d==70))}/{int(np.sum(pos3d==70)+np.sum(neg3d==70))}; "
          f"age 50 has {int(np.sum(pos3d==50))}/{int(np.sum(pos3d==50)+np.sum(neg3d==50))}")

    # Fig 3c under 40 vs 70+ component ratios & saturated-logit linear contrast
    union_5 = np.histogram(pos3d, [0, 40, 50, 60, 70, 101])[0]
    nn_5 = np.histogram(np.r_[pos3d, neg3d], [0, 40, 50, 60, 70, 101])[0]
    sbs_5 = np.array(fig3c_counts["SBS88"])
    id_5 = np.array(fig3c_counts["ID18"])
    both_5 = sbs_5 + id_5 - union_5
    assert list(both_5) == [8, 14, 24, 24, 23] and int(both_5.sum()) == 93
    for lbl, vec in [("SBS88", sbs_5), ("ID18", id_5), ("either", union_5), ("both", both_5)]:
        print(f"  <40 vs 70+ {lbl:6s}: ({vec[0]}/{nn_5[0]})/({vec[-1]}/{nn_5[-1]}) = {(vec[0]/nn_5[0])/(vec[-1]/nn_5[-1]):.4f}")

    # Fig 4a timing dots
    p8_small = extract_circles(7, 0.0, 2.0)
    assert len(p8_small) == 4889
    for lbl, right, cent, step, unit, origin, col in [
        ("SBS88", False, 77.2, 17.78, 55.897, 128.432, 2),
        ("ID18", True, 355.5, 20.93, 82.923, 120.218, 1),
    ]:
        arr = np.array([(x, y) for x, y in p8_small if (x > 320) == right])
        grps = np.rint((arr[:, 0] - cent) / step).astype(int)
        vals = 1.0 + (origin - arr[grps == col, 1]) / unit
        n_lt = int(np.sum(vals < 1.0))
        sp = stats.binomtest(n_lt, len(vals)).pvalue
        print(f"  Fig 4a {lbl:5s}: n={len(vals)}, <1={n_lt}, >1={len(vals)-n_lt}, median={np.median(vals):.5f}, sign p={sp:.4e}")

    # Fig 2e-f 11-country regressions + LOO + site-split control
    d4 = doc[3].get_drawings()
    ys = [[(546.0053, 475.8375, 300), (639.2300, 573.7869, 60)],
          [(542.7954, 501.4980, 200), (635.8770, 594.9877, 40)],
          [(551.3276, 485.9797, 400), (637.3142, 590.6200, 75)]]
    n_mss_country = np.array(t1_rows[33][2:13], dtype=int)
    rec_means = []
    for col, (title, x0, x1, xx) in enumerate([("CRC", 60, 220, asr_crc), ("Colon", 254, 404, asr_colon), ("Rectum", 416, 562, asr_rectum)]):
        panel_out = []
        for i, (sname, (ylo, yhi)) in enumerate(zip(["SBS88", "ID18"], [(474, 551), (569, 645)])):
            coords = []
            for r in d4:
                if r["type"] == "fs" and r["items"][0][0] == "c":
                    ax0, ay0, ax1, ay1 = r["rect"]
                    cx, cy = (ax0 + ax1) / 2.0, (ay0 + ay1) / 2.0
                    if x0 < cx < x1 and ylo < cy < yhi:
                        coords.append((cx, cy))
            assert len(coords) == 11
            x, y = np.array(sorted(coords)).T
            order = xx.argsort().argsort()
            x, y = x[order], y[order]
            y0, y1, val = ys[col][i]
            means = (y0 - y) * val / (y0 - y1)
            panel_out.append(means)
            fit = stats.linregress(xx, means)
            loo_sig = sum(stats.linregress(np.delete(xx, k), np.delete(means, k)).pvalue < 0.05 for k in range(11))
            print(f"  Fig 2 {title:6s} {sname:5s}: slope={fit.slope:.4f}, p={fit.pvalue:.5g}, LOO p<0.05={loo_sig}/11")
        rec_means.append(np.array(panel_out))
    site_colon = []
    for i, tot in enumerate(n_mss_country):
        diffs = [float(np.max(np.abs((j * rec_means[1][:, i] + (tot - j) * rec_means[2][:, i]) / tot - rec_means[0][:, i]))) for j in range(1, tot)]
        assert min(diffs) < 0.01
        site_colon.append(1 + int(np.argmin(diffs)))
    assert sum(site_colon) == 487 and sum(n_mss_country) - sum(site_colon) == 315
    print(f"  Fig 2e-f cross-panel site split: colon={sum(site_colon)}, rectum={sum(n_mss_country)-sum(site_colon)}")

    # Fig 5a caption vs Table 21 & TCFL2 typo
    p9_txt = doc[8].get_text()
    full_txt = "\n".join(p.get_text() for p in doc)
    assert "48 detected driver genes" in p9_txt
    assert all(g in p9_txt for g in t21_genes) and len(t21_genes) == 46
    assert "TCFL2" in full_txt
    print(f"  Fig 5a check: caption says '48 detected driver genes' while Table 21 & Fig 5a have {len(t21_genes)} genes; "
          f"prose typo 'TCFL2' found={('TCFL2' in full_txt)}")

    # ------------------------------------------------------------------
    print("\n=== 3. STATIC AUDIT OF ALL 54 MUTOGRAPHS_CRC SCRIPTS (NO EXECUTION) ===")
    scripts = sorted(p for p in repo_dir.rglob("*") if p.suffix in (".R", ".py") and ".git" not in p.parts)
    assert len(scripts) == 54
    print(f"  Total R/Python scripts scanned: {len(scripts)}")

    # 3a. Hotspot > 10 strict filter (7 scripts)
    hs_hits = []
    for p in scripts:
        lines = p.read_text(encoding="utf-8-sig", errors="replace").splitlines()
        for i, ln in enumerate(lines, 1):
            if "rec_muts_to_consider = names(colSums" in ln and "> threshold_rec_muts" in ln:
                hs_hits.append((p.relative_to(repo_dir).as_posix(), i))
    assert len(hs_hits) == 7
    print(f"  Strict '> threshold_rec_muts' (10) scripts ({len(hs_hits)}): {hs_hits}")

    # 3b. SF7 / SF8 ancestry swap
    for n, expected_mode in [(7, "PCs"), (8, "ancestry")]:
        for panel in ("a", "b", "c-e"):
            fp, = list(repo_dir.glob(f"SF{n}{panel}_*.R"))
            txt = fp.read_text(encoding="utf-8-sig")
            rhs_lines = [ln.strip() for ln in txt.splitlines() if not ln.lstrip().startswith("#") and "~" in ln and ("lm(" in ln or "glm" in ln or "logistf" in ln)]
            uses_pcs = any("PC1" in ln for ln in rhs_lines)
            uses_anc = any(re.search(r"\bancestry\b", ln) for ln in rhs_lines)
            actual = "PCs" if uses_pcs and not uses_anc else "ancestry"
            print(f"  SF{n}{panel} ({fp.name}): expected={expected_mode}, actual={actual}, match={actual==expected_mode}")

    # 3c. Clock-like MSI mean vs median
    clk_lines = (repo_dir / "Supplementary_Note" / "Stats_enrichment_clock-like_MSI.R").read_text(encoding="utf-8-sig").splitlines()
    assert "mean(" in clk_lines[23] and "mean(" in clk_lines[24]
    print(f"  Clock-like script L24-25 use mean(): {clk_lines[23].strip()} / {clk_lines[24].strip()}")

    # 3d. NEW MISSED FINDING: 2d_Volcano_ASR.R OR > 1 on linear regression beta slope
    asr_lines = (repo_dir / "2d_Volcano_ASR.R").read_text(encoding="utf-8-sig").splitlines()
    lm_i = next(i for i, l in enumerate(asr_lines, 1) if "stats::lm" in l)
    or_i = next(i for i, l in enumerate(asr_lines, 1) if "ifelse(OR>1" in l)
    print(f"  [MISSED] 2d_Volcano_ASR.R L{lm_i}={asr_lines[lm_i-1].strip()} | L{or_i}={asr_lines[or_i-1].strip()} (beta threshold bug)")

    # 3e. NEW MISSED FINDING: SF6/SF7/SF8 hardcoded n=97/n=705 & SF6 missing ethnicity not filtered from dfplot
    for fn in ("SF6a_ethnicity_Fig1d.R", "SF7a_ancestry_PCs_Fig1d.R", "SF8a_ancestry_labels_Fig1d.R"):
        txt = (repo_dir / fn).read_text(encoding="utf-8-sig")
        has_hardcoded = "'0-49 (n=97)'" in txt and "'50+ (n=705)'" in txt
        has_filter_na = "filter(!is.na(" in txt
        print(f"  [MISSED] {fn}: hardcoded_n97_705={has_hardcoded}, filters_NA_before_plot={has_filter_na}")
    sf6c_txt = (repo_dir / "SF6c-e_ethnicity_Fig3c-e.R").read_text(encoding="utf-8-sig")
    sets_na = "ethnicity=='Missing'] = NA" in sf6c_txt
    filters_na = "filter(!is.na(ethnicity))" in sf6c_txt
    print(f"  [MISSED] SF6c-e_ethnicity_Fig3c-e.R: sets Missing->NA={sets_na}, filters_NA_ethnicity_before_dfplot={filters_na}")

    # ------------------------------------------------------------------
    print("\n=== 4. EXTERNAL SOURCES & PREPRINT CHECK ===")
    for label, fname, needle in [
        ("Preprint PMC11875255 (5.8)", "PMC11875255.1.xml", "5.8"),
        ("UC San Diego release (3.3 / after 70)", "ucsd.html", "3.3 times more common"),
        ("Shiba et al. PMID 42576026 (44.8%)", "shiba.xml", "44.8%"),
    ]:
        fp = src_dir / fname
        if fp.exists():
            txt = fp.read_text(encoding="utf-8", errors="replace")
            print(f"  {label}: found={needle in txt}")
    hs_pdf = src_dir / "hamasoor.pdf"
    if hs_pdf.exists():
        hs_p17 = fitz.open(hs_pdf)[16].get_text()
        print(f"  Hama Soor p.17 (2.5 / 4 / 3.3 / >70): found={('2.5' in hs_p17 and '4' in hs_p17 and '3.3' in hs_p17 and '>70' in hs_p17)}")

    print("\nALL INDEPENDENT CHECKS PASSED.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", required=True, type=Path, help="Directory with public study PDFs/XLSX/XMLs")
    ap.add_argument("--repo", required=True, type=Path, help="Directory with pinned Mutographs_CRC checkout")
    args = ap.parse_args()
    run_audit(args.sources, args.repo)


if __name__ == "__main__":
    main()
