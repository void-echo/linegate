"""Human cell-line identity by log-likelihood ratio against reference genotypes.

Read model (per site, effective depth capped at D = 10 by proportional scaling):
  hom-ref P = (1 - e)^r e^a, hom-alt P = e^r (1 - e)^a,
  het     P = 0.6 * 0.5^d + 0.2 * 0.9^r * 0.1^a + 0.2 * 0.1^r * 0.9^a,
  null    = Hardy-Weinberg mixture under 1000 Genomes global allele frequency; e = 0.01.
Site LLR = clip(ln P(data | g_claim) - ln P(data | null), -5, +5).
Total LLR sums over sites with a genotype call and depth >= 1.
"""
import numpy as np

from .qc import assess_het_qc, assess_transition_skew, assess_transition_skew_from_mask

EPS = 0.01
DCAP = 10
CLIP = 5.0
MIN_SITES = 500
TN, TP, MS = -20.0, 20.0, MIN_SITES
PS = 0.2  # per-site metric: >= +0.2 consistent, <= -0.2 rejected


def site_ll(r, a):
    d = r + a
    s = np.where(d > DCAP, DCAP / np.maximum(d, 1), 1.0)
    # The binomial coefficient for real counts is common to all states and cancels.
    r2 = r * s
    a2 = a * s
    d2 = r2 + a2
    l1e, le = np.log(1 - EPS), np.log(EPS)
    ll0 = r2 * l1e + a2 * le
    ll2 = r2 * le + a2 * l1e
    ll1 = np.log(0.6 * 0.5 ** d2 + 0.2 * 0.9 ** r2 * 0.1 ** a2 + 0.2 * 0.1 ** r2 * 0.9 ** a2)
    return np.stack([ll0, ll1, ll2])


def null_ll(L, af):
    p = af
    w = np.stack([(1 - p) ** 2, 2 * p * (1 - p), p ** 2])
    m = L.max(0)
    return m + np.log((w * np.exp(L - m)).sum(0))


def score_one(counts, reference):
    idx, r, a = counts.idx, counts.r, counts.a
    G, AF, RS = reference.G, reference.panel.af, reference.ids
    keep = (r + a) >= 1
    idx, r, a = idx[keep], r[keep], a[keep]
    L = site_ll(r, a)
    ln = null_ll(L, AF[idx])
    g = np.asarray(G[:, idx])  # refs x sites
    out_llr = np.zeros(len(RS))
    out_n = np.zeros(len(RS), int)
    for gi in (0, 1, 2):
        m = g == gi
        v = np.clip(L[gi] - ln, -CLIP, CLIP)
        out_llr += (m * v[None, :]).sum(1)
        out_n += m.sum(1)
    return out_llr, out_n, int(len(idx))


def score_claim(counts, reference, claim, include_scores=True, alleles=None, strict_mask=None):
    llr, n_sites, n_cov = score_one(counts, reference)
    scores = {q: {"llr": float(l), "n_sites": int(n)} for q, l, n in zip(reference.ids, llr, n_sites)}
    het_qc = assess_het_qc(counts.idx, counts.r, counts.a, reference.panel.af)
    decisions = call_scores(scores, reference, claim)
    out = {
        "sample_id": counts.sample_id,
        "claim": claim,
        "assembly": counts.assembly or reference.panel.assembly,
        "n_cov": n_cov,
        **het_qc,
        "mouse_fraction": counts.mouse_fraction,
        "species_flag": counts.species_flag,
        **decisions,
    }
    ref_bases = alt_bases = None
    if alleles is not None:
        ref_bases, alt_bases = alleles
    elif reference.panel.ref is not None and reference.panel.alt is not None:
        ref_bases, alt_bases = reference.panel.ref, reference.panel.alt

    if claim not in reference.usable:
        out["base_conversion_warning"] = None
        out["transition_skew_abs"] = None
        out["transition_skew_status"] = "no_reference"
    elif ref_bases is not None and alt_bases is not None:
        if strict_mask is not None:
            ts = assess_transition_skew_from_mask(counts, strict_mask, ref_bases, alt_bases)
        else:
            row_idx = reference.ids.index(claim)
            claimed_gt = np.asarray(reference.G[row_idx, counts.idx])
            ts = assess_transition_skew(counts.idx, counts.r, counts.a, claimed_gt, ref_bases, alt_bases)
        out["base_conversion_warning"] = ts["base_conversion_warning"]
        out["transition_skew_abs"] = ts["transition_skew_abs"]
        out["transition_skew_status"] = ts["transition_skew_status"]
        out["transition_skew"] = ts
    else:
        out["base_conversion_warning"] = None
        out["transition_skew_abs"] = None
        out["transition_skew_status"] = "alleles_not_provided"

    if include_scores:
        out["scores"] = scores
    return out


def call_scores(scores, reference, claim):
    """Apply calibrated run-level identity decisions to an ordered set of reference scores."""
    sc = {q: s["llr"] for q, s in scores.items() if q in reference.usable and s["n_sites"] >= MS}
    b = max(sc, key=sc.get, default=None)
    o = {"best_ref": b, "best": reference.names.get(b), "llr_best": sc.get(b)}
    if claim not in reference.usable:
        o["call"] = o["call_ps"] = "no_reference"
        return o

    GOF, NM = reference.groups, reference.names
    oth = {q: v for q, v in sc.items() if GOF[q] != GOF[claim]}
    b2 = max(oth, key=oth.get, default=None)
    n, l = scores[claim]["n_sites"], scores[claim]["llr"]
    ps = l / max(n, 1)
    o.update({
        "n_claimed": int(n),
        "llr_claimed": float(l),
        "llr_claimed_per_site": float(ps),
        "best_other_ref": b2,
        "best_other": NM.get(b2),
        "llr_best_other": oth.get(b2),
        "best_is_claimed_group": int(GOF[b] == GOF[claim]) if b is not None else None,
    })
    ident = NM[b2] if b2 is not None and oth[b2] >= TP else "not_in_reference_set"
    ident_ref = b2 if b2 is not None and oth[b2] >= TP else ""
    if n < MS:
        o["call"] = o["call_ps"] = "undeterminable"
    else:
        o["call"] = "consistent" if l >= TP else ("rejected" if l <= TN else "grey")
        o["call_ps"] = "consistent" if ps >= PS else ("rejected" if ps <= -PS else "weak")
        if o["call"] == "rejected" or o["call_ps"] == "rejected":
            o["identity"] = ident
            o["identity_ref"] = ident_ref
    return o
