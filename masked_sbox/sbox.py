"""Masked and unmasked tower-field AES S-box (report Sections 4.3 to 4.5).

Notation: a value a is carried as (at, ma) with at = a + ma ("a tilde") and mask ma.
All functions take a backend `c` (see backends.py) as first argument.
"""
# The six fresh masks of one S-box evaluation, 18 random bits (report Figure 1):
# r1, r2, r3 in GF(2^4) and r4, r5, r6 in GF(2^2).
FRESH_MASKS = {"r1": 4, "r2": 4, "r3": 4, "r4": 2, "r5": 2, "r6": 2}


def masked_mul(c, mul, width, at, ma, bt, mb, mc, unsafe=False):
    """Masked product, report Eq. (34):  a*b + mc = mc + at*bt + at*mb + ma*bt + ma*mb.

    The fresh mask mc is added FIRST, so every partial sum is masked by mc.
    unsafe=True adds mc LAST instead (negative control for the leakage test): then the
    partial sums at*bt + at*mb = at*b, ..., up to the unmasked a*b, are computed.
    """
    p1, p2, p3, p4 = mul(at, bt), mul(at, mb), mul(ma, bt), mul(ma, mb)
    if unsafe:
        s = c.add(p1, p2, width)
        s = c.add(s, p3, width)
        s = c.add(s, p4, width)
        return c.add(s, mc, width)
    s = c.add(mc, p1, width)
    s = c.add(s, p2, width)
    s = c.add(s, p3, width)
    return c.add(s, p4, width)


def masked_inv16(c, dt, md, r):
    """Masked inversion in GF(2^4): (d + md, md) -> (d^-1 + md', md'), with md' = (r5, r6)."""
    dht, dlt, mdh, mdl = dt >> 2, dt & 3, md >> 2, md & 3
    # norm e = q0*dh^2 + dh*dl + dl^2  (one masked product, fresh mask r4)
    prod = masked_mul(c, c.mul4, 2, dht, mdh, dlt, mdl, r["r4"])
    et = c.add(c.add(c.cq0(c.sq4(dht)), c.sq4(dlt), 2), prod, 2)
    me = c.add(c.add(c.cq0(c.sq4(mdh)), c.sq4(mdl), 2), r["r4"], 2)
    # e' = e^-1 = e^2 in GF(2^2): linear, so the mask is just squared
    ept, mep = c.sq4(et), c.sq4(me)
    # d'_h = dh*e', d'_l = (dh + dl)*e'  (fresh masks r5, r6)
    dph = masked_mul(c, c.mul4, 2, dht, mdh, ept, mep, r["r5"])
    dpl = masked_mul(c, c.mul4, 2, c.add(dht, dlt, 2), c.add(mdh, mdl, 2), ept, mep, r["r6"])
    return (dph << 2) | dpl, (r["r5"] << 2) | r["r6"]


def masked_inv256(c, at, ma, r, unsafe=False):
    """Masked inversion in GF(2^8) (tower basis): (a + ma, ma) -> (a^-1 + my, my), my = (r2, r3)."""
    aht, alt, mh, ml = at >> 4, at & 15, ma >> 4, ma & 15
    # norm d = p0*ah^2 + ah*al + al^2  (one masked product, fresh mask r1)
    prod = masked_mul(c, c.mul16, 4, aht, mh, alt, ml, r["r1"], unsafe)
    dt = c.add(c.add(c.cp0(c.sq16(aht)), c.sq16(alt), 4), prod, 4)
    md = c.add(c.add(c.cp0(c.sq16(mh)), c.sq16(ml), 4), r["r1"], 4)
    # d' = d^-1 in GF(2^4)
    dpt, mdp = masked_inv16(c, dt, md, r)
    # a'_h = ah*d', a'_l = (ah + al)*d'  (fresh masks r2, r3)
    aph = masked_mul(c, c.mul16, 4, aht, mh, dpt, mdp, r["r2"])
    apl = masked_mul(c, c.mul16, 4, c.add(aht, alt, 4), c.add(mh, ml, 4), dpt, mdp, r["r3"])
    return (aph << 4) | apl, (r["r2"] << 4) | r["r3"]


def masked_sbox(c, D, M, r, unsafe=False):
    """Masked S-box (report Section 4.5): (D, M) with D = s + M  ->  (D', M') with D' + M' = S(s).

    Data lane and mask lane are processed separately; D + M is never computed.
    """
    tD, tM = c.linear8("T", D), c.linear8("T", M)
    yt, my = masked_inv256(c, tD, tM, r, unsafe)
    Dp = c.add_constant(c.linear8("L", c.linear8("Tinv", yt)))   # constant on the data lane only
    Mp = c.linear8("L", c.linear8("Tinv", my))
    return Dp, Mp


def unmasked_tower_sbox(c, s):
    """Unmasked tower S-box with the same arithmetic: the baseline of report Section 6."""
    t = c.linear8("T", s)
    ah, al = t >> 4, t & 15
    d = c.add(c.add(c.cp0(c.sq16(ah)), c.sq16(al), 4), c.mul16(ah, al), 4)
    dh, dl = d >> 2, d & 3
    e = c.add(c.add(c.cq0(c.sq4(dh)), c.sq4(dl), 2), c.mul4(dh, dl), 2)
    ep = c.sq4(e)
    dp = (c.mul4(dh, ep) << 2) | c.mul4(c.add(dh, dl, 2), ep)
    y = (c.mul16(ah, dp) << 4) | c.mul16(c.add(ah, al, 4), dp)
    return c.add_constant(c.linear8("L", c.linear8("Tinv", y)))
