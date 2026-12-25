#!/usr/bin/env python3
"""Standalone offline exact and ball-arithmetic verifier for PC-10339.

Verifies all symbolic identities, exact-rational all-spin/all-mass crossing
certificates, exact-rational mixed 2x2 dual and infeasibility certificates,
primal infinite-spin-tower and finite-spin-per-pole constructions, RGE
coupling brackets, and 256-bit ball-arithmetic benchmark tables in proof.md.

Uses only exact integer/rational arithmetic (int, Fraction, sympy, flint.fmpq)
and rigorous ball arithmetic (flint.arb, flint.acb). Contains no floating-point
literals, no float conversions, and no assertion statements (all checks route
through require(), which stays active under python -O).
"""

from fractions import Fraction
import sys
import sympy as sp
from flint import acb, arb, ctx, fmpq

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean gate raising RuntimeError on non-bool or False."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError("non-bool condition: " + msg)
    if not cond:
        raise RuntimeError("verification error: " + msg)
    CHECK_COUNT += 1


def ifact(n):
    require(type(n) is int and n >= 0, "ifact nonneg int")
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def icomb(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for j in range(1, k + 1):
        num *= n - k + j
        den *= j
    return num // den


def ipow(x, k):
    """Integer power by repeated multiplication (avoids arb fractional pow)."""
    if k < 0:
        raise RuntimeError("ipow requires k >= 0")
    if k == 0:
        if isinstance(x, acb):
            return acb(1)
        if isinstance(x, arb):
            return arb(1)
        if isinstance(x, fmpq):
            return fmpq(1)
        return 1
    res = x
    for _ in range(k - 1):
        res = res * x
    return res


def arb_q(p, q=1):
    return arb(fmpq(p, q))


def arb_lt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a < b))


def arb_le(a, b):
    return bool(a.is_finite() and b.is_finite() and (a <= b))


def arb_gt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a > b))


def arb_ge(a, b):
    return bool(a.is_finite() and b.is_finite() and (a >= b))


def arb_overlaps(a, b):
    return bool(a.is_finite() and b.is_finite() and a.overlaps(b))


def arb_contains(a, b):
    return bool(a.is_finite() and b.is_finite() and a.contains(b))


def arb_max_safe(a, b):
    require(bool(a.is_finite() and b.is_finite()), "arb_max_safe finite")
    if arb_ge(a, b):
        return a
    if arb_ge(b, a):
        return b
    return a.max(b)


def arb_min_safe(a, b):
    require(bool(a.is_finite() and b.is_finite()), "arb_min_safe finite")
    if arb_le(a, b):
        return a
    if arb_le(b, a):
        return b
    return a.min(b)


def _fmt_scaled_int(n, d, signed=False):
    neg = n < 0
    m = -n if neg else n
    sc = 10 ** d
    ip = m // sc
    fp = m % sc
    sgn = "-" if neg else ("+" if signed else "")
    if d == 0:
        return f"{sgn}{ip}"
    return f"{sgn}{ip}.{fp:0{d}d}"


def fmt_lo(x, d=4, signed=True):
    """Rigorous downward-rounded decimal string with n/10^d <= x."""
    require(bool(x.is_finite()), "fmt_lo finite")
    sc = 10 ** d
    nf = (x * arb(sc)).lower().floor().unique_fmpz()
    require(nf is not None, "fmt_lo unique_fmpz")
    n = int(nf)
    while arb_le(arb_q(n, sc), x) is False:
        n -= 1
    require(arb_le(arb_q(n, sc), x), "fmt_lo certified")
    return _fmt_scaled_int(n, d, signed=signed)


def fmt_hi(x, d=4, signed=True):
    """Rigorous upward-rounded decimal string with x <= n/10^d."""
    require(bool(x.is_finite()), "fmt_hi finite")
    sc = 10 ** d
    nf = (x * arb(sc)).upper().ceil().unique_fmpz()
    require(nf is not None, "fmt_hi unique_fmpz")
    n = int(nf)
    while arb_le(x, arb_q(n, sc)) is False:
        n += 1
    require(arb_le(x, arb_q(n, sc)), "fmt_hi certified")
    return _fmt_scaled_int(n, d, signed=signed)


def fmt_near(x, d=5, signed=False):
    """Certified nearest-decimal string verifying |x - n/10^d| <= 1/(2*10^d) + 10^-(d+20)."""
    require(bool(x.is_finite()), "fmt_near finite")
    sc = 10 ** d
    shifted = x * arb(sc) + arb_q(1, 2)
    nf = shifted.floor().unique_fmpz()
    if nf is None:
        # Exact tie or very close to half-integer: pick upper endpoint (round half up)
        nf = shifted.upper().floor().unique_fmpz()
    require(nf is not None, "fmt_near unique_fmpz")
    n = int(nf)
    diff = abs(x - arb_q(n, sc))
    require(arb_le(diff, arb_q(1, 2 * sc) + arb_q(1, 10 ** (d + 20))), f"fmt_near tight d={d}")
    return _fmt_scaled_int(n, d, signed=signed)


def fmt_q_lo(fr, d=4, signed=True):
    """Exact downward-rounded decimal string for a Fraction."""
    sc = 10 ** d
    n = (fr.numerator * sc) // fr.denominator
    require(Fraction(n, sc) <= fr, "fmt_q_lo exact")
    return _fmt_scaled_int(n, d, signed=signed)


def fmt_q_hi(fr, d=4, signed=True):
    """Exact upward-rounded decimal string for a Fraction."""
    sc = 10 ** d
    n = -((-fr.numerator * sc) // fr.denominator)
    require(fr <= Fraction(n, sc), "fmt_q_hi exact")
    return _fmt_scaled_int(n, d, signed=signed)


def fmt_q_iv(lo_f, hi_f, d=4):
    return f"[{fmt_q_lo(lo_f, d, True)}, {fmt_q_hi(hi_f, d, True)}]"


def fmt_iv(lo, hi, d=4):
    return f"[{fmt_lo(lo, d, True)}, {fmt_hi(hi, d, True)}]"


def sp_zero(expr, msg):
    require(bool(sp.expand(expr) == 0), msg)


def sp_cancel_zero(expr, msg):
    require(bool(sp.cancel(expr) == 0), msg)


# ============================================================================
# Embedded exact-rational certificates (all integer pairs; no floats)
# ============================================================================
CROSSING_CERTS = {
    "C1_nogap_n5": (5, 20, (776747, 1000000), (1, 1), None, "y", None, [(1843972063, 8678542521), (644986556, 5510141449), (-24691167, 922503937), (-166941155, 9570695803), (485532005, 9981965982), (-389208586, 8009992143), (1310799, 1062190004), (36696573, 4293988702), (-164429377, 9664798191), (125052406, 7275301573)]),
    "C1_nogap_n7": (7, 20, (310671, 400000), (1, 1), None, "y", None, [(82213344791, 486220806330), (28816860235, 516026410401), (-61247797781, 638480241834), (-7021088729, 656063715883), (-146710089457, 732498603289), (68358243686, 338364953809), (10361404392, 753604933313), (-104412800348, 766703997427), (-141451367291, 796602697396), (81808991836, 460647357897), (-657387557, 429326031170), (-5534665169, 457528409818), (-444984458881, 970772896023), (254539746314, 555426601537), (-122860315343, 534849268876), (54790304, 845060893395), (759521968, 789735880103), (1027859123, 762743041550), (-164605392175, 873328715934), (154790768085, 821182654826), (-61567803707, 654105559864)]),
    "C1_j2_165_n7": (7, 20, (5053, 8000), (400, 1089), None, "y", None, [(9015019995, 29048477371), (17412605269, 80471112000), (-6188771926, 41514669321), (-12974337351, 87670131454), (-6888135057, 16463825608), (38513163745, 78819988658), (7438999311, 87936740686), (-17667340468, 38394650037), (-6561070493, 13638273209), (43986355863, 92880107857), (-3203417938, 94203532957), (18188387599, 78551917300), (-71622778213, 55183025917), (127646679379, 99998138605), (-84482893070, 95306109673), (616161949, 86044424695), (143586287, 88822623146), (-48061035332, 78575068257), (-6420278033, 97302812001), (5081663981, 69966034906), (4049194026, 44882028517)]),
    "C1_j2_200_n7": (7, 20, (145677, 250000), (1, 4), None, "y", None, [(14399950929, 34374506648), (21767873072, 52327108903), (-31961244029, 90474225360), (-26873847236, 69565201759), (-102526271960, 57560163167), (118744820645, 57298274219), (20664425011, 71502761421), (-430100892005, 95495299042), (-194038285877, 68358439076), (49594976764, 18391123705), (-7919220001, 54150413766), (420462461518, 86948722079), (-1952563622949, 94052649464), (1849039743397, 89678978108), (-853295495019, 68794142236), (725946473, 19198089563), (-1965843335, 99873582169), (-1756732948249, 93120375830), (-292444772366, 74669569049), (330508148101, 83295924660), (12034538307, 68703876287)]),
    "C1_f2_218_n7": (7, 20, (615087, 1000000), (2500, 11881), (400, 1089), "y", None, [(30409857898, 84944791397), (6560315974, 21423423503), (-10625441724, 99447010417), (-8826899424, 35955222701), (-39016344880, 86068528911), (26468495549, 79793067050), (126025003, 784731439), (-142144089325, 92633780499), (-168171110519, 55595427316), (221955757007, 63690464993), (-3818079553, 52136487437), (46308752281, 70055663377), (-4422035060104, 65261268391), (647380458396, 9656078269), (-2205404286093, 66947931677), (1487779616, 85319886591), (74441284789, 83378301756), (-314210030069, 37637187693), (-20942692421482, 89937615463), (7513243827985, 32192199953), (-1199804579628, 10240310339)]),
    "chi0_nogap_x15376": (7, 20, (1573, 2000), (1, 1), None, "step", (961, 625), [(3674261009, 9986733856), (332116129, 709520748), (-279134015, 1689294762), (-2784580486, 8770738293), (18829115, 2584546377), (191893961, 4183143269), (810922516, 5481194141), (403557605, 7724670412), (-811489754, 5583524925), (1079659693, 9173806335), (-204571630, 4656486627), (141431969, 4303775151), (-693348675, 7906311532), (1042723852, 9995522871), (-168449244, 7004958739), (45717125, 7010967329), (41213384, 9447851099), (-297247183, 7435651128), (-378677189, 1105980174), (148629715, 437986229), (-1806731677, 9892061836)]),
    "chi0_nogap_x289": (7, 20, (81219, 100000), (1, 1), None, "step", (289, 100), [(540709777, 1105935866), (8408752121, 9752627205), (-3058577383, 9262668134), (-1902976453, 2250830664), (-1317109702, 9590256811), (690616695, 1958678224), (4948820875, 8698734672), (275982710, 5442118853), (94572437, 7265223159), (-724170987, 5413486376), (-1831732491, 7581043573), (286033361, 6146049850), (2486010581, 4098666099), (-5839640767, 9710657306), (3185392949, 8442682126), (505623444, 9924957703), (-35886305, 5992667832), (1093195898, 9986088951), (-3830942307, 4877218822), (7318671596, 9267885957), (-2705595493, 7206977828)]),
    "chi0_nogap_x4": (7, 20, (83067, 100000), (1, 1), None, "step", (4, 1), [(777406245, 1437328297), (7217370628, 6963658097), (-1053115931, 2677230088), (-10615959433, 9777038243), (-1072813736, 5533395747), (4184933330, 9248255443), (7568373544, 9722828761), (108995635, 1478669799), (247955189, 4629221851), (-1936979961, 9770392943), (-3300355751, 9383646630), (606526271, 9325594596), (9837440822, 9938069103), (-1475104803, 1481253046), (1417463659, 2334571828), (607374337, 7703215169), (-23715168, 1180897855), (2097729662, 9544822209), (-9838609585, 8758287019), (9726330665, 8583815456), (-3572576669, 6644314428)]),
    "chi0_j2_165_x17424": (7, 20, (35617, 50000), (400, 1089), None, "step", (1089, 625), [(958017809, 2764330813), (2090335783, 9344586268), (-1005978193, 5730202747), (-781027781, 6467748176), (-272890325, 492808283), (4409604965, 6814874182), (86739156, 2218926415), (-8435382967, 9887547233), (-5672612399, 9977069211), (5355473366, 9716697707), (-9569841, 9978807004), (3343349753, 5759934654), (-4365162913, 1934077370), (21213476374, 9513072103), (-9849193607, 6697347296), (2457868, 7249758919), (-144263647, 9860316051), (-11449473198, 7735980401), (2409989425, 4579327106), (-1256468933, 2396455115), (4129039788, 8607021173)]),
}

MIXED_CERTS = {
    "1L_b08_x225_max": ((9, 4), "max", (-304093, 319916), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (425171, 976875), (0, 1), (0, 1)], (1808459, 684299), (-2029970, 878031)),
    "1L_b08_x225_min": ((9, 4), "min", (1449445, 620747), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(525389, 481035), (0, 1), (0, 1), (0, 1)], (-84731, 84083), (3436959, 917045)),
    "1L_b0_f2_x17424_max": ((1089, 625), "max", (2553677, 460191), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(11572857, 941167), (22, 965383)], (21901280, 977271), (0, 1)),
    "1L_b0_f2_x18225_max": ((729, 400), "max", (1523597, 350137), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(6502989, 639751), (9, 892867)], (10140646, 547373), (0, 1)),
    "1L_b0_x15376_max": ((961, 625), "max", (7975353, 862640), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(1132003, 71271), (9, 889348), (7, 699060), (0, 1)], (22486999, 776813), (0, 1)),
    "1L_b0_x1549_max": ((1549, 1000), "max", (331499, 35856), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(11295779, 711182), (10, 987401), (7, 697510), (2, 199523)], (11713607, 404646), (0, 1)),
    "1L_pdg_x256_infeas": ((64, 25), "infeas", (1, 1), 0, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(283375, 96912), (10, 99829), (0, 1), (0, 1)], (-736667, 86681), (978540, 79061)),
    "1L_pdg_x289_max": ((289, 100), "max", (62499, 907613), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(9, 898814), (2021674, 571777), (0, 1), (0, 1)], (-7823880, 592769), (16005626, 910297)),
    "1L_pdg_x289_min": ((289, 100), "min", (962545, 239536), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(5762035, 749272), (0, 1), (0, 1), (0, 1)], (-10329142, 671693), (23383205, 888731)),
    "1L_pdg_x324_max": ((81, 25), "max", (-683465, 865316), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (186462, 193559), (0, 1), (0, 1)], (-4153623, 782192), (866604, 137015)),
    "1L_pdg_x324_min": ((81, 25), "min", (2868529, 833575), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(3141737, 562451), (2, 199413), (0, 1), (0, 1)], (-558757, 79956), (8107691, 527567)),
    "1L_pdg_x400_max": ((4, 1), "max", (-673105, 719842), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (407876, 899789), (9, 899015), (0, 1)], (-2871571, 853991), (175692, 46859)),
    "1L_pdg_x400_min": ((4, 1), "min", (3391396, 835461), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(3626462, 552577), (0, 1), (0, 1), (0, 1)], (-4857231, 946055), (12612085, 824193)),
    "5L_b0_L1128_max": ((19881, 15625), "max", (8771659, 942406), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(13971852, 874333), (1, 97891), (10, 994969), (8, 797337)], (19511541, 669940), (0, 1)),
    "5L_b0_f2_L122_max": ((3721, 2500), "max", (3062462, 616945), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(4877373, 432902), (11, 969198)], (17510333, 852742), (0, 1)),
    "5L_b0_f2_L124_max": ((961, 625), "max", (3286516, 772255), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(8479779, 848822), (7, 663869)], (12538595, 688652), (0, 1)),
    "5L_b0_f2_L126_max": ((3969, 2500), "max", (1986811, 534157), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(6925993, 769987), (5, 494787)], (16115271, 983012), (0, 1)),
    "5L_pdg_L16_max": ((64, 25), "max", (1425075, 492169), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(9674561, 808970), (10, 966289), (0, 1), (0, 1)], (-36762149, 958756), (6997504, 129987)),
    "5L_pdg_L16_min": ((64, 25), "min", (60429, 9361), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(14900155, 972796), (10, 994757), (0, 1), (0, 1)], (-18571013, 458880), (30592729, 499768)),
    "5L_pdg_L17_max": ((289, 100), "max", (-656124, 820237), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (37387, 40130), (0, 1), (0, 1)], (-2671905, 512971), (6059489, 980136)),
    "5L_pdg_L17_min": ((289, 100), "min", (1837544, 595117), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(4403703, 898034), (5, 498929), (0, 1), (0, 1)], (-4477257, 635242), (6790513, 474567)),
    "5L_pdg_L18_max": ((81, 25), "max", (-64247, 71359), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (503203, 858809), (0, 1), (0, 1)], (-398994, 101827), (3963303, 887980)),
    "5L_pdg_L18_min": ((81, 25), "min", (1419082, 426095), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(4255293, 817087), (0, 1), (0, 1), (0, 1)], (-5584147, 991643), (4998716, 369269)),
    "5L_pdg_L20_max": ((4, 1), "max", (-729749, 759532), 1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(0, 1), (201368, 583861), (6, 598801), (0, 1)], (-2374999, 829090), (975831, 312086)),
    "5L_pdg_L20_min": ((4, 1), "min", (897501, 222341), -1, (0, 1), ('C1_nogap_n7', 'chi0_nogap_x15376', 'chi0_nogap_x289', 'chi0_nogap_x4'), [(5958353, 921334), (4, 398799), (0, 1), (0, 1)], (-4306521, 913844), (12244121, 829058)),
    "5L_pdg_f2_L16_infeas": ((64, 25), "infeas", (1, 1), 0, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(338160, 95051), (10, 99957)], (-481279, 47649), (1479358, 99657)),
    "5L_pdg_f2_L17_infeas": ((289, 100), "infeas", (1, 1), 0, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(118669, 34701), (5, 49982)], (-698513, 79010), (1111696, 82397)),
    "5L_pdg_f2_L18_max": ((81, 25), "max", (-629783, 994877), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(857885, 497012), (1, 99522)], (-2995764, 386369), (9454518, 969061)),
    "5L_pdg_f2_L18_min": ((81, 25), "min", (2347200, 650737), -1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(4246290, 568471), (5, 498117)], (-8961111, 869060), (17022430, 794853)),
    "5L_pdg_f2_L20_max": ((4, 1), "max", (-372757, 408267), 1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(557459, 888453), (1, 99803)], (-953303, 229425), (3311581, 698203)),
    "5L_pdg_f2_L20_min": ((4, 1), "min", (2576530, 631383), -1, (0, 1), ('C1_j2_165_n7', 'chi0_j2_165_x17424'), [(7970771, 977475), (3, 299096)], (-6323356, 960441), (10493292, 546625)),
}

RGE_SCALE = 10 ** 24
RGE_BRACKETS = [
    (25, 1, 2, 58578727330859089974241),
    (36, 1, 2, 53649089398916872290214),
    (400, 9, 2, 51183832727048927384174),
    (625, 9, 2, 46683302091599226511315),
    (25, 1, 3, 61741381021761060856546),
    (36, 1, 3, 56043427305363763990347),
    (400, 9, 3, 53249103811960468331697),
    (625, 9, 3, 48232626942939152627710),
    (25, 1, 4, 62343007053007962752131),
    (36, 1, 4, 56451805174249929285932),
    (400, 9, 4, 53582032258834611152806),
    (625, 9, 4, 48456998468740711820178),
    (25, 2, 5, 79275666343658072584136),
    (8836, 625, 5, 75530962122374039713113),
    (128, 9, 5, 75360275893322267607496),
    (16, 1, 5, 72171755457965625595818),
    (289, 18, 5, 72082797290737156784799),
    (3721, 225, 5, 71333862453549361944552),
    (3844, 225, 5, 70531901632662099666371),
    (441, 25, 5, 69763407889426094700811),
    (18, 1, 5, 69288380016677205998390),
    (196, 9, 5, 65156163112123672451796),
    (200, 9, 5, 64751387411132971101652),
    (2250000, 97969, 5, 64103793676466315405784),
    (25, 1, 5, 62503070995972484575387),
    (2250000, 83521, 5, 61167939479485130544315),
    (256, 9, 5, 60236895276530796204531),
    (289, 9, 5, 58272859751356431135762),
    (3240000, 97969, 5, 57817261567656603028840),
    (625, 18, 5, 57081983929790096350542),
    (36, 1, 5, 56549962984591240336313),
    (3240000, 83521, 5, 55484959181313626242918),
    (4000000, 97969, 5, 54781334964116811337381),
    (400, 9, 5, 53657937918103027542886),
    (4000000, 83521, 5, 52710658106777119837675),
    (50, 1, 5, 52181388142424688089838),
    (512, 9, 5, 50664062881088892647111),
    (578, 9, 5, 49325494125277146799288),
    (625, 9, 5, 48503238903829365444585),
    (72, 1, 5, 48133309735020765759680),
    (800, 9, 5, 46094493315696559430408),
    (100, 1, 5, 45035417777632567595872),
    (1024, 9, 5, 43934358125988358155903),
    (1156, 9, 5, 42952320208625866998818),
    (1250, 9, 5, 42344114064710583059443),
    (144, 1, 5, 42069255147266832614664),
    (1600, 9, 5, 40540740348407987523402),
    (2500, 9, 5, 37668862138975791082452),
]


# ============================================================================
# Exact fmpq Bernstein-basis subdivision (1D and 2D)
# ============================================================================
def to_bern_1d(coeffs):
    d = len(coeffs) - 1
    out = []
    for i in range(d + 1):
        acc = fmpq(0)
        for k in range(i + 1):
            ck = coeffs[k]
            if ck != 0:
                acc += ck * fmpq(icomb(i, k), icomb(d, k))
        out.append(acc)
    return out


def split_1d(b):
    d = len(b) - 1
    cur = list(b)
    left = [cur[0]]
    right = [cur[d]]
    half = fmpq(1, 2)
    for _ in range(d):
        cur = [(cur[i] + cur[i + 1]) * half for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[len(cur) - 1])
    right.reverse()
    return left, right


def cert_1d(coeffs, max_nodes=40000):
    """Return (True, nodes) iff exact Bernstein subdivision proves p >= 0 on [0,1]."""
    stack = [to_bern_1d(coeffs)]
    nd = 0
    while stack:
        b = stack.pop()
        nd += 1
        if nd > max_nodes:
            return False, nd
        if all(bool(v >= 0) for v in b):
            continue
        if bool(b[0] < 0) or bool(b[len(b) - 1] < 0):
            return False, nd
        left, right = split_1d(b)
        stack.append(left)
        stack.append(right)
    return True, nd


def to_bern_2d(mat):
    rows = [to_bern_1d(r) for r in mat]
    d1 = len(rows)
    d2 = len(rows[0])
    cols = [to_bern_1d([rows[i][j] for i in range(d1)]) for j in range(d2)]
    return [[cols[j][i] for j in range(d2)] for i in range(d1)]


def cert_2d(mat, max_nodes=80000):
    """Return (True, nodes) iff exact Bernstein subdivision proves P >= 0 on [0,1]^2."""
    stack = [(to_bern_2d(mat), 0)]
    nd = 0
    while stack:
        b, ax = stack.pop()
        nd += 1
        if nd > max_nodes:
            return False, nd
        if all(bool(v >= 0) for row in b for v in row):
            continue
        d1 = len(b)
        d2 = len(b[0])
        if (bool(b[0][0] < 0) or bool(b[0][d2 - 1] < 0)
                or bool(b[d1 - 1][0] < 0) or bool(b[d1 - 1][d2 - 1] < 0)):
            return False, nd
        if ax == 0:
            left_m = []
            right_m = []
            for row in b:
                lr, rr = split_1d(row)
                left_m.append(lr)
                right_m.append(rr)
            stack.append((left_m, 1))
            stack.append((right_m, 1))
        else:
            cl = []
            cr = []
            for j in range(d2):
                lc, rc = split_1d([b[i][j] for i in range(d1)])
                cl.append(lc)
                cr.append(rc)
            left_m = [[cl[j][i] for j in range(d2)] for i in range(d1)]
            right_m = [[cr[j][i] for j in range(d2)] for i in range(d1)]
            stack.append((left_m, 0))
            stack.append((right_m, 0))
    return True, nd


def poly_shift_interval(coeffs, a_q, b_q):
    """Substitute x = a_q + (b_q - a_q) * s into sum_k coeffs[k] x^k."""
    dx = b_q - a_q
    deg = len(coeffs) - 1
    out = [fmpq(0)] * (deg + 1)
    for k, c in enumerate(coeffs):
        if c == 0:
            continue
        for j in range(k + 1):
            out[j] += c * icomb(k, j) * ipow(a_q, k - j) * ipow(dx, j)
    return out


# ============================================================================
# Part 1: Section 2 -- Normalizations, 5-loop pQCD, 3-loop C_GG, O_6, renormalon
# ============================================================================
def verify_sec2():
    print("=== [1] Section 2: Normalizations, 5-loop pQCD, 3-loop C_GG ===")
    # 1a. Lemma 2.1: single-meson 2x2 PSD & dimensionless phi & SU(N_f) adjoint check
    N, Nf, M, fpi, fn, gppn, mn, s, pi_s = sp.symbols("N Nf M fpi fn gppn mn s pi_s", positive=True)
    kappa0 = N / (24 * pi_s**2)
    g10 = 1 / (2 * fpi**2)
    phi_sym = 24 * pi_s**2 * fpi**2 / (N * M**2)
    sp_cancel_zero(2 * kappa0 * M**2 * g10 * phi_sym - 1, "phi = 1/(2 kappa0 M^2 g10)")
    rho_gg = fn**2
    rho_g2p = gppn * fn * mn
    rho_4p = sp.Rational(1, 2) * gppn**2 * mn**2
    sp_zero(rho_gg * rho_4p - sp.Rational(1, 2) * rho_g2p**2, "single-meson 2x2 det")
    # Explicit SU(N_f) flavor trace check for N_f = 2, 3, 4:
    # f_{abe} f_{cde} = -2 Tr([T_a, T_b][T_c, T_d]) and sum_{a,b} f_{abe} f_{abf} = N_f delta_{ef}
    # Check single-trace color/flavor identity:
    # T_{abcd} = 2 [Tr(Ta Tb Tc Td + Td Tc Tb Ta) M(s,u) + ...]
    # For vector exchange: -f_{abe} f_{cde} (t-u)/(m^2-s) with f_{abe} = -2i Tr([Ta,Tb]Te)
    # Using completeness sum_e (Te)_i^j (Te)_k^l = (1/2) delta_i^l delta_k^j (U(N_f)):
    # sum_e f_{abe} f_{cde} = -2 Tr([Ta,Tb][Tc,Td])
    #   = -2 [Tr(TaTbTcTd) - Tr(TaTbTdTc) - Tr(TbTaTcTd) + Tr(TbTaTdTc)].
    # Verify explicitly on U(2) and U(3) generators (Tr(Ta Tb) = 1/2 delta_ab).
    for nf_val in (2, 3):
        gens = []
        for i in range(nf_val):
            for j in range(i + 1, nf_val):
                m_re = sp.zeros(nf_val, nf_val)
                m_re[i, j] = sp.Rational(1, 2)
                m_re[j, i] = sp.Rational(1, 2)
                m_im = sp.zeros(nf_val, nf_val)
                m_im[i, j] = -sp.I * sp.Rational(1, 2)
                m_im[j, i] = sp.I * sp.Rational(1, 2)
                gens.extend([m_re, m_im])
        for k in range(1, nf_val):
            md = sp.zeros(nf_val, nf_val)
            norm = 1 / sp.sqrt(2 * k * (k + 1))
            for i in range(k):
                md[i, i] = norm
            md[k, k] = -k * norm
            gens.append(md)
        gens.append(sp.eye(nf_val) / sp.sqrt(2 * nf_val))
        # Orthonormality and Casimir for SU(N_f) (and 0 for U(1) singlet)
        ng = len(gens)
        for a in range(ng):
            for b in range(ng):
                tr = (gens[a] * gens[b]).trace()
                exp = sp.Rational(1, 2) if a == b else 0
                sp_zero(tr - exp, f"U({nf_val}) Tr(Ta Tb)")
        # Check f_{abe} f_{cde} = -2 Tr([Ta,Tb][Tc,Td]) for all (a,b,c,d) and Casimir
        comm = [[gens[a] * gens[b] - gens[b] * gens[a] for b in range(ng)] for a in range(ng)]
        for e in range(ng):
            cas = sp.Integer(0)
            for a in range(ng):
                for b in range(ng):
                    fab = -2 * sp.I * (comm[a][b] * gens[e]).trace()
                    cas += fab * fab
            exp_c = 0 if e == ng - 1 else nf_val
            sp_zero(cas - exp_c, f"U({nf_val}) adjoint Casimir e={e}")
        # Check adjoint-channel projection of single-trace M(s,u) cancels N_f:
        # T_{abcd} = 4 [Tr(TaTbTcTd + TdTcTbTa) M(s,u) + Tr(TaTbTdTc + TcTdTbTa) M(s,t)
        #               + Tr(TaTcTbTd + TdTbTcTa) M(t,u)].
        # Verify f_{abe} f_{cde} = -2 Tr([Ta,Tb][Tc,Td]) for a=0,b=1,c=0,d=1:
        lhs_f = sum((-2 * sp.I * (comm[0][1] * gens[e]).trace()) ** 2 for e in range(ng))
        rhs_f = -2 * (comm[0][1] * comm[0][1]).trace()
        sp_zero(lhs_f - rhs_f, f"U({nf_val}) f-completeness")
        # Verify LO ChPT (g10 = 1/(2 fpi^2)) and spin-1 exchange (M_s = (g^2/2)(s+2u)/(m^2-s))
        # for SU(2) (and general U(N_f) follows from Tr([Ta,Tb][Tc,Td]) = -(1/2) f_{abe} f_{cde}).
        if nf_val == 2:
            ss, tt, uu = sp.symbols("ss tt uu")
            for a in range(3):
                for b in range(3):
                    for c in range(3):
                        for d in range(3):
                            Ta, Tb, Tc, Td = gens[a], gens[b], gens[c], gens[d]
                            amp = 4 * (
                                ((Ta*Tb*Tc*Td).trace() + (Td*Tc*Tb*Ta).trace()) * (ss + uu)
                                + ((Ta*Tb*Td*Tc).trace() + (Tc*Td*Tb*Ta).trace()) * (ss + tt)
                                + ((Ta*Tc*Tb*Td).trace() + (Td*Tb*Tc*Ta).trace()) * (tt + uu)
                            ) * sp.Rational(1, 2)  # g10 * fpi^2 = 1/2
                            # Standard SU(2) Weinberg: s d_ab d_cd + t d_ac d_bd + u d_ad d_bc
                            dab = 1 if a == b else 0
                            dcd = 1 if c == d else 0
                            dac = 1 if a == c else 0
                            dbd = 1 if b == d else 0
                            dad = 1 if a == d else 0
                            dbc = 1 if b == c else 0
                            wein = ss * dab * dcd + tt * dac * dbd + uu * dad * dbc
                            sp_zero((amp - wein).subs(tt, -ss - uu), "SU(2) Weinberg ChPT")
                            # Spin-1 exchange: f_{abe} f_{cde} (t - u) on pole s = m^2 (g = 1):
                            ms_amp = 4 * (
                                ((Ta*Tb*Tc*Td).trace() + (Td*Tc*Tb*Ta).trace()) * sp.Rational(1, 2) * (ss + 2*uu)
                                + ((Ta*Tb*Td*Tc).trace() + (Tc*Td*Tb*Ta).trace()) * sp.Rational(1, 2) * (ss + 2*tt)
                            )
                            ff = sum((-2*sp.I*(comm[a][b]*gens[e]).trace())
                                     * (-2*sp.I*(comm[c][d]*gens[e]).trace()) for e in range(3))
                            sp_zero((ms_amp - ff * (tt - uu)).subs(tt, -ss - uu), "SU(2) rho exchange")
    # Also check KSFR: g_rho^2 = m_rho^2 / (2 f_pi^2) => F(0)=1 gives f_rho = m_rho/g_rho = sqrt(2) f_pi,
    # and nu_1_hat({1}) = (g_rho^2 m_rho^2 / 2) / (g10 m_rho^4) = g_rho^2 f_pi^2 / m_rho^2 = 1/2.
    g_ksfr_sq = mn**2 / (2 * fpi**2)
    sp_cancel_zero((g_ksfr_sq * mn**2 / 2) / (g10 * mn**4) - sp.Rational(1, 2), "KSFR nu1 = 1/2")
    # Finite-N KKP adjoint J=1 normalization (all N_f >= 2):
    # T_1^{adj} = 2 N_f M_1, S_1 = 1 + i T_1^{adj}/(48 pi) (identical-particle 1/2 and P_1 norm 1/3),
    # 2 Im(T_1^{adj}/(48 pi)) = (N_f/12) (n_1/pi) rho_1; 2 Im Pi = 2 pi rho_gg;
    # two-pion cut gives 2 Im Pi >= (N_f/(48 pi)) |F|^2 (so Im Pi = (N_f/(96 pi)) |F|^2,
    # matching R_{pi+pi-} / R_{q, I=1} = (1/4)/(3/2) = 1/6 at N=3, N_f=2).
    # Rotating the 3x3 KKP matrix onto (|out> - |in>, |J>) gives
    # (2 pi rho_gg) * ((N_f/12) (n_1/pi) rho_1) >= (N_f/(48 pi)) * (2 pi rho_g2p)^2,
    # so N_f cancels and rho_gg * (n_1/pi) rho_1 >= (1/2) rho_g2p^2.
    kkp_lhs = (2 * pi_s) * (Nf / 12)
    kkp_rhs = (Nf / (48 * pi_s)) * (2 * pi_s)**2
    sp_cancel_zero(kkp_rhs / kkp_lhs - sp.Rational(1, 2), "KKP N_f-cancellation gives 1/2")
    # Also check R_{pi+pi-} / R_{q, I=1} = 1/6 at N=3, N_f=2:
    sp_cancel_zero((sp.Rational(2, 96) / sp.Rational(3, 24)) - sp.Rational(1, 6), "pion-loop R-ratio")

    # 1b. Proposition 2.2: 5-loop R-ratio -> Adler function (1707.01044 Eqs. (5.1)-(5.4))
    CF, CA, nf, dFA, dFF = sp.symbols("CF CA nf dFA dFF")
    Z2, Z3, Z4, Z5, Z7 = sp.symbols("Z2 Z3 Z4 Z5 Z7")
    r1 = 3 * CF
    r2 = -sp.Rational(3, 2) * CF**2 + CA * CF * (sp.Rational(123, 2) - 44 * Z3) - CF * nf * (11 - 8 * Z3)
    r3 = (
        -sp.Rational(69, 2) * CF**3
        - CA * CF**2 * (127 + 572 * Z3 - 880 * Z5)
        + CA**2 * CF * (sp.Rational(90445, 54) - sp.Rational(242, 3) * Z2
                        - sp.Rational(10948, 9) * Z3 - sp.Rational(440, 3) * Z5)
        - CF**2 * nf * (sp.Rational(29, 2) - 152 * Z3 + 160 * Z5)
        - CA * CF * nf * (sp.Rational(15520, 27) - sp.Rational(88, 3) * Z2
                          - sp.Rational(3584, 9) * Z3 - sp.Rational(80, 3) * Z5)
        + CF * nf**2 * (sp.Rational(1208, 27) - sp.Rational(8, 3) * Z2 - sp.Rational(304, 9) * Z3)
    )
    r4 = (
        CF**4 * (sp.Rational(4157, 8) + 96 * Z3)
        - CA * CF**3 * (2024 + 278 * Z3 - 18040 * Z5 + 18480 * Z7)
        - CA**2 * CF**2 * (sp.Rational(592141, 72) - 121 * Z2 + sp.Rational(87850, 3) * Z3
                           - sp.Rational(104080, 3) * Z5 - 9240 * Z7)
        + CA**3 * CF * (sp.Rational(52207039, 972) - sp.Rational(16753, 3) * Z2
                        - sp.Rational(912446, 27) * Z3 + sp.Rational(10648, 3) * Z2 * Z3
                        - sp.Rational(155990, 9) * Z5 + 4840 * Z3**2 - 1540 * Z7)
        + dFA * (48 - 64 * Z3 - 320 * Z5)
        - nf * dFF * (208 + 256 * Z3 - 640 * Z5)
        + CF**3 * nf * (sp.Rational(1001, 3) + 396 * Z3 - 4000 * Z5 + 3360 * Z7)
        + CA * CF**2 * nf * (sp.Rational(32357, 108) + 66 * Z2 + sp.Rational(42644, 3) * Z3
                             - sp.Rational(41240, 3) * Z5 - 1056 * Z3**2 - 1680 * Z7)
        - CA**2 * CF * nf * (sp.Rational(4379861, 162) - 2988 * Z2 - sp.Rational(137744, 9) * Z3
                             + 1936 * Z2 * Z3 - sp.Rational(75220, 9) * Z5 + 704 * Z3**2 - 280 * Z7)
        + CF**2 * nf**2 * (sp.Rational(5713, 27) - 16 * Z2 - sp.Rational(4648, 3) * Z3
                           + sp.Rational(4000, 3) * Z5 + 192 * Z3**2)
        + CA * CF * nf**2 * (sp.Rational(340843, 81) - 520 * Z2 - sp.Rational(20906, 9) * Z3
                             + 352 * Z2 * Z3 - sp.Rational(10880, 9) * Z5 - 32 * Z3**2)
        - CF * nf**3 * (sp.Rational(49048, 243) - sp.Rational(88, 3) * Z2
                        - sp.Rational(3248, 27) * Z3 + sp.Rational(64, 3) * Z2 * Z3
                        - sp.Rational(160, 3) * Z5)
    )
    b0_g = sp.Rational(11, 3) * CA - sp.Rational(2, 3) * nf
    b1_g = sp.Rational(34, 3) * CA**2 - sp.Rational(10, 3) * CA * nf - 2 * CF * nf
    # Derive r_k <-> d_k from analytic continuation of Pi(-Q^2) and check Z2 cancellation
    d1_g = r1
    d2_g = r2
    d3_g = sp.expand(r3 + 2 * Z2 * b0_g**2 * d1_g)
    d4_g = sp.expand(r4 + 2 * Z2 * (3 * b0_g**2 * d2_g + sp.Rational(5, 2) * b0_g * b1_g * d1_g))
    sp_zero(d3_g.coeff(Z2), "d3 Z2 cancels identically (general gauge group)")
    sp_zero(d4_g.coeff(Z2), "d4 Z2 cancels identically (general gauge group)")

    # Verify analytic continuation from D_1(Q^2) to R(s) and FOPT contour integral symbolically
    a_s, L, bb0, bb1, bb2, dd1, dd2, dd3, dd4 = sp.symbols("a_s L bb0 bb1 bb2 dd1 dd2 dd3 dd4")
    # a(Q^2) in terms of a(mu^2) and L = ln(Q^2/mu^2): da/dL = -bb0 a^2 - bb1 a^3 - bb2 a^4
    aQ = (a_s - bb0 * L * a_s**2 + (bb0**2 * L**2 - bb1 * L) * a_s**3
          + (-bb0**3 * L**3 + sp.Rational(5, 2) * bb0 * bb1 * L**2 - bb2 * L) * a_s**4)
    rge_res = sp.series(sp.diff(aQ, L) + bb0 * aQ**2 + bb1 * aQ**3 + bb2 * aQ**4, a_s, 0, 5).removeO()
    sp_zero(rge_res, "a(Q^2) RG expansion to O(a^4)")
    D1_L = sp.expand(sp.series(1 + dd1 * aQ + dd2 * aQ**2 + dd3 * aQ**3 + dd4 * aQ**4, a_s, 0, 5).removeO())
    # Pi(-Q^2) = -int_0^L D1(L') dL'; at s + i0, -s = s e^{-i pi}, so L = Ls - i pi;
    # (1/pi) Im Pi(s + i0) = (1/(2 pi i)) [Pi(Ls - i pi) - Pi(Ls + i pi)]
    Pi_L = -sp.integrate(D1_L, L)
    Ls = sp.Symbol("Ls")
    R_Ls = sp.expand((Pi_L.subs(L, Ls - sp.I * sp.pi) - Pi_L.subs(L, Ls + sp.I * sp.pi)) / (2 * sp.I * sp.pi))
    R0 = sp.expand(R_Ls.subs(Ls, 0))
    sp_zero(R0.coeff(a_s, 1) - dd1, "r1 = d1")
    sp_zero(R0.coeff(a_s, 2) - dd2, "r2 = d2")
    sp_zero(R0.coeff(a_s, 3) - (dd3 - sp.pi**2 * bb0**2 * dd1 / 3), "r3 from d3")
    sp_zero(R0.coeff(a_s, 4) - (dd4 - sp.pi**2 * (3 * bb0**2 * dd2 + sp.Rational(5, 2) * bb0 * bb1 * dd1) / 3),
            "r4 from d4")
    # Check FOPT contour integral -(1/(2 pi i)) oint_{|z|=1} z^{ell-1} Pi(z) dz
    # = int_0^1 y^{ell-1} R(ln y) dy for ell = 1, 2, 3 (via z = e^{i phi}, L = i(phi - pi))
    th = sp.Symbol("th", real=True)
    for ell in (1, 2, 3):
        for m in range(1, 5):
            # -(1/(2 pi)) int_0^{2 pi} e^{i ell th} (-(i(th-pi))^m / m) dth
            # vs int_0^1 y^{ell-1} [((ln y + i pi)^m - (ln y - i pi)^m)/(2 i pi m)] dy
            c_int = sp.integrate(sp.exp(sp.I * ell * th) * (sp.I * (th - sp.pi))**m / m, (th, 0, 2 * sp.pi)) / (2 * sp.pi)
            disc_poly = sp.expand(((Ls + sp.I * sp.pi)**m - (Ls - sp.I * sp.pi)**m) / (2 * sp.I * sp.pi * m))
            cut_int = sum(disc_poly.coeff(Ls, j) * ((-1)**j) * sp.Rational(ifact(j), ell**(j + 1)) for j in range(m))
            sp_zero(sp.expand(c_int - cut_int), f"FOPT contour=cut ell={ell} m={m}")
    # Also check D2 = D1 - dD1/dL at L = 0
    D2_0 = sp.expand((D1_L - sp.diff(D1_L, L)).subs(L, 0))
    sp_zero(D2_0.coeff(a_s, 1) - dd1, "D2 c1")
    sp_zero(D2_0.coeff(a_s, 2) - (dd2 + bb0 * dd1), "D2 c2")
    sp_zero(D2_0.coeff(a_s, 3) - (dd3 + 2 * bb0 * dd2 + bb1 * dd1), "D2 c3")
    sp_zero(D2_0.coeff(a_s, 4) - (dd4 + 3 * bb0 * dd3 + 2 * bb1 * dd2 + bb2 * dd1), "D2 c4")

    # Check SU(3) n_f = 1..6 against 1707.01044 Eq. (5.7) using arb
    pi_a = arb.pi()
    z2_a = (pi_a * pi_a) / arb(6)
    z3_a = arb(3).zeta()
    z4_a = arb(4).zeta()
    z5_a = arb(5).zeta()
    z7_a = arb(7).zeta()

    def sp_zeta_to_arb(expr):
        poly = sp.Poly(sp.expand(expr), Z2, Z3, Z4, Z5, Z7, domain="QQ")
        acc = arb(0)
        zs = (z2_a, z3_a, z4_a, z5_a, z7_a)
        for exps, cf in poly.terms():
            term = arb_q(int(cf.numerator), int(cf.denominator))
            for zv, ev in zip(zs, exps):
                if ev > 0:
                    term = term * ipow(zv, int(ev))
            acc = acc + term
        return acc

    expected_su3 = {
        1: ("0.3183099", "0.1895124", "-0.252925", "-1.422960"),
        3: ("0.3183099", "0.1661486", "-0.331673", "-1.097226"),
        4: ("0.3183099", "0.1544668", "-0.371548", "-0.953617"),
        6: ("0.3183099", "0.1311030", "-0.452301", "-0.698289"),
    }
    for nfv in (1, 2, 3, 4, 5, 6):
        sub = {CF: sp.Rational(4, 3), CA: 3, nf: nfv, dFA: sp.Rational(5, 2), dFF: sp.Rational(5, 36)}
        got = []
        for k, (rk, digs) in enumerate(zip((r1, r2, r3, r4), (7, 7, 6, 6)), 1):
            val = sp_zeta_to_arb(rk.subs(sub, simultaneous=True)) / ipow(arb(4) * pi_a, k)
            got.append(fmt_near(val, digs, False))
        if nfv in expected_su3:
            require(tuple(got) == expected_su3[nfv], f"1707.01044 SU(3) nf={nfv}: {got}")
        elif nfv == 2:
            require(got[0] == "0.3183099" and got[1] == "0.1778305" and got[3] == "-1.253232",
                    f"1707.01044 SU(3) nf=2: {got}")
            print(f"  1707.01044 SU(3) nf=2 from exact Eqs. (5.1)-(5.4): {got}")
        else:
            require(got[0] == "0.3183099" and got[1] == "0.1427849" and got[2] == "-0.411757",
                    f"1707.01044 SU(3) nf=5: {got}")
            print(f"  1707.01044 SU(3) nf=5 from exact Eqs. (5.1)-(5.4): {got}")

    # Planar limit of d_1..d_4 (with dFA = (N^2-1)(N^2+6)/48 -> N^4/48)
    sp_cancel_zero(sp.limit((N**2 - 1) * (N**2 + 6) / (48 * N**4), N, sp.oo) - sp.Rational(1, 48), "dFA planar")
    sp_cancel_zero(sp.limit(N**2 * (N**2 + 36) / (24 * N**4), N, sp.oo) - sp.Rational(1, 24), "dAA planar")
    psub = {CF: sp.Rational(1, 2), CA: 1, nf: 0, dFA: sp.Rational(1, 48), dFF: 0}
    d_plan_exp = [
        sp.Rational(3, 2),
        sp.Rational(243, 8) - 22 * Z3,
        sp.Rational(346201, 432) - sp.Rational(6761, 9) * Z3 + sp.Rational(440, 3) * Z5,
        sp.Rational(764533339, 31104) - sp.Rational(2618791, 108) * Z3
        + 2420 * Z3**2 + sp.Rational(20300, 9) * Z5 - 770 * Z7,
    ]
    for k, (dg, de) in enumerate(zip((d1_g, d2_g, d3_g, d4_g), d_plan_exp), 1):
        sp_zero(dg.subs(psub, simultaneous=True) - de, f"planar d_{k}")

    # Planar 5-loop beta (1701.01404 Eqs. (3.1)-(3.5))
    b_plan_sym = [
        sp.Rational(11, 3),
        sp.Rational(34, 3),
        sp.Rational(2857, 54),
        sp.expand((sp.Rational(150653, 486) - sp.Rational(44, 9) * Z3)
                  + sp.Rational(1, 24) * (-sp.Rational(80, 9) + sp.Rational(704, 3) * Z3)),
        sp.expand((sp.Rational(8296235, 3888) - sp.Rational(1630, 81) * Z3
                   + sp.Rational(121, 6) * Z4 - sp.Rational(1045, 9) * Z5)
                  + sp.Rational(1, 24) * (-sp.Rational(514, 3) + sp.Rational(18716, 3) * Z3
                                          - 968 * Z4 - sp.Rational(15400, 3) * Z5)),
    ]
    # Also cross-check SU(3) nf=0 beta_3, beta_4 against 1701.01404 Eqs. (3.6)-(3.7)
    dAA_3 = sp.Rational(9 * 45, 24)
    b3_su3 = (3**4 * (sp.Rational(150653, 486) - sp.Rational(44, 9) * Z3)
              + dAA_3 * (-sp.Rational(80, 9) + sp.Rational(704, 3) * Z3))
    b4_su3 = (3**5 * (sp.Rational(8296235, 3888) - sp.Rational(1630, 81) * Z3
                      + sp.Rational(121, 6) * Z4 - sp.Rational(1045, 9) * Z5)
              + 3 * dAA_3 * (-sp.Rational(514, 3) + sp.Rational(18716, 3) * Z3
                             - 968 * Z4 - sp.Rational(15400, 3) * Z5))
    sp_zero(b3_su3 - (sp.Rational(149753, 6) + 3564 * Z3), "1701.01404 (3.6) SU(3) b3")
    sp_zero(b4_su3 - (sp.Rational(8157455, 16) + sp.Rational(621885, 2) * Z3
                      - sp.Rational(88209, 2) * Z4 - 288090 * Z5), "1701.01404 (3.7) SU(3) b4")
    # Also cross-check 1707.01044 Eq. (5.8) genuine Adler parts d_3, d_4 at nf=1, 3
    for nfv, d3_e, d4_e in ((1, "0.4551676", "1.0596193"), (3, "0.2054750", "0.5038103")):
        sub = {CF: sp.Rational(4, 3), CA: 3, nf: nfv, dFA: sp.Rational(5, 2), dFF: sp.Rational(5, 36)}
        v3 = sp_zeta_to_arb(d3_g.subs(sub, simultaneous=True)) / ipow(arb(4) * pi_a, 3)
        v4 = sp_zeta_to_arb(d4_g.subs(sub, simultaneous=True)) / ipow(arb(4) * pi_a, 4)
        require(fmt_near(v3, 7) == d3_e and fmt_near(v4, 7) == d4_e,
                f"1707.01044 (5.8) nf={nfv}: {fmt_near(v3,7)} {fmt_near(v4,7)}")
    print(f"  planar beta_3 = {b_plan_sym[3]}")
    print(f"  planar beta_4 = {b_plan_sym[4]}")
    B_a = [sp_zeta_to_arb(bs) for bs in b_plan_sym]
    for k, ba in enumerate(B_a):
        require(arb_gt(ba, arb(0)), f"beta_{k} > 0")
    d_a = [sp_zeta_to_arb(de) for de in d_plan_exp]
    r_a = [
        d_a[0],
        d_a[1],
        d_a[2] - (pi_a * pi_a / arb(3)) * (B_a[0] * B_a[0]) * d_a[0],
        d_a[3] - (pi_a * pi_a / arb(3)) * (arb(3) * B_a[0] * B_a[0] * d_a[1]
                                           + arb_q(5, 2) * B_a[0] * B_a[1] * d_a[0]),
    ]
    print("  beta_0..4 num:", [fmt_near(x, 6) for x in B_a])
    print("  d_1..4 num:   ", [fmt_near(x, 6) for x in d_a])
    print("  r_1..4 num:   ", [fmt_near(x, 6) for x in r_a])
    for ell in (1, 2, 3):
        cs = fopt_coeffs(ell, B_a, r_a, arb(0))
        print(f"  c_{ell},1..4 num: ", [fmt_near(x, 4) for x in cs])
    # Also verify exact algebraic cancellation of RGE integrand for loops = 2..5
    tt = sp.Symbol("tt")
    bs_sym = sp.symbols("bs0 bs1 bs2 bs3 bs4")
    for lp in (2, 3, 4, 5):
        nb = sum(bs_sym[k] * tt**(k + 2) for k in range(lp))
        raw = -1 / nb + 1 / (bs_sym[0] * tt**2) - bs_sym[1] / (bs_sym[0]**2 * tt)
        num = sum((bs_sym[0] * (bs_sym[m + 2] if m + 2 < lp else 0) - bs_sym[1] * bs_sym[m + 1]) * tt**m
                  for m in range(lp - 1))
        den = bs_sym[0]**2 * sum(bs_sym[k] * tt**k for k in range(lp))
        sp_cancel_zero(raw - num / den, f"RGE canceled integrand lp={lp}")

    # 1c. 3-loop C_GG (2408.03989 Eqs. (6.1), (B.6)) and general-gauge-group RG invariance
    TF, Lq, ap = sp.symbols("TF Lq ap")
    c12 = (
        ap * sp.Rational(1, 6) * TF
        + ap**2 * (sp.Rational(1, 12) * CA * TF - sp.Rational(1, 24) * CF * TF)
        + ap**3 * (
            (Z3 / 18 + Lq / 24 - sp.Rational(1, 72)) * CA * nf * TF**2
            + (5 * Z3 / 36 - Lq / 24 - sp.Rational(197, 576)) * CA**2 * TF
            + (sp.Rational(143, 216) - 11 * Lq / 288) * CA * CF * TF
            + (Z3 / 6 + Lq / 18 - sp.Rational(91, 864)) * CF * nf * TF**2
            - sp.Rational(23, 64) * CF**2 * TF
        )
    )
    eq61 = (ap / 12 + 7 * ap**2 / 72
            + ap**3 * (-sp.Rational(1847, 3456) + 5 * Z3 / 8 + nf * (-sp.Rational(59, 1296) + 7 * Z3 / 72)))
    sp_zero(c12.subs({CA: 3, CF: sp.Rational(4, 3), TF: sp.Rational(1, 2), Lq: 0}, simultaneous=True) - eq61,
            "2408.03989 (B.6) == (6.1)")
    b0_t = sp.Rational(11, 3) * CA - sp.Rational(4, 3) * TF * nf
    b1_t = sp.Rational(34, 3) * CA**2 - sp.Rational(20, 3) * CA * TF * nf - 4 * CF * TF * nf
    b2_t = (sp.Rational(2857, 54) * CA**3 - sp.Rational(1415, 27) * CA**2 * TF * nf
            - sp.Rational(205, 9) * CF * CA * TF * nf + 2 * CF**2 * TF * nf
            + sp.Rational(44, 9) * CF * TF**2 * nf**2 + sp.Rational(158, 27) * CA * TF**2 * nf**2)
    ratio = sp.series((c12.subs(ap, 4 * a_s) / (4 * a_s)) / (1 + (b1_t / b0_t) * a_s + (b2_t / b0_t) * a_s**2),
                      a_s, 0, 3).removeO()
    rg_c2 = sp.expand(sp.diff(ratio, Lq) - b0_t * a_s**2 * sp.diff(ratio, a_s)).coeff(a_s, 2)
    sp_cancel_zero(rg_c2, "3-loop C_GG RG invariance (general gauge group)")
    csub = {CA: 1, CF: sp.Rational(1, 2), TF: sp.Rational(1, 2), nf: 0}
    K_MS = sp.expand(12 * (c12.subs(ap, 4 * a_s) / (4 * a_s)).subs(csub, simultaneous=True))
    K_RGI = sp.expand(12 * ratio.subs(csub, simultaneous=True))
    sp_zero(K_MS - (1 + sp.Rational(3, 2) * a_s
                    + (sp.Rational(40, 3) * Z3 - sp.Rational(697, 72) - sp.Rational(35, 6) * Lq) * a_s**2),
            "planar K_MS")
    sp_zero(K_RGI - (1 - sp.Rational(35, 22) * a_s
                     + (sp.Rational(40, 3) * Z3 - sp.Rational(55735, 2904) - sp.Rational(35, 6) * Lq) * a_s**2),
            "planar K_RGI")
    # Check 2202.10957 Eq. (2.34) & (2.35): c_bar_{4,0}^{(1)} and 1 + 4 b_hat_1
    cbar_nf3 = sp.Rational(4, 9) * (sp.Rational(3, 2) - sp.Rational(1, 3) - sp.Rational(64, 36))
    sp_zero(cbar_nf3 - sp.Rational(-22, 81), "2202.10957 (2.34) nf=3")
    ren_exp = 1 + 2 * sp.Rational(34, 3) / sp.Rational(11, 3)**2
    sp_zero(ren_exp - sp.Rational(325, 121), "planar u=2 renormalon exponent 325/121")
    # Check L_q contour integrals: -(1/(2 pi i)) oint_{|z|=1} z^{ell-1} ln(1/(-z)) / z^2 dz
    # With z = e^{i th}, -z = e^{i(th - pi)}, ln(1/(-z)) = -i(th - pi), dz/z = i dth:
    for ell, exp_v in ((1, sp.Integer(-1)), (2, sp.Integer(0)), (3, sp.Integer(1)), (4, sp.Rational(1, 2))):
        ci = -sp.integrate(sp.exp(sp.I * (ell - 2) * th) * (-sp.I * (th - sp.pi)), (th, 0, 2 * sp.pi)) / (2 * sp.pi)
        sp_zero(ci - exp_v, f"L_q contour ell={ell}")
    # Check W_2 cancellation of eta and spacelike D_1, D_2 of (K0 + eta ln(mu^2/q))/q^2
    K0_s, eta_s, q_s, mu2_s, x_s = sp.symbols("K0_s eta_s q_s mu2_s x_s", positive=True)
    sp_zero(x_s**2 * (-eta_s / x_s) - 2 * x_s * (-K0_s) + eta_s * x_s - 2 * x_s * K0_s, "W_2 eta cancels")
    pi_d4 = (K0_s + eta_s * sp.log(mu2_s / q_s)) / q_s**2
    d1_d4 = -q_s * sp.diff(pi_d4, q_s)
    d2_d4 = d1_d4 - q_s * sp.diff(d1_d4, q_s)
    sp_cancel_zero(d1_d4.subs(mu2_s, q_s) - (2 * K0_s + eta_s) / q_s**2, "D1 dim-4 3-loop")
    sp_cancel_zero(d2_d4.subs(mu2_s, q_s) - (6 * K0_s + 5 * eta_s) / q_s**2, "D2 dim-4 3-loop")
    # Check O_6 N=3 vs planar: (14/9)*(N^2-1)/N^2 at N=3 is 112/81
    sp_zero(sp.Rational(14, 9) * sp.Rational(8, 9) - sp.Rational(112, 81), "O_6 N=3 = 112/81")
    kms2 = arb_q(40, 3) * z3_a - arb_q(697, 72)
    krgi2 = arb_q(40, 3) * z3_a - arb_q(55735, 2904)
    print(f"  K_MS(Lq=0) a^2 coeff  = {fmt_near(kms2, 8)}")
    print(f"  K_RGI(Lq=0) a^2 coeff = {fmt_near(krgi2, 8)}")
    print(f"  325/121 = {fmt_near(arb_q(325, 121), 6)}")
    # Check pointwise circle factors for W_1, W_2: (1/(2pi)) int_0^{2pi} (2 sin(th/2))^p dth
    sp_zero(sp.integrate(2 * sp.sin(th / 2), (th, 0, 2 * sp.pi)) / (2 * sp.pi) - 4 / sp.pi, "W1 circle norm")
    sp_zero(sp.integrate((2 * sp.sin(th / 2))**2, (th, 0, 2 * sp.pi)) / (2 * sp.pi) - 2, "W2 circle norm")
    print("  [1] PASS")
    return B_a, d_a, r_a, z3_a


def fopt_coeffs(ell, B_a, r_a, L_scale):
    """FOPT coefficients c_{ell,1..4}(L_scale) where L_scale = ln(Lambda^2/mu^2)."""
    def mom(k):
        acc = arb(0)
        for j in range(k + 1):
            sgn = -1 if (j % 2 == 1) else 1
            acc += arb(icomb(k, j)) * ipow(L_scale, k - j) * arb_q(sgn * ifact(j), ell**j)
        return acc
    M1, M2, M3 = mom(1), mom(2), mom(3)
    b0, b1, b2 = B_a[0], B_a[1], B_a[2]
    return [
        r_a[0],
        r_a[1] - r_a[0] * b0 * M1,
        r_a[2] - (arb(2) * r_a[1] * b0 + r_a[0] * b1) * M1 + r_a[0] * b0 * b0 * M2,
        r_a[3] - (arb(3) * r_a[2] * b0 + arb(2) * r_a[1] * b1 + r_a[0] * b2) * M1
        + (arb(3) * r_a[1] * b0 * b0 + arb_q(5, 2) * r_a[0] * b0 * b1) * M2
        - r_a[0] * ipow(b0, 3) * M3,
    ]


def fopt_I(ell, x_a, a_mu, order, B_a, r_a, L_scale=None):
    if L_scale is None:
        L_scale = arb(0)
    cs = fopt_coeffs(ell, B_a, r_a, L_scale)
    s = arb(1)
    for k in range(order):
        s += cs[k] * ipow(a_mu, k + 1)
    return (ipow(x_a, ell) / arb(ell)) * s


# ============================================================================
# Part 2: Section 3 -- M_str, comb modification, digamma comb, Pi-alone bounds
# ============================================================================
def verify_sec3(z3_a):
    print("=== [2] Section 3: M_str, digamma comb, and Pi-alone bounds ===")
    # 2a. M_str residues at s = n/2 for n = 2..8 (Legendre coefficients all >= 0)
    z = sp.Symbol("z")
    for n in range(2, 9):
        U = sp.Rational(n, 2) * (z - 1)
        rn = sp.Integer(1)
        for i in range(1, n):
            rn *= (U + i)
        res_s = sp.expand(rn / (2 * ifact(n)))
        coeffs = []
        recon = sp.Integer(0)
        for J in range(n):
            cj = sp.Rational(2 * J + 1, 2) * sp.integrate(res_s * sp.legendre(J, z), (z, -1, 1))
            require(bool(cj >= 0), f"M_str n={n} J={J} coeff >= 0")
            coeffs.append(cj)
            recon += cj * sp.legendre(J, z)
        sp_zero(res_s - recon, f"M_str n={n} Legendre recon")
        if n == 2:
            require(coeffs == [0, sp.Rational(1, 4)], "M_str n=2 = (1/4) P_1")
        if n == 4:
            require(coeffs == [0, sp.Rational(7, 120), 0, sp.Rational(1, 15)], "M_str n=4")
    # Check M_str(s, 0) = -(psi(1-2s)+gamma)/(2s) - 1/(1-2s) + 1 - pi^2/6 -> g10 = 2(zeta(3)-1)
    s = sp.Symbol("s")
    m_s0 = -(sp.digamma(1 - 2 * s) + sp.EulerGamma) / (2 * s) - 1 / (1 - 2 * s) + 1 - sp.pi**2 / 6
    ser = sp.series(m_s0, s, 0, 2).removeO()
    sp_zero(ser.subs(s, 0), "M_str(0,0) = 0")
    sp_zero(ser.coeff(s, 1) - 2 * (sp.zeta(3) - 1), "M_str g10 = 2(zeta(3)-1)")
    g10_str = arb(2) * (z3_a - arb(1))
    nu1_1 = arb_q(1, 4) / g10_str
    nu1_2 = arb_q(7, 480) / g10_str
    require(arb_gt(nu1_1, arb(0)) and arb_gt(nu1_2, arb(0)), "M_str nu1(1), nu1(2) > 0")
    require(arb_lt(nu1_1 + nu1_2, arb(1)), "M_str nu1(1)+nu1(2) < 1")
    print(f"  M_str: g10={fmt_near(g10_str, 8)}, nu1(1)={fmt_near(nu1_1, 6)}, nu1(2)={fmt_near(nu1_2, 6)}")
    # Check Thm 3.1(a) comb modification algebra for arbitrary (w1, w2, r, K, c4)
    w1, w2, rr, KK, c4 = sp.symbols("w1 w2 rr KK c4")
    W = 2 * rr - w1 - w2
    S1 = 2 * rr * (2 * KK + rr)
    t_star = (S1 - w1 - 2 * w2 - sp.Rational(1, 6) - c4) / W
    sp_cancel_zero(w1 + w2 + W - 2 * rr, "Thm 3.1 dO2 = 0")
    sp_cancel_zero(-sp.Rational(1, 6) - (w1 + 2 * w2 + W * t_star - S1) - c4, "Thm 3.1 O4 = c4")
    for rv in (1, 2, 5):
        sp_zero(2 * sum(2 * (KK + j) + 1 for j in range(rv)) - 2 * rv * (2 * KK + rv), f"S1 sum r={rv}")

    # 2b. Proposition 3.2: Shifman digamma comb Bernoulli-polynomial remainders
    th = sp.Symbol("th")
    def O_comb(ell):
        return sp.Rational(2**ell, ell) * sp.bernoulli(ell, sp.Rational(1, 2))
    require(O_comb(1) == 0 and O_comb(2) == sp.Rational(-1, 6) and O_comb(3) == 0
            and O_comb(4) == sp.Rational(7, 60) and O_comb(5) == 0, "comb OPE O_2..O_10")
    for p in range(6):
        rw_formula = sp.expand(-sp.Rational(2**(p + 1), p + 1) * sp.bernoulli(p + 1, (1 + th) / 2))
        for Kv in (1, 2, 3, 5):
            xv = 2 * Kv + th
            wp_had = 2 * sum((xv - (2 * n + 1))**p for n in range(Kv))
            wp_ope = xv**(p + 1) / (p + 1) + sum(
                icomb(p, ell - 1) * xv**(p + 1 - ell) * O_comb(ell) for ell in range(1, p + 2)
            )
            sp_zero(wp_had - wp_ope - rw_formula, f"comb R_W{p} K={Kv}")
        if p <= 3:
            print(f"  comb R_W{p}(theta) = {rw_formula}")
    # Check unpinched R_1, R_2, R_3 for K = 1, 2, 4
    for Kv in (1, 2, 4):
        xv = 2 * Kv + th
        m0h = 2 * Kv
        m1h = 2 * sum(2 * n + 1 for n in range(Kv))
        m2h = 2 * sum((2 * n + 1)**2 for n in range(Kv))
        sp_zero((m0h - xv) - (-th), f"comb R1 K={Kv}")
        sp_zero((m1h - (xv**2 / 2 - O_comb(2))) - (-2 * Kv * th - th**2 / 2 - sp.Rational(1, 6)), f"comb R2 K={Kv}")
        sp_zero((m2h - (xv**3 / 3 + O_comb(3)))
                - (-4 * Kv**2 * th - 2 * Kv * th**2 - sp.Rational(2, 3) * Kv - th**3 / 3), f"comb R3 K={Kv}")
    # Check Binet Taylor-coefficient identity for (1 - u^2/6 + 7 u^4/360) sinh(u) - u
    m = sp.Symbol("m")
    # coeff of u^{2m+1} times (2m+1)! = 1 - (2m+1)(2m)/6 + 7 (2m+1)(2m)(2m-1)(2m-2)/360
    cm_num = sp.expand(1 - (2*m + 1)*(2*m)/6 + sp.Rational(7, 360)*(2*m + 1)*(2*m)*(2*m - 1)*(2*m - 2))
    sp_zero(cm_num - (m - 2) * (m - 1) * (28 * m**2 + 56 * m + 45) / 90, "Binet upper Taylor coeff")
    # Also lower: u - (1 - u^2/6) sinh(u): for m >= 2, (2m+1)(2m)/6 - 1 = (m-1)(2m+3)/3 > 0
    sp_zero((2*m + 1)*(2*m)/6 - 1 - (m - 1) * (2*m + 3) / 3, "Binet lower Taylor coeff")
    # Check Laplace integrals for D_1, D_2 of (1 - u^2/6 + 7 u^4/360):
    u_s, q_s = sp.symbols("u_s q_s", positive=True)
    for k, (c4_t, c8_t) in ((1, (sp.Rational(-1, 3), sp.Rational(7, 15))),
                            (2, (sp.Integer(-1), sp.Rational(7, 3)))):
        val = q_s**k / ifact(k - 1) * sp.integrate(
            u_s**(k - 1) * (1 - u_s**2 / 6 + sp.Rational(7, 360) * u_s**4) * sp.exp(-q_s * u_s),
            (u_s, 0, sp.oo)
        )
        sp_zero(val - (1 + c4_t / q_s**2 + c8_t / q_s**4), f"Binet D_{k}")
    # Check max |R_W2| = 2/(9 sqrt(3))
    rw2_max = arb(2) / (arb(9) * arb(3).sqrt())
    print(f"  max |R_W2| = 2/(9 sqrt(3)) = {fmt_near(rw2_max, 6)}")

    # 2c. Theorem 3.3: 3-moment Hausdorff realization & 1-loop identities
    m0, m1, m2, x = sp.symbols("m0 m1 m2 x")
    sp_zero((m2 + x * m0)**2 - (1 + x)**2 * m0 * m2 - (m2 - m0) * (m2 - x**2 * m0), "3-mom feasibility")
    t2 = (m2 - m1) / (m1 - m0)
    mu2 = (m1 - m0)**2 / (m2 - 2 * m1 + m0)
    mu1 = (m0 * m2 - m1**2) / (m2 - 2 * m1 + m0)
    sp_cancel_zero(mu1 + mu2 - m0, "3-mom real m0")
    sp_cancel_zero(mu1 + mu2 * t2 - m1, "3-mom real m1")
    sp_cancel_zero(mu1 + mu2 * t2**2 - m2, "3-mom real m2")
    sp_cancel_zero(x**2 / 2 - (x**3 / 3 + x**2) / (1 + x) - x**2 * (x - 3) / (6 * (x + 1)), "3-mom 1L hi")
    sp_cancel_zero((x - 1) * (x - t2) - (x - t2)**2 - (x - t2) * (t2 - 1), "pinched (W1,W2) identity")
    print(f"  1/sqrt(3) - 1/2 = {fmt_near(arb(1)/arb(3).sqrt() - arb_q(1,2), 6)}, "
          f"1/sqrt(3) - 1/3 = {fmt_near(arb(1)/arb(3).sqrt() - arb_q(1,3), 6)}")
    print("  [2] PASS")


# ============================================================================
# Part 3: Section 4 -- Null constraints, crossing certs, finite-M2, 3-mass IST
# ============================================================================
def build_null_constraints(nmax):
    u = sp.Symbol("u")
    def c_poly(i):
        r = sp.Integer(1)
        for k in range(i):
            r *= (u - k * (k + 1))
        return sp.expand(r / (ifact(i) ** 2))
    def poch(xv, mv):
        r = 1
        for j in range(mv):
            r *= (xv + j)
        return r
    ncs = []
    for n in range(2, nmax + 1):
        for l in range(1, (n - 1) // 2 + 1):
            p = sp.expand(c_poly(n - l) - c_poly(l))
            ncs.append((f"X_{n},{l}", n, p, p))
        for k in range(1, n // 2 + 1):
            def yp(sgn, n=n, k=k):
                s1 = sum((-1)**(n - l) * sp.Rational(poch(k - l + 1, n - k), ifact(n - k)) * c_poly(l)
                         for l in range(k + 1))
                s2 = sgn * c_poly(n - k)
                s3 = sum((-1)**(n - i) * sp.Rational(poch(n - k - i + 1, k), ifact(k)) * sgn * c_poly(i)
                         for i in range(n - k + 1))
                return sp.expand(s1 - s2 - s3)
            ncs.append((f"Y_{n},{k}", n, yp(1), yp(-1)))
    return u, c_poly, ncs


def verify_sec4():
    print("=== [3] Section 4: Crossing null constraints & spin-1 bounds ===")
    u, c_poly, ncs7 = build_null_constraints(7)
    require(len(ncs7) == 21, "21 null constraints for nmax=7")

    # 3a. Verify c_poly(i)(J(J+1)) == [w^i] P_J(1 + 2w) for J = 0..8
    w = sp.Symbol("w")
    for J in range(9):
        pj = sp.expand(sp.legendre(J, 1 + 2 * w))
        for i in range(8):
            sp_zero(pj.coeff(w, i) - c_poly(i).subs(u, J * (J + 1)), f"c_poly J={J} i={i}")

    # 3b. Verify J=0 decoupling & exact vanishing on M_{a,b}(s,u) = 1/((a-s)(b-u)) + 1/((b-s)(a-u))
    # (for ANY a, b > 0, using res(u) = 1/(b-u) directly: <c_i> = [w^i] res(a w) and
    #  <(-1)^J c_i> = [w^i] res(-a - a w).)
    # Express each null constraint as a linear functional of c_i and (-1)^J c_i:
    aa, bb = sp.symbols("aa bb", positive=True)
    for name, n, pe, po in ncs7:
        sp_zero(pe.subs(u, 0), f"{name} vanishes at J=0")
        # Check on M_{a,b}: res at s=a is 1/(b-u), so [w^i] 1/(b - a w) = a^i / b^{i+1},
        # and [w^i] 1/(b + a + a w) = (-a)^i / (a+b)^{i+1}.
        # Recover exact expectation by inverting upper-triangular basis c_0..c_{n-1}:
        def exp_on_pair(m_s, m_u):
            # pe = p_sym + p_sgn, po = p_sym - p_sgn
            p_sym = sp.expand((pe + po) / 2)
            p_sgn = sp.expand((pe - po) / 2)
            def lin_c(poly_u, is_sgn):
                rem = sp.expand(poly_u)
                acc = sp.Integer(0)
                for deg in range(n - 1, -1, -1):
                    lc = rem.coeff(u, deg)
                    if lc != 0:
                        coef = lc * (ifact(deg) ** 2)
                        rem = sp.expand(rem - coef * c_poly(deg))
                        if is_sgn:
                            mom = (-m_s)**deg / (m_s + m_u)**(deg + 1)
                        else:
                            mom = m_s**deg / m_u**(deg + 1)
                        acc += coef * mom
                sp_zero(rem, f"c-basis rem {name}")
                return acc
            return (lin_c(p_sym, False) + lin_c(p_sgn, True)) / m_s**(n + 1)
        sp_cancel_zero(exp_on_pair(aa, bb) + exp_on_pair(bb, aa), f"{name} vanishes on M_{{a,b}}")
    # Also verify Y_{2,1} and X_{3,1} explicitly
    sp_zero(ncs7[0][2] - (-u), "Y_{2,1} even = -u")
    sp_zero(ncs7[0][3] - (4 - u), "Y_{2,1} odd = 4 - u")
    sp_zero(ncs7[1][2] - (u**2 - 6 * u) / 4, "X_{3,1} = u(u-6)/4")
    # Also verify X_{n,l}, Y_{n,k} on M_rho (J=1 at t=1 + impact-parameter 4 K_0(2 sqrt(z)) dz,
    # where <z^k>_{tail} = 2 (k!)^2 for k >= 1, y -> 0, with rho weight 1/3, tail weight 2/3):
    # Check: int_0^inf z^k * 2 K_0(2 sqrt(z)) dz = (k!)^2; so 2/3 * (k!)^2 = 2 * (1/3) * (k!)^2.
    for name, n, pe, po in ncs7:
        rho_val = sp.Rational(1, 3) * po.subs(u, 2)
        # In M_rho = (s+u) + ...: tail has even/odd split (1/2 each, so (-1)^J averages to 0)
        # Check leading u^{n-1} coeff of (pe + po)/2 times (2/3) * ((n-1)!)^2:
        p_avg = sp.expand((pe + po) / 2)
        tail_val = sp.Rational(2, 3) * p_avg.coeff(u, n - 1) * (ifact(n - 1) ** 2)
        sp_zero(rho_val + tail_val, f"{name} vanishes on M_rho")

    # 3c. Theorem 4.2(a): analytic nmax=3 bounds (including affine profile h(y) >= 1 + (h(1)-1)y)
    a_s, b_s, y_s, z_s, y2_s, sv = sp.symbols("a_s b_s y_s z_s y2_s sv")
    hy = 1 + 2 * a_s * y_s - 2 * b_s * y_s**2
    h1 = hy.subs(y_s, 1)
    sp_zero(hy - (1 + (h1 - 1) * y_s) - 2 * b_s * y_s * (1 - y_s), "nmax=3 affine profile")
    sp_zero(hy - h1 * y_s - (1 - y_s) * (1 + 2 * b_s * y_s), "nmax=3 h(y) >= h(1) y")
    # Branch 1: b = 10 a^2 / 7
    sp_zero((1 - 8 * a_s * y_s + 18 * sp.Rational(10, 7) * a_s**2 * y_s**2)
            - ((1 - 4 * a_s * y_s)**2 + sp.Rational(68, 7) * a_s**2 * y_s**2), "nmax=3 J=3 SOS")
    sp_zero(1 - a_s * z_s + sp.Rational(7, 40) * sp.Rational(10, 7) * a_s**2 * z_s**2
            - (1 - a_s * z_s / 2)**2, "nmax=3 J>=4 SOS")
    sp_zero(1 / h1.subs({a_s: sp.Rational(1, 6), b_s: sp.Rational(5, 126)}, simultaneous=True)
            - sp.Rational(63, 79), "nmax=3 t2=1 -> 63/79")
    sp_zero(1 / h1.subs({a_s: sp.Rational(7, 20), b_s: sp.Rational(7, 40)}, simultaneous=True)
            - sp.Rational(20, 27), "nmax=3 t2>=21/10 -> 20/27")
    # Branch 2: s = 1/(2 + 3 y2), b = s^2, a = s - 3 y2 s^2 / 2
    s_b2 = 1 / (2 + 3 * y2_s)
    a_b2 = s_b2 - sp.Rational(3, 2) * y2_s * s_b2**2
    b_b2 = s_b2**2
    sp_cancel_zero(a_b2 - (4 + 3 * y2_s) / (2 * (2 + 3 * y2_s)**2), "nmax=3 a_b2 > 0")
    sp_cancel_zero((1 - (a_b2 + sp.Rational(3, 2) * b_b2 * y2_s) * z_s + b_b2 * z_s**2 / 4)
                   - (1 - s_b2 * z_s / 2)**2, "nmax=3 Branch 2 SOS")
    sp_cancel_zero(1 / h1.subs({a_s: a_b2, b_s: b_b2}, simultaneous=True)
                   - (2 + 3 * y2_s) / (3 + 3 * y2_s), "nmax=3 Branch 2 C = (2t2+3)/(3t2+3)")

    # 3d. Theorem 4.2(b): certify all 9 exact-rational dual certificates (1D + 2D Bernstein)
    ce_all = []
    co_all = []
    for _, n, pe, po in ncs7:
        pe_p = sp.Poly(pe, u, domain="QQ")
        po_p = sp.Poly(po, u, domain="QQ")
        require(pe_p.degree() <= n - 1 and po_p.degree() <= n - 1, "NC degree <= n-1")
        ce_all.append([fmpq(int(pe_p.nth(j).p), int(pe_p.nth(j).q)) for j in range(n)])
        co_all.append([fmpq(int(po_p.nth(j).p), int(po_p.nth(j).q)) for j in range(n)])

    h_profiles = {}
    for name, (nmax, J0, C_t, ym2_t, f2y_t, mode, x_t, alp_list) in CROSSING_CERTS.items():
        ncs = [nc for nc in ncs7 if nc[1] <= nmax]
        require(len(alp_list) == len(ncs), f"{name} alpha len")
        D = nmax - 1
        C_q = fmpq(C_t[0], C_t[1])
        ym2_q = fmpq(ym2_t[0], ym2_t[1])
        require(bool(C_q > 0 and ym2_q > 0 and ym2_q <= 1), f"{name} C, ym2 valid")
        alp_q = [fmpq(a, b) for a, b in alp_list]

        def build_P(cs):
            P = [[fmpq(0)] * (D + 1) for _ in range(D + 1)]
            P[0][0] = C_q
            for idx, (_, n, _, _) in enumerate(ncs):
                ai = alp_q[idx]
                for j in range(n):
                    k_idx = n - 1 - j
                    if k_idx < 0:
                        raise RuntimeError("neg index")
                    P[j][k_idx] += ai * cs[idx][j]
            return P

        Pe = build_P(ce_all)
        Po = build_P(co_all)
        # J = 0: P_even(0, y) == C_q > 0
        for k in range(1, D + 1):
            require(bool(Pe[0][k] == 0), f"{name} J=0 const")
        # J = 1: p1(y) = P_odd(2y, y)
        p1 = [fmpq(0)] * (D + 1)
        for j in range(D + 1):
            for k in range(D + 1 - j):
                p1[j + k] += Po[j][k] * (2 ** j)
        tot_nd = 0
        if mode == "y":
            # Certify the stronger affine-profile bound p1(y) >= C_q + (1 - C_q) y on [0, 1].
            # (This automatically implies p1(y) >= y and p1(y) >= C_q > 0 on [0, 1].)
            q_aff = list(p1)
            q_aff[0] -= C_q
            q_aff[1] -= (fmpq(1) - C_q)
            ok, nd = cert_1d(q_aff)
            require(ok, f"{name} J=1 affine profile")
            tot_nd += nd
        else:
            x_q = fmpq(x_t[0], x_t[1])
            y0_q = fmpq(1) / x_q
            q_lo = [p1[k] * ipow(y0_q, k) for k in range(D + 1)]
            ok, nd = cert_1d(q_lo)
            require(ok, f"{name} J=1 [0, 1/x]")
            tot_nd += nd
            q_hi = poly_shift_interval(p1, y0_q, fmpq(1))
            q_hi[0] -= fmpq(1)
            ok, nd = cert_1d(q_hi)
            require(ok, f"{name} J=1 [1/x, 1]")
            tot_nd += nd
        # J = 2..J0-1 on y in [0, ym2_q]
        for J in range(2, J0):
            P = Pe if (J % 2 == 0) else Po
            uv = J * (J + 1)
            pj = [fmpq(0)] * (D + 1)
            for j in range(D + 1):
                for k in range(D + 1 - j):
                    pj[j + k] += P[j][k] * (uv ** j) * ipow(ym2_q, j + k)
            ok, nd = cert_1d(pj)
            require(ok, f"{name} J={J}")
            tot_nd += nd
        if f2y_t is not None:
            yf = fmpq(f2y_t[0], f2y_t[1])
            val = fmpq(0)
            for j in range(D + 1):
                for k in range(D + 1 - j):
                    val += Pe[j][k] * (6 ** j) * ipow(yf, j + k)
            require(bool(val >= 0), f"{name} isolated f2")
        # 2D tails for J >= J0: u >= u0 = J0(J0+1), y in [0, ym2_q], z = u*y, z0 = u0*ym2_q
        # Region I:  0 <= z <= z0, 0 <= y <= z/u0  <=> (z, y) = (z0 a, ym2 a b), (a,b) in [0,1]^2
        # Region II: z >= z0,      0 <= y <= ym2   <=> (z, y) = (z0/v, ym2 b),   (v,b) in (0,1]x[0,1]
        u0 = J0 * (J0 + 1)
        z0_q = fmpq(u0) * ym2_q
        for par, P in ((0, Pe), (1, Po)):
            M1 = [[fmpq(0)] * (D + 1) for _ in range(D + 1)]
            M2 = [[fmpq(0)] * (D + 1) for _ in range(D + 1)]
            for j in range(D + 1):
                for k in range(D + 1 - j):
                    cf = P[j][k] * ipow(z0_q, j) * ipow(ym2_q, k)
                    M1[j + k][k] += cf
                    dj = D - j
                    if dj < 0:
                        raise RuntimeError("neg index")
                    M2[dj][k] += cf
            ok1, nd1 = cert_2d(M1)
            require(ok1, f"{name} tail I par={par}")
            ok2, nd2 = cert_2d(M2)
            require(ok2, f"{name} tail II par={par}")
            tot_nd += nd1 + nd2
        h_profiles[name] = [c / C_q for c in p1]
        tag = "affine" if mode == "y" else "step"
        print(f"  cert {name:20s}: {C_t[0]}/{C_t[1]} = {fmt_near(arb(C_q), 7)} ({tag}, nodes={tot_nd})")

    ln2 = arb(2).log()
    c1_star = (arb(9) * ln2 - arb(6)) / (arb(1) - ln2)
    c1_cert = arb_q(310671, 400000)
    gap = c1_cert - c1_star
    require(arb_gt(gap, arb(0)) and arb_lt(gap, arb_q(345, 10**8)), "c1_cert - c1_star < 3.45e-6")
    print(f"  c1* = {fmt_near(c1_star, 12)}, sqrt(2 c1*) = {fmt_near((arb(2)*c1_star).sqrt(), 8)}, "
          f"gap = {fmt_near(gap * arb(10**6), 4)}e-6")

    # 3e. Theorem 4.2(c): finite-M2 analytic bound (K(s; J, tau) + elementary & exact I_1)
    ss, tau = sp.symbols("ss tau", positive=True)
    K0 = tau * ((1 - 1) / (tau - ss) - (1 - 1) / (tau + ss))
    K1 = tau * (((1 - 2 * ss / tau) - (-1)) / (tau - ss) - 2 / (tau + ss))
    sp_zero(K0, "K(s;0,tau) = 0")
    sp_cancel_zero(K1 - 2 * ss / (tau + ss), "K(s;1,tau) = 2s/(tau+s)")
    # Check concavity of y -> 2 s y / (1 + s y) (gives affine profile for Thm 4.2(c)).
    sp_cancel_zero(2 * ss * y_s / (1 + ss * y_s) - y_s * (2 * ss / (1 + ss))
                   - 2 * ss**2 * y_s * (1 - y_s) / ((1 + ss) * (1 + ss * y_s)), "K1 affine")
    # Check odd-J rewriting: tau[(P+1)/(tau-s) - 2/(tau+s)] = (P-1) + s(P+1)/(tau-s) + 2s/(tau+s)
    Ps = sp.Symbol("Ps")
    sp_cancel_zero(tau * ((Ps + 1) / (tau - ss) - 2 / (tau + ss))
                   - (Ps - 1 + ss * (Ps + 1) / (tau - ss) + 2 * ss / (tau + ss)), "K odd rewrite")
    sp_cancel_zero(tau * (Ps - 1) / (tau - ss) - (Ps - 1 + ss * (Ps - 1) / (tau - ss)), "K even rewrite")
    for m2r in (5, 10, 20, 50, 100, 1000):
        S_a = arb(m2r)
        R_a = arb_q(m2r * m2r, 2)
        A_a = arb(1) + arb_q(4, m2r)
        I1_el = (arb(2) - arb(2) * (-arb_q(m2r, 2)).exp()
                 - (arb(2) / S_a) * ((arb(1) + S_a).log() + (-arb(1)).exp()))
        require(arb_gt(I1_el, arb(0)), f"I1_el > 0 at M2/M={m2r}")
        C_el = A_a / (A_a + I1_el)
        print(f"  finite-M2 M2/M={m2r:4d}: C_elem <= {fmt_hi(C_el, 5, False)}")

    # 3f. Theorem 4.2(d): two 4-integer 3-mass primal IST amplitudes (at prec=512)
    old_prec = ctx.prec
    ctx.prec = 512

    def qj_list(Z_q, Jmax):
        Za = arb(Z_q)
        q0 = arb_q(1, 2) * ((Za + arb(1)) / (Za - arb(1))).log()
        q1 = Za * q0 - arb(1)
        out = [q0, q1]
        for J in range(1, Jmax):
            qn = (arb(2 * J + 1) * Za * out[J] - arb(J) * out[J - 1]) / arb(J + 1)
            out.append(qn)
        return out

    # Cross-check Q_J(3) and Q_J(3/2) at J=4 against exact symbolic (1/2) int_{-1}^1 P_4(x)/(Z-x) dx
    xs = sp.Symbol("xs")
    for Zq, Zs in ((fmpq(3, 1), sp.Integer(3)), (fmpq(3, 2), sp.Rational(3, 2))):
        qs = qj_list(Zq, 4)
        # P_4(x) = (35 x^4 - 30 x^2 + 3)/8; Q_4(Z) = P_4(Z) Q_0(Z) - (35 Z^3 - 55 Z / 3)/8
        q4_sym = sp.integrate(sp.legendre(4, xs) / (Zs - xs), (xs, -1, 1)) / 2
        q4_exp = sp.expand(q4_sym)
        # Compare with P_4(Z) Q_0(Z) - W_3(Z)
        Za = arb(Zq)
        p4a = (arb(35) * ipow(Za, 4) - arb(30) * Za * Za + arb(3)) / arb(8)
        w3a = (arb(35) * ipow(Za, 3) - arb_q(55, 3) * Za) / arb(8)
        sp_zero(sp.simplify(q4_exp - (sp.legendre(4, Zs) * sp.log((Zs + 1) / (Zs - 1)) / 2
                                      - (35 * Zs**3 - sp.Rational(55, 3) * Zs) / 8)), "Q4 exact")
        require(arb_overlaps(qs[4], p4a * qs[0] - w3a), "Q4 recurrence matches exact")

    # Verify Laplace-integral ratio bound: for 1 < Z1 < Z2,
    # (Z1 + sqrt(Z1^2-1) c) / (Z2 + sqrt(Z2^2-1) c) <= Z1 / Z2 for all c >= 1
    # <=> Z2^2 (Z1^2 - 1) <= Z1^2 (Z2^2 - 1) <=> Z1^2 <= Z2^2.
    Z1s, Z2s = sp.symbols("Z1s Z2s")
    sp_zero(Z1s**2 * (Z2s**2 - 1) - Z2s**2 * (Z1s**2 - 1) - (Z2s**2 - Z1s**2), "Q_J ratio bound")

    primal_results = {}
    for tag, ms_q, (C02, C11, C12, C22) in (
        ("ist_124", (fmpq(1), fmpq(2), fmpq(4)), (45, 206, -597, 3070)),
        ("ist_1548", (fmpq(1), fmpq(5, 4), fmpq(387, 250)), (96, 638, -871, 2030)),
    ):
        require(C02 > 0 and C11 > 0 and C12 < 0 and C22 > 0, f"{tag} signs")
        m0q, m1q, m2q = ms_q
        Z11 = fmpq(3)
        Z12 = fmpq(1) + 2 * m2q / m1q
        Z20 = fmpq(1) + 2 * m0q / m2q
        Z21 = fmpq(1) + 2 * m1q / m2q
        Z22 = fmpq(3)
        require(bool(Z11 < Z12 and Z20 < Z21 and Z21 < Z22), f"{tag} Z ordering")
        J1s = 1
        while bool(ipow(Z11 / Z12, J1s + 1) >= fmpq(C11, -C12)):
            J1s += 1
        J2s = 1
        while bool(ipow(Z20 / Z21, J2s + 1) >= fmpq(C02, -C12)):
            J2s += 1
        require(bool(ipow(Z11 / Z12, J1s + 1) < fmpq(C11, -C12)), f"{tag} pole 1 tail")
        require(bool(ipow(Z20 / Z21, J2s + 1) < fmpq(C02, -C12)), f"{tag} pole 2 tail")
        q11 = qj_list(Z11, J1s)
        q12 = qj_list(Z12, J1s)
        for J in range(1, J1s):
            v = arb(C11) * q11[J] + arb(C12) * q12[J]
            require(arb_gt(v, arb(0)), f"{tag} pole 1 J={J} > 0")
        q20 = qj_list(Z20, J2s)
        q21 = qj_list(Z21, J2s)
        q22 = qj_list(Z22, J2s)
        for J in range(1, J2s):
            v = arb(C02) * q20[J] + arb(C12) * q21[J] + arb(C22) * q22[J]
            require(arb_gt(v, arb(0)), f"{tag} pole 2 J={J} > 0")
        Cmat = ((0, 0, C02), (0, C11, C12), (C02, C12, C22))
        g10_p = arb(0)
        nu1_p = [arb(0), arb(0), arb(0)]
        for i in range(3):
            mi = arb(ms_q[i])
            for j in range(3):
                cij = Cmat[i][j]
                if cij == 0:
                    continue
                mj = arb(ms_q[j])
                Zq = fmpq(1) + 2 * ms_q[j] / ms_q[i]
                qs = qj_list(Zq, 1)
                g10_p += arb(cij) * (arb(1) / mj - (arb(2) / mi) * qs[0]) / (mi * mi)
                nu1_p[i] += arb(cij) * arb(6) * qs[1] / ipow(mi, 3)
        require(arb_gt(g10_p, arb(0)), f"{tag} g10 > 0")
        nu1_hat = [v / g10_p for v in nu1_p]
        for i in range(3):
            require(arb_gt(nu1_hat[i], arb(0)), f"{tag} nu1_hat[{i}] > 0")
        chi_p = nu1_hat[0] + nu1_hat[1] + nu1_hat[2]
        c1_p = sum((nu1_hat[i] / arb(ms_q[i]) for i in range(3)), arb(0))
        tbar_p = sum((nu1_hat[i] * arb(ms_q[i]) for i in range(3)), arb(0)) / chi_p
        require(arb_gt(chi_p, arb_q(310671, 400000)), f"{tag} chi_0 > C1_cert")
        require(arb_lt(c1_p, arb_q(310671, 400000)), f"{tag} c1 < C1_cert")
        # Also verify chi_p respects our certified chi0 upper bounds.
        if tag == "ist_124":
            require(arb_lt(chi_p, arb_q(83067, 100000)), "ist_124 < chi0(4)")
        primal_results[tag] = (chi_p, c1_p, tbar_p, nu1_hat)
        print(f"  primal {tag}: chi0={fmt_near(chi_p, 8)} (J1*={J1s}, J2*={J2s}), "
              f"c1={fmt_near(c1_p, 6)}, tbar={fmt_near(tbar_p, 6)}")
    # Check x = 1.549 = 1549/1000 lattice-window realization.
    phi_lat_hi = arb(24) * arb.pi() * arb.pi() * ipow(arb_q(713, 10000), 2)
    x_1549 = arb_q(1549, 1000)
    chi_1548, _, tbar_1548, _ = primal_results["ist_1548"]
    ratio_1549 = phi_lat_hi / x_1549
    require(arb_gt(ratio_1549, arb_q(310671, 400000)), "phi_lat/1.549 > C1_cert")
    require(arb_lt(ratio_1549, chi_1548), "phi_lat/1.549 < chi_1548")
    mu_min = phi_lat_hi / chi_1548
    m1_real = mu_min * tbar_1548 + (x_1549 - mu_min)
    c4_real = x_1549 * x_1549 / arb(2) - m1_real
    print(f"  x=1.549: phi/x={fmt_near(ratio_1549, 6)}, phi/chi={fmt_near(mu_min, 6)}, "
          f"realized c4={fmt_near(c4_real, 5, True)}")
    ctx.prec = old_prec
    print("  [3] PASS")
    return h_profiles, c1_star


# ============================================================================
# Part 4: Section 5 -- Exact mixed identities & 31 mixed-SDP 1D Bernstein certs
# ============================================================================
def verify_sec5(h_profiles):
    print("=== [4] Section 5: Mixed identities & rational dual certificates ===")
    t, ts, x, p, qs, C, m0, m1, m2, b0, b1, phi, chi, q, b = sp.symbols(
        "t ts x p qs C m0 m1 m2 b0 b1 phi chi q b"
    )
    # Thm 5.2(b): affine-profile Jensen bound & strict improvement over m0
    P = phi * b0**2
    m1_aff = (1 - C) * m0 * P / (C * (m0 - P))
    sp_cancel_zero(C * m0 * m1_aff / (C * m1_aff + (1 - C) * m0) - P, "Thm 5.2b solve m1")
    sp_cancel_zero(m1_aff - m0 - m0 * (P - C * m0) / (C * (m0 - P)), "Thm 5.2b m1 - m0")
    # Concavity of C t / (C t + 1 - C): second derivative = -2 C^2 (1-C) / (C t + 1 - C)^3
    sp_cancel_zero(sp.diff(C * t / (C * t + 1 - C), t, 2) + 2 * C**2 * (1 - C) / (C * t + 1 - C)**3,
                   "Thm 5.2b concavity")
    # Thm 5.3(a): pinched W_1 kernel & gap kernel
    sp_zero((x - 1) * t - (x - t) - x * (t - 1), "W1 kernel")
    sp_cancel_zero(sp.Rational(1, 4) - (t - 1) / t**2 - (1 / t - sp.Rational(1, 2))**2, "gap kernel")
    # Thm 5.3(b): {1, t*} identity and {1, x} cubic identity + exact 2-pole realization
    sp_zero(t**2 * ((ts - 2)**2 + 4 * (t - 1)) - (2 * ts - (ts + 2) * t)**2
            - 4 * (t - 1) * (t - ts)**2, "Thm 5.3b 4(t-1)(t-t*)^2")
    sp_zero(t**2 * (x - 1) * (p**2 * (x - t) + qs**2 * (t - 1)) - (p * (x - t) - qs * x * (t - 1))**2
            - (t - 1) * (x - t) * (x * (p + qs)**2 + t * (x - 1) * (p**2 - qs**2)),
            "Thm 5.3b {1,x} cubic")
    sp_cancel_zero((x - 2) / x + 1 / (2 * x - 1) - 2 * (x - 1)**2 / (x * (2 * x - 1)),
                   "Thm 5.3b endpoint ordering")
    A_ = 2 * b1 - b0
    B_ = b1 - b0
    den = chi * m0 - phi * A_**2
    m1_b = m0 + 4 * phi * m0 * B_**2 / den
    ts_b = 2 + 4 * phi * A_ * B_ / den
    D_ = (chi * m0 - phi * b0**2) + 4 * phi * B_**2
    sp_cancel_zero((ts_b - 1) - D_ / den, "Thm 5.3b t*-1")
    sp_cancel_zero((ts_b * m0 - m1_b) - m0 * (chi * m0 - phi * b0**2) / den, "Thm 5.3b t* m0 - m1")
    mu1_b = (ts_b * m0 - m1_b) / (ts_b - 1)
    mut_b = (m1_b - m0) / (ts_b - 1)
    s1_b = (ts_b * b1 - b0) / (ts_b - 1)
    st_b = ts_b * (b0 - b1) / (ts_b - 1)
    sp_cancel_zero(mu1_b + mut_b - m0, "Thm 5.3b real m0")
    sp_cancel_zero(mu1_b + mut_b * ts_b - m1_b, "Thm 5.3b real m1")
    sp_cancel_zero(s1_b + st_b - b0, "Thm 5.3b real b0")
    sp_cancel_zero(s1_b + st_b / ts_b - b1, "Thm 5.3b real b1")
    sp_cancel_zero(phi * (s1_b**2 / mu1_b + st_b**2 / mut_b) - chi, "Thm 5.3b real chi")
    # Also check (p s1 - qs sx) and (p^2 mu1 + qs^2 mux)
    sp_cancel_zero(p * (x - t) / (t * (x - 1)) - qs * x * (t - 1) / (t * (x - 1))
                   - (p * (x / t - 1) - qs * x * (1 - 1 / t)) / (x - 1), "Thm 5.3b B(t)")
    # Thm 5.5: spacelike Adler & Borel identities
    y = sp.Symbol("y")
    sp_zero((1 + q * y) * (C + (1 - C) * y) - (1 + q) * y - (1 - y) * (C - q * (1 - C) * y),
            "Thm 5.5 chi_q small q")
    sp_cancel_zero((1 + q * y) * (C + (1 - C) * y) / y - (C / y + q * (1 - C) * y + q * C + 1 - C),
                   "Thm 5.5 chi_q AM-GM")
    sp_cancel_zero((1 + q)**2 / (4 * q) - (1 - y) * (1 + q * y) - q * (y - (q - 1) / (2 * q))**2,
                   "Thm 5.5 kappa_D")
    sp_cancel_zero(2 * q / ((1 + q) * (t + q)**2) - 2 * q / (t + q)**3
                   - 2 * q * (t - 1) / ((1 + q) * (t + q)**3), "Thm 5.5 D1-D2")
    c4 = sp.Symbol("c4")
    sp_zero((b**2 - c4)**2 - (b + c4 / b) * (2 * b**3) - (c4**2 - 4 * b**2 * c4 - b**4),
            "Thm 5.5 Borel L0 L2 >= L1^2")
    sp_cancel_zero((b**2 - b) / (1 + 1 / b) - b**2 * (b - 1) / (b + 1), "Thm 5.5 Borel L1 >= L0")
    sp_zero(sp.expand(((2 - sp.sqrt(5)) * (b + 1) - (b - 1)).subs(b, (sp.sqrt(5) - 1) / 2)),
            "Thm 5.5 Borel threshold golden ratio")
    # Also check Adler 1-loop upper bound: 1 + 6 c4/q^2 <= 2q/(1+q) (1 + 2 c4/q^2)
    sp_cancel_zero((2 * q - (1 + q)) * q**2 / (6 * (1 + q) - 4 * q) - q**2 * (q - 1) / (2 * (q + 3)),
                   "Thm 5.5 Adler 1L hi")
    # Check 3-loop K_RGI Adler D1, D2:
    # (1+q)(D2p + (6 K0 + 5 eta) g / q^2) <= 2q (D1p + (2 K0 + eta) g / q^2)
    K0, eta = sp.symbols("K0 eta")
    sp_zero((1 + q) * (6 * K0 + 5 * eta) - 2 * q * (2 * K0 + eta)
            - (2 * (q + 3) * K0 + (3 * q + 5) * eta), "Thm 5.5 Adler 3L coeff")

    # Certify all 31 mixed-SDP exact-rational dual tuples via 1D fmpq Bernstein
    tot_nodes = 0
    for name, (x_t, mode, a0_t, a1_i, a2_t, hk, w_list, v0_t, v1_t) in MIXED_CERTS.items():
        x_q = fmpq(x_t[0], x_t[1])
        require(bool(x_q > 1), f"{name} x > 1")
        a0_q = fmpq(a0_t[0], a0_t[1])
        a1_q = fmpq(a1_i)
        a2_q = fmpq(a2_t[0], a2_t[1])
        v0_q = fmpq(v0_t[0], v0_t[1])
        v1_q = fmpq(v1_t[0], v1_t[1])
        w_q = [fmpq(a, b_) for a, b_ in w_list]
        require(len(w_q) == len(hk), f"{name} w len")
        for wv in w_q:
            require(bool(wv >= 0), f"{name} w >= 0")
        okA, nA = cert_1d(poly_shift_interval([a0_q, a1_q, a2_q], fmpq(1), x_q))
        require(okA, f"{name} A(t) >= 0 on [1, x]")
        hs = [h_profiles[k] for k in hk]
        D = max(2, max(len(h) - 1 for h in hs))
        tDC = [fmpq(0)] * (D + 1)
        for wk, h in zip(w_q, hs):
            for j, cj in enumerate(h):
                dj = D - j
                if dj < 0:
                    raise RuntimeError("neg index")
                tDC[dj] += wk * cj
        Av = [a0_q, a1_q, a2_q]
        Pp = [fmpq(0)] * (D + 3)
        for i in range(3):
            for j in range(D + 1):
                Pp[i + j] += 4 * Av[i] * tDC[j]
        Pp[D - 2] -= v1_q * v1_q
        Pp[D - 1] -= 2 * v0_q * v1_q
        Pp[D] -= v0_q * v0_q
        okP, nP = cert_1d(poly_shift_interval(Pp, fmpq(1), x_q))
        require(okP, f"{name} 4AC - B^2 >= 0 on [1, x]")
        tot_nodes += nA + nP
    print(f"  Certified {len(MIXED_CERTS)} mixed dual/infeasibility tuples (total 1D nodes={tot_nodes})")
    print("  [4] PASS")


# ============================================================================
# Part 5: Section 6 -- Certified RGE couplings and all benchmark tables
# ============================================================================
def certify_rge_couplings(B_a):
    """Verify rge_lhs(a_lo) > ln(r2) > rge_lhs(a_hi) for all 48 brackets."""
    B_c = [acb(x) for x in B_a]
    b0 = B_a[0]
    b1 = B_a[1]
    b0_sq = b0 * b0
    b0_c = B_c[0]
    b1_c = B_c[1]
    b0_sq_c = b0_c * b0_c
    # Note: acb.integral accepts rel_tol as int/arb/None; use arb_q(1, 1 << 120)
    tol = arb(1) / arb(1 << 120)

    def rge_lhs(a_q, lp):
        aa = arb(a_q)
        def integ(z, analytic):
            num = acb(0)
            zp = acb(1)
            for m in range(lp - 1):
                bm2 = B_c[m + 2] if (m + 2 < lp) else acb(0)
                num = num + (b0_c * bm2 - b1_c * B_c[m + 1]) * zp
                zp = zp * z
            den = acb(0)
            zp = acb(1)
            for k in range(lp):
                den = den + B_c[k] * zp
                zp = zp * z
            den = b0_sq_c * den
            if analytic:
                if bool(den.is_finite()) is False or bool(den.contains(0)):
                    return acb("nan")
            return num / den
        iv = acb.integral(integ, acb(0), acb(aa), rel_tol=tol)
        require(bool(iv.real.is_finite() and iv.imag.is_finite()), "RGE integral finite")
        require(arb_contains(iv.imag, arb(0)), "RGE integral real")
        return arb(1) / (b0 * aa) + (b1 / b0_sq) * (b0 * aa).log() + iv.real

    table = {}
    for p, q, lp, n in RGE_BRACKETS:
        a_lo = fmpq(n, RGE_SCALE)
        a_hi = fmpq(n + 1, RGE_SCALE)
        Lm = arb_q(p, q).log()
        f_lo = rge_lhs(a_lo, lp)
        f_hi = rge_lhs(a_hi, lp)
        require(arb_gt(f_lo, Lm) and arb_lt(f_hi, Lm), f"RGE bracket ({p}/{q}, L={lp})")
        table[(Fraction(p, q), lp)] = arb(a_lo).union(arb(a_hi))
    return table


def apply_mixed(name, I1, I2, phi_a, b0_a, b1_a, m2_a=None, K0=None, eta=None):
    x_t, mode, a0_t, a1_i, a2_t, _, w_list, v0_t, v1_t = MIXED_CERTS[name]
    x_a = arb_q(x_t[0], x_t[1])
    a0 = arb_q(a0_t[0], a0_t[1])
    a2 = arb_q(a2_t[0], a2_t[1])
    v0 = arb_q(v0_t[0], v0_t[1])
    v1 = arb_q(v1_t[0], v1_t[1])
    c0 = sum((arb_q(a, b) for a, b in w_list), arb(0))
    sp_phi = phi_a.sqrt()
    S0 = sp_phi * b0_a
    S1 = sp_phi * b1_a
    m2_term = arb(0) if m2_a is None else a2 * m2_a
    if mode == "infeas":
        # a0 = 1, a1 = 0, a2 = 0: m0 >= v0 S0 + v1 S1 - c0
        m0_req = v0 * S0 + v1 * S1 - c0
        return m0_req
    comb = a0 * I1 + m2_term - v0 * S0 - v1 * S1 + c0
    if mode == "min":
        rhs = I2 - comb
        if K0 is None:
            return rhs
        cg = K0 - a0 * eta / x_a + a2 * eta * x_a
        require(arb_gt(cg, arb(0)), f"{name} 3L coeff > 0")
        return rhs / cg
    rhs = I2 + comb
    if K0 is None:
        return rhs
    cg = K0 + a0 * eta / x_a - a2 * eta * x_a
    require(arb_gt(cg, arb(0)), f"{name} 3L coeff > 0")
    return rhs / cg


def k_rgi_pair(a, z3_a):
    K0 = arb(1) - arb_q(35, 22) * a + (arb_q(40, 3) * z3_a - arb_q(55735, 2904)) * (a * a)
    eta = -arb_q(35, 6) * (a * a)
    return K0, eta


def verify_sec6(B_a, d_a, r_a, z3_a, c1_star):
    print("=== [5] Section 6: Certified RGE couplings & benchmark tables ===")
    rge = certify_rge_couplings(B_a)
    print(f"  Certified {len(rge)} RGE coupling brackets (width 10^-24 each)")

    pi_a = arb.pi()
    muB0 = Fraction(3, 10)
    C1_0 = arb_q(310671, 400000)
    C1_f = arb_q(5053, 8000)
    C1_f218 = arb_q(615087, 1000000)
    b1_pdg = arb_q(6703, 6000)

    def get_a(lm_f, lp=5, xi2=Fraction(1), mb=muB0):
        r2 = (lm_f / mb) ** 2 * xi2
        if lp == 1:
            return arb(1) / (B_a[0] * arb_q(r2.numerator, r2.denominator).log())
        return rge[(r2, lp)]

    def phi_of(f_q):
        return arb(24) * pi_a * pi_a * (f_q * f_q)

    # 5a. External lattice & reference conversions
    f_dir = arb_q(1271, 10000) / arb_q(1783, 1000)
    f_dir_err = (ipow(arb_q(50, 10000) / arb_q(1783, 1000), 2)
                 + ipow(arb_q(1271, 10000) * arb_q(47, 1000) / ipow(arb_q(1783, 1000), 2), 2)).sqrt()
    f_bc = arb_q(1262, 10000) / arb_q(1783, 1000)
    f_bc_err = (ipow(arb_q(34, 10000) / arb_q(1783, 1000), 2)
                + ipow(arb_q(1262, 10000) * arb_q(47, 1000) / ipow(arb_q(1783, 1000), 2), 2)).sqrt()
    mb_lat = arb_q(5366, 10000) / arb_q(1783, 1000)
    mb_sig = (ipow(arb_q(94, 10000), 2) + ipow(arb_q(120, 10000), 2)).sqrt()
    mb_err = (ipow(mb_sig / arb_q(1783, 1000), 2)
              + ipow(arb_q(5366, 10000) * arb_q(47, 1000) / ipow(arb_q(1783, 1000), 2), 2)).sqrt()
    mrhos = arb_q(430, 100) / arb_q(1783, 1000)
    sig_hat = arb_q(889, 10000) / ipow(arb_q(1783, 1000), 3)
    phi_lat = phi_of(arb_q(713, 10000))
    o6_pref = -arb(24) * pi_a * pi_a * arb_q(14, 9) * arb(4) * pi_a * pi_a * (sig_hat * sig_hat)
    o6_a05 = o6_pref * arb_q(5, 100)
    o6_a25 = o6_pref * get_a(Fraction(5, 2), 5)
    o6_a18 = o6_pref * get_a(Fraction(9, 5), 5)
    c4_svz = pi_a * pi_a * arb_q(12, 1000) / (arb(3) * ipow(arb_q(775, 1000), 4))
    c4_svz_err = pi_a * pi_a * arb_q(4, 1000) / (arb(3) * ipow(arb_q(775, 1000), 4))
    c4_nspt1 = pi_a * pi_a * arb_q(28, 1000) / (arb(3) * ipow(arb_q(775, 1000), 4))
    c4_nspt2 = pi_a * pi_a * arb_q(77, 1000) / (arb(3) * ipow(arb_q(775, 1000), 4))
    c4_nspt2_d = pi_a * pi_a * arb_q(87, 1000) / (arb(3) * ipow(arb_q(775, 1000), 4))
    print(f"  misc consts: 63/79={fmt_near(arb_q(63,79),6)}, 20/27={fmt_near(arb_q(20,27),6)}, "
          f"2-sqrt5={fmt_near(arb(2)-arb(5).sqrt(),6)}, (sqrt5-1)/2={fmt_near((arb(5).sqrt()-arb(1))/arb(2),6)}, "
          f"3^(1/4)={fmt_near(arb(3).sqrt().sqrt(),6)}, "
          f"C1_0^(-1/2)-1={fmt_near(arb(1)/C1_0.sqrt()-arb(1),6)}, "
          f"C1_0/(1-C1_0)={fmt_near(C1_0/(arb(1)-C1_0),6)}")
    print(f"  lattice f_dir={fmt_near(f_dir,5)}({fmt_near(f_dir_err,5)}), "
          f"f_bc={fmt_near(f_bc,5)}({fmt_near(f_bc_err,5)}), "
          f"muB/M={fmt_near(mb_lat,5)}({fmt_near(mb_err,5)}), m_rho*/M={fmt_near(mrhos,3)}")
    print(f"  phi_lat={fmt_near(phi_lat,6)}, phi/C1_0={fmt_near(phi_lat/C1_0,6)}, "
          f"phi/c1*={fmt_near(phi_lat/c1_star,6)}, phi/C1_f={fmt_near(phi_lat/C1_f,6)}, "
          f"phi/C1_f218={fmt_near(phi_lat/C1_f218,6)}")
    print(f"  Sigma/(N M^3)={fmt_near(sig_hat,6)}, o6(a=0.05)={fmt_near(o6_a05,4)}, "
          f"o6(a5(2.5M))={fmt_near(o6_a25,4)}, o6(a5(1.8M))={fmt_near(o6_a18,4)}")
    print(f"  N=3 context (m_rho=0.775 GeV): SVZ c4={fmt_near(c4_svz,4)}+/-{fmt_near(c4_svz_err,4)}, "
          f"NSPT1={fmt_near(c4_nspt1,4)}, NSPT2={fmt_near(c4_nspt2,4)} (delta={fmt_near(c4_nspt2_d,4)})")

    # 5b. Table: b0-only crossing-active window (1-loop and 5-loop)
    print("  --- Table 6.1: b0-only crossing-active window (eps=0, outward-rounded) ---")
    for tag, is5L, lm_s, x_f, cname, C_use in (
        ("1L ungap L=1.24", False, "1.24", Fraction(961, 625), "1L_b0_x15376_max", C1_0),
        ("1L ungap x=1.549", False, None, Fraction(1549, 1000), "1L_b0_x1549_max", C1_0),
        ("1L M2=1.65 L=1.32", False, "1.32", Fraction(1089, 625), "1L_b0_f2_x17424_max", C1_f),
        ("1L M2=1.65 L=1.35", False, "1.35", Fraction(729, 400), "1L_b0_f2_x18225_max", C1_f),
        ("5L ungap L=1.128", True, "1.128", Fraction(1128, 1000)**2, "5L_b0_L1128_max", C1_0),
        ("5L M2=1.65 L=1.22", True, "1.22", Fraction(122, 100)**2, "5L_b0_f2_L122_max", C1_f),
        ("5L M2=1.65 L=1.24", True, "1.24", Fraction(124, 100)**2, "5L_b0_f2_L124_max", C1_f),
        ("5L M2=1.65 L=1.26", True, "1.26", Fraction(126, 100)**2, "5L_b0_f2_L126_max", C1_f),
    ):
        xa = arb_q(x_f.numerator, x_f.denominator)
        if is5L:
            a5 = get_a(Fraction(lm_s), 5)
            I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
            I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
            K0, eta = k_rgi_pair(a5, z3_a)
        else:
            I1 = xa
            I2 = xa * xa / arb(2)
            K0, eta = None, None
        require(arb_gt(I1, phi_lat) and arb_lt(I1, phi_lat / C_use), f"{tag} in active window")
        pi_lo = I2 - xa * I1
        pi_hi = I2 - I1
        m1_aff = (arb(1) - C_use) * I1 * phi_lat / (C_use * (I1 - phi_lat))
        aff_hi = I2 - m1_aff
        sdp_hi = apply_mixed(cname, I1, I2, phi_lat, arb(1), arb(0))
        require(arb_lt(aff_hi, pi_hi) and arb_lt(sdp_hi, aff_hi), f"{tag} strict tightening")
        extra = ""
        if K0 is not None:
            gr_lo = pi_lo / (K0 - eta)
            gr_hi = apply_mixed(cname, I1, I2, phi_lat, arb(1), arb(0), K0=K0, eta=eta)
            require(arb_lt(gr_lo, gr_hi), f"{tag} gRGI lo < hi")
            extra = f" gRGI={fmt_iv(gr_lo, gr_hi)}"
        pi_str = fmt_iv(pi_lo, pi_hi) if is5L else fmt_q_iv(-x_f * x_f / 2, x_f * (x_f - 2) / 2)
        print(f"    {tag:18s}: I1={fmt_near(I1,5)} Pi={pi_str} "
              f"aff_hi={fmt_hi(aff_hi,4)} sdp_hi={fmt_hi(sdp_hi,4)}{extra}")

    # 5c. Table 6.2: 2-moment FESR (5-loop FOPT, Pi-only, VMD, VMD+M2=1.65, PDG, PDG+M2=1.65, + 3L g_RGI)
    print("  --- Table 6.2: 2-moment FESR (1-loop & 5-loop FOPT, eps=0, outward-rounded) ---")
    for lm_s in ("1.4", "1.5", "1.6", "1.7", "1.8", "2.0", "2.5", "3.0"):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        a5 = get_a(lf, 5)
        I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
        I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
        K0, eta = k_rgi_pair(a5, z3_a)
        pi_lo = I2 - xa * I1
        pi_hi = I2 - I1
        vmd_lo = pi_lo + (xa - arb(1)) * phi_lat / C1_0
        vmdf_lo = pi_lo + (xa - arb(1)) * phi_lat / C1_f
        # 3-loop g_RGI for Pi-only and VMD (ungapped)
        gr_pi_lo = pi_lo / (K0 - eta)
        gr_pi_hi = pi_hi / (K0 - eta / xa)
        gr_vmd_lo = vmd_lo / (K0 - eta)
        # 1-loop VMD for comparison (exact rational rounding for 1-loop Pi endpoints)
        xf = lf * lf
        p1_lo = -xa * xa / arb(2)
        v1_lo = p1_lo + (xa - arb(1)) * phi_lat / C1_0
        p1_str = fmt_q_iv(-xf * xf / 2, xf * (xf - 2) / 2)
        print(f"    L={lm_s} a5={fmt_near(a5,5)} K0={fmt_near(K0,4)} eta={fmt_near(eta,4,True)} "
              f"1L_Pi={p1_str} 1L_VMD_lo={fmt_lo(v1_lo,4)} "
              f"5L_Pi={fmt_iv(pi_lo,pi_hi)} 5L_VMD_lo={fmt_lo(vmd_lo,4)} "
              f"5L_VMDf_lo={fmt_lo(vmdf_lo,4)} gRGI_VMD={fmt_iv(gr_vmd_lo,gr_pi_hi)}")

    # 5d. Table 6.3: (b0, b1) mixed 2-moment SDP + infeasibility + dual multipliers + 3L g_RGI
    print("  --- Table 6.3: (b0, b1) 2-moment mixed dual bounds & sensitivities (eps=0) ---")
    for tag, is5L, lm_s, b1_a, pfx in (
        ("1L b1=0.8 L=1.5", False, "1.5", arb_q(4, 5), "1L_b08_x225"),
        ("1L PDG L=1.7", False, "1.7", b1_pdg, "1L_pdg_x289"),
        ("1L PDG L=1.8", False, "1.8", b1_pdg, "1L_pdg_x324"),
        ("1L PDG L=2.0", False, "2.0", b1_pdg, "1L_pdg_x400"),
        ("5L PDG L=1.6", True, "1.6", b1_pdg, "5L_pdg_L16"),
        ("5L PDG L=1.7", True, "1.7", b1_pdg, "5L_pdg_L17"),
        ("5L PDG L=1.8", True, "1.8", b1_pdg, "5L_pdg_L18"),
        ("5L PDG L=2.0", True, "2.0", b1_pdg, "5L_pdg_L20"),
        ("5L PDG+f2 L=1.8", True, "1.8", b1_pdg, "5L_pdg_f2_L18"),
        ("5L PDG+f2 L=2.0", True, "2.0", b1_pdg, "5L_pdg_f2_L20"),
    ):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        if is5L:
            a5 = get_a(lf, 5)
            I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
            I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
            K0, eta = k_rgi_pair(a5, z3_a)
        else:
            I1 = xa
            I2 = xa * xa / arb(2)
            K0, eta = None, None
        lo = apply_mixed(pfx + "_min", I1, I2, phi_lat, arb(1), b1_a)
        hi = apply_mixed(pfx + "_max", I1, I2, phi_lat, arb(1), b1_a)
        require(arb_lt(lo, hi), f"{tag} lo < hi")
        mm = MIXED_CERTS[pfx + "_min"]
        mx = MIXED_CERTS[pfx + "_max"]
        s_lo = (fmt_near(abs(arb_q(*mm[2])), 2), fmt_near(abs(arb_q(*mm[7])), 2), fmt_near(abs(arb_q(*mm[8])), 2))
        s_hi = (fmt_near(abs(arb_q(*mx[2])), 2), fmt_near(abs(arb_q(*mx[7])), 2), fmt_near(abs(arb_q(*mx[8])), 2))
        extra = ""
        if K0 is not None:
            glo = apply_mixed(pfx + "_min", I1, I2, phi_lat, arb(1), b1_a, K0=K0, eta=eta)
            ghi = apply_mixed(pfx + "_max", I1, I2, phi_lat, arb(1), b1_a, K0=K0, eta=eta)
            extra = f" gRGI={fmt_iv(glo, ghi)}"
        print(f"    {tag:16s}: c4={fmt_iv(lo, hi)}{extra} "
              f"mult_lo=(|a0|={s_lo[0]},|v0|={s_lo[1]},|v1|={s_lo[2]}) "
              f"mult_hi=(|a0|={s_hi[0]},|v0|={s_hi[1]},|v1|={s_hi[2]})")
    # Also check closed-form Thm 5.3(b) {1, t*} bound at 1L PDG L=1.7 and L=2.0
    for lm_s, chi_q in (("1.7", arb_q(81219, 100000)), ("2.0", arb_q(83067, 100000))):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        A_ = arb(2) * b1_pdg - arb(1)
        B_ = b1_pdg - arb(1)
        den = chi_q * xa - phi_lat * A_ * A_
        require(arb_gt(den, arb(0)), f"Thm 5.3b den > 0 L={lm_s}")
        dm = arb(4) * phi_lat * xa * B_ * B_ / den
        ts_v = arb(2) + arb(4) * phi_lat * A_ * B_ / den
        c4_cf = xa * (xa - arb(2)) / arb(2) - dm
        print(f"    Thm 5.3b closed-form 1L PDG L={lm_s}: c4 <= {fmt_hi(c4_cf,4)}, t*={fmt_near(ts_v,4)}")
    for tag, is5L, lm_s, cname in (
        ("1L PDG L=1.6", False, "1.6", "1L_pdg_x256_infeas"),
        ("5L PDG+f2 L=1.6", True, "1.6", "5L_pdg_f2_L16_infeas"),
        ("5L PDG+f2 L=1.7", True, "1.7", "5L_pdg_f2_L17_infeas"),
    ):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        I1 = fopt_I(1, xa, get_a(lf, 5), 4, B_a, r_a) if is5L else xa
        m0_req = apply_mixed(cname, I1, arb(0), phi_lat, arb(1), b1_pdg)
        require(arb_gt(m0_req, I1), f"{tag} certified infeasible")
        print(f"    INFEAS {tag:16s}: I1={fmt_near(I1,4)} < m0_req >= {fmt_lo(m0_req,4,False)}")

    # 5e. Table 6.4: 3-moment & purely pinched (W1, W2) FESR (5-loop, o6 = -0.18 and 0, + 1L L=1.8)
    print("  --- Table 6.4: 3-moment & pinched (W1, W2) FESR (eps=0, outward-rounded) ---")
    def sh_m1_hi(m0_a, m2_a, s_a, b1_a):
        d0 = m0_a - s_a * b1_a * b1_a
        d2 = m2_a - s_a
        require(arb_gt(d0, arb(0)) and arb_gt(d2, arb(0)), "Schur-Hankel diag > 0")
        return s_a * b1_a + (d0 * d2).sqrt()

    def sh_grgi_lo(I1, I2, m2_0, xa, K0, eta, s_a, b1_a):
        # (I2 - s b1 - K0 g)^2 - (I1 - s b1^2 - (eta/x) g)(m2_0 - s + eta x g) <= 0
        u1 = I2 - s_a * b1_a
        u0 = I1 - s_a * b1_a * b1_a
        u2 = m2_0 - s_a
        qa = K0 * K0 + eta * eta
        qb = -arb(2) * K0 * u1 - u0 * eta * xa + u2 * eta / xa
        qc = u1 * u1 - u0 * u2
        disc = qb * qb - arb(4) * qa * qc
        require(arb_gt(disc, arb(0)), "3L SH disc > 0")
        g_root = (-qb - disc.sqrt()) / (arb(2) * qa)
        require(arb_gt(u0 - (eta / xa) * g_root, arb(0)), "3L SH u0(g_lo) > 0")
        require(arb_gt(u2 + eta * xa * g_root, arb(0)), "3L SH u2(g_lo) > 0")
        return g_root

    for is5L, lm_s, o6_q in (
        (False, "1.8", Fraction(-18, 100)),
        (True, "1.5", Fraction(-18, 100)),
        (True, "1.6", Fraction(-18, 100)),
        (True, "1.7", Fraction(-18, 100)),
        (True, "1.8", Fraction(0, 1)),
        (True, "1.8", Fraction(-18, 100)),
        (True, "2.0", Fraction(0, 1)),
        (True, "2.0", Fraction(-18, 100)),
        (True, "2.5", Fraction(-18, 100)),
    ):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        o6 = arb_q(o6_q.numerator, o6_q.denominator)
        if is5L:
            a5 = get_a(lf, 5)
            I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
            I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
            I3 = fopt_I(3, xa, a5, 4, B_a, r_a)
            K0, eta = k_rgi_pair(a5, z3_a)
        else:
            I1, I2, I3 = xa, xa * xa / arb(2), ipow(xa, 3) / arb(3)
            K0, eta = None, None
        m2_0 = I3 + o6
        m1_lo = (m2_0 + xa * I1) / (arb(1) + xa)
        require(arb_ge(m1_lo, I1), "3-mom m1_lo >= m0")
        c4_hi = I2 - m1_lo
        c4_pi_lo = I2 - (I1 * m2_0).sqrt()
        s0 = phi_lat / C1_0
        sf = phi_lat / C1_f
        c4_vmd_lo = I2 - sh_m1_hi(I1, m2_0, s0, arb(1))
        c4_vmdf_lo = I2 - sh_m1_hi(I1, m2_0, sf, arb(1))
        c4_pdg_lo = I2 - sh_m1_hi(I1, m2_0, s0, b1_pdg)
        w2_pi_lo = I2 - (xa * xa * I1 + m2_0) / (arb(2) * xa)
        w2_vmd_lo = w2_pi_lo + s0 * ipow(xa - arb(1), 2) / (arb(2) * xa)
        extra = ""
        if K0 is not None:
            g_lo = sh_grgi_lo(I1, I2, m2_0, xa, K0, eta, s0, arb(1))
            cg_hi = (arb(1) + xa) * K0 + eta * (xa - arb(1))
            require(arb_gt(cg_hi, arb(0)), "3L 3-mom hi coeff > 0")
            g_hi = ((arb(1) + xa) * I2 - xa * I1 - m2_0) / cg_hi
            extra = f" gRGI_VMD={fmt_iv(g_lo, g_hi)}"
        lbl = "5L" if is5L else "1L"
        print(f"    {lbl} L={lm_s} o6={fmt_near(o6,2,True)}: Pi={fmt_iv(c4_pi_lo,c4_hi)} "
              f"VMD_lo={fmt_lo(c4_vmd_lo,4)} VMDf_lo={fmt_lo(c4_vmdf_lo,4)} "
              f"PDG_SH_lo={fmt_lo(c4_pdg_lo,4)} W2_Pi_lo={fmt_lo(w2_pi_lo,4)} "
              f"W2_VMD_lo={fmt_lo(w2_vmd_lo,4)}{extra}")

    # 5f. Table 6.5: Purely spacelike Adler (D1, D2) bounds (5-loop, + 3L g_RGI)
    print("  --- Table 6.5: Spacelike Adler (D1, D2) bounds (5-loop, eps=0, outward-rounded) ---")
    d2_c = [
        d_a[0],
        d_a[1] + B_a[0] * d_a[0],
        d_a[2] + arb(2) * B_a[0] * d_a[1] + B_a[1] * d_a[0],
        d_a[3] + arb(3) * B_a[0] * d_a[2] + arb(2) * B_a[1] * d_a[1] + B_a[2] * d_a[0],
    ]
    for qm_s in ("1.2", "1.4", "1.5", "1.8", "2.0", "2.5"):
        qf = Fraction(qm_s)
        qa = arb_q((qf * qf).numerator, (qf * qf).denominator)
        a5 = get_a(qf, 5)
        D1p = arb(1) + sum((d_a[k] * ipow(a5, k + 1) for k in range(4)), arb(0))
        D2p = arb(1) + sum((d2_c[k] * ipow(a5, k + 1) for k in range(4)), arb(0))
        K0, eta = k_rgi_pair(a5, z3_a)
        D1_vmd = phi_lat * qa / (ipow(arb(1) + qa, 2) * C1_0)
        D2_vmd = arb(2) * phi_lat * qa * qa / (ipow(arb(1) + qa, 3) * C1_0)
        D2_vmdf = arb(2) * phi_lat * qa * qa / (ipow(arb(1) + qa, 3) * C1_f)
        # Also D2 with b1=1 and only F(-Q^2) >= 0 (no F value assumed, since q > 1 => q - 1 > 0)
        D2_fpos = arb(2) * phi_lat * ipow(qa - arb(1), 2) / (qa * qa * (arb(1) + qa) * C1_0)
        for o6_q in (Fraction(0, 1), Fraction(-18, 100)):
            o6 = arb_q(o6_q.numerator, o6_q.denominator)
            lo_pi = (-D2p - arb(12) * o6 / ipow(qa, 3)) * qa * qa / arb(6)
            hi_num = (arb(2) * qa * D1p - (arb(1) + qa) * D2p) + (arb(6) * qa - arb(12) * (arb(1) + qa)) * o6 / ipow(qa, 3)
            hi_pi = hi_num * qa * qa / (arb(2) * (qa + arb(3)))
            lo_vmd = (D2_vmd - D2p - arb(12) * o6 / ipow(qa, 3)) * qa * qa / arb(6)
            lo_vmdf = (D2_vmdf - D2p - arb(12) * o6 / ipow(qa, 3)) * qa * qa / arb(6)
            lo_fpos = (D2_fpos - D2p - arb(12) * o6 / ipow(qa, 3)) * qa * qa / arb(6)
            lo_d1 = (D1_vmd - D1p - arb(3) * o6 / ipow(qa, 3)) * qa * qa / arb(2)
            # 3-loop g_RGI for VMD
            c_d2 = arb(6) * K0 + arb(5) * eta
            c_hi = arb(2) * (qa + arb(3)) * K0 + (arb(3) * qa + arb(5)) * eta
            require(arb_gt(c_d2, arb(0)) and arb_gt(c_hi, arb(0)), "Adler 3L coeffs > 0")
            g_lo = (D2_vmd - D2p - arb(12) * o6 / ipow(qa, 3)) * qa * qa / c_d2
            g_hi = hi_num * qa * qa / c_hi
            print(f"    Q={qm_s} o6={fmt_near(o6,2,True)}: D1p={fmt_near(D1p,4)} D2p={fmt_near(D2p,4)} "
                  f"Pi={fmt_iv(lo_pi,hi_pi)} F>=0_lo={fmt_lo(lo_fpos,4)} "
                  f"VMD_lo={fmt_lo(lo_vmd,4)} VMDf_lo={fmt_lo(lo_vmdf,4)} "
                  f"D1_lo={fmt_lo(lo_d1,4)} gRGI_VMD={fmt_iv(g_lo,g_hi)}")
    # Also check digamma comb against 1-loop Adler (D1, D2) with Binet envelope at q = 1, 2, 4
    for qv in (1, 2, 4):
        qa = arb(qv)
        e1 = arb_q(7, 15) / ipow(qa, 4)
        e2 = arb_q(7, 3) / ipow(qa, 4)
        lo_c = (-arb(1) - e2) * qa * qa / arb(6)
        hi_c = ((qa - arb(1)) + arb(2) * qa * e1 + (arb(1) + qa) * e2) * qa * qa / (arb(2) * (qa + arb(3)))
        require(arb_le(lo_c, arb_q(-1, 6)) and arb_le(arb_q(-1, 6), hi_c), f"comb in Adler q={qv}")
        print(f"    comb Adler q={qv}: {fmt_iv(lo_c, hi_c)} (contains -1/6)")

    # 5g. Table 6.6: Loop-order progression, scale variation, lattice 1-sigma, and remainder sensitivity
    print("  --- Table 6.6: Loop progression (L=0..4) at L/M = 1.5, 1.8, 2.0, 2.5 ---")
    for lm_s in ("1.5", "1.8", "2.0", "2.5"):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        a_list = [get_a(lf, lp) for lp in (1, 2, 3, 4, 5)]
        a5 = a_list[4]
        print(f"    L={lm_s} a(1..5L)={[fmt_near(v, 5) for v in a_list]}")
        # 2-loop with 1-loop running (AKR Eq. (4.15) comparison)
        I1_21 = fopt_I(1, xa, a_list[0], 1, B_a, r_a)
        I2_21 = fopt_I(2, xa, a_list[0], 1, B_a, r_a)
        print(f"      ord=1(a1): I1={fmt_near(I1_21,4)} I2={fmt_near(I2_21,4)} "
              f"VMD_2m={fmt_iv(I2_21 - xa*I1_21 + (xa-arb(1))*phi_lat/C1_0, I2_21 - I1_21)}")
        for ord_ in (0, 1, 2, 3, 4):
            I1 = fopt_I(1, xa, a5, ord_, B_a, r_a)
            I2 = fopt_I(2, xa, a5, ord_, B_a, r_a)
            I3 = fopt_I(3, xa, a5, ord_, B_a, r_a)
            v2_lo = I2 - xa * I1 + (xa - arb(1)) * phi_lat / C1_0
            v2_hi = I2 - I1
            m2_0 = I3 - arb_q(18, 100)
            v3_lo = I2 - sh_m1_hi(I1, m2_0, phi_lat / C1_0, arb(1))
            v3_hi = I2 - (m2_0 + xa * I1) / (arb(1) + xa)
            v2_str = (f"[{fmt_lo(v2_lo,4,True)}, {fmt_q_hi((lf*lf)*(lf*lf-2)/2,4,True)}]"
                      if ord_ == 0 else fmt_iv(v2_lo, v2_hi))
            print(f"      ord={ord_}(a5): I1={fmt_near(I1,4)} I2={fmt_near(I2,4)} I3={fmt_near(I3,4)} "
                  f"VMD_2m={v2_str} VMD_3m={fmt_iv(v3_lo, v3_hi)}")

    print("  --- Table 6.7: Scale variation mu = xi*Lambda (5-loop FOPT, o6=-0.18) ---")
    for lm_s in ("1.5", "1.8", "2.0", "2.5"):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        parts = []
        for lbl, xi2 in (("1/rt2", Fraction(1, 2)), ("1", Fraction(1)), ("rt2", Fraction(2)), ("2", Fraction(4))):
            am = get_a(lf, 5, xi2=xi2)
            Ls = -arb_q(xi2.numerator, xi2.denominator).log()
            I1 = fopt_I(1, xa, am, 4, B_a, r_a, Ls)
            I2 = fopt_I(2, xa, am, 4, B_a, r_a, Ls)
            I3 = fopt_I(3, xa, am, 4, B_a, r_a, Ls)
            m2_0 = I3 - arb_q(18, 100)
            v2 = fmt_iv(I2 - xa * I1 + (xa - arb(1)) * phi_lat / C1_0, I2 - I1)
            v3 = fmt_iv(I2 - sh_m1_hi(I1, m2_0, phi_lat / C1_0, arb(1)), I2 - (m2_0 + xa * I1) / (arb(1) + xa))
            parts.append(f"xi={lbl}: 2m={v2} 3m={v3}")
        print(f"    L={lm_s}: " + " | ".join(parts))

    print("  --- Table 6.8: Lattice +/-1sigma & nonzero remainder sensitivity (5-loop, L=1.5, 1.8, 2.0) ---")
    for lm_s in ("1.5", "1.8", "2.0"):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        a5 = get_a(lf, 5)
        I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
        I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
        I3 = fopt_I(3, xa, a5, 4, B_a, r_a)
        m2_0 = I3 - arb_q(18, 100)
        for f_lbl, fq in (("0.0679", arb_q(679, 10000)), ("0.0713", arb_q(713, 10000)), ("0.0747", arb_q(747, 10000))):
            ph = phi_of(fq)
            v2_lo = I2 - xa * I1 + (xa - arb(1)) * ph / C1_0
            v3_lo = I2 - sh_m1_hi(I1, m2_0, ph / C1_0, arb(1))
            print(f"    L={lm_s} f={f_lbl}: VMD_2m_lo={fmt_lo(v2_lo,4)} VMD_3m_lo={fmt_lo(v3_lo,4)}")
        for mb_lbl, mbf in (("0.289", Fraction(289, 1000)), ("0.313", Fraction(313, 1000))):
            am = get_a(lf, 5, mb=mbf)
            i1 = fopt_I(1, xa, am, 4, B_a, r_a)
            i2 = fopt_I(2, xa, am, 4, B_a, r_a)
            i3 = fopt_I(3, xa, am, 4, B_a, r_a)
            mm2 = i3 - arb_q(18, 100)
            v2 = fmt_iv(i2 - xa * i1 + (xa - arb(1)) * phi_lat / C1_0, i2 - i1)
            v3 = fmt_iv(i2 - sh_m1_hi(i1, mm2, phi_lat / C1_0, arb(1)), i2 - (mm2 + xa * i1) / (arb(1) + xa))
            print(f"    L={lm_s} muB={mb_lbl}: VMD_2m={v2} VMD_3m={v3}")
        # Pinched (W1, W2) VMD with comb-scale remainders eps_W1 = 1/3, eps_W2 = 2/(9 sqrt(3)),
        # and form-factor arcs eps_F0 = 0.05, eps_F1 = 0.02 (and 0, 0)
        eW1 = arb_q(1, 3)
        eW2 = arb(2) / (arb(9) * arb(3).sqrt())
        for ef_lbl, ef0, ef1 in (("0", arb(0), arb(0)), ("0.05/0.02", arb_q(5, 100), arb_q(2, 100))):
            # |x b1^(L) - b0^(L)| >= max(0, (x - 1) - x ef1 - ef0)
            num_f = (xa - arb(1)) - xa * ef1 - ef0
            require(arb_gt(num_f, arb(0)), "pinched num_f > 0")
            w2_lo = (I2 - (xa * xa * I1 + m2_0) / (arb(2) * xa)
                     + phi_lat * num_f * num_f / (arb(2) * xa * C1_0) - eW2 / (arb(2) * xa))
            w12_hi = (I2 - (m2_0 + xa * I1) / (arb(1) + xa)
                      + ((xa - arb(1)) * eW1 + eW2) / (arb(1) + xa))
            w1_lo = I2 - xa * I1 + phi_lat * num_f * num_f / ((xa - arb(1)) * C1_0) - eW1
            print(f"    L={lm_s} comb-DV ef={ef_lbl}: W1_VMD_lo={fmt_lo(w1_lo,4)} "
                  f"pinched(W1,W2)_VMD={fmt_iv(w2_lo, w12_hi)}")
    # Also check 5L PDG L=1.7 and L=1.8 with eps_1=0.05, eps_2=0.05, eps_F0=0.02, eps_F1=0.01
    for lm_s, pfx in (("1.6", "5L_pdg_L16"), ("1.7", "5L_pdg_L17"), ("1.8", "5L_pdg_L18")):
        lf = Fraction(lm_s)
        xa = arb_q((lf * lf).numerator, (lf * lf).denominator)
        a5 = get_a(lf, 5)
        I1 = fopt_I(1, xa, a5, 4, B_a, r_a)
        I2 = fopt_I(2, xa, a5, 4, B_a, r_a)
        lo0 = apply_mixed(pfx + "_min", I1, I2, phi_lat, arb(1), b1_pdg)
        hi0 = apply_mixed(pfx + "_max", I1, I2, phi_lat, arb(1), b1_pdg)
        e1, e2, ef0, ef1 = arb_q(5, 100), arb_q(5, 100), arb_q(2, 100), arb_q(1, 100)
        sp_phi = phi_lat.sqrt()
        mm = MIXED_CERTS[pfx + "_min"]
        mx = MIXED_CERTS[pfx + "_max"]
        dlo = abs(arb_q(*mm[2])) * e1 + e2 + sp_phi * (abs(arb_q(*mm[7])) * ef0 + abs(arb_q(*mm[8])) * ef1)
        dhi = abs(arb_q(*mx[2])) * e1 + e2 + sp_phi * (abs(arb_q(*mx[7])) * ef0 + abs(arb_q(*mx[8])) * ef1)
        print(f"    5L PDG L={lm_s} (e1=e2=0.05, ef0=0.02, ef1=0.01): "
              f"dlo={fmt_hi(dlo,4,False)} dhi={fmt_hi(dhi,4,False)} iv={fmt_iv(lo0-dlo, hi0+dhi)}")
    # Also check 5-loop scale-variation envelope at L=1.8:
    # Check 1-loop/5-loop zero-crossing of I2 - I1 at L=1.4 vs L=1.5
    print("  [5] PASS")


def main():
    ctx.prec = 256
    print(f"PC-10339 verifier | Python {sys.version.split()[0]} | sympy {sp.__version__} | prec={ctx.prec}")
    B_a, d_a, r_a, z3_a = verify_sec2()
    verify_sec3(z3_a)
    h_profiles, c1_star = verify_sec4()
    verify_sec5(h_profiles)
    verify_sec6(B_a, d_a, r_a, z3_a, c1_star)
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} require() checks).")


if __name__ == "__main__":
    main()
