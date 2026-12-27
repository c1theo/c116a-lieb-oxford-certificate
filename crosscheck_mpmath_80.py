#!/usr/bin/env python3
"""80-digit mpmath independent numerical cross-check for C_116a WR #24 certificate."""

from fractions import Fraction
import json
from pathlib import Path
import sys
import mpmath as mp


ROOT = Path(__file__).resolve().parent


def parse_fr(s):
    a, b = s.split("/")
    return Fraction(int(a), int(b))


def fr_to_mpf(fr):
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def main():
    mp.mp.dps = 80
    cert = json.loads((ROOT / "c116a_certificate.json").read_text(encoding="utf-8"))
    pos = json.loads((ROOT / "c116a_posctrl_but2026.json").read_text(encoding="utf-8"))

    # 1. Exact Rogers simplex constant kappa = 6*sqrt(2)*(pi/3 - atan(sqrt(2)))
    kappa_exact = 6 * mp.sqrt(2) * (mp.pi / 3 - mp.atan(mp.sqrt(2)))
    kappa_cert = fr_to_mpf(parse_fr(cert["kappa"]))
    kappa_pos = fr_to_mpf(parse_fr(pos["kappa"]))
    if not (kappa_exact < kappa_cert < kappa_pos):
        sys.exit("mpmath kappa ordering failed")
    print("Rogers kappa exact (40d):", mp.nstr(kappa_exact, 40))
    print("Certified kappa margin  :", mp.nstr(kappa_cert - kappa_exact, 12))

    # 2. Exact B_*(tau) gain vs tau = 3/5
    tau_wr = parse_fr(cert["tau"])
    tau_base = parse_fr(pos["tau"])
    def B_star(t):
        return mp.mpf(3) / 10 * (t**3 / 3 - t**7 / 7)
    b_wr = B_star(fr_to_mpf(tau_wr))
    b_base = B_star(fr_to_mpf(tau_base))
    print("B_*(1507/2500)          :", mp.nstr(b_wr, 20))
    print("B_*(3/5)                :", mp.nstr(b_base, 20))
    print("Free pair budget gain   :", mp.nstr((b_wr / b_base - 1) * 100, 6) + "%")

    # 3. Exact 80-digit C_LO upper bounds
    factor = (4 * mp.pi / 3) ** (mp.mpf(1) / 3)
    for label, obj in (("WR24 (delta=3.210e-6)", cert), ("PosCtrl (delta=3.147e-6)", pos)):
        d_fr = parse_fr(obj["delta"])
        ub_fr = parse_fr(obj["upper_bound"])
        exact_ub = (mp.mpf(9) / 10 - fr_to_mpf(d_fr)) * factor
        cert_ub = fr_to_mpf(ub_fr)
        gap = cert_ub - exact_ub
        if not (0 < gap < mp.mpf("1e-12")):
            sys.exit(f"Tight 12-digit UB check failed for {label}")
        print(f"{label:26s}: exact={mp.nstr(exact_ub, 25)} < cert={mp.nstr(cert_ub, 15)} (gap={mp.nstr(gap, 6)})")

    # 4. Exact Rogers radial-cap integral H(T) at T0 = 1165/1000 over smooth active region 2a^2 + b^2 > 6*(T0^2 - 1)
    T0 = mp.mpf(1165) / 1000
    c_thresh = 6 * (T0**2 - 1)
    a_min = mp.sqrt(c_thresh / 3)  # where 2a^2 + a^2 = 3a^2 = c_thresh
    a_mid = mp.sqrt(c_thresh / 2)  # where 2a^2 = c_thresh (b_0 = 0 for a >= a_mid)
    def inner_int(a):
        b0 = mp.sqrt(max(mp.mpf(0), c_thresh - 2 * a**2))
        return mp.quad(lambda b: 1 - (6 * T0**2 / (6 + 2 * a**2 + b**2)) ** (mp.mpf(3) / 2), [b0, a])
    H_exact = 2 * (mp.quad(inner_int, [a_min, a_mid]) + mp.quad(inner_int, [a_mid, 1]))
    print("Exact H(1165/1000)      :", mp.nstr(H_exact, 20))

    print("MPMATH 80-DIGIT CROSS-CHECK PASS!")


if __name__ == "__main__":
    main()
