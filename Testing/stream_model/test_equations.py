"""Unit tests of the RHESSys stream model against the equations in STREAM_MODEL.md
(repository root). Each case is run through the compiled C code (driver) and through an
independent Python implementation written from the doc; outputs must agree to 1e-9 relative.

  python3 test_equations.py <driver command>     e.g.  ./driver   (or run_tests.sh, which builds it)
"""
import math, random, subprocess, sys

RTOL = 1e-9
SIG = 5.67e-8 * 86400 / 1000.0          # kJ m-2 day-1 K-4
RHOC = 4186.0

# ---------------- doc equations: particles and dissolved chemistry ----------------
def bgc_doc(P, S, I):
    Q, T = I["Q"], I["T"]
    fT = P["Q10"] ** ((T - 20) / 10)                                  # f_T = Q10^((T-20)/10)
    w = P["a"] * (Q / 86400) ** P["b"] if Q > 0 else 0.0              # w = a (Q/86400)^b
    A = w * S["L"]
    HL = Q / A if A > 0 else 0.0                                      # H_L = Q / (w L)
    R = lambda v, f=1.0: (1 - math.exp(-v * f / HL)) if (Q > 1e-9 and v > 0 and A > 0) else 0.0
    B = dict(S); I = dict(I)
    dry = Q <= 1e-9                       # zero flow: inputs stored in the reach, released on the next day with flow
    hold = {k: S.get(k, 0.0) for k in HOLD}
    if not dry:
        for k in HOLD: I[k[1:]] += hold[k]; hold[k] = 0.0
    # leaves: litter in, breakdown k fT min[1,(Q/Qbf)^b] B_leaf, split 15 % leached / 25 % C respired / rest FPOM
    B["POC"] += I["latPOC"]; B["PON"] += I["latPON"]
    share = min(1.0, (Q / S["Qbf"]) ** P["b"]) if (P["wet"] and Q > 0) else (0.0 if P["wet"] else 1.0)
    fr = min(1.0, P["k_frag"] * fT * share)
    brC, brN = fr * B["POC"], fr * B["PON"]
    B["POC"] -= brC; B["PON"] -= brN
    leachC, leachN = P["f_dom"] * brC, P["f_dom"] * brN
    respC = P["f_resp"] * brC                                         # N of the respired share stays in the residue
    B["FPOC"] += brC - leachC - respC; B["FPON"] += brN - leachN
    # FPOM respired at k_fpom fT per day; N -> NH4
    ff = min(1.0, P["k_fpom"] * fT)
    fC, fN = ff * B["FPOC"], ff * B["FPON"]
    B["FPOC"] -= fC; B["FPON"] -= fN
    # entrainment E = (1 - e^-k') B; sediment and soil OM move with FPOM
    rr = min(Q, S["Qbf"]) / S["Qbf"]
    Ec = 0.0 if dry else 1 - math.exp(-P["e_max"] * rr ** P["p"])
    Ef = 0.0 if dry else 1 - math.exp(-P["e_fpom"] * rr ** P["p"])
    sus = {}
    for k, e, src in [("POC", Ec, "CPOC"), ("PON", Ec, "CPON"), ("FPOC", Ef, "FPOC"), ("FPON", Ef, "FPON"),
                      ("SPOC", Ef, "SPOC"), ("SPON", Ef, "SPON"), ("sed", Ef, "sed")]:
        E = e * B[k]; B[k] -= E; sus[k] = I[src] + E
    # deposition D = (1 - exp(-V_dep A_bed / Q)) I_susp
    out = {}
    for k, v in [("POC", P["v_dep"]), ("PON", P["v_dep"]), ("FPOC", P["v_dep_fpom"]), ("FPON", P["v_dep_fpom"]),
                 ("SPOC", P["v_sed"]), ("SPON", P["v_sed"]), ("sed", P["v_sed"])]:
        D = sus[k] if dry else R(v) * sus[k]; B[k] += D; out[k] = sus[k] - D
    # dissolved chain: R_X = 1 - exp(-v fT / H_L); DOMr -> DOM (+ leachate) -> NH4 -> NO3
    dCr, dNr = R(P["vf_DOMr"], fT) * I["DOCr"], R(P["vf_DOMr"], fT) * I["DONr"]
    iDOC, iDON = I["DOC"] + leachC, I["DON"] + leachN
    dC, dN = R(P["vf_DOC"], fT) * iDOC, R(P["vf_DON"], fT) * iDON
    iNH4 = I["NH4"] + dN + dNr + fN
    nit = R(P["vf_nit"], fT) * iNH4
    iNO3 = I["NO3"] + nit
    den = R(P["vf_denit"], fT) * iNO3
    dis = dict(NO3=iNO3 - den, NH4=iNH4 - nit, DON=iDON - dN, DOC=iDOC - dC, DONr=I["DONr"] - dNr, DOCr=I["DOCr"] - dCr)
    if dry:
        for k in dis: hold["h" + k] += dis[k]; dis[k] = 0.0
    return dict(NO3_out=dis["NO3"], NH4_out=dis["NH4"], DON_out=dis["DON"], DOC_out=dis["DOC"],
                DONr_out=dis["DONr"], DOCr_out=dis["DOCr"],
                POC_out=out["POC"] + out["FPOC"] + out["SPOC"], PON_out=out["PON"] + out["FPON"] + out["SPON"],
                CPOC_out=out["POC"], CPON_out=out["PON"], SPOC_out=out["SPOC"], SPON_out=out["SPON"],
                sed_out=out["sed"], bPOC=B["POC"], bPON=B["PON"], bFPOC=B["FPOC"], bFPON=B["FPON"],
                bSPOC=B["SPOC"], bSPON=B["SPON"], bsed=B["sed"], CO2=dC + dCr + respC + fC, denit=den,
                nitrif=nit, H_L=HL, Frag_C=brC, **hold)

HOLD = ["hNO3", "hNH4", "hDON", "hDOC", "hDONr", "hDOCr"]
BKEYS = ["NO3_out", "NH4_out", "DON_out", "DOC_out", "DONr_out", "DOCr_out", "POC_out", "PON_out", "CPOC_out",
         "CPON_out", "SPOC_out", "SPON_out", "sed_out", "bPOC", "bPON", "bFPOC", "bFPON", "bSPOC", "bSPON", "bsed",
         "CO2", "denit", "nitrif", "H_L", "Frag_C"] + HOLD
PKEYS = ["Q10", "v_dep", "v_sed", "f_dom", "f_resp", "k_fpom", "e_fpom", "v_dep_fpom", "k_frag", "e_max", "p",
         "vf_DOC", "vf_DON", "vf_denit", "wet", "vf_nit", "vf_DOMr", "a", "b"]
SKEYS = ["L", "Qbf", "POC", "PON", "FPOC", "FPON", "SPOC", "SPON", "sed"]
IKEYS = ["NO3", "NH4", "DON", "DOC", "DONr", "DOCr", "CPOC", "CPON", "FPOC", "FPON", "SPOC", "SPON", "sed",
         "latPOC", "latPON", "Q", "T"]
DOC_P = dict(Q10=2.0, v_dep=2211.8, v_sed=0.0, f_dom=0.15, f_resp=0.25, k_fpom=0.00104, e_fpom=1.28,
             v_dep_fpom=100.2, k_frag=0.0098, e_max=0.674, p=0.0, vf_DOC=0.1, vf_DON=0.1, vf_denit=0.02, wet=1,
             vf_nit=0.5, vf_DOMr=0.04, a=12.88, b=0.42)

def mass_closes(S, I, o):
    C0 = S["POC"] + S["FPOC"] + S["SPOC"] + I["latPOC"] + I["CPOC"] + I["FPOC"] + I["SPOC"] + I["DOC"] + I["DOCr"]
    N0 = (S["PON"] + S["FPON"] + S["SPON"] + I["latPON"] + I["CPON"] + I["FPON"] + I["SPON"] + I["DON"] + I["DONr"]
          + I["NH4"] + I["NO3"])
    C0 += S.get("hDOC", 0) + S.get("hDOCr", 0)
    N0 += sum(S.get(k, 0) for k in ["hDON", "hDONr", "hNH4", "hNO3"])
    C1 = o["bPOC"] + o["bFPOC"] + o["bSPOC"] + o["POC_out"] + o["DOC_out"] + o["DOCr_out"] + o["CO2"] + o["hDOC"] + o["hDOCr"]
    N1 = (o["bPON"] + o["bFPON"] + o["bSPON"] + o["PON_out"] + o["DON_out"] + o["DONr_out"] + o["NH4_out"]
          + o["NO3_out"] + o["denit"] + o["hDON"] + o["hDONr"] + o["hNH4"] + o["hNO3"])
    S0, S1 = S["sed"] + I["sed"], o["bsed"] + o["sed_out"]
    return max(abs(C0 - C1) / (C0 + 1e-12), abs(N0 - N1) / (N0 + 1e-12), abs(S0 - S1) / (S0 + 1e-12))

# ---------------- doc equations: QUAL2K heat budget ----------------
def es(T): return 6.1275 * math.exp(17.27 * T / (237.3 + T))         # hPa

def H(T, m, S):
    fU = m["wfm"] * (596.3 + 29.81 * m["wind"] ** 2)
    TaK = m["tavg"] + 273.15
    return ((1 - 0.08) * (1 - S) * m["Kdown"] + 0.97 * ((1 - S) * m["Ldown"] + 0.97 * S * SIG * TaK ** 4)
            - 0.97 * SIG * (T + 273.15) ** 4 - fU * (es(T) - es(min(m["tdew"], m["tavg"])))
            - 0.6266 * fU * (T - m["tavg"]))

def temp_doc(m):
    drive = max(m["tavg"], 0.0)                                       # running means of max(Ta, 0)
    Tsub = m["Tsub_mem"] + (drive - m["Tsub_mem"]) * (1 - math.exp(-1 / m["tau_sub"]))
    Tgw = max(0.0, m["Tgw_mem"] + (drive - m["Tgw_mem"]) * (1 - math.exp(-1 / m["tau_gw"])) + m["dT_gw"])
    Qin = m["Q_up"] + m["Q_gw"] + m["Q_sub"]
    sumQT = m["heat_up"] + m["Q_gw"] * Tgw + m["Q_sub"] * Tsub
    bw = m["bw"]
    d = (-bw + math.sqrt(bw * bw + 4 * m["tan"] * m["A_x"])) / (2 * m["tan"])
    ws = bw + 2 * m["tan"] * d
    S = min(1.0, m["c_oh"] * m["h_can"] / ws) * (1 - math.exp(-m["k"] * m["pai"]))   # shade
    As = ws * m["len"]
    f = lambda T: sumQT - Qin * T + As / RHOC * H(T, m, S)                     # 0 = sum Q_k T_k - Q_in T + A_s/rc H(T)
    lo, hi = -60.0, 80.0                                                        # bisection, independent of Newton
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    T = max(0.5 * (lo + hi), 0.0)                                               # floored at 0 C
    return dict(T=T, Tgw=Tgw, Tsub=Tsub, S=S, f=f, As=As, Qin=Qin, Tmix=sumQT / Qin)

# ---------------- cases ----------------
def run_driver(cmd, lines):
    r = subprocess.run(cmd, shell=True, input="\n".join(lines) + "\n", capture_output=True, text=True)
    if r.returncode: sys.exit("driver failed: " + r.stderr)
    return [l.split()[1:] for l in r.stdout.splitlines()], r.stderr

def rel(a, b): return abs(a - b) / max(abs(a), abs(b), 1e-12)

def main():
    rnd = random.Random(20261214)
    drv = sys.argv[1]
    # BGC: random cases + named edge cases
    bcases = []
    for i in range(3000):
        P = dict(DOC_P) if i % 2 == 0 else {k: (v * rnd.uniform(0.2, 5) if k not in ("wet", "p") else v)
                                             for k, v in DOC_P.items()}
        if i % 2: P["wet"] = rnd.choice([0, 1]); P["p"] = rnd.choice([0.0, 0.0, 1.5]); P["v_sed"] = rnd.choice([0, 0.5, 5])
        P["f_dom"] = min(P["f_dom"], 0.5); P["f_resp"] = min(P["f_resp"], 0.45); P["b"] = min(P["b"], 0.9)
        Qbf = 10 ** rnd.uniform(4, 6)
        S = dict(L=rnd.uniform(50, 2000), Qbf=Qbf, **{k: 10 ** rnd.uniform(-3, 3) for k in SKEYS[2:]})
        I = {k: 10 ** rnd.uniform(-4, 2) for k in IKEYS[:15]}
        I["Q"] = Qbf * 10 ** rnd.uniform(-4, 0.7); I["T"] = rnd.uniform(0, 30)
        bcases.append(("random", P, S, I))
    P0 = dict(DOC_P); S0 = dict(L=500, Qbf=5e4, **{k: 1.0 for k in SKEYS[2:]}); I0 = {k: 0.1 for k in IKEYS}
    for name, upd in [("Q above bankfull", dict(Q=2e5, T=20)), ("T = 20 C (f_T = 1)", dict(Q=5e3, T=20)),
                      ("zero flow", dict(Q=0.0, T=15)), ("tiny flow", dict(Q=1.0, T=5))]:
        I = dict(I0); I.update(upd); bcases.append((name, P0, S0, I))
    lines = ["B " + " ".join(repr(float(P[k])) if k != "wet" else str(int(P[k])) for k in PKEYS) + " "
             + " ".join(repr(float(S[k])) for k in SKEYS) + " " + " ".join(repr(float(I[k])) for k in IKEYS)
             for _, P, S, I in bcases]
    res, err = run_driver(drv, lines)
    worst, wkey, mb, fails = 0.0, "", 0.0, []
    for (name, P, S, I), r in zip(bcases, res):
        c = dict(zip(BKEYS, map(float, r))); d = bgc_doc(P, S, I)
        for k in BKEYS:
            e = rel(c[k], d[k])
            if e > worst: worst, wkey = e, f"{k} ({name})"
            if e > RTOL: fails.append((name, k, c[k], d[k]))
        mb = max(mb, mass_closes(S, I, c))
    print(f"BGC: {len(bcases)} cases x {len(BKEYS)} outputs; worst rel. diff vs doc {worst:.1e} [{wkey}]; "
          f"worst mass-balance residual {mb:.1e}; failures {len(fails)}")
    for f in fails[:10]: print("   FAIL", f)
    # a reach through wet, dry, dry, wet, wet days: state carried by the C code (tag C) and by the doc version
    days = [5e3, 0.0, 0.0, 2e3, 8e3]
    St = dict(S0); lines = []; ref = []
    for j, q in enumerate(days):
        I = dict(I0); I.update(Q=q, T=12.0 + j)
        lines.append(("B " if j == 0 else "C ") + " ".join(repr(float(P0[k])) if k != "wet" else str(int(P0[k])) for k in PKEYS)
                     + " " + " ".join(repr(float(S0[k])) for k in SKEYS) + " " + " ".join(repr(float(I[k])) for k in IKEYS))
        d = bgc_doc(P0, St, I); ref.append(d)
        St = dict(L=S0["L"], Qbf=S0["Qbf"], POC=d["bPOC"], PON=d["bPON"], FPOC=d["bFPOC"], FPON=d["bFPON"],
                  SPOC=d["bSPOC"], SPON=d["bSPON"], sed=d["bsed"], **{k: d[k] for k in HOLD})
    res2, err3 = run_driver(drv, lines); err += err3
    wseq = max(rel(float(x), d[k]) for r, d in zip(res2, ref) for k, x in zip(BKEYS, r))
    print(f"Multi-day wet/dry/dry/wet/wet reach: worst rel. diff vs doc {wseq:.1e}")
    for j, (q, r) in enumerate(zip(days, res2)):
        c = dict(zip(BKEYS, map(float, r)))
        print(f"   day {j+1} Q {q:7.0f} m3/d: NO3_out {c['NO3_out']:.4f} DOC_out {c['DOC_out']:.4f} POC_out {c['POC_out']:.4f} "
              f"held NO3 {c['hNO3']:.4f} held DOC {c['hDOC']:.4f} bed FPOC {c['bFPOC']:.4f} kg")
    if wseq > RTOL: fails.append(("sequence", "", wseq, 0))
    # temperature
    tcases = []
    for i in range(3000):
        m = dict(tau_gw=365, dT_gw=1.0, tau_sub=60, c_oh=1.0, wfm=1.0, Tsub_mem=rnd.uniform(0, 25),
                 Tgw_mem=rnd.uniform(5, 18), bw=rnd.uniform(0.5, 8), len=rnd.uniform(50, 3000),
                 Q_up=10 ** rnd.uniform(1, 6), Q_gw=10 ** rnd.uniform(0, 4), Q_sub=10 ** rnd.uniform(0, 5),
                 tavg=rnd.uniform(-10, 32), Kdown=rnd.uniform(0, 30000), wind=rnd.uniform(0, 6),
                 pai=rnd.uniform(0, 8), k=rnd.uniform(0.3, 0.7), h_can=rnd.uniform(0, 35), A_x=10 ** rnd.uniform(-2, 1.5),
                 tan=rnd.uniform(0.5, 3))
        m["heat_up"] = m["Q_up"] * rnd.uniform(0, 28)
        m["tdew"] = m["tavg"] - rnd.uniform(0, 12)
        m["Ldown"] = 0.8 * SIG * (m["tavg"] + 273.15) ** 4 * rnd.uniform(0.85, 1.25)
        tcases.append(("random", m))
    big = dict(tcases[0][1]); big.update(len=1e9, Q_up=1.0, heat_up=10.0, Q_gw=0.0, Q_sub=0.0, tavg=15, tdew=8)
    zero = dict(tcases[1][1]); zero.update(len=0.0)
    tcases += [("A_s huge -> H(T) = 0", big), ("A_s = 0 -> mixing temperature", zero)]
    TK = ["tau_gw", "dT_gw", "tau_sub", "c_oh", "wfm", "Tsub_mem", "Tgw_mem", "bw", "len", "Q_up", "heat_up",
          "Q_gw", "Q_sub", "tavg", "tdew", "Kdown", "Ldown", "wind", "pai", "k", "h_can", "A_x", "tan"]
    res, err2 = run_driver(drv, ["T " + " ".join(repr(float(m[k])) for k in TK) for _, m in tcases])
    worstT = worstS = worstR = 0.0; nfail = 0
    for (name, m), r in zip(tcases, res):
        c = list(map(float, r)); d = temp_doc(m)
        dT = abs(c[0] - d["T"]); worstT = max(worstT, dT)
        worstS = max(worstS, abs(c[1] - d["Tgw"]), abs(c[2] - d["Tsub"]), abs(c[3] - d["S"]))
        if c[0] > 0: worstR = max(worstR, abs(d["f"](c[0])) / (d["Qin"] * max(1.0, abs(c[0]))))
        if dT > 1e-5: nfail += 1
    print(f"Temperature: {len(tcases)} cases; worst |T_C - T_doc| {worstT:.1e} C; worst source/shade diff "
          f"{worstS:.1e}; worst relative residual of the doc heat equation at the C root {worstR:.1e}; failures {nfail}")
    cb, mb_ = list(map(float, res[-2])), tcases[-2][1]
    S = temp_doc(mb_)["S"]
    print(f"  limit A_s huge: T = {cb[0]:.6f} C, H(T) = {H(cb[0], mb_, S):.2e} kJ/m2/day")
    cz, mz = list(map(float, res[-1])), temp_doc(tcases[-1][1])
    print(f"  limit A_s = 0: T = {cz[0]:.6f} C, mixing temperature = {max(mz['Tmix'], 0):.6f} C")
    nconv = (err + err2).count("did not converge"); nmb = (err + err2).count("mass balance")
    print(f"stderr: {nconv} non-convergence warnings, {nmb} mass-balance warnings")
    ok = not fails and nfail == 0 and nconv == 0 and nmb == 0 and mb < 1e-9
    print("ALL PASS" if ok else "SOME TESTS FAILED")
    sys.exit(0 if ok else 1)

main()
