#!/usr/bin/env python3
"""Reviewer R1.1, R1.2, R1.3, R1.8, R2.1, R2.2, R2.6, R3.3.

Single-qubit algebra of the DD windows, (a) as designed from Eq. (4)-(5) and
(b) as compiled (gate lists read from the archived QPY, see a1_*).

Checks
 1. Phase rule (4) for n=2,3,4 and palindromic property phi_k = phi_{n+1-k},
    phi_{k+n} = phi_k + pi  -> exact cancellation for any common angle error.
 2. Deviation from identity (up to global phase) of each window under a common
    multiplicative pulse-area error eps: RX(theta) -> RX(theta(1+eps)).
 3. Net rotation axis of the residual window operator (which Pauli it preserves).
 4. First-order (average-Hamiltonian / toggling-frame) weight of a static
    Z detuning over the 800-ns window, with finite 24-ns pulses and the exact
    archived gap lists; Bare = 1 by definition.
Outputs: revision/outputs/sequence_algebra.txt, sequence_algebra.csv
"""
import numpy as np, csv
from pathlib import Path
from scipy.linalg import expm
ROOT = Path(__file__).resolve().parents[2]
I2 = np.eye(2); X = np.array([[0,1],[1,0]],complex); Y = np.array([[0,-1j],[1j,0]]); Z = np.diag([1.,-1]).astype(complex)
def RX(t): return expm(-0.5j*t*X)
def RZ(t): return expm(-0.5j*t*Z)
def Rphi(phi,t): return RZ(phi)@RX(t)@RZ(-phi)
def dev(U):
    # Frobenius distance to identity minimising over global phase
    ph = np.trace(U)/abs(np.trace(U)) if abs(np.trace(U))>1e-12 else 1
    return np.linalg.norm(U/ph - I2)
def axis(U):
    ph = np.trace(U)/abs(np.trace(U)) if abs(np.trace(U))>1e-12 else 1
    V = U/ph
    v = np.array([np.imag(np.trace(V@P))/-2 for P in (X,Y,Z)])
    n = np.linalg.norm(v); return (v/n if n>1e-14 else v), 2*np.arcsin(min(1,n))

def phases(n): return [((k-1)*(n-k)/n*np.pi) % (2*np.pi) for k in range(1,2*n+1)]
out = []
P = lambda *a: (print(*a), out.append(" ".join(str(x) for x in a)))
P("== 1. Phase rule ==")
for n in (2,3,4):
    ph = phases(n); deg = [round(np.degrees(p)) % 360 for p in ph]
    base = ph[:n]; pal = np.allclose(np.mod(np.array(base)-np.array(base[::-1]),2*np.pi),0)
    twin = np.allclose(np.mod(np.array(ph[n:])-np.array(base)-np.pi,2*np.pi),0)
    P(f"n={n}: phases(deg)={deg}  base palindromic={pal}  twin=base+pi={twin}")

# designed windows: list of (phi, theta-multiplier)
designed = {
 "XY4": [(0,1),(np.pi/2,1),(0,1),(np.pi/2,1)],
 "T4": [(p,1) for p in phases(2)],
 "T6": [(p,1) for p in phases(3)],
 "T8": [(p,1) for p in phases(4)],
}
# compiled windows (time order) from QPY: ('rx', angle/pi) or ('rz', angle/pi); RZ is virtual (exact)
compiled = {
 "XY4 (compiled)": [("rx",1),("rx",-1),("rz",-1),("rx",1),("rx",-1),("rz",-1)],
 "T4 d=0 (compiled XXXX)": [("rx",1)]*4,
 "T8 (compiled)": [("rx",1),("rx",-1),("rz",-1),("rx",-1),("rz",-1),("rx",1),("rx",1),("rx",-1),("rz",-1),("rx",-1),("rz",-1),("rx",1)],
 "T4 d=-0.1 (compiled)": [("rx",.9),("rx",.9),("rx",-.9),("rx",-.9)],
 "T4 d=+0.1 (compiled)": [("rx",-.9),("rx",-.9),("rx",.9),("rx",.9)],
 "T4 d=-0.2 (compiled)": [("rx",.8),("rx",.8),("rx",-.8),("rx",-.8)],
 "T4 d=+0.2 (compiled)": [("rx",-.8),("rx",-.8),("rx",.8),("rx",.8)],
 "T4 d=+-0.001 (compiled)": [("rx",.999),("rx",.999),("rx",-.999),("rx",-.999)],
}
def U_designed(seq, eps):
    U = I2
    for phi,m in seq: U = Rphi(phi, np.pi*m*(1+eps)) @ U
    return U
def U_compiled(seq, eps):
    U = I2
    for g,a in seq: U = (RX(np.pi*a*(1+eps)) if g=="rx" else RZ(np.pi*a)) @ U
    return U
rows=[]
P("\n== 2/3. Deviation from identity under common pulse-area error eps (pulse angle x (1+eps)) ==")
for lab,seq,f in [(k,v,U_designed) for k,v in designed.items()]+[(k,v,U_compiled) for k,v in compiled.items()]:
    ds = {e: dev(f(seq,e)) for e in (0,0.01,0.05,0.2)}
    ax, ang = axis(f(seq,0.05))
    P(f"{lab:28s} dev(eps=0)={ds[0]:.1e} dev(0.01)={ds[0.01]:.3e} dev(0.05)={ds[0.05]:.3e} dev(0.2)={ds[0.2]:.3e}  residual axis@eps=0.05={np.round(ax,3)} angle={ang:.4f} rad")
    rows.append(dict(window=lab, dev_eps0=ds[0], dev_eps001=ds[0.01], dev_eps005=ds[0.05], dev_eps02=ds[0.2], resid_axis_x=ax[0], resid_axis_y=ax[1], resid_axis_z=ax[2], resid_angle_eps005=ang))

P("\n== 4. First-order toggling-frame weight of static Z detuning (Bare = 1) ==")
# Window of 200 dt; pulses 6 dt each; gaps from archived schedule.
gaps = {"Bare":[200], "XY4":[36,35,35,35,35], "T4":[36,35,35,35,35], "T6":[24,24,24,23,23,23,23], "T8":[17]*8+[16]}
def toggling_weight(seq_kind, seqgates, gaps, nsub=200):
    # integrate U_c(t)^dag Z U_c(t) over the window; return |(1/T) int| norm relative to Z
    T = sum(gaps)+6*(len(gaps)-1); acc = np.zeros((2,2),complex); Uc = I2
    dtp = 1.0
    for i,g in enumerate(gaps):
        acc += g * (Uc.conj().T@Z@Uc)
        if i < len(gaps)-1:
            gate = seqgates[i]
            # finite pulse: split into nsub slices
            for s in range(nsub):
                if seq_kind=="designed":
                    phi,m = gate; step = Rphi(phi, np.pi*m/nsub)
                else:
                    step = gate(nsub)
                Uc = step@Uc
                acc += (6/nsub)*(Uc.conj().T@Z@Uc)
    A = acc/T
    return np.sqrt(0.5*np.real(np.trace(A.conj().T@A)))
for lab in ["Bare","XY4","T4","T6","T8"]:
    seq = [] if lab=="Bare" else designed[lab]
    w = toggling_weight("designed", seq, gaps[lab])
    signed = sum(((-1)**i)*g for i,g in enumerate(gaps[lab]))
    P(f"{lab:5s} gaps={gaps[lab]}  first-order Z-detuning weight={w:.3f}  (ideal-pulse estimate |sum(+-gaps)|/200={abs(signed)/200:.3f})")
    rows.append(dict(window=lab+" (Z-detuning first-order weight)", dev_eps0=w))
# compiled T4 at fractional angle: Z no longer simply flips
for d in (0.0,0.001,0.1,0.2):
    th = (1-d)
    seq = [lambda n,a=th: RX(np.pi*a/n)]*2+[lambda n,a=th: RX(-np.pi*a/n)]*2
    w = toggling_weight("compiled", seq, gaps["T4"])
    P(f"T4 compiled |delta|={d}: first-order Z-detuning weight={w:.3f}")
    rows.append(dict(window=f"T4 compiled |delta|={d} (Z-detuning first-order weight)", dev_eps0=w))
(ROOT/"revision/outputs/sequence_algebra.txt").write_text("\n".join(out)+"\n")
with open(ROOT/"revision/outputs/sequence_algebra.csv","w",newline="") as f:
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
