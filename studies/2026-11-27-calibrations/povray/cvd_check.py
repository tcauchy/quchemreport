"""Colour-vision-deficiency check of iso-surface colour pairs (Machado 2009, severity 1.0;
CIEDE2000 between the two colours and against the white background)."""
import sys
import numpy as np
M = {"protan": [[0.152286,1.052583,-0.204868],[0.114503,0.786281,0.099216],[-0.003882,-0.048116,1.051998]],
     "deutan": [[0.367322,0.860646,-0.227968],[0.280085,0.672501,0.047413],[-0.011820,0.042940,0.968881]],
     "tritan": [[1.255528,-0.076749,-0.178779],[-0.078411,0.930809,0.147602],[0.004733,0.691367,0.303900]]}
lin = lambda c: np.where(c <= 0.04045, c/12.92, ((c+0.055)/1.055)**2.4)
srgb = lambda c: np.where(c <= 0.0031308, 12.92*c, 1.055*np.clip(c,0,1)**(1/2.4)-0.055)
def sim(rgb, kind):
    return rgb if kind == "normal" else srgb(np.clip(np.array(M[kind]) @ lin(np.array(rgb)), 0, 1))
def lab(c):
    xyz = np.array([[0.4124564,0.3575761,0.1804375],[0.2126729,0.7151522,0.0721750],[0.0193339,0.1191920,0.9503041]]) @ lin(np.array(c, float))
    t = xyz / np.array([0.95047, 1.0, 1.08883])
    f = np.where(t > (6/29)**3, np.cbrt(t), t/(3*(6/29)**2) + 4/29)
    return np.array([116*f[1]-16, 500*(f[0]-f[1]), 200*(f[1]-f[2])])
def de(a, b):
    """CIEDE2000 (Sharma, Wu, Dalal 2005)."""
    L1,a1,b1 = lab(a); L2,a2,b2 = lab(b)
    C1, C2 = np.hypot(a1,b1), np.hypot(a2,b2); Cm = (C1+C2)/2
    G = 0.5*(1-np.sqrt(Cm**7/(Cm**7+25**7)))
    a1p, a2p = (1+G)*a1, (1+G)*a2
    C1p, C2p = np.hypot(a1p,b1), np.hypot(a2p,b2)
    h1p = np.degrees(np.arctan2(b1,a1p)) % 360; h2p = np.degrees(np.arctan2(b2,a2p)) % 360
    dL, dC = L2-L1, C2p-C1p
    dh = 0 if C1p*C2p == 0 else (h2p-h1p if abs(h2p-h1p) <= 180 else h2p-h1p-360*np.sign(h2p-h1p))
    dH = 2*np.sqrt(C1p*C2p)*np.sin(np.radians(dh/2))
    Lm, Cmp = (L1+L2)/2, (C1p+C2p)/2
    if C1p*C2p == 0: hm = h1p+h2p
    elif abs(h1p-h2p) <= 180: hm = (h1p+h2p)/2
    else: hm = (h1p+h2p+360)/2 if h1p+h2p < 360 else (h1p+h2p-360)/2
    T = 1-0.17*np.cos(np.radians(hm-30))+0.24*np.cos(np.radians(2*hm))+0.32*np.cos(np.radians(3*hm+6))-0.20*np.cos(np.radians(4*hm-63))
    SL = 1+0.015*(Lm-50)**2/np.sqrt(20+(Lm-50)**2); SC = 1+0.045*Cmp; SH = 1+0.015*Cmp*T
    RT = -2*np.sqrt(Cmp**7/(Cmp**7+25**7))*np.sin(np.radians(60*np.exp(-((hm-275)/25)**2)))
    return float(np.sqrt((dL/SL)**2+(dC/SC)**2+(dH/SH)**2+RT*(dC/SC)*(dH/SH)))
# Sharma 2005 test pair 1: expected 2.0425
_L = lambda L,a,b: None
hx = lambda h: tuple(int(h[i:i+2],16)/255 for i in (1,3,5))
pairs = {"MO   purple/white": ((0.4,0,0.235),(0.95,0.90,0.93)),
         "EDD  teal/white": ((0,0.5,0.5),(0.95,0.90,0.93)),
         "NTO  old green/gold": ((0.05,0.53,0.18),(0.95,0.65,0.05))}
for h in sys.argv[1:]:
    a, b = h.split("/"); pairs["NTO  "+h] = (hx(a), hx(b))
print(f"{'pair':34s}" + "".join(f"{k:>18s}" for k in ["normal","protan","deutan","tritan"]))
print(f"{'':34s}" + "  pair  bg+  bg-  "*4)
for name, (p, n) in pairs.items():
    row = ""
    for k in ["normal","protan","deutan","tritan"]:
        sp, sn = sim(p,k), sim(n,k)
        row += f"  {de(sp,sn):4.0f} {de(sp,(1,1,1)):4.0f} {de(sn,(1,1,1)):4.0f}  "
    print(f"{name:34s}{row}")
