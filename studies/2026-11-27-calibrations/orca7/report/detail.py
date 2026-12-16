"""Absolute values behind the largest relative differences of compare_json.txt (12/12/2026)."""
import json, sys
a = json.load(open("out_v61/acetone_v61/acetone_v61_results.json"))
b = json.load(open("out_v70/acetone_v70/acetone_v70_results.json"))
for la, lb in zip(a["logs"], b["logs"]):
    name = la.get("file") or la.get("path") or la.get("name")
    if la.get("frequencies_cm1"):
        print(name, "frequencies / IR intensities (6.1 -> 7.0):")
        for f1, f2, i1, i2 in zip(la["frequencies_cm1"], lb["frequencies_cm1"], la["ir_intensities_km_mol"], lb["ir_intensities_km_mol"]):
            if abs(f1 - f2) > 0.5 or abs(i1 - i2) > 0.05:
                print(f"   {f1:9.2f} {f2:9.2f}   {i1:9.3f} {i2:9.3f}")
    for key in ("excited_states", "optimized_excited_states"):
        for s1, s2 in zip(la.get(key) or [], lb.get(key) or []):
            r1, r2 = s1.get("rotatory_strength_length_1e-40_cgs"), s2.get("rotatory_strength_length_1e-40_cgs")
            f1, f2 = s1.get("oscillator_strength"), s2.get("oscillator_strength")
            e1, e2 = s1.get("energy_eV"), s2.get("energy_eV")
            if (r1 is not None and abs(r1 - r2) > 0.05) or (f1 and abs(f1 - f2) > 1e-4) or abs(e1 - e2) > 5e-4:
                print(f"   {name} {key[:9]} {s1.get('label', '')}: E {e1:.4f}/{e2:.4f} eV, f {f1:.5f}/{f2:.5f}, R {r1}/{r2}")
print("keys of a log:", sorted(a["logs"][0])[:12])
fa, fb = a["logs"][0]["frequencies_cm1"], b["logs"][0]["frequencies_cm1"]
k = max(range(len(fa)), key=lambda i: abs(fa[i] - fb[i]))
print(f"largest frequency difference: {fa[k]:.2f} -> {fb[k]:.2f} cm-1; lowest {fa[0]:.2f} -> {fb[0]:.2f}")
d = [(abs(s1["rotatory_strength_length_1e-40_cgs"] - s2["rotatory_strength_length_1e-40_cgs"]), s1["rotatory_strength_length_1e-40_cgs"], s2["rotatory_strength_length_1e-40_cgs"])
     for la, lb in zip(a["logs"], b["logs"]) for key in ("excited_states", "optimized_excited_states")
     for s1, s2 in zip(la.get(key) or [], lb.get(key) or []) if s1.get("rotatory_strength_length_1e-40_cgs") is not None]
print("largest R difference (1e-40 cgs): %.3f (%.3f -> %.3f)" % max(d))
