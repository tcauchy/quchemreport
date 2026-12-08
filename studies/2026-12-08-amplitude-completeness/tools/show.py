"""Print the ROW lines of compare.py outputs as a table (point 2b)."""
import json, sys
for path in sys.argv[1:]:
    for l in open(path):
        if not l.startswith("ROW "): continue
        r = json.loads(l[4:]); c = r["check"] or {}
        f = lambda k, fmt: (fmt % r[k]) if r.get(k) is not None else "-"
        chk = ""
        if c:
            x = c["X"]; chk = f"chk X miss {x['missing']} extra {x['extra']} d {x['max_diff'] if x['max_diff'] is None else round(x['max_diff'],5)}"
            if c.get("Y"): y = c["Y"]; chk += f" Y miss {y['missing']} extra {y['extra']}"
            chk += f" MO {'=' if c['same_MO_energies'] else '!='} dE {c['dE_cm-1']:.2f}"
        print(f"{r['case']:13} S{r['state']:<2} {str(r['sym'])[:14]:14} x2 {r['x2_printed']:.4f}/{r['x2_all']:.4f} "
              f"EDD {f('edd_rel_l2','%.3f')} rhoT {f('rhoT_rel_l2','%.3f')} dCT {f('dct_printed_pm','%.0f')}/{f('dct_all_pm','%.0f')} "
              f"max/log {f('rhoT_max_all_over_log','%.3f')} err/log {f('rhoT_max_err_over_log','%.3f')} "
              f"| Xcut: EDD {f('edd_rel_l2_Xcut_Yall','%.3f')} rhoT {f('rhoT_rel_l2_Xcut_Yall','%.3f')} "
              f"Ycut: EDD {f('edd_rel_l2_Xall_Ycut','%.3f')} rhoT {f('rhoT_rel_l2_Xall_Ycut','%.3f')} | {chk}")
