# Pixel tolerance of the portable snapshot mode: noise against real changes (10/12/2026)

Tool: pixcmp.py (results pixcmp_results.json). Per picture: share of pixels differing (any channel), share
differing by more than 64/255, largest channel difference.

| pairs | pictures | share differing | share > 64/255 | largest difference |
|---|---:|---|---|---|
| noise, Debian 13 vs cluster (TDIP-T3 excluded, fixed by 477f2c7) | 7 | 0-1.03 % | 0 | 1-40 |
| noise, two cluster runs, pictures the change does not touch (MEP, topology, dipoles) | 7 | 0.36-1.15 % | 0 | 2-20 |
| real, grid reduction k=1 -> 2 (study 09/12) | 193 | 2.67-37 % | 0.008-0.56 % | 123-255 |
| real, iso-value rule of 07/12 (iso-surface pictures) | 185 | 13-58 % | 5.5-23 % | 239-255 |
| real, TDIP-T3 centre (477f2c7) | 1 | 11.2 % | 3.8 % | 255 |

The 2 % threshold approved by Thomas Cauchy (10/12/2026) separates these sets (noise <= 1.15 %, real >= 2.67 %),
with a thin margin. A second criterion separates them without margin problem: no noise pixel differs by more
than 40/255, every real change has pixels differing by 123/255 or more. Proposed: a picture differs when more
than 2 % of its pixels differ OR one pixel differs by more than 64/255 (a small lobe or label that appears
or disappears changes few pixels, but strongly).
