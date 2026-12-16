# F-SCI-3 commit 1 [presentation] (gauge named in the CD and CPL captions): expected snapshot differences

Written 14/12/2026 before any check. Only report.tex changes: the sentence "Rotatory strengths in the length gauge,
R(length), which depends on the origin of the program." added to the CD caption of camphor_g09, camphor_orca,
hcfclbr_g09, hcfclbr_orca (one each) and to the CPL caption of camphor_g09 and camphor_orca (one each).
No value, no file (pictures, JSON) difference; the 8 other cases unchanged.

## Check result (job 63251, fast 63252 = 685 passed; read 14/12/2026)
As predicted: no value difference in the 12 cases; report.tex (and its copy <case>_full_report.tex, the one file
difference) changes in camphor_g09 and camphor_orca (CD and CPL captions: 2 hunks each) and hcfclbr_g09 and
hcfclbr_orca (CD caption: 1 hunk each), each hunk adding the gauge sentence only; the 8 other cases identical.
